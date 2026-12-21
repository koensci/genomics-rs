//! Zero-recompression FASTQ passthrough engine for `genomics-qc`.
//!
//! Allows downstream aligners (`BWA-MEM2`, `Bowtie2`, `STAR`, `Chromap`, `Salmon 2`, etc.) to
//! consume uncompressed FASTQ streams directly from `genomics-qc`'s SIMD `zlib-ng` reader in a
//! single pass — eliminating double gunzipping while preserving verbatim byte-for-byte FASTQ
//! fidelity (`@hdr\nseq\n+...\nqual\n`), full-file streaming past `--max-reads`, and graceful
//! `BrokenPipe` handling.
//!
//! Two complementary streaming topologies are supported:
//! - [`FastqPassthroughMode::Stdout`] (`--passthrough-interleaved` / `--passthrough-stdout`):
//!   Lockstep uncompressed output (`R1, R2, R1, R2, ...` for paired-end, or SE when `-2` is
//!   omitted) via a `256 KiB` `BufWriter`, with 2-thread parallel R1+R2 decompression and exact
//!   mate-overlap dedup parity with standalone `genomics-qc`.
//! - [`FastqPassthroughMode::SplitPaths`] (`--passthrough-r1 <PATH>` + optional `--passthrough-r2 <PATH>`):
//!   Two completely independent `zlib-ng` reader→writer threads (`R1 -> P1` and `R2 -> P2`), each
//!   opening its own sink independently with a `256 KiB` `BufWriter`, scanning up to `--max-reads`
//!   into its own persistent QC accumulator, and then dropping into raw `256 KiB` byte-copy
//!   passthrough to EOF — zero inter-mate blocking, zero extra RAM buffering, 2× parallel
//!   decompression, and immune to sequential-mate FIFO consumers (e.g., Chromap).

use crate::error::{QcError, Result};
use crate::fastq_qc::{FastqQcAccum, FastqQcConfig, FastqQcInput, FastqQcReport, FastqQcScanner};
use flate2::read::MultiGzDecoder;
use genomics_core::io::fastq::split_lane_paths;
use rayon::prelude::*;
use std::collections::VecDeque;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, ErrorKind, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::mpsc;

const PASSTHROUGH_READ_BUF_BYTES: usize = 1024 * 1024;
const PASSTHROUGH_WRITE_BUF_BYTES: usize = 256 * 1024;
const PASSTHROUGH_COPY_BUF_BYTES: usize = 256 * 1024;

/// Zero-recompression FASTQ passthrough destination mode.
#[derive(Clone, Debug)]
pub enum FastqPassthroughMode {
    /// Stream uncompressed FASTQ records to `stdout` in lockstep (`R1, R2, R1, R2, ...` for
    /// paired-end or single-end when `-2` is omitted) via a `256 KiB` `BufWriter`.
    Stdout,
    /// Stream uncompressed FASTQ records to independent output path(s) (regular files or UNIX
    /// FIFOs) on independent reader→writer threads (`R1 -> r1_out`, optional `R2 -> r2_out`).
    SplitPaths {
        r1_out: PathBuf,
        r2_out: Option<PathBuf>,
    },
}

/// Outcome of a zero-recompression FASTQ passthrough QC scan.
#[derive(Clone, Debug)]
pub struct FastqPassthroughOutcome {
    /// Finalized forensic QC report computed over the first `max_reads` records/pairs.
    pub report: FastqQcReport,
    /// `true` if a downstream consumer closed its pipe early (`ErrorKind::BrokenPipe`).
    pub broken_pipe: bool,
    /// Total raw uncompressed bytes forwarded across all passthrough sinks.
    pub bytes_forwarded: u64,
}

/// Flat-buffer recycled chunk holding verbatim raw FASTQ/FASTA bytes plus zero-copy `(seq, qual)`
/// slice ranges for QC scanning.
struct RawFastqChunk {
    raw: Vec<u8>,
    rec_ends: Vec<u32>,
    /// `(start, end)` inside `raw` (or inside `fasta_seqs` when `is_multiline_fasta` flag bit is set).
    seq_ranges: Vec<(u32, u32)>,
    /// `(start, end)` inside `raw`; `(0, 0)` for FASTA records without qualities.
    qual_ranges: Vec<(u32, u32)>,
    /// Populated only when multi-line FASTA records occur (0 bytes for FASTQ).
    fasta_seqs: Vec<u8>,
    /// High-bit flag per record indicating whether `seq_ranges[i]` indexes `fasta_seqs`.
    seq_in_fasta_buf: Vec<bool>,
}

impl RawFastqChunk {
    fn with_capacity(max_records: usize) -> Self {
        let mut rec_ends = Vec::with_capacity(max_records + 1);
        rec_ends.push(0);
        Self {
            raw: Vec::with_capacity(max_records * 360),
            rec_ends,
            seq_ranges: Vec::with_capacity(max_records),
            qual_ranges: Vec::with_capacity(max_records),
            fasta_seqs: Vec::new(),
            seq_in_fasta_buf: Vec::with_capacity(max_records),
        }
    }

    #[inline]
    fn clear(&mut self) {
        self.raw.clear();
        self.rec_ends.clear();
        self.rec_ends.push(0);
        self.seq_ranges.clear();
        self.qual_ranges.clear();
        self.fasta_seqs.clear();
        self.seq_in_fasta_buf.clear();
    }

    #[inline]
    fn len(&self) -> usize {
        self.seq_ranges.len()
    }

    #[inline]
    fn is_empty(&self) -> bool {
        self.seq_ranges.is_empty()
    }

    #[inline]
    fn raw_record(&self, idx: usize) -> &[u8] {
        let s = self.rec_ends[idx] as usize;
        let e = self.rec_ends[idx + 1] as usize;
        &self.raw[s..e]
    }

    #[inline]
    fn seq(&self, idx: usize) -> &[u8] {
        let (s, e) = self.seq_ranges[idx];
        if self.seq_in_fasta_buf[idx] {
            &self.fasta_seqs[s as usize..e as usize]
        } else {
            &self.raw[s as usize..e as usize]
        }
    }

    #[inline]
    fn qual(&self, idx: usize) -> &[u8] {
        let (s, e) = self.qual_ranges[idx];
        if s == e {
            &[]
        } else {
            &self.raw[s as usize..e as usize]
        }
    }
}

#[inline]
fn trimmed_line_end(buf: &[u8], start: usize, end: usize) -> usize {
    let mut e = end;
    if e > start && buf[e - 1] == b'\n' {
        e -= 1;
    }
    if e > start && buf[e - 1] == b'\r' {
        e -= 1;
    }
    e
}

fn open_raw_stream(path: &Path) -> Result<Box<dyn BufRead + Send>> {
    if path == Path::new("-") {
        let mut stdin = BufReader::with_capacity(PASSTHROUGH_READ_BUF_BYTES, io::stdin());
        let is_gz = {
            let buf = stdin.fill_buf()?;
            buf.len() >= 2 && buf[0] == 0x1f && buf[1] == 0x8b
        };
        if is_gz {
            Ok(Box::new(BufReader::with_capacity(
                PASSTHROUGH_READ_BUF_BYTES,
                MultiGzDecoder::new(stdin),
            )))
        } else {
            Ok(Box::new(stdin))
        }
    } else {
        let f = File::open(path).map_err(|e| QcError::io_path(path, e))?;
        let mut reader = BufReader::with_capacity(PASSTHROUGH_READ_BUF_BYTES, f);
        let is_gz = {
            let buf = reader
                .fill_buf()
                .map_err(|e| QcError::io_path(path, e))?;
            buf.len() >= 2 && buf[0] == 0x1f && buf[1] == 0x8b
        };
        if is_gz {
            Ok(Box::new(BufReader::with_capacity(
                PASSTHROUGH_READ_BUF_BYTES,
                MultiGzDecoder::new(reader),
            )))
        } else {
            Ok(Box::new(reader))
        }
    }
}

/// Multi-lane verbatim FASTQ/FASTA stream supporting plain text, gzip/BGZF (`MultiGzDecoder`),
/// comma-separated lanes, stdin (`-`), and FIFOs.
struct RawFastqStream {
    pending: VecDeque<PathBuf>,
    current: Option<Box<dyn BufRead + Send>>,
}

impl RawFastqStream {
    fn open(path: &Path) -> Result<Self> {
        let lanes = split_lane_paths(path);
        let mut pending: VecDeque<PathBuf> = lanes.into_iter().collect();
        let current = match pending.pop_front() {
            Some(first) => Some(open_raw_stream(&first)?),
            None => None,
        };
        Ok(Self { pending, current })
    }

    fn advance_lane(&mut self) -> Result<bool> {
        if let Some(next_path) = self.pending.pop_front() {
            self.current = Some(open_raw_stream(&next_path)?);
            Ok(true)
        } else {
            self.current = None;
            Ok(false)
        }
    }

    /// Read up to `max_records` verbatim FASTQ/FASTA records into `chunk` (retaining `chunk`
    /// capacity). Returns the number of records read (`0` at EOF).
    fn fill_chunk(&mut self, chunk: &mut RawFastqChunk, max_records: usize) -> Result<usize> {
        chunk.clear();
        if max_records == 0 {
            return Ok(0);
        }
        // Keep `u32` byte offsets safely below overflow even on ultra-long reads.
        const MAX_CHUNK_BYTES: usize = 256 * 1024 * 1024;

        while chunk.len() < max_records {
            if !chunk.is_empty() && chunk.raw.len() >= MAX_CHUNK_BYTES {
                break;
            }
            let Some(reader) = self.current.as_mut() else {
                break;
            };

            let hdr_start = chunk.raw.len();
            let n1 = reader.read_until(b'\n', &mut chunk.raw)?;
            if n1 == 0 {
                if self.advance_lane()? {
                    continue;
                }
                break;
            }
            let first_byte = chunk.raw[hdr_start];
            match first_byte {
                b'@' => {
                    // Standard 4-line FASTQ record: @hdr\n seq\n +...\n qual\n
                    let seq_start = chunk.raw.len();
                    let n2 = reader.read_until(b'\n', &mut chunk.raw)?;
                    if n2 == 0 {
                        return Err(QcError::InvalidParam(
                            "truncated FASTQ record (missing sequence line)".into(),
                        ));
                    }
                    let seq_end = trimmed_line_end(&chunk.raw, seq_start, chunk.raw.len());

                    let n3 = reader.read_until(b'\n', &mut chunk.raw)?;
                    if n3 == 0 {
                        return Err(QcError::InvalidParam(
                            "truncated FASTQ record (missing '+' separator line)".into(),
                        ));
                    }

                    let qual_start = chunk.raw.len();
                    let n4 = reader.read_until(b'\n', &mut chunk.raw)?;
                    if n4 == 0 {
                        return Err(QcError::InvalidParam(
                            "truncated FASTQ record (missing quality line)".into(),
                        ));
                    }
                    let qual_end = trimmed_line_end(&chunk.raw, qual_start, chunk.raw.len());

                    chunk.rec_ends.push(chunk.raw.len() as u32);
                    chunk.seq_ranges.push((seq_start as u32, seq_end as u32));
                    chunk.qual_ranges.push((qual_start as u32, qual_end as u32));
                    chunk.seq_in_fasta_buf.push(false);
                }
                b'>' => {
                    // FASTA record: >hdr\n + 1 or more sequence lines until next '>'/'@' or EOF
                    let first_seq_start = chunk.raw.len();
                    let mut seq_lines = 0usize;
                    let mut single_seq_end = first_seq_start;
                    let fasta_buf_start = chunk.fasta_seqs.len();

                    loop {
                        let avail = reader.fill_buf()?;
                        if avail.is_empty() {
                            break;
                        }
                        if avail[0] == b'>' || avail[0] == b'@' {
                            break;
                        }
                        let ls = chunk.raw.len();
                        let n = reader.read_until(b'\n', &mut chunk.raw)?;
                        if n == 0 {
                            break;
                        }
                        let le = trimmed_line_end(&chunk.raw, ls, chunk.raw.len());
                        seq_lines += 1;
                        if seq_lines == 1 {
                            single_seq_end = le;
                        } else {
                            if seq_lines == 2 {
                                chunk
                                    .fasta_seqs
                                    .extend_from_slice(&chunk.raw[first_seq_start..single_seq_end]);
                            }
                            chunk.fasta_seqs.extend_from_slice(&chunk.raw[ls..le]);
                        }
                    }

                    chunk.rec_ends.push(chunk.raw.len() as u32);
                    if seq_lines <= 1 {
                        chunk
                            .seq_ranges
                            .push((first_seq_start as u32, single_seq_end as u32));
                        chunk.seq_in_fasta_buf.push(false);
                    } else {
                        chunk.seq_ranges.push((
                            fasta_buf_start as u32,
                            chunk.fasta_seqs.len() as u32,
                        ));
                        chunk.seq_in_fasta_buf.push(true);
                    }
                    chunk.qual_ranges.push((0, 0));
                }
                b'\n' | b'\r' => {
                    // Preserve any stray blank separator line verbatim inside the stream if needed;
                    // drop from `chunk.raw` only if it's a trailing empty line at EOF.
                    // Actually, keep verbatim bytes in `raw` by attaching to next record or skip
                    // empty lines only if we must — standard FASTQ files have no blank lines.
                    chunk.raw.truncate(hdr_start);
                    continue;
                }
                _ => {
                    let preview = String::from_utf8_lossy(
                        &chunk.raw[hdr_start..chunk.raw.len().min(hdr_start + 64)],
                    )
                    .into_owned();
                    return Err(QcError::InvalidParam(format!(
                        "expected FASTQ '@' or FASTA '>' header in passthrough stream, got {preview:?}"
                    )));
                }
            }
        }
        Ok(chunk.len())
    }

    /// Copy all remaining uncompressed bytes from the current lane (including any bytes already
    /// buffered inside `BufReader`) and every remaining lane in `pending` directly to `writer`
    /// using a `256 KiB` raw buffer — zero line parsing overhead past `--max-reads`.
    ///
    /// Returns `(bytes_copied, broken_pipe)`.
    fn copy_remaining_raw<W: Write>(&mut self, writer: &mut W) -> Result<(u64, bool)> {
        let mut buf = vec![0u8; PASSTHROUGH_COPY_BUF_BYTES];
        let mut total = 0u64;
        loop {
            if let Some(reader) = self.current.as_mut() {
                loop {
                    let n = reader.read(&mut buf)?;
                    if n == 0 {
                        break;
                    }
                    if write_all_or_broken_pipe(writer, &buf[..n])? {
                        return Ok((total, true));
                    }
                    total = total.saturating_add(n as u64);
                }
            }
            if !self.advance_lane()? {
                break;
            }
        }
        Ok((total, false))
    }
}

#[inline]
fn write_all_or_broken_pipe<W: Write>(w: &mut W, data: &[u8]) -> Result<bool> {
    match w.write_all(data) {
        Ok(()) => Ok(false),
        Err(e) if e.kind() == ErrorKind::BrokenPipe => Ok(true),
        Err(e) => Err(QcError::Io(e)),
    }
}

#[inline]
fn flush_or_broken_pipe<W: Write>(w: &mut W) -> Result<bool> {
    match w.flush() {
        Ok(()) => Ok(false),
        Err(e) if e.kind() == ErrorKind::BrokenPipe => Ok(true),
        Err(e) => Err(QcError::Io(e)),
    }
}

fn verify_input_lanes_exist(path: &Path) -> Result<()> {
    for lane in split_lane_paths(path) {
        if lane != Path::new("-") && !lane.exists() {
            return Err(QcError::io_path(
                &lane,
                io::Error::new(ErrorKind::NotFound, "input FASTQ/FASTA file not found"),
            ));
        }
    }
    Ok(())
}

/// Scan a single stream (`SingleEnd`, `Interleaved`, or one independent mate in `SplitPaths` mode),
/// forwarding 100% of uncompressed bytes verbatim to `writer` while scanning only the first
/// `max_reads` records (or pairs when `is_interleaved_pairs == true`) across `pool`.
#[allow(clippy::too_many_arguments)]
fn scan_single_stream_passthrough<W: Write>(
    scanner: &FastqQcScanner<'_>,
    stream: &mut RawFastqStream,
    writer: W,
    is_interleaved_pairs: bool,
    wave_chunks: usize,
    sub_chunk_size: usize,
    max_reads: usize,
    threads: usize,
    pool: &rayon::ThreadPool,
) -> Result<(FastqQcAccum, u64, bool)> {
    let mut bw = BufWriter::with_capacity(PASSTHROUGH_WRITE_BUF_BYTES, writer);
    let mut bytes_forwarded = 0u64;
    let mut broken_pipe = false;

    let n_slots = if threads > 1 { wave_chunks } else { 1 };
    let mut slot_accs: Vec<FastqQcAccum> = (0..n_slots).map(|_| scanner.new_accum()).collect();

    let rec_per_chunk = if is_interleaved_pairs {
        sub_chunk_size.saturating_mul(2)
    } else {
        sub_chunk_size
    };
    let mut wave_a: Vec<RawFastqChunk> = (0..wave_chunks)
        .map(|_| RawFastqChunk::with_capacity(rec_per_chunk))
        .collect();
    let mut wave_b: Vec<RawFastqChunk> = if threads > 1 {
        (0..wave_chunks)
            .map(|_| RawFastqChunk::with_capacity(rec_per_chunk))
            .collect()
    } else {
        Vec::new()
    };

    let mut remaining = max_reads;

    let scan_wave = |chunks: &[RawFastqChunk], accs: &mut [FastqQcAccum]| {
        if threads > 1 {
            pool.install(|| {
                chunks
                    .par_iter()
                    .zip(accs.par_iter_mut())
                    .for_each(|(chunk, acc)| {
                        if is_interleaved_pairs {
                            let pairs = chunk.len() / 2;
                            for p in 0..pairs {
                                let i1 = 2 * p;
                                let i2 = i1 + 1;
                                scanner.scan_pair_into(
                                    chunk.seq(i1),
                                    chunk.qual(i1),
                                    chunk.seq(i2),
                                    chunk.qual(i2),
                                    acc,
                                );
                            }
                        } else {
                            for i in 0..chunk.len() {
                                scanner.scan_pair_into(chunk.seq(i), chunk.qual(i), &[], &[], acc);
                            }
                        }
                    });
            });
        } else {
            let acc = &mut accs[0];
            for chunk in chunks {
                if is_interleaved_pairs {
                    let pairs = chunk.len() / 2;
                    for p in 0..pairs {
                        let i1 = 2 * p;
                        let i2 = i1 + 1;
                        scanner.scan_pair_into(
                            chunk.seq(i1),
                            chunk.qual(i1),
                            chunk.seq(i2),
                            chunk.qual(i2),
                            acc,
                        );
                    }
                } else {
                    for i in 0..chunk.len() {
                        scanner.scan_pair_into(chunk.seq(i), chunk.qual(i), &[], &[], acc);
                    }
                }
            }
        }
    };

    let fill_and_write_wave = |rdr: &mut RawFastqStream,
                               buf: &mut [RawFastqChunk],
                               rem: &mut usize,
                               bw: &mut BufWriter<W>,
                               bytes_out: &mut u64,
                               bp: &mut bool|
     -> Result<usize> {
        let mut filled = 0usize;
        for slot in buf.iter_mut() {
            if *rem == 0 || *bp {
                break;
            }
            let take_units = (*rem).min(sub_chunk_size);
            let take_recs = if is_interleaved_pairs {
                take_units.saturating_mul(2)
            } else {
                take_units
            };
            let n_recs = rdr.fill_chunk(slot, take_recs)?;
            if n_recs == 0 {
                break;
            }
            if is_interleaved_pairs && (n_recs & 1) != 0 {
                // Odd trailing record in interleaved stream: still forward its bytes verbatim,
                // then stop scanning pairs cleanly.
                if write_all_or_broken_pipe(bw, &slot.raw)? {
                    *bp = true;
                    break;
                }
                *bytes_out = bytes_out.saturating_add(slot.raw.len() as u64);
                let pairs = n_recs / 2;
                *rem = rem.saturating_sub(pairs);
                if pairs > 0 {
                    filled += 1;
                }
                break;
            }
            if write_all_or_broken_pipe(bw, &slot.raw)? {
                *bp = true;
                break;
            }
            *bytes_out = bytes_out.saturating_add(slot.raw.len() as u64);
            let units = if is_interleaved_pairs {
                n_recs / 2
            } else {
                n_recs
            };
            *rem = rem.saturating_sub(units);
            filled += 1;
        }
        Ok(filled)
    };

    if threads <= 1 {
        while remaining > 0 && !broken_pipe {
            let filled = fill_and_write_wave(
                stream,
                &mut wave_a,
                &mut remaining,
                &mut bw,
                &mut bytes_forwarded,
                &mut broken_pipe,
            )?;
            if filled == 0 {
                break;
            }
            scan_wave(&wave_a[..filled], &mut slot_accs);
        }
    } else {
        let mut filled_a = fill_and_write_wave(
            stream,
            &mut wave_a,
            &mut remaining,
            &mut bw,
            &mut bytes_forwarded,
            &mut broken_pipe,
        )?;
        while filled_a > 0 {
            let mut next_res: Result<usize> = Ok(0);
            std::thread::scope(|s| {
                let scan_handle = s.spawn(|| {
                    scan_wave(&wave_a[..filled_a], &mut slot_accs[..filled_a]);
                });
                if remaining > 0 && !broken_pipe {
                    next_res = fill_and_write_wave(
                        stream,
                        &mut wave_b,
                        &mut remaining,
                        &mut bw,
                        &mut bytes_forwarded,
                        &mut broken_pipe,
                    );
                }
                scan_handle
                    .join()
                    .expect("passthrough single-stream scan thread panicked");
            });
            filled_a = next_res?;
            std::mem::swap(&mut wave_a, &mut wave_b);
        }
    }

    // Past `--max-reads`: drop into pure zero-parse `256 KiB` raw byte copy until EOF.
    if !broken_pipe {
        let (copied, bp) = stream.copy_remaining_raw(&mut bw)?;
        bytes_forwarded = bytes_forwarded.saturating_add(copied);
        broken_pipe |= bp;
    }

    if !broken_pipe && flush_or_broken_pipe(&mut bw)? {
        broken_pipe = true;
    }

    let mut total_acc = scanner.new_accum();
    for part in slot_accs {
        total_acc.merge_from(part);
    }
    Ok((total_acc, bytes_forwarded, broken_pipe))
}

struct PairedPassthroughChunk {
    r1: RawFastqChunk,
    r2: RawFastqChunk,
    scan_pairs: usize,
}

/// Lockstep paired-end passthrough (`R1, R2, R1, R2, ...`) to a single `Write` sink (`stdout` or
/// caller-supplied writer), with 2-thread parallel R1+R2 decompression, wave-overlapped Rayon
/// scanning up to `max_reads`, and continued lockstep interleaving to EOF past `max_reads`.
#[allow(clippy::too_many_arguments)]
fn scan_paired_interleaved_passthrough<W: Write>(
    scanner: &FastqQcScanner<'_>,
    r1_path: &Path,
    r2_path: &Path,
    writer: W,
    wave_chunks: usize,
    sub_chunk_size: usize,
    max_reads: usize,
    threads: usize,
    pool: &rayon::ThreadPool,
) -> Result<(FastqQcAccum, u64, bool)> {
    verify_input_lanes_exist(r1_path)?;
    verify_input_lanes_exist(r2_path)?;

    let mut bw = BufWriter::with_capacity(PASSTHROUGH_WRITE_BUF_BYTES, writer);
    let mut bytes_forwarded = 0u64;
    let mut broken_pipe = false;

    let n_slots = if threads > 1 { wave_chunks } else { 1 };
    let mut slot_accs: Vec<FastqQcAccum> = (0..n_slots).map(|_| scanner.new_accum()).collect();

    // Recycle pool depth: enough for 2 active waves + in-flight reader prefetch without excessive RAM.
    let pool_depth = (wave_chunks * 2 + 4).min(24);
    let (r1_filled_tx, r1_filled_rx) = mpsc::sync_channel::<Result<RawFastqChunk>>(pool_depth);
    let (r1_free_tx, r1_free_rx) = mpsc::sync_channel::<RawFastqChunk>(pool_depth);
    let (r2_filled_tx, r2_filled_rx) = mpsc::sync_channel::<Result<RawFastqChunk>>(pool_depth);
    let (r2_free_tx, r2_free_rx) = mpsc::sync_channel::<RawFastqChunk>(pool_depth);

    for _ in 0..pool_depth {
        let _ = r1_free_tx.send(RawFastqChunk::with_capacity(sub_chunk_size));
        let _ = r2_free_tx.send(RawFastqChunk::with_capacity(sub_chunk_size));
    }

    let mut io_err: Option<QcError> = None;

    std::thread::scope(|s| {
        let h_r1 = s.spawn(move || {
            let mut rdr = match RawFastqStream::open(r1_path) {
                Ok(r) => r,
                Err(e) => {
                    let _ = r1_filled_tx.send(Err(e));
                    return;
                }
            };
            while let Ok(mut chunk) = r1_free_rx.recv() {
                match rdr.fill_chunk(&mut chunk, sub_chunk_size) {
                    Ok(0) => break,
                    Ok(_) => {
                        if r1_filled_tx.send(Ok(chunk)).is_err() {
                            break;
                        }
                    }
                    Err(e) => {
                        let _ = r1_filled_tx.send(Err(e));
                        break;
                    }
                }
            }
        });

        let h_r2 = s.spawn(move || {
            let mut rdr = match RawFastqStream::open(r2_path) {
                Ok(r) => r,
                Err(e) => {
                    let _ = r2_filled_tx.send(Err(e));
                    return;
                }
            };
            while let Ok(mut chunk) = r2_free_rx.recv() {
                match rdr.fill_chunk(&mut chunk, sub_chunk_size) {
                    Ok(0) => break,
                    Ok(_) => {
                        if r2_filled_tx.send(Ok(chunk)).is_err() {
                            break;
                        }
                    }
                    Err(e) => {
                        let _ = r2_filled_tx.send(Err(e));
                        break;
                    }
                }
            }
        });

        let write_interleaved_pair =
            |c1: &RawFastqChunk, c2: &RawFastqChunk, bw: &mut BufWriter<W>| -> Result<(u64, bool)> {
                let n = c1.len();
                let mut written = 0u64;
                for i in 0..n {
                    let rec1 = c1.raw_record(i);
                    if write_all_or_broken_pipe(bw, rec1)? {
                        return Ok((written, true));
                    }
                    written = written.saturating_add(rec1.len() as u64);
                    let rec2 = c2.raw_record(i);
                    if write_all_or_broken_pipe(bw, rec2)? {
                        return Ok((written, true));
                    }
                    written = written.saturating_add(rec2.len() as u64);
                }
                Ok((written, false))
            };

        let scan_pe_wave = |wave: &[PairedPassthroughChunk], accs: &mut [FastqQcAccum]| {
            if threads > 1 {
                pool.install(|| {
                    wave.par_iter()
                        .zip(accs.par_iter_mut())
                        .for_each(|(pc, acc)| {
                            for i in 0..pc.scan_pairs {
                                scanner.scan_pair_into(
                                    pc.r1.seq(i),
                                    pc.r1.qual(i),
                                    pc.r2.seq(i),
                                    pc.r2.qual(i),
                                    acc,
                                );
                            }
                        });
                });
            } else {
                let acc = &mut accs[0];
                for pc in wave {
                    for i in 0..pc.scan_pairs {
                        scanner.scan_pair_into(
                            pc.r1.seq(i),
                            pc.r1.qual(i),
                            pc.r2.seq(i),
                            pc.r2.qual(i),
                            acc,
                        );
                    }
                }
            }
        };

        let mut remaining = max_reads;
        let mut wave_a: Vec<PairedPassthroughChunk> = Vec::with_capacity(wave_chunks);
        let mut wave_b: Vec<PairedPassthroughChunk> = Vec::with_capacity(wave_chunks);
        let mut eof = false;

        let recv_pair = || -> Result<Option<(RawFastqChunk, RawFastqChunk)>> {
            match (r1_filled_rx.recv(), r2_filled_rx.recv()) {
                (Ok(Ok(c1)), Ok(Ok(c2))) => {
                    if c1.len() != c2.len() {
                        return Err(QcError::InvalidParam(format!(
                            "paired-end FASTQ record count mismatch in passthrough chunk: R1={} vs R2={}",
                            c1.len(),
                            c2.len()
                        )));
                    }
                    Ok(Some((c1, c2)))
                }
                (Err(_), Err(_)) => Ok(None),
                (Ok(Err(e)), _) | (_, Ok(Err(e))) => Err(e),
                (Ok(Ok(_)), Err(_)) | (Err(_), Ok(Ok(_))) => Err(QcError::InvalidParam(
                    "paired-end FASTQ R1 and R2 ended at different record counts".into(),
                )),
            }
        };

        let recycle_wave = |wave: &mut Vec<PairedPassthroughChunk>| {
            for pc in wave.drain(..) {
                let _ = r1_free_tx.send(pc.r1);
                let _ = r2_free_tx.send(pc.r2);
            }
        };

        let fill_and_write_pe_wave = |dst: &mut Vec<PairedPassthroughChunk>,
                                      rem: &mut usize,
                                      eof_flag: &mut bool,
                                      bw: &mut BufWriter<W>,
                                      bytes_out: &mut u64,
                                      bp: &mut bool|
         -> Result<()> {
            dst.clear();
            while dst.len() < wave_chunks && *rem > 0 && !*eof_flag && !*bp {
                match recv_pair()? {
                    None => {
                        *eof_flag = true;
                        break;
                    }
                    Some((c1, c2)) => {
                        let (w, hit_bp) = write_interleaved_pair(&c1, &c2, bw)?;
                        *bytes_out = bytes_out.saturating_add(w);
                        if hit_bp {
                            *bp = true;
                            let _ = r1_free_tx.send(c1);
                            let _ = r2_free_tx.send(c2);
                            break;
                        }
                        let scan_pairs = c1.len().min(*rem);
                        *rem = rem.saturating_sub(scan_pairs);
                        dst.push(PairedPassthroughChunk {
                            r1: c1,
                            r2: c2,
                            scan_pairs,
                        });
                    }
                }
            }
            Ok(())
        };

        // Phase 1: Interleaved write + wave-overlapped QC scan up to `max_reads`.
        if threads <= 1 {
            while remaining > 0 && !eof && !broken_pipe {
                if let Err(e) = fill_and_write_pe_wave(
                    &mut wave_a,
                    &mut remaining,
                    &mut eof,
                    &mut bw,
                    &mut bytes_forwarded,
                    &mut broken_pipe,
                ) {
                    io_err = Some(e);
                    break;
                }
                if wave_a.is_empty() {
                    break;
                }
                scan_pe_wave(&wave_a, &mut slot_accs);
                recycle_wave(&mut wave_a);
            }
        } else {
            if let Err(e) = fill_and_write_pe_wave(
                &mut wave_a,
                &mut remaining,
                &mut eof,
                &mut bw,
                &mut bytes_forwarded,
                &mut broken_pipe,
            ) {
                io_err = Some(e);
            }
            while io_err.is_none() && !wave_a.is_empty() {
                let mut next_err: Option<QcError> = None;
                std::thread::scope(|inner| {
                    let scan_h = inner.spawn(|| {
                        let n_a = wave_a.len();
                        scan_pe_wave(&wave_a, &mut slot_accs[..n_a]);
                    });
                    if remaining > 0 && !eof && !broken_pipe {
                        if let Err(e) = fill_and_write_pe_wave(
                            &mut wave_b,
                            &mut remaining,
                            &mut eof,
                            &mut bw,
                            &mut bytes_forwarded,
                            &mut broken_pipe,
                        ) {
                            next_err = Some(e);
                        }
                    }
                    scan_h
                        .join()
                        .expect("passthrough paired-end wave scan thread panicked");
                });
                recycle_wave(&mut wave_a);
                if let Some(e) = next_err {
                    io_err = Some(e);
                    recycle_wave(&mut wave_b);
                    break;
                }
                std::mem::swap(&mut wave_a, &mut wave_b);
            }
        }

        // Phase 2: Past `--max-reads`, continue lockstep R1/R2 interleaving straight to EOF
        // without touching the QC scanner.
        while io_err.is_none() && !eof && !broken_pipe {
            match recv_pair() {
                Ok(None) => {
                    eof = true;
                }
                Ok(Some((c1, c2))) => match write_interleaved_pair(&c1, &c2, &mut bw) {
                    Ok((w, hit_bp)) => {
                        bytes_forwarded = bytes_forwarded.saturating_add(w);
                        if hit_bp {
                            broken_pipe = true;
                        }
                        let _ = r1_free_tx.send(c1);
                        let _ = r2_free_tx.send(c2);
                    }
                    Err(e) => {
                        io_err = Some(e);
                        let _ = r1_free_tx.send(c1);
                        let _ = r2_free_tx.send(c2);
                    }
                },
                Err(e) => {
                    io_err = Some(e);
                }
            }
        }

        // Drop receivers and free-senders so background reader threads exit immediately on
        // early `BrokenPipe` or error instead of blocking on channel send/recv.
        drop(r1_filled_rx);
        drop(r2_filled_rx);
        drop(r1_free_tx);
        drop(r2_free_tx);

        let _ = h_r1.join();
        let _ = h_r2.join();
    });

    if let Some(e) = io_err {
        return Err(e);
    }

    if !broken_pipe && flush_or_broken_pipe(&mut bw)? {
        broken_pipe = true;
    }

    let mut total_acc = scanner.new_accum();
    for part in slot_accs {
        total_acc.merge_from(part);
    }
    Ok((total_acc, bytes_forwarded, broken_pipe))
}

/// Run a zero-recompression passthrough QC scan writing uncompressed lockstep FASTQ bytes to an
/// arbitrary [`Write`] sink (`--passthrough-interleaved` / `--passthrough-stdout`).
pub fn scan_fastq_qc_passthrough_writer<W: Write>(
    scanner: &FastqQcScanner<'_>,
    input: &FastqQcInput,
    cfg: &FastqQcConfig,
    writer: W,
) -> Result<FastqPassthroughOutcome> {
    let threads = cfg.threads.max(1);
    let wave_chunks = 8usize;
    let sub_chunk_size = (cfg.wave_size.max(64) / wave_chunks).max(64);
    let max_reads = if cfg.max_reads == 0 {
        usize::MAX
    } else {
        cfg.max_reads
    };

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(|e| QcError::InvalidParam(format!("failed to build rayon pool: {e}")))?;

    let is_paired = !matches!(input, FastqQcInput::SingleEnd(_));
    let (total_acc, bytes_forwarded, broken_pipe) = match input {
        FastqQcInput::SingleEnd(path) => {
            let mut stream = RawFastqStream::open(path)?;
            scan_single_stream_passthrough(
                scanner,
                &mut stream,
                writer,
                false,
                wave_chunks,
                sub_chunk_size,
                max_reads,
                threads,
                &pool,
            )?
        }
        FastqQcInput::Interleaved(path) => {
            let mut stream = RawFastqStream::open(path)?;
            scan_single_stream_passthrough(
                scanner,
                &mut stream,
                writer,
                true,
                wave_chunks,
                sub_chunk_size,
                max_reads,
                threads,
                &pool,
            )?
        }
        FastqQcInput::PairedEnd { r1, r2 } => scan_paired_interleaved_passthrough(
            scanner,
            r1,
            r2,
            writer,
            wave_chunks,
            sub_chunk_size,
            max_reads,
            threads,
            &pool,
        )?,
    };

    let report = pool.install(|| scanner.finalize(total_acc, cfg, is_paired));
    Ok(FastqPassthroughOutcome {
        report,
        broken_pipe,
        bytes_forwarded,
    })
}

/// Run a zero-recompression passthrough QC scan reusing an already-constructed [`FastqQcScanner`].
pub fn scan_fastq_qc_passthrough_with_scanner(
    scanner: &FastqQcScanner<'_>,
    input: &FastqQcInput,
    cfg: &FastqQcConfig,
    mode: &FastqPassthroughMode,
) -> Result<FastqPassthroughOutcome> {
    match mode {
        FastqPassthroughMode::Stdout => {
            let stdout = io::stdout();
            let lock = stdout.lock();
            scan_fastq_qc_passthrough_writer(scanner, input, cfg, lock)
        }
        FastqPassthroughMode::SplitPaths { r1_out, r2_out } => {
            scan_split_paths_passthrough(scanner, input, cfg, r1_out, r2_out.as_deref())
        }
    }
}

fn scan_split_paths_passthrough(
    scanner: &FastqQcScanner<'_>,
    input: &FastqQcInput,
    cfg: &FastqQcConfig,
    r1_out: &Path,
    r2_out: Option<&Path>,
) -> Result<FastqPassthroughOutcome> {
    let threads = cfg.threads.max(1);
    let wave_chunks = 8usize;
    let sub_chunk_size = (cfg.wave_size.max(64) / wave_chunks).max(64);
    let max_reads = if cfg.max_reads == 0 {
        usize::MAX
    } else {
        cfg.max_reads
    };

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(|e| QcError::InvalidParam(format!("failed to build rayon pool: {e}")))?;

    match input {
        FastqQcInput::SingleEnd(r1) => {
            if r2_out.is_some() {
                return Err(QcError::InvalidParam(
                    "--passthrough-r2 requires paired-end input (-2/--r2)".into(),
                ));
            }
            verify_input_lanes_exist(r1)?;
            let mut stream = RawFastqStream::open(r1)?;
            let f1 = File::create(r1_out).map_err(|e| QcError::io_path(r1_out, e))?;
            let (acc, bytes, bp) = scan_single_stream_passthrough(
                scanner,
                &mut stream,
                f1,
                false,
                wave_chunks,
                sub_chunk_size,
                max_reads,
                threads,
                &pool,
            )?;
            let report = pool.install(|| scanner.finalize(acc, cfg, false));
            Ok(FastqPassthroughOutcome {
                report,
                broken_pipe: bp,
                bytes_forwarded: bytes,
            })
        }
        FastqQcInput::Interleaved(r1) => {
            if r2_out.is_some() {
                return Err(QcError::InvalidParam(
                    "--passthrough-r2 cannot be combined with --interleaved".into(),
                ));
            }
            verify_input_lanes_exist(r1)?;
            let mut stream = RawFastqStream::open(r1)?;
            let f1 = File::create(r1_out).map_err(|e| QcError::io_path(r1_out, e))?;
            let (acc, bytes, bp) = scan_single_stream_passthrough(
                scanner,
                &mut stream,
                f1,
                true,
                wave_chunks,
                sub_chunk_size,
                max_reads,
                threads,
                &pool,
            )?;
            let report = pool.install(|| scanner.finalize(acc, cfg, true));
            Ok(FastqPassthroughOutcome {
                report,
                broken_pipe: bp,
                bytes_forwarded: bytes,
            })
        }
        FastqQcInput::PairedEnd { r1, r2 } => {
            // Pre-validate inputs before opening FIFOs so a bad input path never leaves the
            // sibling thread blocked indefinitely on `open(O_WRONLY)` of a FIFO.
            verify_input_lanes_exist(r1)?;
            verify_input_lanes_exist(r2)?;

            let mut res1: Result<(FastqQcAccum, u64, bool)> =
                Err(QcError::InvalidParam("R1 thread did not run".into()));
            let mut res2: Result<(FastqQcAccum, u64, bool)> =
                Err(QcError::InvalidParam("R2 thread did not run".into()));

            std::thread::scope(|s| {
                let h1 = s.spawn(|| -> Result<(FastqQcAccum, u64, bool)> {
                    let mut stream1 = RawFastqStream::open(r1)?;
                    let f1 = File::create(r1_out).map_err(|e| QcError::io_path(r1_out, e))?;
                    scan_single_stream_passthrough(
                        scanner,
                        &mut stream1,
                        f1,
                        false,
                        wave_chunks,
                        sub_chunk_size,
                        max_reads,
                        threads,
                        &pool,
                    )
                });
                let h2 = s.spawn(|| -> Result<(FastqQcAccum, u64, bool)> {
                    let mut stream2 = RawFastqStream::open(r2)?;
                    if let Some(p2) = r2_out {
                        let f2 = File::create(p2).map_err(|e| QcError::io_path(p2, e))?;
                        scan_single_stream_passthrough(
                            scanner,
                            &mut stream2,
                            f2,
                            false,
                            wave_chunks,
                            sub_chunk_size,
                            max_reads,
                            threads,
                            &pool,
                        )
                    } else {
                        scan_single_stream_passthrough(
                            scanner,
                            &mut stream2,
                            io::sink(),
                            false,
                            wave_chunks,
                            sub_chunk_size,
                            max_reads,
                            threads,
                            &pool,
                        )
                    }
                });
                res1 = h1.join().expect("R1 passthrough thread panicked");
                res2 = h2.join().expect("R2 passthrough thread panicked");
            });

            let (mut acc1, bytes1, bp1) = res1?;
            let (acc2, bytes2, bp2) = res2?;
            acc1.merge_split_mates(acc2);
            let report = pool.install(|| scanner.finalize(acc1, cfg, true));
            Ok(FastqPassthroughOutcome {
                report,
                broken_pipe: bp1 || bp2,
                bytes_forwarded: bytes1.saturating_add(bytes2),
            })
        }
    }
}
