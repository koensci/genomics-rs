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

/// Fast 64-bit FNV-1a hash of a normalized FASTQ/FASTA read name (matching
/// `genomics_core::io::fastq`: strips leading `@`/`>`, drops anything after ASCII space/tab,
/// strips trailing `/1`/`/2` or SRA `.1`/`.2` mate suffix when an earlier `.` is present).
#[inline]
fn hash_read_name_passthrough(header_line: &[u8]) -> u64 {
    let mut s = header_line
        .strip_prefix(b"@")
        .or_else(|| header_line.strip_prefix(b">"))
        .unwrap_or(header_line);
    if let Some(ws) = s.iter().position(|&b| b == b' ' || b == b'\t') {
        s = &s[..ws];
    }
    let has_slash_mate =
        s.len() >= 2 && s[s.len() - 2] == b'/' && (s[s.len() - 1] == b'1' || s[s.len() - 1] == b'2');
    let has_dot_mate = s.len() >= 4
        && s[s.len() - 2] == b'.'
        && (s[s.len() - 1] == b'1' || s[s.len() - 1] == b'2')
        && s[..s.len() - 2].contains(&b'.');
    if has_slash_mate || has_dot_mate {
        s = &s[..s.len() - 2];
    }
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for &b in s {
        h ^= b as u64;
        h = h.wrapping_mul(0x0100_0000_01b3);
    }
    h
}

/// Flat-buffer recycled chunk holding verbatim raw FASTQ/FASTA bytes plus zero-copy `(seq, qual)`
/// slice ranges and normalized read-name hashes for QC scanning and paired-end sync verification.
struct RawFastqChunk {
    raw: Vec<u8>,
    rec_ends: Vec<usize>,
    /// `(start, end)` inside `raw` (or inside `fasta_seqs` when `seq_in_fasta_buf[i]` is true).
    seq_ranges: Vec<(usize, usize)>,
    /// `(start, end)` inside `raw`; `(0, 0)` for FASTA records without qualities.
    qual_ranges: Vec<(usize, usize)>,
    /// Normalized read-name FNV-1a hashes for O(1) paired-end R1/R2 synchronization checks.
    name_hashes: Vec<u64>,
    /// Populated only when multi-line FASTA records occur (0 bytes for FASTQ).
    fasta_seqs: Vec<u8>,
    /// Flag per record indicating whether `seq_ranges[i]` indexes `fasta_seqs`.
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
            name_hashes: Vec::with_capacity(max_records),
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
        self.name_hashes.clear();
        self.fasta_seqs.clear();
        self.seq_in_fasta_buf.clear();
    }

    #[inline]
    fn len(&self) -> usize {
        self.seq_ranges.len()
    }

    #[inline]
    fn raw_record(&self, idx: usize) -> &[u8] {
        let s = self.rec_ends[idx];
        let e = self.rec_ends[idx + 1];
        &self.raw[s..e]
    }

    #[inline]
    fn seq(&self, idx: usize) -> &[u8] {
        let (s, e) = self.seq_ranges[idx];
        if self.seq_in_fasta_buf[idx] {
            &self.fasta_seqs[s..e]
        } else {
            &self.raw[s..e]
        }
    }

    #[inline]
    fn qual(&self, idx: usize) -> &[u8] {
        let (s, e) = self.qual_ranges[idx];
        if s == e {
            &[]
        } else {
            &self.raw[s..e]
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
    ///
    /// Guarantees every emitted record terminates with `\n` so interleaving or multi-lane
    /// concatenation never glues adjacent records if an input file omitted its final newline.
    fn fill_chunk(&mut self, chunk: &mut RawFastqChunk, max_records: usize) -> Result<usize> {
        chunk.clear();
        if max_records == 0 {
            return Ok(0);
        }

        while chunk.len() < max_records {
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
            let hdr_end = trimmed_line_end(&chunk.raw, hdr_start, chunk.raw.len());
            let first_byte = chunk.raw[hdr_start];
            match first_byte {
                b'@' => {
                    let name_hash = hash_read_name_passthrough(&chunk.raw[hdr_start..hdr_end]);
                    // Standard 4-line FASTQ record: @hdr\n seq\n +...\n qual\n
                    let seq_start = chunk.raw.len();
                    let n2 = reader.read_until(b'\n', &mut chunk.raw)?;
                    if n2 == 0 {
                        return Err(QcError::InvalidParam(
                            "truncated FASTQ record (missing sequence line)".into(),
                        ));
                    }
                    let seq_end = trimmed_line_end(&chunk.raw, seq_start, chunk.raw.len());

                    let plus_start = chunk.raw.len();
                    let n3 = reader.read_until(b'\n', &mut chunk.raw)?;
                    if n3 == 0 {
                        return Err(QcError::InvalidParam(
                            "truncated FASTQ record (missing '+' separator line)".into(),
                        ));
                    }
                    if chunk.raw[plus_start] != b'+' {
                        let preview = String::from_utf8_lossy(
                            &chunk.raw[plus_start..chunk.raw.len().min(plus_start + 32)],
                        )
                        .into_owned();
                        return Err(QcError::InvalidParam(format!(
                            "malformed FASTQ record: expected '+' separator line, got {preview:?}"
                        )));
                    }

                    let qual_start = chunk.raw.len();
                    let n4 = reader.read_until(b'\n', &mut chunk.raw)?;
                    if n4 == 0 {
                        return Err(QcError::InvalidParam(
                            "truncated FASTQ record (missing quality line)".into(),
                        ));
                    }
                    let qual_end = trimmed_line_end(&chunk.raw, qual_start, chunk.raw.len());
                    if seq_end - seq_start != qual_end - qual_start {
                        return Err(QcError::InvalidParam(format!(
                            "malformed FASTQ record: sequence length {} != quality length {}",
                            seq_end - seq_start,
                            qual_end - qual_start
                        )));
                    }

                    // Ensure record ends with `\n` so interleaving / multi-lane concat never glues lines.
                    if !chunk.raw.ends_with(b"\n") {
                        chunk.raw.push(b'\n');
                    }

                    chunk.rec_ends.push(chunk.raw.len());
                    chunk.seq_ranges.push((seq_start, seq_end));
                    chunk.qual_ranges.push((qual_start, qual_end));
                    chunk.name_hashes.push(name_hash);
                    chunk.seq_in_fasta_buf.push(false);
                }
                b'>' => {
                    let name_hash = hash_read_name_passthrough(&chunk.raw[hdr_start..hdr_end]);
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

                    if !chunk.raw.ends_with(b"\n") {
                        chunk.raw.push(b'\n');
                    }

                    chunk.rec_ends.push(chunk.raw.len());
                    if seq_lines <= 1 {
                        chunk.seq_ranges.push((first_seq_start, single_seq_end));
                        chunk.seq_in_fasta_buf.push(false);
                    } else {
                        chunk
                            .seq_ranges
                            .push((fasta_buf_start, chunk.fasta_seqs.len()));
                        chunk.seq_in_fasta_buf.push(true);
                    }
                    chunk.qual_ranges.push((0, 0));
                    chunk.name_hashes.push(name_hash);
                }
                b'\n' | b'\r' => {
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
    /// using a `256 KiB` raw buffer — zero per-record allocation past `--max-reads`.
    ///
    /// Inserts a single `\n` at lane boundaries if a non-empty lane omitted its trailing newline,
    /// and counts complete trailing FASTA (`>` headers) / FASTQ (4-line records) cleanly across
    /// multi-line wrapped FASTA and trailing blank lines.
    /// Returns `(bytes_copied, record_count, broken_pipe)`.
    fn copy_remaining_raw<W: Write>(&mut self, writer: &mut W) -> Result<(u64, u64, bool)> {
        #[derive(Clone, Copy, PartialEq, Eq)]
        enum RawCopyState {
            RecordStart,
            FastqLine(u8),
            FastaSkipToNl,
            FastaBodyLineStart,
        }

        let mut buf = vec![0u8; PASSTHROUGH_COPY_BUF_BYTES];
        let mut total = 0u64;
        let mut records = 0u64;
        loop {
            let mut lane_wrote_any = false;
            let mut lane_last_byte = b'\n';
            let mut state = RawCopyState::RecordStart;
            if let Some(reader) = self.current.as_mut() {
                loop {
                    let n = reader.read(&mut buf)?;
                    if n == 0 {
                        break;
                    }
                    let slice = &buf[..n];
                    if write_all_or_broken_pipe(writer, slice)? {
                        return Ok((total, records, true));
                    }
                    total = total.saturating_add(n as u64);
                    lane_wrote_any = true;
                    lane_last_byte = slice[n - 1];

                    let mut pos = 0usize;
                    while pos < n {
                        match state {
                            RawCopyState::RecordStart => {
                                while pos < n && (slice[pos] == b'\r' || slice[pos] == b'\n') {
                                    pos += 1;
                                }
                                if pos >= n {
                                    break;
                                }
                                match slice[pos] {
                                    b'>' => {
                                        records = records.saturating_add(1);
                                        pos += 1;
                                        state = RawCopyState::FastaSkipToNl;
                                    }
                                    b'@' => {
                                        pos += 1;
                                        state = RawCopyState::FastqLine(0);
                                    }
                                    _ => {
                                        pos += 1;
                                        state = RawCopyState::FastaSkipToNl;
                                    }
                                }
                            }
                            RawCopyState::FastaSkipToNl => {
                                if let Some(off) = slice[pos..].iter().position(|&b| b == b'\n') {
                                    pos += off + 1;
                                    state = RawCopyState::FastaBodyLineStart;
                                } else {
                                    pos = n;
                                }
                            }
                            RawCopyState::FastaBodyLineStart => {
                                while pos < n && (slice[pos] == b'\r' || slice[pos] == b'\n') {
                                    pos += 1;
                                }
                                if pos >= n {
                                    break;
                                }
                                match slice[pos] {
                                    b'>' => {
                                        records = records.saturating_add(1);
                                        pos += 1;
                                        state = RawCopyState::FastaSkipToNl;
                                    }
                                    b'@' => {
                                        pos += 1;
                                        state = RawCopyState::FastqLine(0);
                                    }
                                    _ => {
                                        pos += 1;
                                        state = RawCopyState::FastaSkipToNl;
                                    }
                                }
                            }
                            RawCopyState::FastqLine(line_idx) => {
                                if let Some(off) = slice[pos..].iter().position(|&b| b == b'\n') {
                                    pos += off + 1;
                                    if line_idx == 3 {
                                        records = records.saturating_add(1);
                                        state = RawCopyState::RecordStart;
                                    } else {
                                        state = RawCopyState::FastqLine(line_idx + 1);
                                    }
                                } else {
                                    pos = n;
                                }
                            }
                        }
                    }
                }
            }
            if matches!(
                state,
                RawCopyState::FastqLine(0) | RawCopyState::FastqLine(1) | RawCopyState::FastqLine(2)
            ) {
                return Err(QcError::InvalidParam(
                    "truncated FASTQ record in passthrough tail".into(),
                ));
            }
            if state == RawCopyState::FastqLine(3) {
                if !lane_wrote_any || lane_last_byte == b'\n' {
                    return Err(QcError::InvalidParam(
                        "truncated FASTQ record (missing quality line) in passthrough tail".into(),
                    ));
                }
                records = records.saturating_add(1);
            }
            if lane_wrote_any && lane_last_byte != b'\n' && !self.pending.is_empty() {
                if write_all_or_broken_pipe(writer, b"\n")? {
                    return Ok((total, records, true));
                }
                total = total.saturating_add(1);
            }
            if !self.advance_lane()? {
                break;
            }
        }
        Ok((total, records, false))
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

struct SingleStreamOutcome {
    acc: FastqQcAccum,
    bytes_forwarded: u64,
    trailing_records: u64,
    name_digest: u64,
    broken_pipe: bool,
}

#[inline]
fn mix_name_digest(mut digest: u64, name_hashes: &[u64]) -> u64 {
    for &nh in name_hashes {
        digest = digest
            .wrapping_mul(0x9E37_79B9_7F4A_7C15)
            .wrapping_add(nh ^ 0xBF58_476D_1CE4_E5B9);
        digest = digest.rotate_left(13);
    }
    digest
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
) -> Result<SingleStreamOutcome> {
    let mut bw = BufWriter::with_capacity(PASSTHROUGH_WRITE_BUF_BYTES, writer);
    let mut bytes_forwarded = 0u64;
    let mut trailing_records = 0u64;
    let mut name_digest = 0u64;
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
                               digest: &mut u64,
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
            if !is_interleaved_pairs {
                *digest = mix_name_digest(*digest, &slot.name_hashes);
            }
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
                &mut name_digest,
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
            &mut name_digest,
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
                        &mut name_digest,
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
        let (copied, recs, bp) = stream.copy_remaining_raw(&mut bw)?;
        bytes_forwarded = bytes_forwarded.saturating_add(copied);
        trailing_records = recs;
        broken_pipe |= bp;
    }

    if !broken_pipe && flush_or_broken_pipe(&mut bw)? {
        broken_pipe = true;
    }

    let mut total_acc = scanner.new_accum();
    for part in slot_accs {
        total_acc.merge_from(part);
    }
    Ok(SingleStreamOutcome {
        acc: total_acc,
        bytes_forwarded,
        trailing_records,
        name_digest,
        broken_pipe,
    })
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
                    if c1.name_hashes != c2.name_hashes {
                        let bad_idx = c1
                            .name_hashes
                            .iter()
                            .zip(c2.name_hashes.iter())
                            .position(|(a, b)| a != b)
                            .unwrap_or(0);
                        return Err(QcError::InvalidParam(format!(
                            "paired-end FASTQ R1/R2 read name mismatch at chunk index {bad_idx}"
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
            let out = scan_single_stream_passthrough(
                scanner,
                &mut stream,
                writer,
                false,
                wave_chunks,
                sub_chunk_size,
                max_reads,
                threads,
                &pool,
            )?;
            (out.acc, out.bytes_forwarded, out.broken_pipe)
        }
        FastqQcInput::Interleaved(path) => {
            let mut stream = RawFastqStream::open(path)?;
            let out = scan_single_stream_passthrough(
                scanner,
                &mut stream,
                writer,
                true,
                wave_chunks,
                sub_chunk_size,
                max_reads,
                threads,
                &pool,
            )?;
            (out.acc, out.bytes_forwarded, out.broken_pipe)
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
            let out = scan_single_stream_passthrough(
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
            let report = pool.install(|| scanner.finalize(out.acc, cfg, false));
            Ok(FastqPassthroughOutcome {
                report,
                broken_pipe: out.broken_pipe,
                bytes_forwarded: out.bytes_forwarded,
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
            let out = scan_single_stream_passthrough(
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
            let report = pool.install(|| scanner.finalize(out.acc, cfg, true));
            Ok(FastqPassthroughOutcome {
                report,
                broken_pipe: out.broken_pipe,
                bytes_forwarded: out.bytes_forwarded,
            })
        }
        FastqQcInput::PairedEnd { r1, r2 } => {
            // Pre-validate inputs before opening FIFOs so a bad input path never leaves the
            // sibling thread blocked indefinitely on `open(O_WRONLY)` of a FIFO.
            verify_input_lanes_exist(r1)?;
            verify_input_lanes_exist(r2)?;

            let mut res1: Result<SingleStreamOutcome> =
                Err(QcError::InvalidParam("R1 thread did not run".into()));
            let mut res2: Result<SingleStreamOutcome> =
                Err(QcError::InvalidParam("R2 thread did not run".into()));

            std::thread::scope(|s| {
                let h1 = s.spawn(|| -> Result<SingleStreamOutcome> {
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
                let h2 = s.spawn(|| -> Result<SingleStreamOutcome> {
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

            let mut out1 = res1?;
            let out2 = res2?;
            if !out1.broken_pipe && !out2.broken_pipe {
                if out1.acc.reads_scanned != out2.acc.reads_scanned
                    || out1.trailing_records != out2.trailing_records
                {
                    return Err(QcError::InvalidParam(format!(
                        "paired-end FASTQ R1/R2 record count mismatch in split passthrough: \
                         scanned R1={} vs R2={}, trailing records R1={} vs R2={}",
                        out1.acc.reads_scanned,
                        out2.acc.reads_scanned,
                        out1.trailing_records,
                        out2.trailing_records
                    )));
                }
                if out1.name_digest != out2.name_digest {
                    return Err(QcError::InvalidParam(
                        "paired-end FASTQ R1/R2 read name mismatch or out-of-order mates \
                         in split passthrough"
                            .into(),
                    ));
                }
            }
            out1.acc.merge_split_mates(out2.acc);
            let report = pool.install(|| scanner.finalize(out1.acc, cfg, true));
            Ok(FastqPassthroughOutcome {
                report,
                broken_pipe: out1.broken_pipe || out2.broken_pipe,
                bytes_forwarded: out1.bytes_forwarded.saturating_add(out2.bytes_forwarded),
            })
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fastq_qc::FastqQcExternalPanels;
    use genomics_core::io::fastq::{FastqReader, QualFastqChunk};
    use genomics_core::umi::UmiMode;

    fn count_fastq_records(path: &Path) -> usize {
        let mut rdr = FastqReader::open(path, UmiMode::None).unwrap();
        let mut ch = QualFastqChunk::with_capacity(64, false);
        let mut total = 0usize;
        while rdr.fill_chunk(&mut ch, 64).unwrap() {
            total += ch.len();
        }
        total
    }

    #[test]
    fn test_audit_passthrough_no_trailing_nl_validation_sync_and_asymmetric_pe() {
        let dir = tempfile::tempdir().unwrap();
        let scanner = FastqQcScanner::new(FastqQcExternalPanels::default(), 20);
        let cfg = FastqQcConfig {
            sample_name: "AUDIT_PT".into(),
            max_reads: 0,
            threads: 2,
            ..Default::default()
        };

        // 1. GR-P0-6: PE passthrough & multi-lane passthrough when R1 / Lane 1 omit trailing `\n`
        let r1_nonl = dir.path().join("r1_nonl.fq");
        let r2_ok = dir.path().join("r2_ok.fq");
        std::fs::write(
            &r1_nonl,
            b"@P1/1\nACGTACGT\n+\nIIIIIIII\n@P2/1\nTTTTTTTT\n+\nIIIIIIII",
        )
        .unwrap();
        std::fs::write(
            &r2_ok,
            b"@P1/2\nGGGGGGGG\n+\nIIIIIIII\n@P2/2\nCCCCCCCC\n+\nIIIIIIII\n",
        )
        .unwrap();
        let mut il_buf = Vec::new();
        scan_fastq_qc_passthrough_writer(
            &scanner,
            &FastqQcInput::PairedEnd {
                r1: r1_nonl.clone(),
                r2: r2_ok.clone(),
            },
            &cfg,
            &mut il_buf,
        )
        .unwrap();
        let il_path = dir.path().join("il_nonl_out.fq");
        std::fs::write(&il_path, &il_buf).unwrap();
        assert_eq!(count_fastq_records(&il_path), 4);

        let l1 = dir.path().join("l1.fq");
        let l2 = dir.path().join("l2.fq");
        std::fs::write(&l1, b"@L1\nACGTACGT\n+\nIIIIIIII").unwrap();
        std::fs::write(&l2, b"@L2\nTTTTTTTT\n+\nIIIIIIII\n").unwrap();
        let multi = PathBuf::from(format!("{},{}", l1.display(), l2.display()));
        // Also test multi-lane boundary in `copy_remaining_raw` past max_reads=1!
        let mut ml_buf = Vec::new();
        let cfg_cap1 = FastqQcConfig {
            max_reads: 1,
            ..cfg.clone()
        };
        scan_fastq_qc_passthrough_writer(
            &scanner,
            &FastqQcInput::SingleEnd(multi),
            &cfg_cap1,
            &mut ml_buf,
        )
        .unwrap();
        let ml_path = dir.path().join("ml_out.fq");
        std::fs::write(&ml_path, &ml_buf).unwrap();
        assert_eq!(count_fastq_records(&ml_path), 2);

        // 2. GR-P1-4: Malformed `+` line, `seq_len != qual_len`, R1/R2 name mismatch, split count mismatch
        let bad_plus = dir.path().join("bad_plus.fq");
        std::fs::write(&bad_plus, b"@R1\nACGTACGT\nX\nIIIIIIII\n").unwrap();
        assert!(scan_fastq_qc_passthrough_writer(
            &scanner,
            &FastqQcInput::SingleEnd(bad_plus),
            &cfg,
            io::sink(),
        )
        .is_err());

        let bad_ql = dir.path().join("bad_ql.fq");
        std::fs::write(&bad_ql, b"@R1\nACGTACGT\n+\nIII\n").unwrap();
        assert!(scan_fastq_qc_passthrough_writer(
            &scanner,
            &FastqQcInput::SingleEnd(bad_ql),
            &cfg,
            io::sink(),
        )
        .is_err());

        let r2_bad_name = dir.path().join("r2_bad_name.fq");
        std::fs::write(
            &r2_bad_name,
            b"@P1/2\nGGGGGGGG\n+\nIIIIIIII\n@WRONG/2\nCCCCCCCC\n+\nIIIIIIII\n",
        )
        .unwrap();
        assert!(scan_fastq_qc_passthrough_writer(
            &scanner,
            &FastqQcInput::PairedEnd {
                r1: r1_nonl.clone(),
                r2: r2_bad_name,
            },
            &cfg,
            io::sink(),
        )
        .is_err());

        let r2_short_cnt = dir.path().join("r2_short_cnt.fq");
        std::fs::write(&r2_short_cnt, b"@P1/2\nGGGGGGGG\n+\nIIIIIIII\n").unwrap();
        assert!(scan_fastq_qc_passthrough_with_scanner(
            &scanner,
            &FastqQcInput::PairedEnd {
                r1: r1_nonl,
                r2: r2_short_cnt,
            },
            &cfg,
            &FastqPassthroughMode::SplitPaths {
                r1_out: dir.path().join("sp1.fq"),
                r2_out: Some(dir.path().join("sp2.fq")),
            },
        )
        .is_err());

        // 3. GR-P1-3: Asymmetric long R1 (100 kb) vs short R2 (100 bp) pairs must stay synchronized!
        let asym_r1 = dir.path().join("asym_r1.fq.gz");
        let asym_r2 = dir.path().join("asym_r2.fq.gz");
        {
            use flate2::write::GzEncoder;
            use flate2::Compression;
            let s1 = "A".repeat(100_000);
            let q1 = "I".repeat(100_000);
            let s2 = "T".repeat(100);
            let q2 = "I".repeat(100);
            let mut g1 = GzEncoder::new(File::create(&asym_r1).unwrap(), Compression::fast());
            let mut g2 = GzEncoder::new(File::create(&asym_r2).unwrap(), Compression::fast());
            // 1,600 * ~200 KB = 320 MB (> old 256 MiB chunk cap!)
            for i in 0..1_600 {
                writeln!(g1, "@A{i}/1\n{s1}\n+\n{q1}").unwrap();
                writeln!(g2, "@A{i}/2\n{s2}\n+\n{q2}").unwrap();
            }
            g1.finish().unwrap();
            g2.finish().unwrap();
        }
        let asym_cfg = FastqQcConfig {
            sample_name: "ASYM".into(),
            max_reads: 10,
            threads: 2,
            ..Default::default()
        };
        let asym_out = scan_fastq_qc_passthrough_writer(
            &scanner,
            &FastqQcInput::PairedEnd {
                r1: asym_r1,
                r2: asym_r2,
            },
            &asym_cfg,
            io::sink(),
        )
        .expect("asymmetric >256 MiB chunk PE passthrough must succeed");
        assert_eq!(asym_out.report.reads_scanned, 10);
        assert!(asym_out.bytes_forwarded > 300_000_000);
    }

    #[test]
    fn test_round3_split_passthrough_multiline_fasta_blank_lines_and_swapped_names() {
        let dir = tempfile::tempdir().unwrap();
        let scanner = FastqQcScanner::new(FastqQcExternalPanels::default(), 20);
        let cfg1 = FastqQcConfig {
            sample_name: "R3_PT".into(),
            max_reads: 1,
            threads: 2,
            ..Default::default()
        };

        // 1. GR2-P1-4: Multi-line wrapped FASTA past --max-reads=1 in split mode must pass!
        let fa1 = dir.path().join("wrap_r1.fa");
        let fa2 = dir.path().join("wrap_r2.fa");
        std::fs::write(&fa1, b">P1/1\nACGTACGT\n>P2/1\nACGTACGT\nTTTTGGGG\n").unwrap();
        std::fs::write(&fa2, b">P1/2\nGGGGCCCC\n>P2/2\nAAAACCCC\n").unwrap();
        scan_fastq_qc_passthrough_with_scanner(
            &scanner,
            &FastqQcInput::PairedEnd { r1: fa1, r2: fa2 },
            &cfg1,
            &FastqPassthroughMode::SplitPaths {
                r1_out: dir.path().join("wrap_o1.fa"),
                r2_out: Some(dir.path().join("wrap_o2.fa")),
            },
        )
        .expect("multi-line wrapped FASTA past max_reads must pass in split mode");

        // 2. GR2-P1-4: Trailing blank line AND Phred-31 '@' quality line past --max-reads=1 must pass!
        let b1 = dir.path().join("blank_r1.fq");
        let b2 = dir.path().join("blank_r2.fq");
        std::fs::write(&b1, b"@P1/1\nACGT\n+\nIIII\n@P2/1\nTGCA\n+\n@@@@\n\n").unwrap();
        std::fs::write(&b2, b"@P1/2\nAAAA\n+\nIIII\n@P2/2\nTTTT\n+\nIIII\n").unwrap();
        scan_fastq_qc_passthrough_with_scanner(
            &scanner,
            &FastqQcInput::PairedEnd { r1: b1, r2: b2 },
            &cfg1,
            &FastqPassthroughMode::SplitPaths {
                r1_out: dir.path().join("b_o1.fq"),
                r2_out: Some(dir.path().join("b_o2.fq")),
            },
        )
        .expect("trailing blank line and '@' quality past max_reads must pass in split mode");

        // 3. GR2-P1-4: Unequal trailing record counts past --max-reads=1 must still return Err!
        let u1 = dir.path().join("uneq_r1.fq");
        let u2 = dir.path().join("uneq_r2.fq");
        std::fs::write(
            &u1,
            b"@P1/1\nACGT\n+\nIIII\n@P2/1\nTGCA\n+\nIIII\n@P3/1\nAAAA\n+\nIIII\n",
        )
        .unwrap();
        std::fs::write(&u2, b"@P1/2\nAAAA\n+\nIIII\n@P2/2\nTTTT\n+\nIIII\n").unwrap();
        assert!(scan_fastq_qc_passthrough_with_scanner(
            &scanner,
            &FastqQcInput::PairedEnd { r1: u1, r2: u2 },
            &cfg1,
            &FastqPassthroughMode::SplitPaths {
                r1_out: dir.path().join("u_o1.fq"),
                r2_out: Some(dir.path().join("u_o2.fq")),
            },
        )
        .is_err());

        // 4. GR2-P1-4: Swapped R1/R2 read names in split mode must return Err!
        let s1 = dir.path().join("swap_r1.fq");
        let s2 = dir.path().join("swap_r2.fq");
        std::fs::write(
            &s1,
            b"@READ_A/1\nACGTACGT\n+\nIIIIIIII\n@READ_B/1\nTTTTTTTT\n+\nIIIIIIII\n",
        )
        .unwrap();
        std::fs::write(
            &s2,
            b"@READ_B/2\nGGGGGGGG\n+\nIIIIIIII\n@READ_A/2\nCCCCCCCC\n+\nIIIIIIII\n",
        )
        .unwrap();
        assert!(scan_fastq_qc_passthrough_with_scanner(
            &scanner,
            &FastqQcInput::PairedEnd { r1: s1, r2: s2 },
            &FastqQcConfig {
                max_reads: 0,
                ..cfg1.clone()
            },
            &FastqPassthroughMode::SplitPaths {
                r1_out: dir.path().join("s_o1.fq"),
                r2_out: Some(dir.path().join("s_o2.fq")),
            },
        )
        .is_err());

        // 5. GR4-P1-3: Truncated 2-line FASTQ record past --max-reads=1 must return Err!
        let tr1 = dir.path().join("trunc_tail_r1.fq");
        let tr2 = dir.path().join("trunc_tail_r2.fq");
        std::fs::write(
            &tr1,
            b"@P1/1\nACGT\n+\nIIII\n@P2/1\nTGCA\n+\nIIII\n@TRUNC/1\nACGT\n",
        )
        .unwrap();
        std::fs::write(&tr2, b"@P1/2\nAAAA\n+\nIIII\n@P2/2\nTTTT\n+\nIIII\n").unwrap();
        assert!(scan_fastq_qc_passthrough_with_scanner(
            &scanner,
            &FastqQcInput::PairedEnd { r1: tr1, r2: tr2 },
            &cfg1,
            &FastqPassthroughMode::SplitPaths {
                r1_out: dir.path().join("tr_o1.fq"),
                r2_out: Some(dir.path().join("tr_o2.fq")),
            },
        )
        .is_err());
    }
}
