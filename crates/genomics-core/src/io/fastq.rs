//! Flat-buffer recycled streaming FASTQ reader supporting plain `.fastq`, `.fastq.gz` (`zlib-ng`),
//! comma-separated multi-lane paths, `--interleaved` paired-end streams, `-` stdin, and FIFOs,
//! with **2-thread parallel R1 + R2 gzip decompression** and two chunk modes:
//! - [`QualFastqChunk`] / [`PairedQualChunk`]: sequences + base qualities + optional UMI hashes (Spurfowl, Loris, Drongo)
//! - [`SeqChunk`] / [`PairedSeqChunk`]: zero-quality-allocation sequence-only chunks (Langur).

use crate::error::{CoreError, Result};
use crate::io::bgzf::{is_bgzf_header, ParallelBgzfReader};
use crate::umi::{extract_umi_hash, UmiMode};
use flate2::read::MultiGzDecoder;
use std::collections::VecDeque;
use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::path::{Path, PathBuf};
use std::sync::mpsc::{self, Receiver, SyncSender};
use std::thread::{self, JoinHandle};

/// Default records/pairs per parallel chunk.
pub const DEFAULT_CHUNK_SIZE: usize = 4_096;

/// Recommended bounded wave/pool capacity (`n_threads + 6`) capping in-flight FASTQ RAM.
#[inline]
pub fn recommended_pool_capacity(n_threads: usize) -> usize {
    n_threads.max(1) + 6
}

/// Fast 64-bit FNV-1a hash of a stripped FASTQ/FASTA read name (drops leading `@` or `>`,
/// anything after ASCII whitespace, trailing `/1` or `/2` mate suffix, and SRA spot-mate
/// `.1`/`.2` suffix when an earlier `.` is present such as `SRR12345.100.1`).
#[inline]
fn hash_read_name(header_line: &[u8]) -> u64 {
    let mut s = header_line
        .strip_prefix(b"@")
        .or_else(|| header_line.strip_prefix(b">"))
        .unwrap_or(header_line);
    if let Some(ws) = memchr::memchr2(b' ', b'\t', s) {
        s = &s[..ws];
    }
    let has_slash_mate =
        s.len() >= 2 && s[s.len() - 2] == b'/' && (s[s.len() - 1] == b'1' || s[s.len() - 1] == b'2');
    let has_dot_mate = s.len() >= 4
        && s[s.len() - 2] == b'.'
        && (s[s.len() - 1] == b'1' || s[s.len() - 1] == b'2')
        && memchr::memchr(b'.', &s[..s.len() - 2]).is_some();
    if has_slash_mate || has_dot_mate {
        s = &s[..s.len() - 2];
    }
    let mut h: u64 = 0xcbf29ce484222325;
    for &b in s {
        h ^= b as u64;
        h = h.wrapping_mul(0x100000001b3);
    }
    h
}

/// Flat-buffer FASTQ chunk sharing a single `offsets` vector between `seqs` and `quals`
/// (zero per-read `Vec<u8>` allocations; recyclable across waves via [`Self::clear_for_reuse`]).
#[derive(Clone, Debug, Default)]
pub struct QualFastqChunk {
    pub seqs: Vec<u8>,
    pub quals: Vec<u8>,
    pub offsets: Vec<u32>,
    /// 64-bit hash of each stripped read name for O(1) paired-end R1/R2 synchronization verification.
    pub name_hashes: Vec<u64>,
    /// Populated only when `umi_mode != UmiMode::None` (otherwise empty, 0 bytes).
    pub umi_hashes: Vec<u64>,
}

impl QualFastqChunk {
    pub fn with_capacity(max_records: usize, store_umis: bool) -> Self {
        let mut offsets = Vec::with_capacity(max_records + 1);
        offsets.push(0);
        Self {
            seqs: Vec::with_capacity(max_records * 152),
            quals: Vec::with_capacity(max_records * 152),
            offsets,
            name_hashes: Vec::with_capacity(max_records),
            umi_hashes: if store_umis {
                Vec::with_capacity(max_records)
            } else {
                Vec::new()
            },
        }
    }

    #[inline]
    pub fn clear_for_reuse(&mut self) {
        self.seqs.clear();
        self.quals.clear();
        self.offsets.clear();
        self.offsets.push(0);
        self.name_hashes.clear();
        self.umi_hashes.clear();
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.offsets.len().saturating_sub(1)
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    #[inline]
    pub fn seq(&self, idx: usize) -> &[u8] {
        let s = self.offsets[idx] as usize;
        let e = self.offsets[idx + 1] as usize;
        &self.seqs[s..e]
    }

    #[inline]
    pub fn qual(&self, idx: usize) -> &[u8] {
        let s = self.offsets[idx] as usize;
        let e = self.offsets[idx + 1] as usize;
        &self.quals[s..e]
    }

    #[inline]
    pub fn umi(&self, idx: usize) -> u64 {
        self.umi_hashes.get(idx).copied().unwrap_or(0)
    }
}

/// Flat-buffer paired-end chunk pair `(r1, r2)` with base qualities.
#[derive(Clone, Debug, Default)]
pub struct PairedQualChunk {
    pub chunk_id: u64,
    pub r1: QualFastqChunk,
    pub r2: QualFastqChunk,
}

impl PairedQualChunk {
    pub fn with_capacity(max_pairs: usize, store_umis: bool) -> Self {
        Self {
            chunk_id: 0,
            r1: QualFastqChunk::with_capacity(max_pairs, store_umis),
            r2: QualFastqChunk::with_capacity(max_pairs, false),
        }
    }

    #[inline]
    pub fn clear_for_reuse(&mut self) {
        self.r1.clear_for_reuse();
        self.r2.clear_for_reuse();
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.r1.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.r1.is_empty()
    }
}

/// Lightweight sequence-only FASTQ chunk (allocates ZERO quality or UMI buffers; ideal for Langur).
#[derive(Clone, Debug, Default)]
pub struct SeqChunk {
    pub seqs: Vec<u8>,
    pub offsets: Vec<u32>,
    pub name_hashes: Vec<u64>,
}

impl SeqChunk {
    pub fn with_capacity(max_records: usize) -> Self {
        let mut offsets = Vec::with_capacity(max_records + 1);
        offsets.push(0);
        Self {
            seqs: Vec::with_capacity(max_records * 108),
            offsets,
            name_hashes: Vec::with_capacity(max_records),
        }
    }

    #[inline]
    pub fn clear_for_reuse(&mut self) {
        self.seqs.clear();
        self.offsets.clear();
        self.offsets.push(0);
        self.name_hashes.clear();
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.offsets.len().saturating_sub(1)
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    #[inline]
    pub fn seq(&self, idx: usize) -> &[u8] {
        let s = self.offsets[idx] as usize;
        let e = self.offsets[idx + 1] as usize;
        &self.seqs[s..e]
    }
}

/// Lightweight paired-end sequence-only chunk pair `(r1, r2)` with zero quality allocations.
#[derive(Clone, Debug, Default)]
pub struct PairedSeqChunk {
    pub chunk_id: u64,
    pub r1: SeqChunk,
    pub r2: SeqChunk,
}

impl PairedSeqChunk {
    pub fn with_capacity(max_pairs: usize) -> Self {
        Self {
            chunk_id: 0,
            r1: SeqChunk::with_capacity(max_pairs),
            r2: SeqChunk::with_capacity(max_pairs),
        }
    }

    #[inline]
    pub fn clear_for_reuse(&mut self) {
        self.r1.clear_for_reuse();
        self.r2.clear_for_reuse();
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.r1.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.r1.is_empty()
    }
}

/// Split a comma-separated FASTQ path specification (preserving `-` for stdin and any existing
/// filesystem path that legitimately contains a literal comma).
pub fn split_lane_paths(path: &Path) -> Vec<PathBuf> {
    let s = path.to_string_lossy();
    if s == "-" {
        return vec![PathBuf::from("-")];
    }
    if s.contains(',') && !path.exists() {
        s.split(',')
            .map(str::trim)
            .filter(|p| !p.is_empty())
            .map(PathBuf::from)
            .collect()
    } else {
        vec![path.to_path_buf()]
    }
}

const FASTQ_READ_BUF_BYTES: usize = 2 * 1024 * 1024;

fn open_fastq_stream(path: &Path, force_gz: bool) -> Result<Box<dyn BufRead + Send>> {
    let bgzf_workers = std::thread::available_parallelism()
        .map(|n| (n.get() / 2).clamp(1, 4))
        .unwrap_or(1);
    if path == Path::new("-") {
        let mut stdin = BufReader::with_capacity(FASTQ_READ_BUF_BYTES, io::stdin());
        let (is_gz, is_bgzf) = {
            let buf = stdin.fill_buf()?;
            let gz = force_gz || (buf.len() >= 2 && buf[0] == 0x1f && buf[1] == 0x8b);
            let bgzf = gz && bgzf_workers > 1 && is_bgzf_header(buf);
            (gz, bgzf)
        };
        if is_bgzf {
            let pr = ParallelBgzfReader::new(stdin, bgzf_workers)?;
            Ok(Box::new(BufReader::with_capacity(FASTQ_READ_BUF_BYTES, pr)))
        } else if is_gz {
            Ok(Box::new(BufReader::with_capacity(
                FASTQ_READ_BUF_BYTES,
                MultiGzDecoder::new(stdin),
            )))
        } else {
            Ok(Box::new(stdin))
        }
    } else {
        // Single-open buffered peek so FIFOs / named pipes / `<(...)` work cleanly!
        let f = File::open(path).map_err(|e| CoreError::io_path(path, e))?;
        let mut reader = BufReader::with_capacity(FASTQ_READ_BUF_BYTES, f);
        let (is_gz, is_bgzf) = {
            let buf = reader
                .fill_buf()
                .map_err(|e| CoreError::io_path(path, e))?;
            let gz = force_gz || (buf.len() >= 2 && buf[0] == 0x1f && buf[1] == 0x8b);
            let bgzf = gz && bgzf_workers > 1 && is_bgzf_header(buf);
            (gz, bgzf)
        };
        if is_bgzf {
            let pr = ParallelBgzfReader::new(reader, bgzf_workers)?;
            Ok(Box::new(BufReader::with_capacity(FASTQ_READ_BUF_BYTES, pr)))
        } else if is_gz {
            Ok(Box::new(BufReader::with_capacity(
                FASTQ_READ_BUF_BYTES,
                MultiGzDecoder::new(reader),
            )))
        } else {
            Ok(Box::new(reader))
        }
    }
}

#[derive(Copy, Clone, Eq, PartialEq)]
enum RecordKind {
    Fastq,
    Fasta,
}

/// Multi-lane sequential single-stream flat-buffer FASTQ/FASTA reader.
pub struct FastqReader {
    pending: VecDeque<PathBuf>,
    current: Option<Box<dyn BufRead + Send>>,
    umi_mode: UmiMode,
    force_gz: bool,
    line_buf: Vec<u8>,
}

impl FastqReader {
    pub fn open(path: &Path, umi_mode: UmiMode) -> Result<Self> {
        Self::open_with_force_gz(path, umi_mode, false)
    }

    /// Open a single-stream FASTQ/FASTA reader with an explicit `force_gz` override
    /// (useful for gzipped FIFOs or stdin streams when callers already know the encoding).
    pub fn open_with_force_gz(path: &Path, umi_mode: UmiMode, force_gz: bool) -> Result<Self> {
        let lanes = split_lane_paths(path);
        if lanes.is_empty() {
            return Err(CoreError::InvalidParam("empty FASTQ path".into()));
        }
        let mut pending: VecDeque<PathBuf> = lanes.into();
        let first = pending.pop_front().unwrap();
        let current = Some(open_fastq_stream(&first, force_gz)?);
        Ok(Self {
            pending,
            current,
            umi_mode,
            force_gz,
            line_buf: Vec::with_capacity(512),
        })
    }

    fn read_line_into_scratch(&mut self, allow_next_lane: bool) -> Result<bool> {
        loop {
            if self.current.is_none() {
                if allow_next_lane {
                    if let Some(next_path) = self.pending.pop_front() {
                        self.current = Some(open_fastq_stream(&next_path, self.force_gz)?);
                    } else {
                        return Ok(false);
                    }
                } else {
                    return Ok(false);
                }
            }
            let reader = self.current.as_mut().unwrap();
            self.line_buf.clear();
            let n = reader.read_until(b'\n', &mut self.line_buf)?;
            if n == 0 {
                if allow_next_lane {
                    if let Some(next_path) = self.pending.pop_front() {
                        self.current = Some(open_fastq_stream(&next_path, self.force_gz)?);
                        continue;
                    }
                }
                self.current = None;
                return Ok(false);
            }
            while self
                .line_buf
                .last()
                .is_some_and(|&b| b == b'\n' || b == b'\r')
            {
                self.line_buf.pop();
            }
            return Ok(true);
        }
    }

    #[inline]
    fn read_header_fast(
        &mut self,
        mut name_hashes: Option<&mut Vec<u64>>,
        mut umi_hashes: Option<&mut Vec<u64>>,
        allow_next_lane: bool,
    ) -> Result<Option<RecordKind>> {
        loop {
            if self.current.is_none() {
                if allow_next_lane {
                    if let Some(next_path) = self.pending.pop_front() {
                        self.current = Some(open_fastq_stream(&next_path, self.force_gz)?);
                    } else {
                        return Ok(None);
                    }
                } else {
                    return Ok(None);
                }
            }
            let reader = self.current.as_mut().unwrap();
            let avail = reader.fill_buf()?;
            if avail.is_empty() {
                if allow_next_lane {
                    if let Some(next_path) = self.pending.pop_front() {
                        self.current = Some(open_fastq_stream(&next_path, self.force_gz)?);
                        continue;
                    }
                }
                self.current = None;
                return Ok(None);
            }
            if let Some(nl) = memchr::memchr(b'\n', avail) {
                let mut end = nl;
                if end > 0 && avail[end - 1] == b'\r' {
                    end -= 1;
                }
                if end == 0 {
                    reader.consume(nl + 1);
                    continue;
                }
                let line = &avail[..end];
                let kind = match line[0] {
                    b'@' => RecordKind::Fastq,
                    b'>' => RecordKind::Fasta,
                    _ => {
                        let msg = String::from_utf8_lossy(line).into_owned();
                        reader.consume(nl + 1);
                        return Err(CoreError::Parse(format!(
                            "expected FASTQ '@' or FASTA '>' header, got {msg:?}"
                        )));
                    }
                };
                if let Some(nh) = name_hashes.as_deref_mut() {
                    nh.push(hash_read_name(line));
                }
                if let Some(uh) = umi_hashes.as_deref_mut() {
                    if self.umi_mode != UmiMode::None {
                        uh.push(extract_umi_hash(line, self.umi_mode));
                    }
                }
                reader.consume(nl + 1);
                return Ok(Some(kind));
            }
            if !self.read_line_into_scratch(allow_next_lane)? {
                return Ok(None);
            }
            if self.line_buf.is_empty() {
                continue;
            }
            let kind = match self.line_buf.first().copied() {
                Some(b'@') => RecordKind::Fastq,
                Some(b'>') => RecordKind::Fasta,
                _ => {
                    return Err(CoreError::Parse(format!(
                        "expected FASTQ '@' or FASTA '>' header, got {:?}",
                        String::from_utf8_lossy(&self.line_buf)
                    )));
                }
            };
            if let Some(nh) = name_hashes.as_deref_mut() {
                nh.push(hash_read_name(&self.line_buf));
            }
            if let Some(uh) = umi_hashes.as_deref_mut() {
                if self.umi_mode != UmiMode::None {
                    uh.push(extract_umi_hash(&self.line_buf, self.umi_mode));
                }
            }
            return Ok(Some(kind));
        }
    }

    fn read_fasta_seq_append_to(&mut self, dst: &mut Vec<u8>) -> Result<usize> {
        let start_len = dst.len();
        while let Some(reader) = self.current.as_mut() {
            let avail = reader.fill_buf()?;
            if avail.is_empty() {
                self.current = None;
                break;
            }
            if avail[0] == b'>' || avail[0] == b'@' {
                break;
            }
            if let Some(nl) = memchr::memchr(b'\n', avail) {
                let mut end = nl;
                if end > 0 && avail[end - 1] == b'\r' {
                    end -= 1;
                }
                dst.extend_from_slice(&avail[..end]);
                reader.consume(nl + 1);
            } else {
                if !self.read_line_into_scratch(false)? {
                    break;
                }
                dst.extend_from_slice(&self.line_buf);
            }
        }
        Ok(dst.len() - start_len)
    }

    #[inline]
    fn read_line_append_to(&mut self, dst: &mut Vec<u8>) -> Result<Option<usize>> {
        let reader = match self.current.as_mut() {
            Some(r) => r,
            None => return Ok(None),
        };
        let avail = reader.fill_buf()?;
        if avail.is_empty() {
            self.current = None;
            return Ok(None);
        }
        if let Some(nl) = memchr::memchr(b'\n', avail) {
            let mut end = nl;
            if end > 0 && avail[end - 1] == b'\r' {
                end -= 1;
            }
            dst.extend_from_slice(&avail[..end]);
            reader.consume(nl + 1);
            return Ok(Some(end));
        }
        if !self.read_line_into_scratch(false)? {
            return Ok(None);
        }
        let len = self.line_buf.len();
        dst.extend_from_slice(&self.line_buf);
        Ok(Some(len))
    }

    #[inline]
    fn skip_line_checked_len(&mut self) -> Result<Option<usize>> {
        let reader = match self.current.as_mut() {
            Some(r) => r,
            None => return Ok(None),
        };
        let avail = reader.fill_buf()?;
        if avail.is_empty() {
            self.current = None;
            return Ok(None);
        }
        if let Some(nl) = memchr::memchr(b'\n', avail) {
            let mut end = nl;
            if end > 0 && avail[end - 1] == b'\r' {
                end -= 1;
            }
            reader.consume(nl + 1);
            return Ok(Some(end));
        }
        if !self.read_line_into_scratch(false)? {
            return Ok(None);
        }
        Ok(Some(self.line_buf.len()))
    }

    #[inline]
    fn skip_plus_line(&mut self) -> Result<()> {
        let reader = match self.current.as_mut() {
            Some(r) => r,
            None => return Err(CoreError::Parse("truncated FASTQ '+' separator line".into())),
        };
        let avail = reader.fill_buf()?;
        if avail.is_empty() {
            self.current = None;
            return Err(CoreError::Parse("truncated FASTQ '+' separator line".into()));
        }
        if let Some(nl) = memchr::memchr(b'\n', avail) {
            let mut end = nl;
            if end > 0 && avail[end - 1] == b'\r' {
                end -= 1;
            }
            if end == 0 || avail[0] != b'+' {
                let msg = String::from_utf8_lossy(&avail[..end]).into_owned();
                reader.consume(nl + 1);
                return Err(CoreError::Parse(format!(
                    "expected FASTQ '+' separator, got {msg:?}"
                )));
            }
            reader.consume(nl + 1);
            return Ok(());
        }
        if !self.read_line_into_scratch(false)? {
            return Err(CoreError::Parse("truncated FASTQ '+' separator line".into()));
        }
        if self.line_buf.first() != Some(&b'+') {
            return Err(CoreError::Parse(format!(
                "expected FASTQ '+' separator, got {:?}",
                String::from_utf8_lossy(&self.line_buf)
            )));
        }
        Ok(())
    }

    /// Append one record into `chunk` (storing sequence, quality, and name hash).
    pub fn read_into_chunk(&mut self, chunk: &mut QualFastqChunk, record_umi: bool) -> Result<bool> {
        self.read_into_qual_opt(chunk, true, record_umi, true)
    }

    fn read_into_qual_opt(
        &mut self,
        chunk: &mut QualFastqChunk,
        record_name_hash: bool,
        record_umi: bool,
        allow_next_lane: bool,
    ) -> Result<bool> {
        let nh_opt = if record_name_hash {
            Some(&mut chunk.name_hashes)
        } else {
            None
        };
        let umi_opt = if record_umi {
            Some(&mut chunk.umi_hashes)
        } else {
            None
        };
        let Some(kind) = self.read_header_fast(nh_opt, umi_opt, allow_next_lane)? else {
            return Ok(false);
        };
        match kind {
            RecordKind::Fastq => {
                let seq_len = self
                    .read_line_append_to(&mut chunk.seqs)?
                    .ok_or_else(|| CoreError::Parse("truncated FASTQ sequence line".into()))?;
                self.skip_plus_line()?;
                let qual_len = self
                    .read_line_append_to(&mut chunk.quals)?
                    .ok_or_else(|| CoreError::Parse("truncated FASTQ quality line".into()))?;
                if qual_len != seq_len {
                    return Err(CoreError::Parse(format!(
                        "FASTQ seq len ({seq_len}) != qual len ({qual_len})"
                    )));
                }
            }
            RecordKind::Fasta => {
                let seq_len = self.read_fasta_seq_append_to(&mut chunk.seqs)?;
                chunk
                    .quals
                    .resize(chunk.quals.len() + seq_len, b'I');
            }
        }
        let new_off = u32::try_from(chunk.seqs.len())
            .map_err(|_| CoreError::Parse("FASTQ chunk exceeds 4 GiB offset limit".into()))?;
        chunk.offsets.push(new_off);
        Ok(true)
    }

    fn read_into_seq_opt(
        &mut self,
        chunk: &mut SeqChunk,
        record_name_hash: bool,
        allow_next_lane: bool,
    ) -> Result<bool> {
        let nh_opt = if record_name_hash {
            Some(&mut chunk.name_hashes)
        } else {
            None
        };
        let Some(kind) = self.read_header_fast(nh_opt, None, allow_next_lane)? else {
            return Ok(false);
        };
        match kind {
            RecordKind::Fastq => {
                let seq_len = self
                    .read_line_append_to(&mut chunk.seqs)?
                    .ok_or_else(|| CoreError::Parse("truncated FASTQ sequence line".into()))?;
                self.skip_plus_line()?;
                let qual_len = self
                    .skip_line_checked_len()?
                    .ok_or_else(|| CoreError::Parse("truncated FASTQ quality line".into()))?;
                if qual_len != seq_len {
                    return Err(CoreError::Parse(format!(
                        "FASTQ seq len ({seq_len}) != qual len ({qual_len})"
                    )));
                }
            }
            RecordKind::Fasta => {
                let _ = self.read_fasta_seq_append_to(&mut chunk.seqs)?;
            }
        }
        let new_off = u32::try_from(chunk.seqs.len())
            .map_err(|_| CoreError::Parse("FASTQ chunk exceeds 4 GiB offset limit".into()))?;
        chunk.offsets.push(new_off);
        Ok(true)
    }

    /// Single-pass 4-line FASTQ slice fast-path draining complete records straight from `fill_buf()`
    /// with 1 `consume()` per buffer refill (falls back cleanly on buffer boundary / FASTA / blank lines).
    fn drain_fastq_qual_fast(
        &mut self,
        chunk: &mut QualFastqChunk,
        remaining: usize,
        record_name_hash: bool,
        record_umi: bool,
    ) -> Result<usize> {
        let Some(reader) = self.current.as_mut() else {
            return Ok(0);
        };
        let avail = reader.fill_buf()?;
        if avail.is_empty() || avail[0] != b'@' {
            return Ok(0);
        }
        let mut pos = 0usize;
        let mut count = 0usize;
        let len = avail.len();
        while count < remaining && pos < len {
            if avail[pos] != b'@' {
                break;
            }
            let Some(rel1) = memchr::memchr(b'\n', &avail[pos..]) else {
                break;
            };
            let p1 = pos + rel1;
            let s2 = p1 + 1;
            let Some(rel2) = memchr::memchr(b'\n', &avail[s2..]) else {
                break;
            };
            let p2 = s2 + rel2;
            let s3 = p2 + 1;
            let Some(rel3) = memchr::memchr(b'\n', &avail[s3..]) else {
                break;
            };
            let p3 = s3 + rel3;
            let s4 = p3 + 1;
            let Some(rel4) = memchr::memchr(b'\n', &avail[s4..]) else {
                break;
            };
            let p4 = s4 + rel4;

            if avail[s3] != b'+' {
                break;
            }
            let h_end = if p1 > pos && avail[p1 - 1] == b'\r' {
                p1 - 1
            } else {
                p1
            };
            let seq_end = if p2 > s2 && avail[p2 - 1] == b'\r' {
                p2 - 1
            } else {
                p2
            };
            let qual_end = if p4 > s4 && avail[p4 - 1] == b'\r' {
                p4 - 1
            } else {
                p4
            };
            let seq = &avail[s2..seq_end];
            let qual = &avail[s4..qual_end];
            let seq_len = seq.len();
            let qual_len = qual.len();
            if seq_len != qual_len {
                reader.consume(pos);
                return Err(CoreError::Parse(format!(
                    "FASTQ seq len ({seq_len}) != qual len ({qual_len})"
                )));
            }
            if record_name_hash {
                chunk.name_hashes.push(hash_read_name(&avail[pos..h_end]));
            }
            if record_umi {
                chunk
                    .umi_hashes
                    .push(extract_umi_hash(&avail[pos..h_end], self.umi_mode));
            }
            chunk.seqs.extend_from_slice(seq);
            chunk.quals.extend_from_slice(qual);
            let new_off = u32::try_from(chunk.seqs.len()).map_err(|_| {
                CoreError::Parse("FASTQ chunk exceeds 4 GiB offset limit".into())
            })?;
            chunk.offsets.push(new_off);
            pos = p4 + 1;
            count += 1;
        }
        if pos > 0 {
            reader.consume(pos);
        }
        Ok(count)
    }

    fn drain_fastq_seq_fast(
        &mut self,
        chunk: &mut SeqChunk,
        remaining: usize,
        record_name_hash: bool,
    ) -> Result<usize> {
        let Some(reader) = self.current.as_mut() else {
            return Ok(0);
        };
        let avail = reader.fill_buf()?;
        if avail.is_empty() || avail[0] != b'@' {
            return Ok(0);
        }
        let mut pos = 0usize;
        let mut count = 0usize;
        let len = avail.len();
        while count < remaining && pos < len {
            if avail[pos] != b'@' {
                break;
            }
            let Some(rel1) = memchr::memchr(b'\n', &avail[pos..]) else {
                break;
            };
            let p1 = pos + rel1;
            let s2 = p1 + 1;
            let Some(rel2) = memchr::memchr(b'\n', &avail[s2..]) else {
                break;
            };
            let p2 = s2 + rel2;
            let s3 = p2 + 1;
            let Some(rel3) = memchr::memchr(b'\n', &avail[s3..]) else {
                break;
            };
            let p3 = s3 + rel3;
            let s4 = p3 + 1;
            let Some(rel4) = memchr::memchr(b'\n', &avail[s4..]) else {
                break;
            };
            let p4 = s4 + rel4;

            if avail[s3] != b'+' {
                break;
            }
            let h_end = if p1 > pos && avail[p1 - 1] == b'\r' {
                p1 - 1
            } else {
                p1
            };
            let seq_end = if p2 > s2 && avail[p2 - 1] == b'\r' {
                p2 - 1
            } else {
                p2
            };
            let qual_end = if p4 > s4 && avail[p4 - 1] == b'\r' {
                p4 - 1
            } else {
                p4
            };
            let seq = &avail[s2..seq_end];
            let seq_len = seq.len();
            let qual_len = qual_end - s4;
            if seq_len != qual_len {
                reader.consume(pos);
                return Err(CoreError::Parse(format!(
                    "FASTQ seq len ({seq_len}) != qual len ({qual_len})"
                )));
            }
            if record_name_hash {
                chunk.name_hashes.push(hash_read_name(&avail[pos..h_end]));
            }
            chunk.seqs.extend_from_slice(seq);
            let new_off = u32::try_from(chunk.seqs.len()).map_err(|_| {
                CoreError::Parse("FASTQ chunk exceeds 4 GiB offset limit".into())
            })?;
            chunk.offsets.push(new_off);
            pos = p4 + 1;
            count += 1;
        }
        if pos > 0 {
            reader.consume(pos);
        }
        Ok(count)
    }

    fn fill_chunk_inner(
        &mut self,
        chunk: &mut QualFastqChunk,
        max_records: usize,
        record_name_hash: bool,
    ) -> Result<bool> {
        chunk.clear_for_reuse();
        let record_umi = self.umi_mode != UmiMode::None;
        let mut read = 0usize;
        while read < max_records {
            let fast_n = self.drain_fastq_qual_fast(
                chunk,
                max_records - read,
                record_name_hash,
                record_umi,
            )?;
            read += fast_n;
            if read >= max_records {
                break;
            }
            if !self.read_into_qual_opt(chunk, record_name_hash, record_umi, true)? {
                break;
            }
            read += 1;
        }
        Ok(!chunk.is_empty())
    }

    fn fill_seq_chunk_inner(
        &mut self,
        chunk: &mut SeqChunk,
        max_records: usize,
        record_name_hash: bool,
    ) -> Result<bool> {
        chunk.clear_for_reuse();
        let mut read = 0usize;
        while read < max_records {
            let fast_n =
                self.drain_fastq_seq_fast(chunk, max_records - read, record_name_hash)?;
            read += fast_n;
            if read >= max_records {
                break;
            }
            if !self.read_into_seq_opt(chunk, record_name_hash, true)? {
                break;
            }
            read += 1;
        }
        Ok(!chunk.is_empty())
    }

    /// Fill `chunk` with up to `max_records` (with qualities; skips read-name hashing on SE reads).
    /// Returns `Ok(false)` at EOF.
    pub fn fill_chunk(&mut self, chunk: &mut QualFastqChunk, max_records: usize) -> Result<bool> {
        self.fill_chunk_inner(chunk, max_records, false)
    }

    /// Fill `chunk` with up to `max_records` (sequence-only; skips quality allocation & name hashing).
    pub fn fill_seq_chunk(&mut self, chunk: &mut SeqChunk, max_records: usize) -> Result<bool> {
        self.fill_seq_chunk_inner(chunk, max_records, false)
    }
}

enum R2Request {
    FillQual {
        chunk: QualFastqChunk,
        max_pairs: usize,
        record_name_hash: bool,
    },
    FillQualWave {
        chunks: Vec<QualFastqChunk>,
        max_pairs: usize,
        record_name_hash: bool,
    },
    FillSeq {
        chunk: SeqChunk,
        max_pairs: usize,
        record_name_hash: bool,
    },
    FillSeqWave {
        chunks: Vec<SeqChunk>,
        max_pairs: usize,
        record_name_hash: bool,
    },
    Shutdown,
}

enum R2Response {
    Qual {
        chunk: QualFastqChunk,
        res: Result<bool>,
    },
    QualWave {
        chunks: Vec<QualFastqChunk>,
        res: Result<usize>,
    },
    Seq {
        chunk: SeqChunk,
        res: Result<bool>,
    },
    SeqWave {
        chunks: Vec<SeqChunk>,
        res: Result<usize>,
    },
}

/// Persistent dedicated OS thread owning the R2 [`FastqReader`] (never uses Rayon).
///
/// Spawned at most once per [`PairedFastqReader`] over bounded channels, preserving all
/// caller-allocated chunk capacities across waves and joining cleanly on [`Drop`].
struct R2Worker {
    req_tx: Option<SyncSender<R2Request>>,
    resp_rx: Receiver<R2Response>,
    handle: Option<JoinHandle<()>>,
}

impl R2Worker {
    fn spawn(mut r2: FastqReader) -> Result<Self> {
        let (req_tx, req_rx) = mpsc::sync_channel::<R2Request>(1);
        let (resp_tx, resp_rx) = mpsc::sync_channel::<R2Response>(1);
        let handle = thread::Builder::new()
            .name("genomics-r2-reader".to_owned())
            .spawn(move || {
                while let Ok(req) = req_rx.recv() {
                    match req {
                        R2Request::FillQual {
                            mut chunk,
                            max_pairs,
                            record_name_hash,
                        } => {
                            let res = r2.fill_chunk_inner(&mut chunk, max_pairs, record_name_hash);
                            if resp_tx.send(R2Response::Qual { chunk, res }).is_err() {
                                break;
                            }
                        }
                        R2Request::FillQualWave {
                            mut chunks,
                            max_pairs,
                            record_name_hash,
                        } => {
                            let res = (|| -> Result<usize> {
                                let mut n = 0usize;
                                for slot in &mut chunks {
                                    if !r2.fill_chunk_inner(slot, max_pairs, record_name_hash)? {
                                        break;
                                    }
                                    n += 1;
                                }
                                Ok(n)
                            })();
                            if resp_tx.send(R2Response::QualWave { chunks, res }).is_err() {
                                break;
                            }
                        }
                        R2Request::FillSeq {
                            mut chunk,
                            max_pairs,
                            record_name_hash,
                        } => {
                            let res =
                                r2.fill_seq_chunk_inner(&mut chunk, max_pairs, record_name_hash);
                            if resp_tx.send(R2Response::Seq { chunk, res }).is_err() {
                                break;
                            }
                        }
                        R2Request::FillSeqWave {
                            mut chunks,
                            max_pairs,
                            record_name_hash,
                        } => {
                            let res = (|| -> Result<usize> {
                                let mut n = 0usize;
                                for slot in &mut chunks {
                                    if !r2.fill_seq_chunk_inner(
                                        slot,
                                        max_pairs,
                                        record_name_hash,
                                    )? {
                                        break;
                                    }
                                    n += 1;
                                }
                                Ok(n)
                            })();
                            if resp_tx.send(R2Response::SeqWave { chunks, res }).is_err() {
                                break;
                            }
                        }
                        R2Request::Shutdown => break,
                    }
                }
            })
            .map_err(CoreError::Io)?;
        Ok(Self {
            req_tx: Some(req_tx),
            resp_rx,
            handle: Some(handle),
        })
    }

    fn send(&self, req: R2Request) -> Result<()> {
        self.req_tx
            .as_ref()
            .ok_or_else(|| CoreError::Parse("R2 reader worker already shut down".into()))?
            .send(req)
            .map_err(|_| CoreError::Parse("R2 reader worker disconnected unexpectedly".into()))
    }

    fn recv(&self) -> Result<R2Response> {
        self.resp_rx
            .recv()
            .map_err(|_| CoreError::Parse("R2 reader worker terminated unexpectedly".into()))
    }
}

impl Drop for R2Worker {
    fn drop(&mut self) {
        if let Some(tx) = self.req_tx.take() {
            let _ = tx.send(R2Request::Shutdown);
        }
        if let Some(handle) = self.handle.take() {
            let _ = handle.join();
        }
    }
}

enum R2ReaderState {
    Inline(Box<FastqReader>),
    Worker(R2Worker),
    Closed,
}

impl R2ReaderState {
    fn ensure_worker(&mut self) -> Result<&mut R2Worker> {
        if matches!(self, Self::Inline(_)) {
            let prev = std::mem::replace(self, Self::Closed);
            if let Self::Inline(r2) = prev {
                *self = Self::Worker(R2Worker::spawn(*r2)?);
            }
        }
        match self {
            Self::Worker(w) => Ok(w),
            _ => Err(CoreError::Parse("R2 reader worker unavailable".into())),
        }
    }
}

enum PairedFastqInner {
    Separate {
        r1: FastqReader,
        r2: R2ReaderState,
        r2_wave_scratch: Vec<QualFastqChunk>,
        r2_seq_wave_scratch: Vec<SeqChunk>,
    },
    /// Parallel multi-lane paired-end reader (`2..=8` matched R1/R2 lanes): each lane owns its own
    /// `Separate` paired reader and waves decompress all active lanes concurrently, draining chunks
    /// in strict deterministic round-robin lane order independent of wave size or thread count.
    MultiLaneSeparate {
        lanes: Vec<PairedFastqReader>,
        rr: usize,
    },
    Interleaved {
        stream: FastqReader,
    },
}

/// Paired-end flat-buffer FASTQ/FASTA reader supporting separate R1/R2 files (with a single persistent
/// background R2 decompression thread, zero per-chunk spawns), parallel multi-lane R1/R2 files, or
/// `--interleaved` streams.
pub struct PairedFastqReader {
    inner: PairedFastqInner,
}

impl PairedFastqReader {
    pub fn open_separate(r1_path: &Path, r2_path: &Path, umi_mode: UmiMode) -> Result<Self> {
        Self::open_separate_with_force_gz(r1_path, r2_path, umi_mode, false)
    }

    /// Open separate R1/R2 streams with an explicit `force_gz` override.
    pub fn open_separate_with_force_gz(
        r1_path: &Path,
        r2_path: &Path,
        umi_mode: UmiMode,
        force_gz: bool,
    ) -> Result<Self> {
        let r1_lanes = split_lane_paths(r1_path);
        let r2_lanes = split_lane_paths(r2_path);
        if r1_lanes.len() > 1 && r1_lanes.len() == r2_lanes.len() && r1_lanes.len() <= 8 {
            let mut lanes = Vec::with_capacity(r1_lanes.len());
            for (l1, l2) in r1_lanes.iter().zip(&r2_lanes) {
                lanes.push(Self {
                    inner: PairedFastqInner::Separate {
                        r1: FastqReader::open_with_force_gz(l1, umi_mode, force_gz)?,
                        r2: R2ReaderState::Inline(Box::new(FastqReader::open_with_force_gz(
                            l2,
                            UmiMode::None,
                            force_gz,
                        )?)),
                        r2_wave_scratch: Vec::new(),
                        r2_seq_wave_scratch: Vec::new(),
                    },
                });
            }
            return Ok(Self {
                inner: PairedFastqInner::MultiLaneSeparate { lanes, rr: 0 },
            });
        }
        Ok(Self {
            inner: PairedFastqInner::Separate {
                r1: FastqReader::open_with_force_gz(r1_path, umi_mode, force_gz)?,
                r2: R2ReaderState::Inline(Box::new(FastqReader::open_with_force_gz(
                    r2_path,
                    UmiMode::None,
                    force_gz,
                )?)),
                r2_wave_scratch: Vec::new(),
                r2_seq_wave_scratch: Vec::new(),
            },
        })
    }

    pub fn open_interleaved(path: &Path, umi_mode: UmiMode) -> Result<Self> {
        Self::open_interleaved_with_force_gz(path, umi_mode, false)
    }

    /// Open an interleaved paired-end stream with an explicit `force_gz` override.
    pub fn open_interleaved_with_force_gz(
        path: &Path,
        umi_mode: UmiMode,
        force_gz: bool,
    ) -> Result<Self> {
        Ok(Self {
            inner: PairedFastqInner::Interleaved {
                stream: FastqReader::open_with_force_gz(path, umi_mode, force_gz)?,
            },
        })
    }

    /// True if opened from a single interleaved paired-end stream.
    #[inline]
    pub fn is_interleaved(&self) -> bool {
        matches!(self.inner, PairedFastqInner::Interleaved { .. })
    }

    /// Fill `pair_chunk` with up to `max_pairs` using 2-thread parallel R1+R2 decompression
    /// via the persistent background R2 thread (zero per-chunk spawns). Returns `Ok(false)` at EOF.
    pub fn fill_chunk(
        &mut self,
        pair_chunk: &mut PairedQualChunk,
        chunk_id: u64,
        max_pairs: usize,
    ) -> Result<bool> {
        self.fill_chunk_mode(pair_chunk, chunk_id, max_pairs, true)
    }

    /// Fill `pair_chunk` sequentially on 1 thread (useful for determinism verification tests).
    pub fn fill_chunk_single_thread(
        &mut self,
        pair_chunk: &mut PairedQualChunk,
        chunk_id: u64,
        max_pairs: usize,
    ) -> Result<bool> {
        self.fill_chunk_mode(pair_chunk, chunk_id, max_pairs, false)
    }

    fn fill_chunk_mode(
        &mut self,
        pair_chunk: &mut PairedQualChunk,
        chunk_id: u64,
        max_pairs: usize,
        parallel: bool,
    ) -> Result<bool> {
        pair_chunk.clear_for_reuse();
        pair_chunk.chunk_id = chunk_id;
        match &mut self.inner {
            PairedFastqInner::Separate { r1, r2, .. } => {
                if parallel {
                    let worker = r2.ensure_worker()?;
                    let r2_buf = std::mem::take(&mut pair_chunk.r2);
                    worker.send(R2Request::FillQual {
                        chunk: r2_buf,
                        max_pairs,
                        record_name_hash: true,
                    })?;
                    let res1 = r1.fill_chunk_inner(&mut pair_chunk.r1, max_pairs, true);
                    let resp = worker.recv()?;
                    let res2 = match resp {
                        R2Response::Qual { chunk, res } => {
                            pair_chunk.r2 = chunk;
                            res
                        }
                        _ => {
                            return Err(CoreError::Parse(
                                "unexpected R2 worker response variant".into(),
                            ))
                        }
                    };
                    let _ = res1?;
                    let _ = res2?;
                } else {
                    match r2 {
                        R2ReaderState::Inline(r2_rdr) => {
                            let _ = r1.fill_chunk_inner(&mut pair_chunk.r1, max_pairs, true)?;
                            let _ = r2_rdr.fill_chunk_inner(&mut pair_chunk.r2, max_pairs, true)?;
                        }
                        R2ReaderState::Worker(worker) => {
                            let _ = r1.fill_chunk_inner(&mut pair_chunk.r1, max_pairs, true)?;
                            let r2_buf = std::mem::take(&mut pair_chunk.r2);
                            worker.send(R2Request::FillQual {
                                chunk: r2_buf,
                                max_pairs,
                                record_name_hash: true,
                            })?;
                            match worker.recv()? {
                                R2Response::Qual { chunk, res } => {
                                    pair_chunk.r2 = chunk;
                                    let _ = res?;
                                }
                                _ => {
                                    return Err(CoreError::Parse(
                                        "unexpected R2 worker response variant".into(),
                                    ))
                                }
                            }
                        }
                        R2ReaderState::Closed => {
                            return Err(CoreError::Parse("R2 reader closed".into()));
                        }
                    }
                }
                verify_pair_sync(
                    chunk_id,
                    pair_chunk.r1.len(),
                    pair_chunk.r2.len(),
                    &pair_chunk.r1.name_hashes,
                    &pair_chunk.r2.name_hashes,
                )?;
            }
            PairedFastqInner::MultiLaneSeparate { lanes, rr } => {
                while !lanes.is_empty() {
                    if *rr >= lanes.len() {
                        *rr = 0;
                    }
                    let got = lanes[*rr].fill_chunk_mode(pair_chunk, chunk_id, max_pairs, parallel)?;
                    if got {
                        *rr = (*rr + 1) % lanes.len();
                        break;
                    } else {
                        lanes.remove(*rr);
                    }
                }
            }
            PairedFastqInner::Interleaved { stream } => {
                let rec_umi = stream.umi_mode != UmiMode::None;
                for pi in 0..max_pairs {
                    if !stream.read_into_qual_opt(&mut pair_chunk.r1, true, rec_umi, true)? {
                        break;
                    }
                    if !stream.read_into_qual_opt(&mut pair_chunk.r2, true, false, false)? {
                        return Err(CoreError::Parse(
                            "interleaved FASTQ ended after R1 without matching R2".into(),
                        ));
                    }
                    if pair_chunk.r1.name_hashes[pi] != pair_chunk.r2.name_hashes[pi] {
                        return Err(CoreError::Parse(format!(
                            "interleaved FASTQ R1 and R2 read names out of sync at chunk {chunk_id} pair {pi}"
                        )));
                    }
                }
            }
        }
        Ok(!pair_chunk.is_empty())
    }

    /// Fill an entire wave of paired quality chunks using the persistent background R2 thread
    /// (zero thread spawns per wave; preserves all pre-allocated chunk capacities).
    pub fn fill_wave(
        &mut self,
        buf: &mut [PairedQualChunk],
        chunk_id: &mut u64,
        max_pairs: usize,
    ) -> Result<usize> {
        match &mut self.inner {
            PairedFastqInner::Separate {
                r1,
                r2,
                r2_wave_scratch,
                ..
            } => {
                if buf.is_empty() {
                    return Ok(0);
                }
                let worker = r2.ensure_worker()?;
                let mut r2_chunks = std::mem::take(r2_wave_scratch);
                r2_chunks.clear();
                r2_chunks.reserve(buf.len());
                for slot in buf.iter_mut() {
                    r2_chunks.push(std::mem::take(&mut slot.r2));
                }
                worker.send(R2Request::FillQualWave {
                    chunks: r2_chunks,
                    max_pairs,
                    record_name_hash: true,
                })?;

                let res1 = (|| -> Result<usize> {
                    let mut n = 0usize;
                    for slot in buf.iter_mut() {
                        if !r1.fill_chunk_inner(&mut slot.r1, max_pairs, true)? {
                            break;
                        }
                        n += 1;
                    }
                    Ok(n)
                })();

                let resp = worker.recv()?;
                let res2 = match resp {
                    R2Response::QualWave { mut chunks, res } => {
                        for (slot, c2) in buf.iter_mut().zip(chunks.drain(..)) {
                            slot.r2 = c2;
                        }
                        *r2_wave_scratch = chunks;
                        res
                    }
                    _ => {
                        return Err(CoreError::Parse(
                            "unexpected R2 worker response variant".into(),
                        ))
                    }
                };

                let n1 = res1?;
                let n2 = res2?;
                if n1 != n2 {
                    return Err(CoreError::Parse(format!(
                        "R1 ({n1} chunks) and R2 ({n2} chunks) FASTQ files have mismatched read counts"
                    )));
                }
                for slot in &mut buf[..n1] {
                    slot.chunk_id = *chunk_id;
                    verify_pair_sync(
                        *chunk_id,
                        slot.r1.len(),
                        slot.r2.len(),
                        &slot.r1.name_hashes,
                        &slot.r2.name_hashes,
                    )?;
                    *chunk_id += 1;
                }
                Ok(n1)
            }
            PairedFastqInner::MultiLaneSeparate { lanes, rr } => {
                let mut filled = 0usize;
                while filled < buf.len() && !lanes.is_empty() {
                    if *rr >= lanes.len() {
                        *rr = 0;
                    }
                    if *rr > 0 {
                        lanes.rotate_left(*rr);
                        *rr = 0;
                    }
                    let batch = (buf.len() - filled).min(lanes.len());
                    let results: Vec<Result<bool>> = std::thread::scope(|s| {
                        let mut handles = Vec::with_capacity(batch);
                        for (lane, slot) in
                            lanes[..batch].iter_mut().zip(&mut buf[filled..filled + batch])
                        {
                            handles.push(
                                s.spawn(move || lane.fill_chunk_mode(slot, 0, max_pairs, true)),
                            );
                        }
                        handles
                            .into_iter()
                            .map(|h| h.join().expect("multi-lane paired reader panicked"))
                            .collect()
                    });
                    let mut write_slot = filled;
                    let mut keep_lane = vec![true; lanes.len()];
                    for (bi, res) in results.into_iter().enumerate() {
                        let got = res?;
                        if got {
                            if write_slot != filled + bi {
                                buf.swap(write_slot, filled + bi);
                            }
                            buf[write_slot].chunk_id = *chunk_id;
                            *chunk_id += 1;
                            write_slot += 1;
                        } else {
                            keep_lane[bi] = false;
                        }
                    }
                    filled = write_slot;
                    let kept_in_batch = keep_lane[..batch].iter().filter(|&&k| k).count();
                    let mut ki = 0usize;
                    lanes.retain(|_| {
                        let keep = keep_lane[ki];
                        ki += 1;
                        keep
                    });
                    *rr = if lanes.is_empty() {
                        0
                    } else {
                        kept_in_batch % lanes.len()
                    };
                }
                Ok(filled)
            }
            PairedFastqInner::Interleaved { .. } => {
                let mut filled = 0usize;
                for slot in buf.iter_mut() {
                    if !self.fill_chunk(slot, *chunk_id, max_pairs)? {
                        break;
                    }
                    *chunk_id += 1;
                    filled += 1;
                }
                Ok(filled)
            }
        }
    }

    /// Fill a lightweight sequence-only `PairedSeqChunk` (zero quality buffer allocations;
    /// reuses the persistent background R2 thread for parallel decompression).
    pub fn fill_seq_chunk(
        &mut self,
        pair_chunk: &mut PairedSeqChunk,
        chunk_id: u64,
        max_pairs: usize,
    ) -> Result<bool> {
        self.fill_seq_chunk_opt(pair_chunk, chunk_id, max_pairs, true)
    }

    fn fill_seq_chunk_opt(
        &mut self,
        pair_chunk: &mut PairedSeqChunk,
        chunk_id: u64,
        max_pairs: usize,
        verify_names: bool,
    ) -> Result<bool> {
        pair_chunk.clear_for_reuse();
        pair_chunk.chunk_id = chunk_id;
        match &mut self.inner {
            PairedFastqInner::Separate { r1, r2, .. } => {
                let worker = r2.ensure_worker()?;
                let r2_buf = std::mem::take(&mut pair_chunk.r2);
                worker.send(R2Request::FillSeq {
                    chunk: r2_buf,
                    max_pairs,
                    record_name_hash: verify_names,
                })?;
                let res1 = r1.fill_seq_chunk_inner(&mut pair_chunk.r1, max_pairs, verify_names);
                let resp = worker.recv()?;
                let res2 = match resp {
                    R2Response::Seq { chunk, res } => {
                        pair_chunk.r2 = chunk;
                        res
                    }
                    _ => {
                        return Err(CoreError::Parse(
                            "unexpected R2 worker response variant".into(),
                        ))
                    }
                };
                let _ = res1?;
                let _ = res2?;
                if verify_names {
                    verify_pair_sync(
                        chunk_id,
                        pair_chunk.r1.len(),
                        pair_chunk.r2.len(),
                        &pair_chunk.r1.name_hashes,
                        &pair_chunk.r2.name_hashes,
                    )?;
                } else if pair_chunk.r1.len() != pair_chunk.r2.len() {
                    return Err(CoreError::Parse(format!(
                        "R1 ({}) and R2 ({}) FASTQ files have mismatched read counts",
                        pair_chunk.r1.len(),
                        pair_chunk.r2.len()
                    )));
                }
            }
            PairedFastqInner::MultiLaneSeparate { lanes, rr } => {
                while !lanes.is_empty() {
                    if *rr >= lanes.len() {
                        *rr = 0;
                    }
                    let got = lanes[*rr]
                        .fill_seq_chunk_opt(pair_chunk, chunk_id, max_pairs, verify_names)?;
                    if got {
                        *rr = (*rr + 1) % lanes.len();
                        break;
                    } else {
                        lanes.remove(*rr);
                    }
                }
            }
            PairedFastqInner::Interleaved { stream } => {
                for pi in 0..max_pairs {
                    if !stream.read_into_seq_opt(&mut pair_chunk.r1, verify_names, true)? {
                        break;
                    }
                    if !stream.read_into_seq_opt(&mut pair_chunk.r2, verify_names, false)? {
                        return Err(CoreError::Parse(
                            "interleaved FASTQ ended after R1 without matching R2".into(),
                        ));
                    }
                    if verify_names && pair_chunk.r1.name_hashes[pi] != pair_chunk.r2.name_hashes[pi]
                    {
                        return Err(CoreError::Parse(format!(
                            "interleaved FASTQ R1 and R2 read names out of sync at chunk {chunk_id} pair {pi}"
                        )));
                    }
                }
            }
        }
        Ok(!pair_chunk.is_empty())
    }

    /// Fill an entire wave of lightweight sequence-only [`PairedSeqChunk`]s using the persistent
    /// background R2 thread, verifying R1/R2 read-name synchronization.
    pub fn fill_seq_wave(
        &mut self,
        buf: &mut [PairedSeqChunk],
        chunk_id: &mut u64,
        max_pairs: usize,
    ) -> Result<usize> {
        self.fill_seq_wave_opt(buf, chunk_id, max_pairs, true)
    }

    /// Fill an entire wave of sequence-only [`PairedSeqChunk`]s skipping per-read FNV-1a header
    /// hashing (checks R1/R2 pair counts only; maximum throughput for sequence-only aligners).
    pub fn fill_seq_wave_unchecked(
        &mut self,
        buf: &mut [PairedSeqChunk],
        chunk_id: &mut u64,
        max_pairs: usize,
    ) -> Result<usize> {
        self.fill_seq_wave_opt(buf, chunk_id, max_pairs, false)
    }

    fn fill_seq_wave_opt(
        &mut self,
        buf: &mut [PairedSeqChunk],
        chunk_id: &mut u64,
        max_pairs: usize,
        verify_names: bool,
    ) -> Result<usize> {
        match &mut self.inner {
            PairedFastqInner::Separate {
                r1,
                r2,
                r2_seq_wave_scratch,
                ..
            } => {
                if buf.is_empty() {
                    return Ok(0);
                }
                let worker = r2.ensure_worker()?;
                let mut r2_chunks = std::mem::take(r2_seq_wave_scratch);
                r2_chunks.clear();
                r2_chunks.reserve(buf.len());
                for slot in buf.iter_mut() {
                    r2_chunks.push(std::mem::take(&mut slot.r2));
                }
                worker.send(R2Request::FillSeqWave {
                    chunks: r2_chunks,
                    max_pairs,
                    record_name_hash: verify_names,
                })?;

                let res1 = (|| -> Result<usize> {
                    let mut n = 0usize;
                    for slot in buf.iter_mut() {
                        if !r1.fill_seq_chunk_inner(&mut slot.r1, max_pairs, verify_names)? {
                            break;
                        }
                        n += 1;
                    }
                    Ok(n)
                })();

                let resp = worker.recv()?;
                let res2 = match resp {
                    R2Response::SeqWave { mut chunks, res } => {
                        for (slot, c2) in buf.iter_mut().zip(chunks.drain(..)) {
                            slot.r2 = c2;
                        }
                        *r2_seq_wave_scratch = chunks;
                        res
                    }
                    _ => {
                        return Err(CoreError::Parse(
                            "unexpected R2 worker response variant".into(),
                        ))
                    }
                };

                let n1 = res1?;
                let n2 = res2?;
                if n1 != n2 {
                    return Err(CoreError::Parse(format!(
                        "R1 ({n1} chunks) and R2 ({n2} chunks) FASTQ files have mismatched read counts"
                    )));
                }
                for slot in &mut buf[..n1] {
                    slot.chunk_id = *chunk_id;
                    if verify_names {
                        verify_pair_sync(
                            *chunk_id,
                            slot.r1.len(),
                            slot.r2.len(),
                            &slot.r1.name_hashes,
                            &slot.r2.name_hashes,
                        )?;
                    } else if slot.r1.len() != slot.r2.len() {
                        return Err(CoreError::Parse(format!(
                            "R1 ({}) and R2 ({}) FASTQ files have mismatched read counts",
                            slot.r1.len(),
                            slot.r2.len()
                        )));
                    }
                    *chunk_id += 1;
                }
                Ok(n1)
            }
            PairedFastqInner::MultiLaneSeparate { lanes, rr } => {
                let mut filled = 0usize;
                while filled < buf.len() && !lanes.is_empty() {
                    if *rr >= lanes.len() {
                        *rr = 0;
                    }
                    if *rr > 0 {
                        lanes.rotate_left(*rr);
                        *rr = 0;
                    }
                    let batch = (buf.len() - filled).min(lanes.len());
                    let results: Vec<Result<bool>> = std::thread::scope(|s| {
                        let mut handles = Vec::with_capacity(batch);
                        for (lane, slot) in
                            lanes[..batch].iter_mut().zip(&mut buf[filled..filled + batch])
                        {
                            handles.push(s.spawn(move || {
                                lane.fill_seq_chunk_opt(slot, 0, max_pairs, verify_names)
                            }));
                        }
                        handles
                            .into_iter()
                            .map(|h| h.join().expect("multi-lane paired seq reader panicked"))
                            .collect()
                    });
                    let mut write_slot = filled;
                    let mut keep_lane = vec![true; lanes.len()];
                    for (bi, res) in results.into_iter().enumerate() {
                        let got = res?;
                        if got {
                            if write_slot != filled + bi {
                                buf.swap(write_slot, filled + bi);
                            }
                            buf[write_slot].chunk_id = *chunk_id;
                            *chunk_id += 1;
                            write_slot += 1;
                        } else {
                            keep_lane[bi] = false;
                        }
                    }
                    filled = write_slot;
                    let kept_in_batch = keep_lane[..batch].iter().filter(|&&k| k).count();
                    let mut ki = 0usize;
                    lanes.retain(|_| {
                        let keep = keep_lane[ki];
                        ki += 1;
                        keep
                    });
                    *rr = if lanes.is_empty() {
                        0
                    } else {
                        kept_in_batch % lanes.len()
                    };
                }
                Ok(filled)
            }
            PairedFastqInner::Interleaved { .. } => {
                let mut filled = 0usize;
                for slot in buf.iter_mut() {
                    if !self.fill_seq_chunk_opt(slot, *chunk_id, max_pairs, verify_names)? {
                        break;
                    }
                    *chunk_id += 1;
                    filled += 1;
                }
                Ok(filled)
            }
        }
    }
}

/// Resync-capable interleaved paired-end FASTQ/FASTA reader that gracefully emits stray unpaired
/// singletons (common in `PAIRED`-labeled SRA archives streamed via `sracha fastq --split interleaved`)
/// without aborting synchronization on subsequent valid pairs.
///
/// Paired mates (matching normalized read names) are emitted as `(r1, r2)` in [`PairedQualChunk`];
/// unpaired singletons are emitted with an empty `r2` slice (`r2.seq(i).is_empty()`) while buffering
/// at most 1 lookahead record to re-sync on the very next pair.
pub struct InterleavedResyncReader {
    stream: FastqReader,
    pending: QualFastqChunk,
    singletons_resynced: u64,
}

impl InterleavedResyncReader {
    /// Open an interleaved FASTQ/FASTA stream with singleton re-sync support.
    pub fn open(path: &Path, umi_mode: UmiMode) -> Result<Self> {
        Self::open_with_force_gz(path, umi_mode, false)
    }

    /// Open an interleaved FASTQ/FASTA stream with singleton re-sync and an explicit `force_gz` override.
    pub fn open_with_force_gz(path: &Path, umi_mode: UmiMode, force_gz: bool) -> Result<Self> {
        let store_umis = umi_mode != UmiMode::None;
        Ok(Self {
            stream: FastqReader::open_with_force_gz(path, umi_mode, force_gz)?,
            pending: QualFastqChunk::with_capacity(2, store_umis),
            singletons_resynced: 0,
        })
    }

    /// Total number of unpaired singleton records gracefully emitted & re-synced so far.
    #[inline]
    pub fn singletons_resynced(&self) -> u64 {
        self.singletons_resynced
    }

    /// Fill `pair_chunk` with up to `max_frags` fragments (each paired read OR unpaired singleton
    /// counts as 1 fragment; singletons have an empty `r2` slice). Returns `Ok(false)` at EOF.
    pub fn fill_chunk(
        &mut self,
        pair_chunk: &mut PairedQualChunk,
        chunk_id: u64,
        max_frags: usize,
    ) -> Result<bool> {
        pair_chunk.clear_for_reuse();
        pair_chunk.chunk_id = chunk_id;
        let rec_umi = self.stream.umi_mode != UmiMode::None;

        for _ in 0..max_frags {
            // 1. Obtain first record (rec_a) into pair_chunk.r1
            if !self.pending.is_empty() {
                pair_chunk.r1.seqs.extend_from_slice(self.pending.seq(0));
                pair_chunk.r1.quals.extend_from_slice(self.pending.qual(0));
                let new_off = u32::try_from(pair_chunk.r1.seqs.len()).map_err(|_| {
                    CoreError::Parse("FASTQ chunk exceeds 4 GiB offset limit".into())
                })?;
                pair_chunk.r1.offsets.push(new_off);
                pair_chunk.r1.name_hashes.push(self.pending.name_hashes[0]);
                if rec_umi {
                    pair_chunk.r1.umi_hashes.push(self.pending.umi(0));
                }
                self.pending.clear_for_reuse();
            } else if !self
                .stream
                .read_into_qual_opt(&mut pair_chunk.r1, true, rec_umi, true)?
            {
                break;
            }

            let a_hash = *pair_chunk.r1.name_hashes.last().unwrap();

            // 2. Read next record directly into pair_chunk.r2 (zero-copy fast path for clean pairs)
            if !self
                .stream
                .read_into_qual_opt(&mut pair_chunk.r2, true, rec_umi, true)?
            {
                // Trailing singleton at EOF
                let cur_off = pair_chunk.r2.seqs.len() as u32;
                pair_chunk.r2.offsets.push(cur_off);
                pair_chunk.r2.name_hashes.push(0);
                self.singletons_resynced += 1;
                break;
            }

            let b_hash = *pair_chunk.r2.name_hashes.last().unwrap();
            if b_hash == a_hash {
                // Cleanly paired: discard any temporary UMI recorded on R2
                if rec_umi {
                    pair_chunk.r2.umi_hashes.pop();
                }
            } else {
                // Mismatched read names: emit rec_a as a singleton (empty R2 slice) and keep rec_b
                // in 1-record lookahead `self.pending` so the very next pair re-syncs cleanly.
                let n_offs = pair_chunk.r2.offsets.len();
                let prev_len = pair_chunk.r2.offsets[n_offs - 2] as usize;
                self.pending.clear_for_reuse();
                self.pending
                    .seqs
                    .extend_from_slice(&pair_chunk.r2.seqs[prev_len..]);
                self.pending
                    .quals
                    .extend_from_slice(&pair_chunk.r2.quals[prev_len..]);
                self.pending.offsets.push(self.pending.seqs.len() as u32);
                self.pending.name_hashes.push(b_hash);
                if rec_umi {
                    if let Some(u) = pair_chunk.r2.umi_hashes.pop() {
                        self.pending.umi_hashes.push(u);
                    }
                }
                pair_chunk.r2.seqs.truncate(prev_len);
                pair_chunk.r2.quals.truncate(prev_len);
                pair_chunk.r2.offsets[n_offs - 1] = prev_len as u32;
                *pair_chunk.r2.name_hashes.last_mut().unwrap() = 0;
                self.singletons_resynced += 1;
            }
        }

        Ok(!pair_chunk.is_empty())
    }
}

fn verify_pair_sync(
    chunk_id: u64,
    len1: usize,
    len2: usize,
    names1: &[u64],
    names2: &[u64],
) -> Result<()> {
    if len1 != len2 {
        return Err(CoreError::Parse(format!(
            "R1 ({len1}) and R2 ({len2}) FASTQ files have mismatched read counts"
        )));
    }
    if names1 != names2 {
        let bad_idx = names1
            .iter()
            .zip(names2)
            .position(|(a, b)| a != b)
            .unwrap_or(0);
        return Err(CoreError::Parse(format!(
            "R1 and R2 FASTQ read names are out of sync at chunk {chunk_id} pair {bad_idx}"
        )));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::write::GzEncoder;
    use flate2::Compression;
    use std::io::Write;

    #[test]
    fn test_fastq_2thread_vs_1thread_determinism_multilane_and_seq_only() {
        let dir = tempfile::tempdir().unwrap();
        let r1_l1 = dir.path().join("r1_L1.fq.gz");
        let r1_l2 = dir.path().join("r1_L2.fq.gz");
        let r2_l1 = dir.path().join("r2_L1.fq.gz");
        let r2_l2 = dir.path().join("r2_L2.fq.gz");

        let write_fq_gz = |p: &Path, start: usize, end: usize, mate: usize| {
            let f = File::create(p).unwrap();
            let mut w = GzEncoder::new(f, Compression::fast());
            for i in start..end {
                let seq = if mate == 1 {
                    "ACGTACGTACGTACGTACGTACGTACGT"
                } else {
                    "TGCATGCATGCATGCATGCATGCATGCA"
                };
                let qual = "IIIIIIIIIIIIIIIIIIIIIIIIIIII";
                writeln!(w, "@READ_{i:05}_ACGTACGT/{mate}\n{seq}\n+\n{qual}").unwrap();
            }
            w.finish().unwrap();
        };

        write_fq_gz(&r1_l1, 0, 120, 1);
        write_fq_gz(&r1_l2, 120, 250, 1);
        write_fq_gz(&r2_l1, 0, 120, 2);
        write_fq_gz(&r2_l2, 120, 250, 2);

        let r1_spec = PathBuf::from(format!("{},{}", r1_l1.display(), r1_l2.display()));
        let r2_spec = PathBuf::from(format!("{},{}", r2_l1.display(), r2_l2.display()));

        // 2-thread parallel reader
        let mut rdr_par =
            PairedFastqReader::open_separate(&r1_spec, &r2_spec, UmiMode::UnderscoreSuffix)
                .unwrap();
        let mut par_seqs = Vec::new();
        let mut par_quals = Vec::new();
        let mut par_umis = Vec::new();
        let mut ch = PairedQualChunk::with_capacity(64, true);
        let mut cid = 0;
        while rdr_par.fill_chunk(&mut ch, cid, 64).unwrap() {
            for i in 0..ch.len() {
                par_seqs.push((ch.r1.seq(i).to_vec(), ch.r2.seq(i).to_vec()));
                par_quals.push((ch.r1.qual(i).to_vec(), ch.r2.qual(i).to_vec()));
                par_umis.push(ch.r1.umi(i));
            }
            cid += 1;
        }

        // 1-thread sequential reader
        let mut rdr_seq =
            PairedFastqReader::open_separate(&r1_spec, &r2_spec, UmiMode::UnderscoreSuffix)
                .unwrap();
        let mut seq_seqs = Vec::new();
        let mut seq_quals = Vec::new();
        let mut seq_umis = Vec::new();
        let mut cid2 = 0;
        while rdr_seq.fill_chunk_single_thread(&mut ch, cid2, 64).unwrap() {
            for i in 0..ch.len() {
                seq_seqs.push((ch.r1.seq(i).to_vec(), ch.r2.seq(i).to_vec()));
                seq_quals.push((ch.r1.qual(i).to_vec(), ch.r2.qual(i).to_vec()));
                seq_umis.push(ch.r1.umi(i));
            }
            cid2 += 1;
        }

        assert_eq!(par_seqs.len(), 250);
        assert_eq!(par_seqs, seq_seqs);
        assert_eq!(par_quals, seq_quals);
        assert_eq!(par_umis, seq_umis);
        assert!(par_umis.iter().all(|&u| u != 0));

        // Lightweight seq-only mode (Langur)
        let mut rdr_so = PairedFastqReader::open_separate(&r1_spec, &r2_spec, UmiMode::None).unwrap();
        let mut so_ch = PairedSeqChunk::with_capacity(64);
        let mut so_seqs = Vec::new();
        let mut cid3 = 0;
        while rdr_so.fill_seq_chunk(&mut so_ch, cid3, 64).unwrap() {
            for i in 0..so_ch.len() {
                so_seqs.push((so_ch.r1.seq(i).to_vec(), so_ch.r2.seq(i).to_vec()));
            }
            cid3 += 1;
        }
        assert_eq!(so_seqs, par_seqs);

        // Wave mode via persistent R2 worker thread (verifies exact parity + capacity preservation)
        let mut rdr_wave =
            PairedFastqReader::open_separate(&r1_spec, &r2_spec, UmiMode::UnderscoreSuffix)
                .unwrap();
        let mut wave_buf = vec![
            PairedQualChunk::with_capacity(64, true),
            PairedQualChunk::with_capacity(64, true),
        ];
        let mut wave_seqs = Vec::new();
        let mut wave_umis = Vec::new();
        let mut cid4 = 0u64;
        loop {
            let n = rdr_wave.fill_wave(&mut wave_buf, &mut cid4, 64).unwrap();
            if n == 0 {
                break;
            }
            for ch_w in &wave_buf[..n] {
                for i in 0..ch_w.len() {
                    wave_seqs.push((ch_w.r1.seq(i).to_vec(), ch_w.r2.seq(i).to_vec()));
                    wave_umis.push(ch_w.r1.umi(i));
                }
            }
        }
        assert_eq!(wave_seqs, par_seqs);
        assert_eq!(wave_umis, par_umis);

        // Seq-only wave mode (checked and unchecked)
        let mut rdr_sw =
            PairedFastqReader::open_separate_with_force_gz(&r1_spec, &r2_spec, UmiMode::None, true)
                .unwrap();
        let mut sw_buf = vec![
            PairedSeqChunk::with_capacity(64),
            PairedSeqChunk::with_capacity(64),
        ];
        let mut sw_seqs = Vec::new();
        let mut cid5 = 0u64;
        loop {
            let n = rdr_sw
                .fill_seq_wave_unchecked(&mut sw_buf, &mut cid5, 64)
                .unwrap();
            if n == 0 {
                break;
            }
            for ch_w in &sw_buf[..n] {
                assert!(ch_w.r1.name_hashes.is_empty());
                for i in 0..ch_w.len() {
                    sw_seqs.push((ch_w.r1.seq(i).to_vec(), ch_w.r2.seq(i).to_vec()));
                }
            }
        }
        assert_eq!(sw_seqs, par_seqs);

        // FASTA (>) auto-sniffing (SE + interleaved PE)
        let fa_path = dir.path().join("reads.fa");
        std::fs::write(
            &fa_path,
            ">PAIR1/1\nACGTACGT\nTTAA\n>PAIR1/2\nTGCATGCA\n>PAIR2/1\nGGGGCCCC\n>PAIR2/2\nAAAATTTT\n",
        )
        .unwrap();
        let mut fa_rdr = PairedFastqReader::open_interleaved(&fa_path, UmiMode::None).unwrap();
        let mut fa_ch = PairedSeqChunk::with_capacity(8);
        assert!(fa_rdr.fill_seq_chunk(&mut fa_ch, 0, 8).unwrap());
        assert_eq!(fa_ch.len(), 2);
        assert_eq!(fa_ch.r1.seq(0), b"ACGTACGTTTAA");
        assert_eq!(fa_ch.r2.seq(0), b"TGCATGCA");
        assert_eq!(fa_ch.r1.seq(1), b"GGGGCCCC");
        assert_eq!(fa_ch.r2.seq(1), b"AAAATTTT");
    }

    #[test]
    fn test_interleaved_resync_reader_handles_singletons_and_dot_suffixes() {
        // Verify two-dot SRA mate suffix stripping vs single-dot spot numbering
        assert_eq!(
            hash_read_name(b"@SRR12345.100.1 length=100"),
            hash_read_name(b"@SRR12345.100.2 length=100")
        );
        assert_ne!(
            hash_read_name(b"@SRR12345.1 length=100"),
            hash_read_name(b"@SRR12345.2 length=100")
        );
        assert_eq!(
            hash_read_name(b"@SRR12345.1 1 length=100"),
            hash_read_name(b"@SRR12345.1 2 length=100")
        );

        let dir = tempfile::tempdir().unwrap();
        let fq_path = dir.path().join("messy_interleaved.fq");
        // Pair 1 (SRA .1/.2), stray singleton S2, Pair 3 (/1 /2), stray trailing singleton S4
        std::fs::write(
            &fq_path,
            concat!(
                "@SRR999.1.1\nAAAAAAAA\n+\nIIIIIIII\n",
                "@SRR999.1.2\nCCCCCCCC\n+\nIIIIIIII\n",
                "@SRR999.2.1\nGGGGGGGG\n+\nIIIIIIII\n",
                "@SRR999.3/1\nTTTTTTTT\n+\nIIIIIIII\n",
                "@SRR999.3/2\nACGTACGT\n+\nIIIIIIII\n",
                "@SRR999.4\nTGCATGCA\n+\nIIIIIIII\n",
            ),
        )
        .unwrap();

        let mut rdr = InterleavedResyncReader::open(&fq_path, UmiMode::None).unwrap();
        let mut ch = PairedQualChunk::with_capacity(2, false);
        let mut out: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
        let mut cid = 0u64;
        // Use small max_frags = 2 to verify lookahead pending persists cleanly across chunk boundaries!
        while rdr.fill_chunk(&mut ch, cid, 2).unwrap() {
            for i in 0..ch.len() {
                out.push((ch.r1.seq(i).to_vec(), ch.r2.seq(i).to_vec()));
            }
            cid += 1;
        }
        assert_eq!(rdr.singletons_resynced(), 2);
        assert_eq!(
            out,
            vec![
                (b"AAAAAAAA".to_vec(), b"CCCCCCCC".to_vec()),
                (b"GGGGGGGG".to_vec(), Vec::new()),
                (b"TTTTTTTT".to_vec(), b"ACGTACGT".to_vec()),
                (b"TGCATGCA".to_vec(), Vec::new()),
            ]
        );
    }

    #[test]
    fn test_multilane_fasta_lane2_and_comma_in_existing_filename() {
        let dir = tempfile::tempdir().unwrap();

        // 1. Multi-lane FASTA (lane 2+ must NOT get dropped at EOF of lane 1)
        let fa_l1 = dir.path().join("lane1.fa");
        let fa_l2 = dir.path().join("lane2.fa");
        std::fs::write(&fa_l1, ">R1\nACGTACGT\n>R2\nTTTTAAAA\n").unwrap();
        std::fs::write(&fa_l2, ">R3\nCCCCGGGG\n>R4\nGGCCAATT\n").unwrap();
        let multi_spec = PathBuf::from(format!("{},{}", fa_l1.display(), fa_l2.display()));

        let mut rdr = FastqReader::open(&multi_spec, UmiMode::None).unwrap();
        let mut ch = QualFastqChunk::with_capacity(16, false);
        let mut seqs = Vec::new();
        while rdr.fill_chunk(&mut ch, 16).unwrap() {
            for i in 0..ch.len() {
                seqs.push(ch.seq(i).to_vec());
            }
        }
        assert_eq!(
            seqs,
            vec![
                b"ACGTACGT".to_vec(),
                b"TTTTAAAA".to_vec(),
                b"CCCCGGGG".to_vec(),
                b"GGCCAATT".to_vec(),
            ]
        );

        // 2. Existing filename containing a literal comma must NOT be split as multi-lane
        let comma_path = dir.path().join("sample,1_R1.fq");
        std::fs::write(&comma_path, "@C1\nACGTACGT\n+\nIIIIIIII\n").unwrap();
        let split = split_lane_paths(&comma_path);
        assert_eq!(split.len(), 1);
        assert_eq!(split[0], comma_path);
        let mut rdr_c = FastqReader::open(&comma_path, UmiMode::None).unwrap();
        assert!(rdr_c.fill_chunk(&mut ch, 4).unwrap());
        assert_eq!(ch.len(), 1);
        assert_eq!(ch.seq(0), b"ACGTACGT");
    }

    #[test]
    fn test_multilane_paired_parallel_wave_deterministic_and_bgzf() {
        use crate::io::bgzf::BgzfWriter;
        use flate2::Compression;
        use std::io::Write;

        let dir = tempfile::tempdir().unwrap();
        let mut r1_paths = Vec::new();
        let mut r2_paths = Vec::new();
        // 3 lanes with unequal pair counts (7, 3, 11) compressed as SAMv1 BGZF
        let counts = [7usize, 3, 11];
        for (li, &n) in counts.iter().enumerate() {
            let p1 = dir.path().join(format!("L{li}_R1.fq.gz"));
            let p2 = dir.path().join(format!("L{li}_R2.fq.gz"));
            let mut w1 = BgzfWriter::new(File::create(&p1).unwrap(), Compression::fast());
            let mut w2 = BgzfWriter::new(File::create(&p2).unwrap(), Compression::fast());
            for i in 0..n {
                writeln!(w1, "@L{li}_P{i}/1\nACGTACGT\n+\nIIIIIIII").unwrap();
                writeln!(w2, "@L{li}_P{i}/2\nTGCATGCA\n+\nIIIIIIII").unwrap();
            }
            w1.finish().unwrap();
            w2.finish().unwrap();
            r1_paths.push(p1.to_string_lossy().into_owned());
            r2_paths.push(p2.to_string_lossy().into_owned());
        }
        let r1_spec = PathBuf::from(r1_paths.join(","));
        let r2_spec = PathBuf::from(r2_paths.join(","));

        // Compare single-chunk single-thread vs wave_size=2 vs wave_size=5 -> MUST be 100% identical!
        let drain_wave = |wave_len: usize| -> Vec<(u64, Vec<u64>)> {
            let mut rdr =
                PairedFastqReader::open_separate(&r1_spec, &r2_spec, UmiMode::None).unwrap();
            let mut buf: Vec<PairedQualChunk> = (0..wave_len)
                .map(|_| PairedQualChunk::with_capacity(4, false))
                .collect();
            let mut cid = 0u64;
            let mut out = Vec::new();
            loop {
                let n = rdr.fill_wave(&mut buf, &mut cid, 4).unwrap();
                if n == 0 {
                    break;
                }
                for ch in &buf[..n] {
                    out.push((ch.chunk_id, ch.r1.name_hashes.clone()));
                }
            }
            out
        };

        let mut rdr_st =
            PairedFastqReader::open_separate(&r1_spec, &r2_spec, UmiMode::None).unwrap();
        let mut single_ch = PairedQualChunk::with_capacity(4, false);
        let mut st_cid = 0u64;
        let mut st_out = Vec::new();
        while rdr_st
            .fill_chunk_single_thread(&mut single_ch, st_cid, 4)
            .unwrap()
        {
            st_out.push((single_ch.chunk_id, single_ch.r1.name_hashes.clone()));
            st_cid += 1;
        }
        assert_eq!(st_out.iter().map(|(_, v)| v.len()).sum::<usize>(), 21);
        assert_eq!(
            drain_wave(2),
            st_out,
            "wave_size=2 must match single-thread round-robin exact"
        );
        assert_eq!(
            drain_wave(5),
            st_out,
            "wave_size=5 must match single-thread round-robin exact"
        );

        // Also verify fill_seq_wave matches exact total count & hashes
        let mut rdr_seq =
            PairedFastqReader::open_separate(&r1_spec, &r2_spec, UmiMode::None).unwrap();
        let mut sbuf: Vec<PairedSeqChunk> =
            (0..4).map(|_| PairedSeqChunk::with_capacity(4)).collect();
        let mut scid = 0u64;
        let mut seq_out = Vec::new();
        loop {
            let n = rdr_seq.fill_seq_wave(&mut sbuf, &mut scid, 4).unwrap();
            if n == 0 {
                break;
            }
            for ch in &sbuf[..n] {
                seq_out.push((ch.chunk_id, ch.r1.name_hashes.clone()));
            }
        }
        assert_eq!(
            seq_out, st_out,
            "fill_seq_wave multi-lane must match exact round-robin order"
        );
    }
}
