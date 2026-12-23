//! Pure-Rust BGZF (Blocked GNU Zip Format, RFC 1952 / SAMv1 spec) streaming writer built on
//! `flate2` (`zlib-ng`), emitting files that are simultaneously standard `gzip`-readable AND
//! directly `tabix`-indexable.

use crate::error::Result;
use flate2::read::MultiGzDecoder;
use flate2::{Compress, Compression, Decompress, FlushCompress, FlushDecompress};
use rayon::prelude::*;
use std::io::{Cursor, Read, Write};
use std::sync::OnceLock;

/// Maximum uncompressed bytes per BGZF block (`<= 65,280` per SAMv1 spec to guarantee `BSIZE < 65,536`).
pub const BGZF_MAX_BLOCK_SIZE: usize = 65_280;

/// SAMv1 BGZF hard upper bound on uncompressed block size (`ISIZE <= 65,536`).
const BGZF_MAX_ISIZE: usize = 65_536;

/// Shared lazily-initialized dedicated thread pool for parallel BGZF block inflation.
/// Isolated from Rayon's global pool (so calling `ParallelBgzfReader` inside a Rayon job cannot
/// deadlock) while preventing per-file pool oversubscription on multi-lane paired-end inputs.
fn shared_bgzf_pool() -> std::io::Result<&'static rayon::ThreadPool> {
    static POOL: OnceLock<std::result::Result<rayon::ThreadPool, String>> = OnceLock::new();
    let res = POOL.get_or_init(|| {
        let threads = std::thread::available_parallelism()
            .map(|n| n.get() / 2)
            .unwrap_or(4)
            .clamp(2, 8);
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .thread_name(|i| format!("bgzf-inflate-{i}"))
            .build()
            .map_err(|e| format!("BGZF thread pool init failed: {e}"))
    });
    res.as_ref().map_err(|e| std::io::Error::other(e.clone()))
}

/// Standard empty BGZF EOF marker block (28 bytes per SAMv1 spec).
pub const BGZF_EOF_BLOCK: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02,
    0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

/// Compress a single `<= BGZF_MAX_BLOCK_SIZE` slice into a complete SAMv1-compliant BGZF block.
///
/// Automatically falls back to a stored DEFLATE block (`Compression::none()`) if fast compression
/// expands an incompressible high-entropy payload past the 64 KiB SAMv1 `BSIZE` limit.
pub fn compress_bgzf_block(raw: &[u8], level: Compression) -> std::io::Result<Vec<u8>> {
    if raw.len() > BGZF_MAX_BLOCK_SIZE {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            format!(
                "BGZF raw block size {} exceeds BGZF_MAX_BLOCK_SIZE ({BGZF_MAX_BLOCK_SIZE})",
                raw.len()
            ),
        ));
    }
    let isize_val = raw.len() as u32;
    let crc = crc32fast::hash(raw);
    let mut comp = Compress::new(level, false);
    let mut out = vec![0u8; 18 + raw.len() + 1024];
    let status = comp
        .compress(raw, &mut out[18..], FlushCompress::Finish)
        .map_err(|e| std::io::Error::other(format!("BGZF deflate error: {e}")))?;
    let mut cdata_len = comp.total_out() as usize;
    if status != flate2::Status::StreamEnd || 26 + cdata_len - 1 > u16::MAX as usize {
        // Fallback to stored DEFLATE block (`Compression::none()`): guaranteed <= raw.len() + 10 bytes.
        let mut stored = Compress::new(Compression::none(), false);
        let st2 = stored
            .compress(raw, &mut out[18..], FlushCompress::Finish)
            .map_err(|e| std::io::Error::other(format!("BGZF stored deflate error: {e}")))?;
        if st2 != flate2::Status::StreamEnd {
            return Err(std::io::Error::other(
                "BGZF stored deflate did not finish cleanly",
            ));
        }
        cdata_len = stored.total_out() as usize;
    }
    let bsize = u16::try_from(26 + cdata_len - 1)
        .map_err(|_| std::io::Error::other("BGZF block exceeds 64 KiB BSIZE limit"))?;
    out[0] = 31;
    out[1] = 139;
    out[2] = 8;
    out[3] = 4;
    out[9] = 255;
    out[10..12].copy_from_slice(&6u16.to_le_bytes());
    out[12] = b'B';
    out[13] = b'C';
    out[14..16].copy_from_slice(&2u16.to_le_bytes());
    out[16..18].copy_from_slice(&bsize.to_le_bytes());
    out.truncate(18 + cdata_len);
    out.extend_from_slice(&crc.to_le_bytes());
    out.extend_from_slice(&isize_val.to_le_bytes());
    Ok(out)
}

/// Streaming RFC 1952 BGZF writer supporting both sequential [`Write`] and deterministic
/// parallel 64 KiB block compression via [`BgzfWriter::write_all_parallel`].
///
/// Includes a [`Drop`] guard that flushes any remaining buffered bytes and emits the 28-byte
/// SAMv1 BGZF EOF marker if dropped without calling [`BgzfWriter::finish`].
pub struct BgzfWriter<W: Write> {
    inner: Option<W>,
    buf: Vec<u8>,
    comp_buf: Vec<u8>,
    comp: Compress,
    level: Compression,
    finished: bool,
}

impl<W: Write> BgzfWriter<W> {
    pub fn new(inner: W, level: Compression) -> Self {
        Self {
            inner: Some(inner),
            buf: Vec::with_capacity(BGZF_MAX_BLOCK_SIZE),
            comp_buf: Vec::with_capacity(BGZF_MAX_BLOCK_SIZE + 1024),
            comp: Compress::new(level, false),
            level,
            finished: false,
        }
    }

    fn inner_mut(&mut self) -> std::io::Result<&mut W> {
        self.inner
            .as_mut()
            .ok_or_else(|| std::io::Error::other("BgzfWriter already finished"))
    }

    fn flush_block(&mut self) -> std::io::Result<()> {
        if self.buf.is_empty() {
            return Ok(());
        }
        let isize_val = self.buf.len() as u32;
        let crc = crc32fast::hash(&self.buf);

        self.comp_buf.clear();
        self.comp_buf.resize(self.buf.len() + 1024, 0);
        self.comp.reset();
        let status = self
            .comp
            .compress(&self.buf, &mut self.comp_buf, FlushCompress::Finish)
            .map_err(|e| std::io::Error::other(format!("BGZF deflate error: {e}")))?;
        let mut cdata_len = self.comp.total_out() as usize;
        if status != flate2::Status::StreamEnd || 26 + cdata_len - 1 > u16::MAX as usize {
            let mut stored = Compress::new(Compression::none(), false);
            let st2 = stored
                .compress(&self.buf, &mut self.comp_buf, FlushCompress::Finish)
                .map_err(|e| std::io::Error::other(format!("BGZF stored deflate error: {e}")))?;
            if st2 != flate2::Status::StreamEnd {
                return Err(std::io::Error::other(
                    "BGZF stored deflate did not finish cleanly",
                ));
            }
            cdata_len = stored.total_out() as usize;
        }
        let bsize = u16::try_from(26 + cdata_len - 1)
            .map_err(|_| std::io::Error::other("BGZF block exceeds 64 KiB BSIZE limit"))?;

        let mut hdr = [0u8; 18];
        hdr[0] = 31;
        hdr[1] = 139;
        hdr[2] = 8;
        hdr[3] = 4;
        hdr[9] = 255;
        hdr[10..12].copy_from_slice(&6u16.to_le_bytes());
        hdr[12] = b'B';
        hdr[13] = b'C';
        hdr[14..16].copy_from_slice(&2u16.to_le_bytes());
        hdr[16..18].copy_from_slice(&bsize.to_le_bytes());

        let inner = self
            .inner
            .as_mut()
            .ok_or_else(|| std::io::Error::other("BgzfWriter already finished"))?;
        inner.write_all(&hdr)?;
        inner.write_all(&self.comp_buf[..cdata_len])?;
        inner.write_all(&crc.to_le_bytes())?;
        inner.write_all(&isize_val.to_le_bytes())?;
        self.buf.clear();
        Ok(())
    }

    /// Compress an arbitrary byte slice in parallel 64 KiB BGZF blocks (bit-identical across thread counts).
    pub fn write_all_parallel(&mut self, data: &[u8]) -> std::io::Result<()> {
        if data.is_empty() {
            return Ok(());
        }
        if data.len() < BGZF_MAX_BLOCK_SIZE * 2 {
            return self.write_all(data);
        }
        let mut offset = 0usize;
        if !self.buf.is_empty() {
            let need = BGZF_MAX_BLOCK_SIZE - self.buf.len();
            let take = need.min(data.len());
            self.buf.extend_from_slice(&data[..take]);
            offset += take;
            if self.buf.len() == BGZF_MAX_BLOCK_SIZE {
                self.flush_block()?;
            }
        }
        let rem = &data[offset..];
        let full_bytes = (rem.len() / BGZF_MAX_BLOCK_SIZE) * BGZF_MAX_BLOCK_SIZE;
        if full_bytes > 0 {
            let level = self.level;
            let blocks: std::io::Result<Vec<Vec<u8>>> = rem[..full_bytes]
                .par_chunks(BGZF_MAX_BLOCK_SIZE)
                .map(|ch| compress_bgzf_block(ch, level))
                .collect();
            let blocks = blocks?;
            let inner = self.inner_mut()?;
            for blk in blocks {
                inner.write_all(&blk)?;
            }
        }
        if full_bytes < rem.len() {
            self.buf.extend_from_slice(&rem[full_bytes..]);
        }
        Ok(())
    }

    fn finish_inner(&mut self) -> std::io::Result<()> {
        if !self.finished {
            self.flush_block()?;
            let inner = self.inner_mut()?;
            inner.write_all(&BGZF_EOF_BLOCK)?;
            inner.flush()?;
            self.finished = true;
        }
        Ok(())
    }

    /// Flush the final partial block, emit the 28-byte SAMv1 BGZF EOF marker, and return the inner writer.
    pub fn finish(mut self) -> Result<W> {
        self.finish_inner()?;
        Ok(self.inner.take().expect("BgzfWriter inner missing"))
    }
}

impl<W: Write> Drop for BgzfWriter<W> {
    fn drop(&mut self) {
        if !self.finished && self.inner.is_some() {
            let _ = self.finish_inner();
        }
    }
}

impl<W: Write> Write for BgzfWriter<W> {
    fn write(&mut self, mut src: &[u8]) -> std::io::Result<usize> {
        let total = src.len();
        while !src.is_empty() {
            let space = BGZF_MAX_BLOCK_SIZE - self.buf.len();
            let take = src.len().min(space);
            self.buf.extend_from_slice(&src[..take]);
            src = &src[take..];
            if self.buf.len() == BGZF_MAX_BLOCK_SIZE {
                self.flush_block()?;
            }
        }
        Ok(total)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.flush_block()?;
        self.inner_mut()?.flush()
    }
}

/// Number of raw 64 KiB BGZF blocks inflated per parallel batch (~4 MiB decompressed).
const BGZF_READ_BATCH_BLOCKS: usize = 64;

/// Check whether a peeked prefix starts with a valid SAMv1 BGZF member header
/// (`ID1=0x1f, ID2=0x8b, CM=8, FLG & FEXTRA != 0`, and a `BC` extra subfield with `SLEN=2`).
#[inline]
pub fn is_bgzf_header(buf: &[u8]) -> bool {
    parse_bgzf_bsize(buf).is_some()
}

/// Parse the total compressed block size (`BSIZE + 1`) from a BGZF header buffer.
/// Returns `Some((bsize_total, header_len_with_extra))` if `buf` begins with a valid BGZF header.
#[inline]
fn parse_bgzf_bsize(buf: &[u8]) -> Option<(usize, usize)> {
    if buf.len() < 18 {
        return None;
    }
    if buf[0] != 0x1f || buf[1] != 0x8b || buf[2] != 8 || (buf[3] & 4) == 0 {
        return None;
    }
    let xlen = u16::from_le_bytes([buf[10], buf[11]]) as usize;
    let hdr_end = 12 + xlen;
    if hdr_end > buf.len() {
        return None;
    }
    let mut pos = 12usize;
    while pos + 4 <= hdr_end {
        let si1 = buf[pos];
        let si2 = buf[pos + 1];
        let slen = u16::from_le_bytes([buf[pos + 2], buf[pos + 3]]) as usize;
        pos += 4;
        if pos + slen > hdr_end {
            return None;
        }
        if si1 == b'B' && si2 == b'C' && slen == 2 {
            let bsize = u16::from_le_bytes([buf[pos], buf[pos + 1]]) as usize + 1;
            if bsize >= hdr_end + 8 {
                return Some((bsize, hdr_end));
            }
            return None;
        }
        pos += slen;
    }
    None
}

/// Inflate one complete raw BGZF block (`hdr + cdata + crc32 + isize`) and verify CRC32 & ISIZE.
fn inflate_bgzf_block(blk: &[u8], hdr_extra_end: usize) -> std::io::Result<Vec<u8>> {
    if blk.len() < hdr_extra_end + 8 {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            "truncated BGZF block",
        ));
    }
    let flg = blk[3];
    let mut cdata_start = hdr_extra_end;
    let footer_start = blk.len() - 8;
    // Skip optional RFC 1952 header fields (FNAME, FCOMMENT, FHCRC) if present
    if (flg & 8) != 0 {
        while cdata_start < footer_start && blk[cdata_start] != 0 {
            cdata_start += 1;
        }
        cdata_start = (cdata_start + 1).min(footer_start);
    }
    if (flg & 16) != 0 {
        while cdata_start < footer_start && blk[cdata_start] != 0 {
            cdata_start += 1;
        }
        cdata_start = (cdata_start + 1).min(footer_start);
    }
    if (flg & 2) != 0 {
        cdata_start = (cdata_start + 2).min(footer_start);
    }
    if cdata_start > footer_start {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            "corrupt BGZF header flags",
        ));
    }
    let expected_crc = u32::from_le_bytes([
        blk[footer_start],
        blk[footer_start + 1],
        blk[footer_start + 2],
        blk[footer_start + 3],
    ]);
    let expected_isize = u32::from_le_bytes([
        blk[footer_start + 4],
        blk[footer_start + 5],
        blk[footer_start + 6],
        blk[footer_start + 7],
    ]) as usize;

    if expected_isize > BGZF_MAX_ISIZE {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            format!("BGZF ISIZE {expected_isize} exceeds SAMv1 max ({BGZF_MAX_ISIZE})"),
        ));
    }
    if expected_isize == 0 {
        if expected_crc != 0 {
            return Err(std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                "invalid BGZF empty-block CRC32",
            ));
        }
        return Ok(Vec::new());
    }
    let mut out = vec![0u8; expected_isize];
    let mut dec = Decompress::new(false);
    let status = dec
        .decompress(&blk[cdata_start..footer_start], &mut out, FlushDecompress::Finish)
        .map_err(|e| {
            std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                format!("BGZF inflate error: {e}"),
            )
        })?;
    let n_out = dec.total_out() as usize;
    if status != flate2::Status::StreamEnd || n_out != expected_isize {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            format!("BGZF ISIZE mismatch: expected {expected_isize}, inflated {n_out}"),
        ));
    }
    let actual_crc = crc32fast::hash(&out);
    if actual_crc != expected_crc {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            format!("BGZF CRC32 mismatch: expected {expected_crc:#010x}, got {actual_crc:#010x}"),
        ));
    }
    Ok(out)
}

fn read_exact_or_eof<R: Read>(r: &mut R, dst: &mut [u8]) -> std::io::Result<usize> {
    let mut filled = 0usize;
    while filled < dst.len() {
        match r.read(&mut dst[filled..]) {
            Ok(0) => break,
            Ok(n) => filled += n,
            Err(ref e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        }
    }
    Ok(filled)
}

/// Parallel SAMv1 BGZF streaming reader using a shared lazily-initialized dedicated worker pool
/// (deadlock-free even when called inside Rayon, zero per-file thread oversubscription on
/// multi-lane paired-end inputs) with automatic fallback to `MultiGzDecoder` if a non-BGZF gzip
/// member appears mid-stream.
pub struct ParallelBgzfReader<R: Read + Send> {
    inner: Option<R>,
    fallback: Option<Box<dyn Read + Send>>,
    pool: Option<&'static rayon::ThreadPool>,
    out_buf: Vec<u8>,
    out_pos: usize,
    eof: bool,
}

impl<R: Read + Send + 'static> ParallelBgzfReader<R> {
    /// Create a parallel BGZF reader. When `n_workers > 1`, inflates 64-block batches on the
    /// shared dedicated BGZF worker pool; when `n_workers <= 1`, inflates sequentially in-thread.
    pub fn new(inner: R, n_workers: usize) -> std::io::Result<Self> {
        let pool = if n_workers > 1 {
            Some(shared_bgzf_pool()?)
        } else {
            None
        };
        Ok(Self {
            inner: Some(inner),
            fallback: None,
            pool,
            out_buf: Vec::with_capacity(BGZF_READ_BATCH_BLOCKS * BGZF_MAX_BLOCK_SIZE),
            out_pos: 0,
            eof: false,
        })
    }

    fn refill_batch(&mut self) -> std::io::Result<()> {
        self.out_buf.clear();
        self.out_pos = 0;

        if let Some(ref mut fb) = self.fallback {
            let mut tmp = [0u8; 256 * 1024];
            let n = fb.read(&mut tmp)?;
            if n == 0 {
                self.eof = true;
            } else {
                self.out_buf.extend_from_slice(&tmp[..n]);
            }
            return Ok(());
        }

        let Some(ref mut inner) = self.inner else {
            self.eof = true;
            return Ok(());
        };

        let mut raw_blocks: Vec<(Vec<u8>, usize)> = Vec::with_capacity(BGZF_READ_BATCH_BLOCKS);
        let mut switch_prefix: Option<Vec<u8>> = None;

        for _ in 0..BGZF_READ_BATCH_BLOCKS {
            let mut h12 = [0u8; 12];
            let n12 = read_exact_or_eof(inner, &mut h12)?;
            if n12 == 0 {
                if raw_blocks.is_empty() {
                    self.eof = true;
                }
                break;
            }
            if n12 < 12 || h12[0] != 0x1f || h12[1] != 0x8b || h12[2] != 8 || (h12[3] & 4) == 0 {
                switch_prefix = Some(h12[..n12].to_vec());
                break;
            }
            let xlen = u16::from_le_bytes([h12[10], h12[11]]) as usize;
            let hdr_len = 12 + xlen;
            let mut hdr = vec![0u8; hdr_len];
            hdr[..12].copy_from_slice(&h12);
            let nx = read_exact_or_eof(inner, &mut hdr[12..])?;
            if nx < xlen {
                hdr.truncate(12 + nx);
                switch_prefix = Some(hdr);
                break;
            }
            let Some((bsize_total, hdr_end)) = parse_bgzf_bsize(&hdr) else {
                switch_prefix = Some(hdr);
                break;
            };
            let mut blk = vec![0u8; bsize_total];
            blk[..hdr_len].copy_from_slice(&hdr);
            let rem = bsize_total - hdr_len;
            let nrem = read_exact_or_eof(inner, &mut blk[hdr_len..])?;
            if nrem < rem {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::UnexpectedEof,
                    "truncated BGZF block payload",
                ));
            }
            raw_blocks.push((blk, hdr_end));
        }

        if !raw_blocks.is_empty() {
            let inflated: std::io::Result<Vec<Vec<u8>>> = if let Some(pool) = self.pool {
                pool.install(|| {
                    raw_blocks
                        .par_iter()
                        .map(|(blk, hdr_end)| inflate_bgzf_block(blk, *hdr_end))
                        .collect()
                })
            } else {
                raw_blocks
                    .iter()
                    .map(|(blk, hdr_end)| inflate_bgzf_block(blk, *hdr_end))
                    .collect()
            };
            for part in inflated? {
                self.out_buf.extend_from_slice(&part);
            }
        }

        if let Some(prefix) = switch_prefix {
            let rest = self.inner.take().expect("inner reader present");
            let chained = Cursor::new(prefix).chain(rest);
            self.fallback = Some(Box::new(MultiGzDecoder::new(chained)));
            if self.out_buf.is_empty() {
                return self.refill_batch();
            }
        }
        Ok(())
    }
}

impl<R: Read + Send + 'static> Read for ParallelBgzfReader<R> {
    fn read(&mut self, dst: &mut [u8]) -> std::io::Result<usize> {
        if dst.is_empty() {
            return Ok(0);
        }
        while self.out_pos >= self.out_buf.len() {
            if self.eof {
                return Ok(0);
            }
            self.refill_batch()?;
        }
        let avail = self.out_buf.len() - self.out_pos;
        let take = avail.min(dst.len());
        dst[..take].copy_from_slice(&self.out_buf[self.out_pos..self.out_pos + take]);
        self.out_pos += take;
        Ok(take)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::read::MultiGzDecoder;
    use std::io::Read;

    #[test]
    fn test_bgzf_roundtrip_sequential_and_parallel_bit_exact() {
        let mut payload = Vec::new();
        for i in 0..20_000u32 {
            writeln!(payload, "chr1\t{}\t{}\t.\t1", i * 10, i * 10 + 150).unwrap();
        }
        let mut seq_out = Vec::new();
        {
            let mut w = BgzfWriter::new(&mut seq_out, Compression::fast());
            w.write_all(&payload).unwrap();
            w.finish().unwrap();
        }
        let mut par_out = Vec::new();
        {
            let mut w = BgzfWriter::new(&mut par_out, Compression::fast());
            w.write_all_parallel(&payload).unwrap();
            w.finish().unwrap();
        }

        assert_eq!(&seq_out[0..4], &[0x1f, 0x8b, 0x08, 0x04]);
        assert_eq!(&seq_out[12..14], b"BC");
        assert_eq!(&seq_out[seq_out.len() - 28..], &BGZF_EOF_BLOCK);
        assert_eq!(seq_out, par_out, "sequential and parallel BGZF must be bit-identical");

        let mut dec = MultiGzDecoder::new(&seq_out[..]);
        let mut decoded = Vec::new();
        dec.read_to_end(&mut decoded).unwrap();
        assert_eq!(decoded, payload);

        // Drop guard: dropping without calling `.finish()` must still emit valid BGZF + EOF!
        let mut drop_out = Vec::new();
        {
            let mut w = BgzfWriter::new(&mut drop_out, Compression::fast());
            w.write_all(b"chr1\t10\t20\n").unwrap();
        }
        assert_eq!(&drop_out[drop_out.len() - 28..], &BGZF_EOF_BLOCK);
        let mut dec2 = MultiGzDecoder::new(&drop_out[..]);
        let mut decoded2 = Vec::new();
        dec2.read_to_end(&mut decoded2).unwrap();
        assert_eq!(decoded2, b"chr1\t10\t20\n");
    }

    #[test]
    fn test_bgzf_incompressible_fast_fallback_and_oversized_reject() {
        let mut rng = 0x1234_5678_9abc_def0u64;
        let rand_full: Vec<u8> = (0..BGZF_MAX_BLOCK_SIZE)
            .map(|_| {
                rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
                (rng >> 32) as u8
            })
            .collect();

        for level in [
            Compression::none(),
            Compression::fast(),
            Compression::default(),
            Compression::best(),
        ] {
            let blk = compress_bgzf_block(&rand_full, level).expect("incompressible block ok");
            assert!(blk.len() <= u16::MAX as usize + 1);
            let mut dec = MultiGzDecoder::new(&blk[..]);
            let mut back = Vec::new();
            dec.read_to_end(&mut back).unwrap();
            assert_eq!(back, rand_full);

            let mut out = Vec::new();
            {
                let mut bw = BgzfWriter::new(&mut out, level);
                bw.write_all(&rand_full).unwrap();
                bw.finish().unwrap();
            }
            let mut dec2 = MultiGzDecoder::new(&out[..]);
            let mut back2 = Vec::new();
            dec2.read_to_end(&mut back2).unwrap();
            assert_eq!(back2, rand_full);
        }

        // Oversized input past BGZF_MAX_BLOCK_SIZE must return a clean InvalidInput error.
        let oversized = vec![b'A'; BGZF_MAX_BLOCK_SIZE + 1];
        assert!(compress_bgzf_block(&oversized, Compression::fast()).is_err());
    }

    #[test]
    fn test_parallel_bgzf_reader_roundtrip_hybrid_fallback_and_crc_check() {
        use flate2::write::GzEncoder;

        let mut payload = Vec::new();
        for i in 0..80_000u32 {
            writeln!(payload, "@read_{i}\nACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIII").unwrap();
        }
        let mut bgzf_bytes = Vec::new();
        {
            let mut w = BgzfWriter::new(&mut bgzf_bytes, Compression::fast());
            w.write_all_parallel(&payload).unwrap();
            w.finish().unwrap();
        }
        assert!(is_bgzf_header(&bgzf_bytes));

        // 1. Parallel BGZF decode matches original byte-for-byte
        let mut rdr = ParallelBgzfReader::new(Cursor::new(bgzf_bytes.clone()), 4).unwrap();
        let mut decoded = Vec::new();
        rdr.read_to_end(&mut decoded).unwrap();
        assert_eq!(decoded, payload);

        // 2. Hybrid concatenated stream (BGZF + plain non-BGZF gzip) falls back cleanly!
        let tail = b"@tail_plain\nTTTTGGGGCCCCAAAA\n+\nIIIIIIIIIIIIIIII\n";
        let mut plain_gz = Vec::new();
        {
            let mut gz = GzEncoder::new(&mut plain_gz, Compression::fast());
            gz.write_all(tail).unwrap();
            gz.finish().unwrap();
        }
        assert!(!is_bgzf_header(&plain_gz));
        let mut hybrid = bgzf_bytes.clone();
        hybrid.extend_from_slice(&plain_gz);
        let mut hrdr = ParallelBgzfReader::new(Cursor::new(hybrid), 4).unwrap();
        let mut hdec = Vec::new();
        hrdr.read_to_end(&mut hdec).unwrap();
        let mut expected = payload.clone();
        expected.extend_from_slice(tail);
        assert_eq!(hdec, expected);

        // 3. Corrupted CRC32 inside a BGZF block must return an error!
        let mut corrupt = bgzf_bytes;
        let len = corrupt.len();
        corrupt[len - 36] ^= 0xFF;
        let mut crdr = ParallelBgzfReader::new(Cursor::new(corrupt), 2).unwrap();
        let mut dummy = Vec::new();
        assert!(crdr.read_to_end(&mut dummy).is_err());

        // 4. Oversized ISIZE = u32::MAX must return InvalidData cleanly without panicking or OOM!
        let mut oom_blk = compress_bgzf_block(b"ACGT\n", Compression::fast()).unwrap();
        let blen = oom_blk.len();
        oom_blk[blen - 4..blen].copy_from_slice(&u32::MAX.to_le_bytes());
        let err = inflate_bgzf_block(&oom_blk, 18).unwrap_err();
        assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
        let mut ordr = ParallelBgzfReader::new(Cursor::new(oom_blk), 2).unwrap();
        let mut odummy = Vec::new();
        let rerr = ordr.read_to_end(&mut odummy).unwrap_err();
        assert_eq!(rerr.kind(), std::io::ErrorKind::InvalidData);
    }
}
