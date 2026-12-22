//! Pure-Rust BGZF (Blocked GNU Zip Format, RFC 1952 / SAMv1 spec) streaming writer built on
//! `flate2` (`zlib-ng`), emitting files that are simultaneously standard `gzip`-readable AND
//! directly `tabix`-indexable.

use crate::error::Result;
use flate2::{Compress, Compression, FlushCompress};
use rayon::prelude::*;
use std::io::Write;

/// Maximum uncompressed bytes per BGZF block (`<= 65,280` per SAMv1 spec to guarantee `BSIZE < 65,536`).
pub const BGZF_MAX_BLOCK_SIZE: usize = 65_280;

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
}
