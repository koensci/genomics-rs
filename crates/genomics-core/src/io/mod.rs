//! Streaming genomics I/O primitives:
//! - [`bgzf`]: Pure-Rust RFC 1952 BGZF writer (`tabix`-compatible, parallel 64 KiB blocks)
//! - [`fastq`]: Multi-lane / plain / `.gz` / stdin / FIFO / interleaved FASTQ chunk reader with
//!   2-thread parallel R1 + R2 gzip decompression and optional quality-free [`fastq::SeqChunk`] mode.

pub mod bgzf;
pub mod fastq;

pub use bgzf::{
    compress_bgzf_block, is_bgzf_header, BgzfWriter, ParallelBgzfReader, BGZF_EOF_BLOCK,
    BGZF_MAX_BLOCK_SIZE,
};
pub use fastq::{
    recommended_pool_capacity, split_lane_paths, FastqReader, InterleavedResyncReader,
    PairedFastqReader, PairedQualChunk, PairedSeqChunk, QualFastqChunk, SeqChunk,
    DEFAULT_CHUNK_SIZE,
};
