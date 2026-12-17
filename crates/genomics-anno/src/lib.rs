#![forbid(unsafe_code)]
//! Shared zero-copy companion annotation DB and zero-FASTA GTF2.2 ORF/HGVS/NMD engine
//! for Spurfowl, Loris, and Drongo.
//!
//! This crate depends **only** on [`genomics_core`] and forbids `unsafe` code completely
//! (all memory-mapped I/O goes through [`genomics_core::container::ReadOnlyMmap`]).
//!
//! # Modules
//! - [`ann`]: Unified zero-copy reader & builders supporting **100% backwards-compatible
//!   reading and writing of BOTH Loris `.lann v1` (`LORISAN1`) and Spurfowl `.sann v1`
//!   (`SPURAN01`)** files on disk, reconciling header CRC32 scope, header bitflag drift,
//!   section-tag numbering, `CellLineRecord` tail layout, `MaskedRegionKind` discriminants,
//!   and `MicrobialCategory` (`0..=4`).
//! - [`orf`]: Zero-FASTA pipelined multi-threaded `.gtf.gz` / `.gtf` slab parser,
//!   `MANE_Select` canonical transcript selector, nuclear (Table 1) + mitochondrial
//!   (`chrM`, Table 2) codon translation, 3'-shifted HGVS `c.` & `p.`, canonical `±1-2 bp`
//!   and extended `±3-20 bp` splice sites, and 50-nt EJC NMD + Lindeboom `NMD_Escape`
//!   behind the 1-method [`orf::ExonSeqProvider`] trait.

pub mod ann;
pub mod error;
pub mod orf;

pub use error::{AnnoError, Result};
