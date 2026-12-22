#![forbid(unsafe_code)]
//! Shared zero-copy companion annotation DB and zero-FASTA GTF2.2 ORF/HGVS/NMD engine
//! for Spurfowl, Loris, and Drongo.
//!
//! This crate depends **only** on [`genomics_core`] and forbids `unsafe` code completely
//! (all memory-mapped I/O goes through [`genomics_core::container::ReadOnlyMmap`]).
//!
//! # Modules
//! - [`ann`]: Unified zero-copy reader & builders for canonical **`.gann v1` (`GENANN01`)**
//!   companion databases plus **100% backwards-compatible reading and writing of legacy Loris
//!   `.lann v1` (`LORISAN1`) and Spurfowl `.sann v1` (`SPURAN01`)** files on disk, reconciling
//!   header CRC32 scope, header bitflag drift, section-tag numbering, `CellLineRecord` tail
//!   layout, `MaskedRegionKind` discriminants, and `MicrobialCategory` (`0..=4`).
//! - [`build`]: Shared pure-Rust file compiler (`build_gann_from_files` /
//!   `build_gann_from_files_with_hooks`) ingesting gnomAD, REDIportal, ClinVar, hotspots, PoN,
//!   fingerprint SNPs, DepMap/CCLE cell lines + Cellosaurus synonyms + genotype matrices,
//!   masked regions, splice flanks, and human-subtracted microbial/viral/vector k-mer panels
//!   into deterministic `.gann v1` databases.
//! - [`orf`]: Zero-FASTA pipelined multi-threaded `.gtf.gz` / `.gtf` slab parser,
//!   `MANE_Select` canonical transcript selector, nuclear (Table 1) + mitochondrial
//!   (`chrM`, Table 2) codon translation, 3'-shifted HGVS `c.` & `p.`, canonical `±1-2 bp`
//!   and extended `±3-20 bp` splice sites, and 50-nt EJC NMD + Lindeboom `NMD_Escape`
//!   behind the 1-method [`orf::ExonSeqProvider`] trait.

pub mod ann;
pub mod build;
pub mod error;
pub mod orf;

pub use ann::{
    read_msi_pon_tsv, write_msi_pon_tsv_gz, MsiPonEntry, MsiPonRecord, FLAG_HAS_MSI_PON,
    GANN_FLAG_HAS_MSI_PON, MSI_PON_TSV_HEADER,
};
pub use error::{AnnoError, Result};
