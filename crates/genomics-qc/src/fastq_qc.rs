//! Alignment-free, zero-index single-pass forensic QC scanner for raw FASTQ/FASTA streams.
//!
//! Combines three forensic QC assays in a single rolling 2-bit k-mer pass directly over
//! single-end, paired-end, interleaved, gzipped, or stdin (`-`) FASTQ/FASTA reads:
//!
//! 1. **Cell-line authentication & reference-free contamination estimation (`k = 25`)**:
//!    Genotypes 1,998 genome-wide uniqueness-verified GRCh38 fingerprinting SNPs
//!    (178/180 Broad DepMap + 1,820 stratified CCLE Birdseed exonic, promoter/TSS, and
//!    genome-wide SNPs, plus 49 GENCODE v50 spliced exon-junction SNP flanks) with exact
//!    SNP-base Phred quality filtering and R1/R2 overlap deduplication, feeding [`authenticate_sample`].
//! 2. **Assay-aware genetic sex QC (`k = 25`)**:
//!    Auto-detects RNA-seq vs DNA (WES vs WGS/ATAC/ChIP/Hi-C) via constitutive autosomal
//!    splice-junction probes (`occ == 0` in genomic GRCh38) and classifies sex using
//!    `XIST` / 7 male-specific `chrY` RNA markers (with 1-bp Hamming guard against non-`chrY`
//!    GRCh38) for RNA-seq and [`classify_dna_sex`] for DNA libraries, with `chrX` het-SNP rescue.
//! 3. **Microbial, viral, cross-species & 17-cassette vector screening (`k = 25` + `k = 21`)**:
//!    Reuses the rolling `fwd25`/`rc25` state to extract `canon21 = (fwd25 & MASK_21).min(rc25 >> 8)`
//!    for the 17 built-in PerturbAtlas vector cassettes alongside [`MicrobialScreenIndex`]
//!    (built-in 35-taxon panel: 11 *Mycoplasma*/*Acholeplasma* + 18 viruses/retroviruses +
//!    3 stratified cross-species organisms [*Mus musculus*, *Drosophila melanogaster*,
//!    *Spodoptera frugiperda* / Sf9] + 3 wet-lab bacterial/yeast contaminants by default, or full
//!    `.gann`/`.lann` override).
//!
//! Output is strictly bit-identical across thread counts (`-t 1 == -t 4 == -t 8`) and emits
//! `<out>.qc.tsv`, `<out>.fp_sites.tsv.gz`, `<out>.fingerprint.tsv`, and `<out>.microbial.tsv`
//! directly compatible with [`crate::cohort::run_cohort_qc`].

use crate::cohort::CANONICAL_QC_COLUMNS;
use crate::error::{QcError, Result};
use crate::fingerprint::{
    authenticate_sample, builtin_depmap_panel, write_fingerprint_tsv, write_fp_sites_tsv_gz,
    AssayProfile, FingerprintConfig, FingerprintPanel, SampleFingerprintReport, SiteCounts,
};
use crate::microbial::{
    builtin_microbial_screen, summarize_microbial, write_microbial_tsv, MicrobialAccum,
    MicrobialQcReport, MicrobialScreenIndex, SpikeInSpecies,
};
use crate::sex::{classify_dna_sex, DnaSexInput};
pub use crate::passthrough::{
    scan_fastq_qc_passthrough_with_scanner, scan_fastq_qc_passthrough_writer, FastqPassthroughMode,
    FastqPassthroughOutcome,
};
use flate2::read::MultiGzDecoder;
use genomics_core::bloom::BlockedBloom5;
use genomics_core::io::fastq::{
    FastqReader, InterleavedResyncReader, PairedFastqReader, PairedQualChunk, QualFastqChunk,
};
use genomics_core::umi::UmiMode;
use genomics_core::seq::{
    canonical_chrom_bare, for_each_sampled_canonical_kmer, mix64, ASCII_TO_2BIT,
};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use smallvec::SmallVec;
use std::fs::File;
use std::io::{BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::sync::OnceLock;

const GQPRB_MAGIC: [u8; 8] = *b"GQPRB001";
const GQPRB_VERSION: u32 = 1;
const PROBE_K: usize = 25;
const K25_MASK: u64 = (1u64 << 50) - 1;
const K21_MASK: u64 = (1u64 << 42) - 1;
/// Base Bloom filter words (`8,192` u64 = 64 KiB L1-resident for <= 12k probes; dynamically
/// scales to `16,384` u64 = 128 KiB for larger 8k-SNP panels to keep Bloom FPR ~1e-5).
const PROBE_BLOOM_WORDS_BASE: usize = 8_192;
const PROBE_BLOOM_WORDS_LARGE: usize = 16_384;

/// Probe category for assay-aware sex & normalization k-mers embedded in `builtin_kmer_qc_probes.bin.gz`.
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash, Ord, PartialOrd)]
#[repr(u8)]
pub enum ProbeClass {
    /// Exonic `XIST` 25-mers (`chrX`, unique in GRCh38).
    XistExon = 0,
    /// Exonic male-specific `chrY` 25-mers (`RPS4Y1`, `DDX3Y`, `KDM5D`, `UTY`, `EIF1AY`, `ZFY`, `USP9Y`; unique + 1-bp Hamming-guarded against non-`chrY` GRCh38).
    ChrYRnaExon = 1,
    /// Exonic non-PAR `chrX` 25-mers across diverse `chrX` genes (excluding `XIST`).
    ChrXNonParExon = 2,
    /// Exonic autosomal housekeeping 25-mers across 25 ubiquitous `chr1`–`chr22` genes.
    AutoHousekeepingExon = 3,
    /// Constitutive autosomal exon–exon splice-junction 25-mers (`occ == 0` in genomic GRCh38).
    AutoSpliceJunction = 4,
    /// Genomic `chrY` MSY X-degenerate 25-mers (unique + 1-bp Hamming-guarded against non-`chrY` GRCh38).
    ChrYMsyGenomic = 5,
    /// Genomic non-PAR `chrX` 25-mers.
    ChrXNonParGenomic = 6,
    /// Genomic autosomal 25-mers evenly distributed across `chr1`–`chr22`.
    AutoGenomic = 7,
}

impl ProbeClass {
    /// Total number of probe classes.
    pub const COUNT: usize = 8;

    /// Decode a `u8` discriminant into a [`ProbeClass`].
    #[inline]
    pub const fn from_u8(v: u8) -> Option<Self> {
        match v {
            0 => Some(Self::XistExon),
            1 => Some(Self::ChrYRnaExon),
            2 => Some(Self::ChrXNonParExon),
            3 => Some(Self::AutoHousekeepingExon),
            4 => Some(Self::AutoSpliceJunction),
            5 => Some(Self::ChrYMsyGenomic),
            6 => Some(Self::ChrXNonParGenomic),
            7 => Some(Self::AutoGenomic),
            _ => None,
        }
    }
}

/// One uniqueness-verified canonical 25-mer flanking probe for a DepMap fingerprinting SNP.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub struct SnpKmerProbe {
    /// Canonical 2-bit encoded 25-mer (`fwd.min(rc)`).
    pub canon_kmer: u64,
    /// Index into `builtin_depmap_panel().fp_snps()` (`0..8000`).
    pub snp_idx: u16,
    /// 0-based position of the SNP base within the genomic `+` orientation 25-mer (`0..25`).
    pub snp_offset: u8,
    /// `true` if this probe carries the ALT allele; `false` for REF.
    pub is_alt: bool,
    /// `true` if the genomic `+` orientation 25-mer is canonical (`fwd <= rc`).
    pub fwd_is_canon: bool,
    /// `true` if this probe spans an annotated GENCODE v50 splice junction (`occ == 0` in genomic GRCh38).
    pub is_spliced: bool,
}

impl SnpKmerProbe {
    /// 0-based position of the SNP base within the canonical orientation 25-mer (`0..25`).
    #[inline]
    pub const fn canon_snp_offset(self) -> u8 {
        if self.fwd_is_canon {
            self.snp_offset
        } else {
            (PROBE_K as u8 - 1) - self.snp_offset
        }
    }
}

/// One uniqueness-verified canonical 25-mer probe for sex or autosomal assay normalization.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub struct SexKmerProbe {
    /// Canonical 2-bit encoded 25-mer (`fwd.min(rc)`).
    pub canon_kmer: u64,
    /// Probe class.
    pub class: ProbeClass,
}

/// Owned in-memory GRCh38 k-mer QC probe table decoded from `GQPRB001`.
#[derive(Clone, Debug)]
pub struct OwnedKmerQcProbes {
    /// Probe k-mer length (`25`).
    pub k: usize,
    /// All SNP REF/ALT flanking probes sorted by `canon_kmer`.
    pub snp_probes: Vec<SnpKmerProbe>,
    /// All sex and autosomal normalization probes sorted by `canon_kmer`.
    pub sex_probes: Vec<SexKmerProbe>,
    /// Number of probes in each [`ProbeClass`].
    pub class_probe_counts: [u32; ProbeClass::COUNT],
}

fn read_leb128_u64(raw: &[u8], pos: &mut usize) -> Result<u64> {
    let mut val = 0u64;
    let mut shift = 0u32;
    loop {
        if *pos >= raw.len() {
            return Err(QcError::InvalidParam(
                "truncated GQPRB LEB128 varint".into(),
            ));
        }
        let b = raw[*pos];
        *pos += 1;
        if shift >= 64 || (shift == 63 && (b & 0x7E) != 0) {
            return Err(QcError::InvalidParam(
                "overflow in GQPRB LEB128 varint".into(),
            ));
        }
        val |= ((b & 0x7F) as u64) << shift;
        if (b & 0x80) == 0 {
            return Ok(val);
        }
        shift += 7;
    }
}

impl OwnedKmerQcProbes {
    /// Decompress and decode a gzipped `GQPRB001` probe table payload.
    pub fn from_gz_bytes(gz_bytes: &[u8]) -> Result<Self> {
        let mut dec = MultiGzDecoder::new(gz_bytes);
        let mut raw = Vec::new();
        dec.read_to_end(&mut raw)?;
        Self::from_bytes(&raw)
    }

    /// Decode an uncompressed `GQPRB001` probe table payload.
    pub fn from_bytes(raw: &[u8]) -> Result<Self> {
        let mut pos = 0usize;
        let read_exact = |p: &mut usize, n: usize| -> Result<&[u8]> {
            let end = p
                .checked_add(n)
                .ok_or_else(|| QcError::InvalidParam("GQPRB offset overflow".into()))?;
            if end > raw.len() {
                return Err(QcError::InvalidParam("truncated GQPRB payload".into()));
            }
            let slice = &raw[*p..end];
            *p = end;
            Ok(slice)
        };

        let magic = read_exact(&mut pos, 8)?;
        if magic != GQPRB_MAGIC {
            return Err(QcError::InvalidParam(format!(
                "invalid GQPRB magic {magic:?}"
            )));
        }
        let version = u32::from_le_bytes(read_exact(&mut pos, 4)?.try_into().unwrap());
        if version != GQPRB_VERSION {
            return Err(QcError::InvalidParam(format!(
                "unsupported GQPRB version {version}"
            )));
        }
        let k = read_exact(&mut pos, 1)?[0] as usize;
        if k != PROBE_K {
            return Err(QcError::InvalidParam(format!(
                "unsupported GQPRB k={k} (expected {PROBE_K})"
            )));
        }
        let _reserved = read_exact(&mut pos, 3)?;
        let num_snp = u32::from_le_bytes(read_exact(&mut pos, 4)?.try_into().unwrap()) as usize;
        let num_sex = u32::from_le_bytes(read_exact(&mut pos, 4)?.try_into().unwrap()) as usize;

        // Bounds-check counts against remaining payload bytes before reserving capacity:
        // each SNP probe requires >= 4 bytes (1 LEB128 + 2 snp_idx + 1 flags),
        // each sex probe requires >= 2 bytes (1 LEB128 + 1 class).
        let rem_bytes = raw.len().saturating_sub(pos);
        let min_snp_bytes = num_snp
            .checked_mul(4)
            .ok_or_else(|| QcError::InvalidParam("GQPRB num_snp overflow".into()))?;
        let min_sex_bytes = num_sex
            .checked_mul(2)
            .ok_or_else(|| QcError::InvalidParam("GQPRB num_sex overflow".into()))?;
        let min_total = min_snp_bytes
            .checked_add(min_sex_bytes)
            .ok_or_else(|| QcError::InvalidParam("GQPRB probe count overflow".into()))?;
        if min_total > rem_bytes {
            return Err(QcError::InvalidParam(format!(
                "truncated GQPRB payload: need >= {min_total} bytes for {num_snp} SNP + {num_sex} sex probes, have {rem_bytes}"
            )));
        }

        let mut snp_kmers = Vec::with_capacity(num_snp);
        let mut prev = 0u64;
        for _ in 0..num_snp {
            let delta = read_leb128_u64(raw, &mut pos)?;
            prev = prev
                .checked_add(delta)
                .ok_or_else(|| QcError::InvalidParam("GQPRB snp k-mer overflow".into()))?;
            snp_kmers.push(prev);
        }
        let snp_idx_bytes = read_exact(&mut pos, num_snp * 2)?;
        let snp_flags_bytes = read_exact(&mut pos, num_snp)?;
        let mut snp_probes = Vec::with_capacity(num_snp);
        for i in 0..num_snp {
            let snp_idx = u16::from_le_bytes([snp_idx_bytes[i * 2], snp_idx_bytes[i * 2 + 1]]);
            let packed = snp_flags_bytes[i];
            let snp_offset = packed & 0x1F;
            if (snp_offset as usize) >= k {
                return Err(QcError::InvalidParam(format!(
                    "GQPRB snp_offset {snp_offset} >= k={k}"
                )));
            }
            snp_probes.push(SnpKmerProbe {
                canon_kmer: snp_kmers[i],
                snp_idx,
                snp_offset,
                is_alt: (packed & (1 << 5)) != 0,
                fwd_is_canon: (packed & (1 << 6)) != 0,
                is_spliced: (packed & (1 << 7)) != 0,
            });
        }

        let mut sex_kmers = Vec::with_capacity(num_sex);
        prev = 0;
        for _ in 0..num_sex {
            let delta = read_leb128_u64(raw, &mut pos)?;
            prev = prev
                .checked_add(delta)
                .ok_or_else(|| QcError::InvalidParam("GQPRB sex k-mer overflow".into()))?;
            sex_kmers.push(prev);
        }
        let sex_cls_bytes = read_exact(&mut pos, num_sex)?;
        let mut sex_probes = Vec::with_capacity(num_sex);
        let mut class_probe_counts = [0u32; ProbeClass::COUNT];
        for i in 0..num_sex {
            let class = ProbeClass::from_u8(sex_cls_bytes[i]).ok_or_else(|| {
                QcError::InvalidParam(format!("invalid GQPRB ProbeClass {}", sex_cls_bytes[i]))
            })?;
            class_probe_counts[class as usize] += 1;
            sex_probes.push(SexKmerProbe {
                canon_kmer: sex_kmers[i],
                class,
            });
        }

        Ok(Self {
            k,
            snp_probes,
            sex_probes,
            class_probe_counts,
        })
    }
}

static BUILTIN_KMER_QC_PROBES_GZ: &[u8] = include_bytes!("../data/builtin_kmer_qc_probes.bin.gz");

/// Lazy-loaded (`OnceLock`) embedded GRCh38 uniqueness-verified `k = 25` QC probe table
/// (~42.7 KiB compressed: 4,094 SNP REF/ALT probes covering 1,998/2,000 stratified GRCh38
/// fingerprinting SNPs + 49 spliced exon-junction flanks, and 3,600 assay-aware sex/autosomal
/// normalization probes).
pub fn builtin_kmer_qc_probes() -> &'static OwnedKmerQcProbes {
    static CACHE: OnceLock<OwnedKmerQcProbes> = OnceLock::new();
    CACHE.get_or_init(|| {
        OwnedKmerQcProbes::from_gz_bytes(BUILTIN_KMER_QC_PROBES_GZ)
            .expect("embedded builtin_kmer_qc_probes.bin.gz must decode cleanly")
    })
}

/// Input FASTQ/FASTA stream specification (supports plain, `.gz`/BGZF, FIFOs, and `-` stdin).
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum FastqQcInput {
    /// Single-end FASTQ/FASTA path (or `"-"` for stdin).
    SingleEnd(PathBuf),
    /// Separate paired-end R1 and R2 FASTQ/FASTA paths.
    PairedEnd { r1: PathBuf, r2: PathBuf },
    /// Single interleaved paired-end FASTQ/FASTA stream (or `"-"` for stdin).
    Interleaved(PathBuf),
}

/// User-selected assay mode for sex calling and fingerprint profile presets.
#[derive(Copy, Clone, Debug, Eq, PartialEq, Default)]
pub enum QcAssayMode {
    /// Automatically infer RNA vs DNA (WES vs WGS/ATAC/ChIP/Hi-C) from splice-junction and exonic probes.
    #[default]
    Auto,
    /// Force RNA-seq mode (`XIST` / `chrY` RNA markers + `AssayProfile::RnaSeq`).
    Rna,
    /// Force DNA mode (`classify_dna_sex` + `AssayProfile::DnaWes` or `AssayProfile::Chromatin`).
    Dna,
}

impl QcAssayMode {
    /// Parse a CLI/config assay string (`"auto"`, `"rna"`, `"dna"`).
    pub fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "auto" => Some(Self::Auto),
            "rna" | "rna-seq" | "rnaseq" => Some(Self::Rna),
            "dna" | "wes" | "wgs" | "atac" | "chip" | "hic" | "chromatin" => Some(Self::Dna),
            _ => None,
        }
    }

    /// Canonical lowercase label for this assay mode.
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Auto => "auto",
            Self::Rna => "rna",
            Self::Dna => "dna",
        }
    }
}

/// Inferred library assay class used to select sex and fingerprinting models.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum InferredAssay {
    /// RNA-seq (polyA or total RNA; confirmed via constitutive autosomal splice-junction probes).
    Rna,
    /// DNA whole-exome or targeted exonic capture (strong exonic-over-genomic enrichment without splice junctions).
    DnaWes,
    /// Whole-genome, ATAC-seq, CUT&RUN, CUT&Tag, ChIP-seq, or Hi-C DNA library.
    Dna,
}

impl InferredAssay {
    /// Canonical `.qc.tsv` `Assay_Inferred` string.
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Rna => "RNA",
            Self::DnaWes => "DNA_WES",
            Self::Dna => "DNA",
        }
    }

    /// Matching [`AssayProfile`] preset for [`FingerprintConfig::for_profile`].
    pub const fn fingerprint_profile(self) -> AssayProfile {
        match self {
            Self::Rna => AssayProfile::RnaSeq,
            Self::DnaWes => AssayProfile::DnaWes,
            Self::Dna => AssayProfile::Chromatin,
        }
    }
}

/// Configuration for [`scan_fastq_qc`].
#[derive(Clone, Debug)]
pub struct FastqQcConfig {
    /// Sample identifier emitted into `.qc.tsv` and `.fingerprint.tsv`.
    pub sample_name: String,
    /// Maximum reads (SE) or read pairs (PE/interleaved) to scan (`0` = unlimited; default `5_000_000`).
    pub max_reads: usize,
    /// Number of worker threads (`1` = deterministic inline; `-t 1 == -t 4 == -t 8` bit-identical).
    pub threads: usize,
    /// Minimum Phred base quality at the exact SNP base position (default `20`; ignored for FASTA).
    pub min_bq: u8,
    /// Assay classification mode (`Auto`, `Rna`, or `Dna`).
    pub assay: QcAssayMode,
    /// Reads/pairs per wave (default `16_384`, keeping Max RSS well below 50 MB).
    pub wave_size: usize,
}

impl Default for FastqQcConfig {
    fn default() -> Self {
        Self {
            sample_name: "SAMPLE".to_owned(),
            max_reads: 5_000_000,
            threads: 1,
            min_bq: 20,
            assay: QcAssayMode::Auto,
            wave_size: 16_384,
        }
    }
}

/// Optional external panel overrides (e.g. from a `.gann` / `.lann` companion database).
///
/// Any `None` field automatically falls back to the embedded built-in GRCh38 DepMap and
/// *Mycoplasma*/viral/17-vector panels, preserving the acyclic crate DAG (`genomics-qc` never
/// depends on `genomics-anno`).
#[derive(Default)]
pub struct FastqQcExternalPanels<'a> {
    /// Optional external [`FingerprintPanel`] override (SNPs are mapped onto the built-in probe
    /// table by `(canonical_chrom_bare, pos, ref_base, alt_base)`).
    pub fp_panel: Option<&'a dyn FingerprintPanel>,
    /// Optional external [`MicrobialScreenIndex`] override (defaults to [`builtin_microbial_screen`]).
    pub microbial_index: Option<&'a MicrobialScreenIndex<'a>>,
}

/// Sex & assay-detection telemetry emitted by [`scan_fastq_qc`].
#[derive(Clone, Debug)]
pub struct FastqQcSexReport {
    /// Final inferred sex label (`Female`, `Male`, `Ambiguous_XX_XY`, `XX`, `XY`, `XXY_or_Mixed_Sex`,
    /// `Mixed_Sex_or_ChrY_Loss`, `XX_or_X0`, `X0_or_Uncertain`, or `Uncertain`).
    pub inferred_sex: &'static str,
    /// Inferred assay (`RNA`, `DNA_WES`, or `DNA`).
    pub assay_inferred: InferredAssay,
    /// Fragment hits per [`ProbeClass`] (deduplicated per read/pair).
    pub class_frags: [u64; ProbeClass::COUNT],
    /// Total probe hits per [`ProbeClass`] (including multiple probes per fragment).
    pub class_probe_hits: [u64; ProbeClass::COUNT],
    /// Distinct probes hit at least once per [`ProbeClass`].
    pub class_distinct_probes: [u32; ProbeClass::COUNT],
    /// `XIST` exonic fragments per million scanned fragments.
    pub xist_rpm: f64,
    /// Male-specific `chrY` RNA exonic fragments per million scanned fragments.
    pub chry_rpm: f64,
    /// Normalized non-PAR `chrX` / autosomal dosage ratio.
    pub chrx_auto_ratio: f64,
    /// Normalized MSY X-degenerate `chrY` / autosomal dosage ratio.
    pub chry_auto_ratio: f64,
    /// Covered non-PAR `chrX` fingerprint SNPs (`dp >= 5`).
    pub chrx_covered_snps: usize,
    /// Heterozygous non-PAR `chrX` fingerprint SNPs.
    pub chrx_het_snps: usize,
}

/// Complete forensic QC report returned by [`scan_fastq_qc`].
#[derive(Clone, Debug)]
pub struct FastqQcReport {
    pub sample_name: String,
    pub reads_scanned: u64,
    pub is_paired: bool,
    /// Number of stray unpaired singleton reads gracefully re-synced in `--interleaved` mode.
    pub singletons_resynced: u64,
    pub assay_inferred: InferredAssay,
    pub fp_covered_snps: usize,
    pub fp_mean_dp: f64,
    pub site_counts: Vec<SiteCounts>,
    pub fingerprint: SampleFingerprintReport,
    pub sex: FastqQcSexReport,
    pub microbial: MicrobialQcReport,
    pub contam_status: &'static str,
    pub vector_status: &'static str,
    pub vector_top_hit: String,
    pub microbial_top_hit: String,
    pub mouse_pct: f64,
}

#[derive(Copy, Clone, Debug)]
enum PackedProbeHit {
    Snp {
        target_snp_idx: u16,
        canon_snp_offset: u8,
        is_alt: bool,
        fwd_is_canon: bool,
    },
    Sex {
        class: ProbeClass,
        probe_id: u16,
    },
}

/// Per-worker / per-chunk deterministic accumulator merged in chunk order.
#[derive(Clone, Debug)]
pub struct FastqQcAccum {
    pub reads_scanned: u64,
    pub site_counts: Vec<SiteCounts>,
    pub sex_class_frags: [u64; ProbeClass::COUNT],
    pub sex_probe_hits: [u64; ProbeClass::COUNT],
    pub sex_distinct_bits: Vec<u64>,
    pub microbial: MicrobialAccum,
}

impl FastqQcAccum {
    fn new(num_snps: usize, num_sex_probes: usize, num_taxa: usize) -> Self {
        Self {
            reads_scanned: 0,
            site_counts: vec![SiteCounts::default(); num_snps],
            sex_class_frags: [0u64; ProbeClass::COUNT],
            sex_probe_hits: [0u64; ProbeClass::COUNT],
            sex_distinct_bits: vec![0u64; num_sex_probes.div_ceil(64)],
            microbial: MicrobialAccum::new(num_taxa),
        }
    }

    pub(crate) fn merge_from(&mut self, other: Self) {
        self.reads_scanned = self.reads_scanned.saturating_add(other.reads_scanned);
        for (dst, src) in self.site_counts.iter_mut().zip(other.site_counts) {
            dst.merge_from(src);
        }
        for i in 0..ProbeClass::COUNT {
            self.sex_class_frags[i] =
                self.sex_class_frags[i].saturating_add(other.sex_class_frags[i]);
            self.sex_probe_hits[i] =
                self.sex_probe_hits[i].saturating_add(other.sex_probe_hits[i]);
        }
        for (dst, src) in self
            .sex_distinct_bits
            .iter_mut()
            .zip(other.sex_distinct_bits)
        {
            *dst |= src;
        }
        self.microbial.merge_from(other.microbial);
    }

    /// Merge two independently scanned mates (`R1` and `R2` from split-path passthrough mode)
    /// into a single paired-end-consistent accumulator.
    ///
    /// - `reads_scanned` and `microbial.unmapped_screened` take `max(r1, r2)` (pair count).
    /// - `site_counts` and unique k-mer / distinct-probe bitsets merge losslessly via exact sum / union.
    /// - `microbial.{taxon_reads, shared_reads, vector_reads}` and `sex_class_frags` are scaled by
    ///   `n_pairs / (r1_n + r2_n)` (rounded up so non-zero single-mate hits stay `>= 1`) so
    ///   `Mycoplasma`/viral/vector RPMs and `XIST`/`chrY` RPMs remain consistent with lockstep
    ///   paired-end mode instead of inflating by 2×.
    pub(crate) fn merge_split_mates(&mut self, other: Self) {
        let r1_n = self.reads_scanned;
        let r2_n = other.reads_scanned;
        let r1_unmapped = self.microbial.unmapped_screened;
        let r2_unmapped = other.microbial.unmapped_screened;

        self.merge_from(other);

        let n_pairs = r1_n.max(r2_n);
        self.reads_scanned = n_pairs;
        self.microbial.unmapped_screened = r1_unmapped.max(r2_unmapped);

        let total_mates = r1_n.saturating_add(r2_n);
        if r1_n > 0 && r2_n > 0 && total_mates > n_pairs {
            let scale = |sum: u64| -> u64 {
                if sum == 0 {
                    0
                } else {
                    let scaled = ((sum as u128) * (n_pairs as u128))
                        .div_ceil(total_mates as u128) as u64;
                    scaled.max(1)
                }
            };
            for c in &mut self.sex_class_frags {
                *c = scale(*c);
            }
            for c in &mut self.microbial.taxon_reads {
                *c = scale(*c);
            }
            for c in &mut self.microbial.shared_reads {
                *c = scale(*c);
            }
            for c in &mut self.microbial.vector_reads {
                *c = scale(*c);
            }
        }
    }
}

/// Reusable fused rolling 2-bit k-mer scanner backed by an L1-cache-resident 64 KiB Bloom filter.
pub struct FastqQcScanner<'a> {
    probes: &'static OwnedKmerQcProbes,
    fp_panel: &'a dyn FingerprintPanel,
    microbial: &'a MicrobialScreenIndex<'a>,
    probe_bloom: BlockedBloom5,
    probe_map: FxHashMap<u64, PackedProbeHit>,
    sex_probe_classes: Vec<ProbeClass>,
    min_bq: u8,
    mapped_snp_probes: usize,
}

impl<'a> FastqQcScanner<'a> {
    /// Construct a fused QC scanner using the embedded GRCh38 probe table and optional external panels.
    pub fn new(panels: FastqQcExternalPanels<'a>, min_bq: u8) -> Self {
        let probes = builtin_kmer_qc_probes();
        let builtin_fp = builtin_depmap_panel();
        // When an external panel (e.g. a legacy 180-SNP `.gann` DB) has fewer SNPs than
        // the built-in 2,000-SNP panel, retain the richer built-in panel for SNP genotyping
        // and authentication while still using the external microbial/cross-species index.
        let use_external_fp = panels
            .fp_panel
            .is_some_and(|ext| ext.num_snps() >= builtin_fp.num_snps());
        if let Some(ext) = panels.fp_panel {
            if !use_external_fp {
                eprintln!(
                    "[genomics-qc] warning: external FP panel has {} SNPs (< built-in {} SNPs); \
                     retaining richer built-in panel for SNP authentication while honoring external microbial DB",
                    ext.num_snps(),
                    builtin_fp.num_snps()
                );
            }
        }
        let fp_panel: &'a dyn FingerprintPanel = if use_external_fp {
            panels.fp_panel.unwrap()
        } else {
            builtin_fp
        };
        let microbial: &'a MicrobialScreenIndex<'a> = match panels.microbial_index {
            Some(m) => m,
            None => builtin_microbial_screen(),
        };

        // Map built-in SNP indices (0..builtin_fp.num_snps()) onto active fp_panel indices.
        let mut builtin_to_target: Vec<Option<u16>> = vec![None; builtin_fp.num_snps()];
        if !use_external_fp {
            for (i, slot) in builtin_to_target.iter_mut().enumerate() {
                *slot = Some(i as u16);
            }
        } else {
            type ExtSnpEntry = (u16, Option<(u8, u8)>);
            let mut ext_by_pos: FxHashMap<(String, u32), Vec<ExtSnpEntry>> =
                FxHashMap::default();
            for ext_i in 0..fp_panel.num_snps() {
                let (c, p) = fp_panel.snp_chrom_pos(ext_i);
                let bare = canonical_chrom_bare(c);
                let alleles = fp_panel.snp_ref_alt_bases(ext_i);
                if let Ok(ext_u16) = u16::try_from(ext_i) {
                    ext_by_pos.entry((bare, p)).or_default().push((ext_u16, alleles));
                }
            }
            for (bi, snp) in builtin_fp.fp_snps().iter().enumerate() {
                let bare = builtin_fp.chrom_canonical_name(snp.chrom_id).to_owned();
                let (bref, balt) = (snp.ref_base(), snp.alt_base());
                if let Some(cands) = ext_by_pos.get(&(bare, snp.pos)) {
                    for &(ext_i, alleles) in cands {
                        if alleles.is_none_or(|(er, ea)| {
                            er.eq_ignore_ascii_case(&bref) && ea.eq_ignore_ascii_case(&balt)
                        }) {
                            builtin_to_target[bi] = Some(ext_i);
                            break;
                        }
                    }
                }
            }
        }

        let total_entries = probes.snp_probes.len() + probes.sex_probes.len();
        let bloom_words = if total_entries > 12_000 {
            PROBE_BLOOM_WORDS_LARGE
        } else {
            PROBE_BLOOM_WORDS_BASE
        };
        let mut probe_bloom = BlockedBloom5::with_words(bloom_words);
        let mut probe_map = FxHashMap::with_capacity_and_hasher(total_entries, Default::default());
        let mut mapped_snp_probes = 0usize;

        for p in &probes.snp_probes {
            let Some(Some(target_snp_idx)) = builtin_to_target.get(p.snp_idx as usize).copied()
            else {
                continue;
            };
            probe_bloom.insert_mixed(mix64(p.canon_kmer));
            probe_map.insert(
                p.canon_kmer,
                PackedProbeHit::Snp {
                    target_snp_idx,
                    canon_snp_offset: p.canon_snp_offset(),
                    is_alt: p.is_alt,
                    fwd_is_canon: p.fwd_is_canon,
                },
            );
            mapped_snp_probes += 1;
        }

        let mut sex_probe_classes = Vec::with_capacity(probes.sex_probes.len());
        for (pid, sp) in probes.sex_probes.iter().enumerate() {
            probe_bloom.insert_mixed(mix64(sp.canon_kmer));
            probe_map.insert(
                sp.canon_kmer,
                PackedProbeHit::Sex {
                    class: sp.class,
                    probe_id: pid as u16,
                },
            );
            sex_probe_classes.push(sp.class);
        }

        Self {
            probes,
            fp_panel,
            microbial,
            probe_bloom,
            probe_map,
            sex_probe_classes,
            min_bq,
            mapped_snp_probes,
        }
    }

    /// Number of active SNP k-mer probes mapped onto the configured [`FingerprintPanel`].
    #[inline]
    pub fn mapped_snp_probes(&self) -> usize {
        self.mapped_snp_probes
    }

    /// Allocate a fresh [`FastqQcAccum`] sized for this scanner's active panels.
    pub fn new_accum(&self) -> FastqQcAccum {
        FastqQcAccum::new(
            self.fp_panel.num_snps(),
            self.sex_probe_classes.len(),
            self.microbial.num_taxa(),
        )
    }

    /// Scan one read pair (or single-end read when `s2` is empty) in a single fused rolling 2-bit pass.
    pub fn scan_pair_into(
        &self,
        s1: &[u8],
        q1: &[u8],
        s2: &[u8],
        q2: &[u8],
        acc: &mut FastqQcAccum,
    ) {
        acc.reads_scanned += 1;

        let mut pair_snps: SmallVec<[(u16, bool, bool, u8); 4]> = SmallVec::new();
        let mut pair_sex_mask = 0u8;
        let mut vec_hits: SmallVec<[(u16, u64); 16]> = SmallVec::new();
        let mut micro_hits: SmallVec<[(u32, u16); 16]> = SmallVec::new();

        let use_fused_micro =
            self.microbial.has_microbial_kmers() && self.microbial.k() == PROBE_K;
        let micro_stride_mask = self.microbial.stride_mask();
        let min_q_ascii = 33u8.saturating_add(self.min_bq);

        self.scan_one_read(
            s1,
            q1,
            min_q_ascii,
            use_fused_micro,
            micro_stride_mask,
            &mut pair_snps,
            &mut pair_sex_mask,
            &mut vec_hits,
            &mut micro_hits,
            acc,
        );
        if !s2.is_empty() {
            self.scan_one_read(
                s2,
                q2,
                min_q_ascii,
                use_fused_micro,
                micro_stride_mask,
                &mut pair_snps,
                &mut pair_sex_mask,
                &mut vec_hits,
                &mut micro_hits,
                acc,
            );
        }

        // Fallback microbial scan if an external DB uses k != 25
        if self.microbial.has_microbial_kmers() && !use_fused_micro {
            let mk = self.microbial.k();
            for_each_sampled_canonical_kmer(s1, mk, micro_stride_mask, |canon| {
                if let Some(h) = self.microbial.lookup_kmer(canon) {
                    micro_hits.push(h);
                }
            });
            if !s2.is_empty() {
                for_each_sampled_canonical_kmer(s2, mk, micro_stride_mask, |canon| {
                    if let Some(h) = self.microbial.lookup_kmer(canon) {
                        micro_hits.push(h);
                    }
                });
            }
        }

        // Deduplicate overlapping R1/R2 SNP observations within the same fragment
        if pair_snps.len() == 1 {
            let (si, is_alt, is_fwd, _) = pair_snps[0];
            record_site_obs(&mut acc.site_counts[si as usize], is_alt, is_fwd);
        } else if pair_snps.len() > 1 {
            pair_snps.sort_unstable_by(|a, b| {
                a.0.cmp(&b.0)
                    .then_with(|| b.3.cmp(&a.3))
                    .then_with(|| a.1.cmp(&b.1))
            });
            let mut idx = 0usize;
            while idx < pair_snps.len() {
                let si = pair_snps[idx].0;
                let start = idx;
                while idx < pair_snps.len() && pair_snps[idx].0 == si {
                    idx += 1;
                }
                let grp = &pair_snps[start..idx];
                let first_alt = grp[0].1;
                let all_agree = grp.iter().all(|g| g.1 == first_alt);
                if all_agree {
                    record_site_obs(&mut acc.site_counts[si as usize], first_alt, grp[0].2);
                } else {
                    // Discordant R1/R2 overlap: resolve only if top BQ beats opposing allele by >= 5
                    let best_ref = grp
                        .iter()
                        .filter(|g| !g.1)
                        .map(|g| (g.3, g.2))
                        .max_by_key(|x| x.0);
                    let best_alt = grp
                        .iter()
                        .filter(|g| g.1)
                        .map(|g| (g.3, g.2))
                        .max_by_key(|x| x.0);
                    if let (Some((rq, rf)), Some((aq, af))) = (best_ref, best_alt) {
                        if rq >= aq.saturating_add(5) {
                            record_site_obs(&mut acc.site_counts[si as usize], false, rf);
                        } else if aq >= rq.saturating_add(5) {
                            record_site_obs(&mut acc.site_counts[si as usize], true, af);
                        }
                    }
                }
            }
        }

        // Record fragment-deduplicated sex/normalization class counts
        if pair_sex_mask != 0 {
            let mut m = pair_sex_mask;
            while m != 0 {
                let bit = m.trailing_zeros() as usize;
                acc.sex_class_frags[bit] += 1;
                m &= m - 1;
            }
        }

        // Record microbial + vector hits (fast path skips consensus work on 99.9%+ clean human reads)
        if vec_hits.is_empty() && micro_hits.is_empty() {
            acc.microbial.unmapped_screened += 1;
        } else {
            self.microbial.record_fused_pair_hits(
                s1,
                s2,
                &mut vec_hits,
                &mut micro_hits,
                &mut acc.microbial,
            );
        }
    }

    #[allow(clippy::too_many_arguments)]
    #[inline]
    fn scan_one_read(
        &self,
        seq: &[u8],
        qual: &[u8],
        min_q_ascii: u8,
        use_fused_micro: bool,
        micro_stride_mask: u64,
        pair_snps: &mut SmallVec<[(u16, bool, bool, u8); 4]>,
        pair_sex_mask: &mut u8,
        vec_hits: &mut SmallVec<[(u16, u64); 16]>,
        micro_hits: &mut SmallVec<[(u32, u16); 16]>,
        acc: &mut FastqQcAccum,
    ) {
        let len = seq.len();
        if len < 21 {
            return;
        }
        let has_qual = !qual.is_empty() && qual.len() == len;
        let vec_stride_mask = if len < 50 {
            3usize
        } else if len >= 75 {
            15usize
        } else {
            7usize
        };
        let mut vec_hit_bloom = false;
        let mut fwd = 0u64;
        let mut rc = 0u64;
        let mut valid = 0usize;

        for (i, &b) in seq.iter().enumerate() {
            let c = ASCII_TO_2BIT[b as usize];
            if c >= 4 {
                fwd = 0;
                rc = 0;
                valid = 0;
                continue;
            }
            let c64 = c as u64;
            fwd = ((fwd << 2) | c64) & K25_MASK;
            rc = (rc >> 2) | ((c64 ^ 3) << 48);
            valid += 1;

            // Coarse-to-fine built-in 17-cassette 21-mer vector screen (first/last 21-mer +
            // stride 16/8/4); any Bloom hit triggers full stride-1 `probe_vector_21mers` below.
            if valid >= 21 && (((valid - 21) & vec_stride_mask) == 0 || i + 1 == len) {
                let fwd21 = fwd & K21_MASK;
                let rc21 = rc >> 8;
                vec_hit_bloom |= self.microbial.vector_bloom_contains(fwd21.min(rc21));
            }

            if valid >= PROBE_K {
                let canon25 = fwd.min(rc);
                let h = mix64(canon25);

                // 1. L1-resident Bloom check for SNP + Sex/Auto probes
                if self.probe_bloom.contains_mixed(h) {
                    if let Some(&hit) = self.probe_map.get(&canon25) {
                        match hit {
                            PackedProbeHit::Snp {
                                target_snp_idx,
                                canon_snp_offset,
                                is_alt,
                                fwd_is_canon,
                            } => {
                                let read_is_canon_fwd = fwd <= rc;
                                let start = i + 1 - PROBE_K;
                                let snp_read_pos = if read_is_canon_fwd {
                                    start + (canon_snp_offset as usize)
                                } else {
                                    start + ((PROBE_K - 1) - (canon_snp_offset as usize))
                                };
                                let bq_ascii = if has_qual { qual[snp_read_pos] } else { 255 };
                                if bq_ascii >= min_q_ascii {
                                    let is_fwd_strand = read_is_canon_fwd == fwd_is_canon;
                                    pair_snps.push((
                                        target_snp_idx,
                                        is_alt,
                                        is_fwd_strand,
                                        bq_ascii,
                                    ));
                                }
                            }
                            PackedProbeHit::Sex { class, probe_id } => {
                                *pair_sex_mask |= 1u8 << (class as u8);
                                acc.sex_probe_hits[class as usize] += 1;
                                let pid = probe_id as usize;
                                acc.sex_distinct_bits[pid >> 6] |= 1u64 << (pid & 63);
                            }
                        }
                    }
                }

                // 2. Microbial 25-mer check (sampled hash mask)
                if use_fused_micro && (h & micro_stride_mask) == 0 {
                    if let Some(mhit) = self.microbial.lookup_kmer_premixed(canon25, h) {
                        micro_hits.push(mhit);
                    }
                }
            }
        }
        if vec_hit_bloom {
            self.microbial.probe_vector_21mers(seq, vec_hits);
        }
    }

    /// Finalize an accumulated scan into a full [`FastqQcReport`].
    pub fn finalize(
        &self,
        acc: FastqQcAccum,
        cfg: &FastqQcConfig,
        is_paired: bool,
    ) -> FastqQcReport {
        // Count distinct probes hit per ProbeClass
        let mut class_distinct = [0u32; ProbeClass::COUNT];
        for (pid, &cls) in self.sex_probe_classes.iter().enumerate() {
            if ((acc.sex_distinct_bits[pid >> 6] >> (pid & 63)) & 1) != 0 {
                class_distinct[cls as usize] += 1;
            }
        }

        let mut assay_inferred = infer_assay(
            cfg.assay,
            &acc.sex_class_frags,
            &class_distinct,
            &self.probes.class_probe_counts,
        );

        let mut fp_cfg = FingerprintConfig::for_profile(assay_inferred.fingerprint_profile());
        // Promoter-enriched chromatin libraries (ATAC-seq, H3K27ac ChIP-seq, CUT&Tag) can
        // exceed the exonic/genomic enrichment ratio of `DnaWes` while remaining sparse at
        // individual SNPs (`mean_dp ~ 1–3×`). Fall back to `AssayProfile::Chromatin` (which
        // enables shallow-depth relaxation down to `min_dp = 1`) AND update `assay_inferred`
        // to `InferredAssay::Dna` whenever a `DnaWes`-classified library has shallow per-site
        // depth (`mean_dp < 4.0`) or `< 30` sites at `DP >= 5`.
        if assay_inferred == InferredAssay::DnaWes {
            let mut dp5_sites = 0usize;
            let mut cov_sites = 0usize;
            let mut tot_dp = 0u64;
            for sc in &acc.site_counts {
                let d = sc.depth();
                if d > 0 {
                    cov_sites += 1;
                    tot_dp += d as u64;
                    if d >= fp_cfg.min_dp {
                        dp5_sites += 1;
                    }
                }
            }
            let mean_dp = if cov_sites > 0 {
                (tot_dp as f64) / (cov_sites as f64)
            } else {
                0.0
            };
            if cov_sites > 0 && (dp5_sites < fp_cfg.min_sites_for_call.max(30) || mean_dp < 4.0) {
                fp_cfg = FingerprintConfig::for_profile(AssayProfile::Chromatin);
                assay_inferred = InferredAssay::Dna;
            }
        }
        let fingerprint = authenticate_sample(self.fp_panel, &acc.site_counts, &fp_cfg, None);

        // Compute covered SNP depth stats & non-PAR chrX het SNP counts
        let mut fp_covered_snps = 0usize;
        let mut fp_total_dp = 0u64;
        let mut chrx_covered_snps = 0usize;
        let mut chrx_het_snps = 0usize;
        for (si, sc) in acc.site_counts.iter().enumerate() {
            let dp = sc.depth();
            if dp > 0 {
                fp_covered_snps += 1;
                fp_total_dp += dp as u64;
            }
            if self.fp_panel.snp_is_chrx(si) && dp >= 5 {
                chrx_covered_snps += 1;
                let alt = sc.alt_total();
                let r = sc.ref_total();
                let vaf = (alt as f64) / (dp as f64);
                if alt >= 2 && r >= 2 && (0.15..=0.85).contains(&vaf) {
                    chrx_het_snps += 1;
                }
            }
        }
        let fp_mean_dp = if fp_covered_snps > 0 {
            (fp_total_dp as f64) / (fp_covered_snps as f64)
        } else {
            0.0
        };

        let sex = classify_sex_from_probes(
            assay_inferred,
            acc.reads_scanned,
            &acc.sex_class_frags,
            &acc.sex_probe_hits,
            &class_distinct,
            &self.probes.class_probe_counts,
            chrx_covered_snps,
            chrx_het_snps,
        );

        let microbial = summarize_microbial(
            self.microbial,
            &acc.microbial,
            acc.reads_scanned.max(1),
            SpikeInSpecies::None,
            u64::MAX,
        );

        let contam_status = fingerprint.ref_free_contam.status;

        // Vector & top microbial summary telemetry
        let mut top_vec: Option<(&str, f64)> = None;
        let mut top_micro: Option<(&str, f64)> = None;
        let mut mouse_reads = 0u64;
        for t in &microbial.all_detected {
            let lname = t.name.to_ascii_lowercase();
            if t.status != "Trace" && (lname.contains("mus_musculus") || lname.contains("mouse")) {
                mouse_reads = mouse_reads.saturating_add(t.reads);
            }
            if t.role == "Vector" || t.role == "Immortalization_Vector" {
                if t.status == "Detected" && top_vec.is_none() {
                    top_vec = Some((t.name.as_str(), t.rpm));
                }
            } else if matches!(t.status, "Detected" | "Contaminated" | "Low_Trace")
                && top_micro.is_none()
            {
                top_micro = Some((t.name.as_str(), t.rpm));
            }
        }
        let (vector_status, vector_top_hit) = match top_vec {
            Some((nm, rpm)) => ("Detected", format!("{nm}:{rpm:.1}RPM")),
            None => ("Clean", "None".to_owned()),
        };
        let microbial_top_hit = match top_micro {
            Some((nm, rpm)) => format!("{nm}:{rpm:.1}RPM"),
            None => "None".to_owned(),
        };
        let mouse_pct = if acc.reads_scanned > 0 {
            100.0 * (mouse_reads as f64) / (acc.reads_scanned as f64)
        } else {
            0.0
        };

        FastqQcReport {
            sample_name: cfg.sample_name.clone(),
            reads_scanned: acc.reads_scanned,
            is_paired,
            singletons_resynced: 0,
            assay_inferred,
            fp_covered_snps,
            fp_mean_dp,
            site_counts: acc.site_counts,
            fingerprint,
            sex,
            microbial,
            contam_status,
            vector_status,
            vector_top_hit,
            microbial_top_hit,
            mouse_pct,
        }
    }
}

#[inline]
fn record_site_obs(sc: &mut SiteCounts, is_alt: bool, is_fwd: bool) {
    match (is_alt, is_fwd) {
        (false, true) => sc.ref_fwd = sc.ref_fwd.saturating_add(1),
        (false, false) => sc.ref_rev = sc.ref_rev.saturating_add(1),
        (true, true) => sc.alt_fwd = sc.alt_fwd.saturating_add(1),
        (true, false) => sc.alt_rev = sc.alt_rev.saturating_add(1),
    }
}

fn infer_assay(
    mode: QcAssayMode,
    class_frags: &[u64; ProbeClass::COUNT],
    class_distinct: &[u32; ProbeClass::COUNT],
    probe_counts: &[u32; ProbeClass::COUNT],
) -> InferredAssay {
    let sj_frags = class_frags[ProbeClass::AutoSpliceJunction as usize];
    let sj_distinct = class_distinct[ProbeClass::AutoSpliceJunction as usize];
    let hk_frags = class_frags[ProbeClass::AutoHousekeepingExon as usize];
    let gen_frags = class_frags[ProbeClass::AutoGenomic as usize];

    let hk_n = probe_counts[ProbeClass::AutoHousekeepingExon as usize].max(1) as f64;
    let gen_n = probe_counts[ProbeClass::AutoGenomic as usize].max(1) as f64;
    let hk_per_probe = (hk_frags as f64) / hk_n;
    let gen_per_probe = (gen_frags as f64) / gen_n;

    let classify_dna_subtype = || -> InferredAssay {
        if hk_frags >= 50 && hk_per_probe >= 4.0 * gen_per_probe.max(0.01) {
            InferredAssay::DnaWes
        } else {
            InferredAssay::Dna
        }
    };

    match mode {
        QcAssayMode::Rna => InferredAssay::Rna,
        QcAssayMode::Dna => classify_dna_subtype(),
        QcAssayMode::Auto => {
            let sj_ratio = if hk_frags > 0 {
                (sj_frags as f64) / (hk_frags as f64)
            } else if sj_frags > 0 {
                1.0
            } else {
                0.0
            };
            let is_rna = (sj_frags >= 10 && sj_distinct >= 3 && sj_ratio >= 0.01)
                || (sj_frags >= 25 && sj_distinct >= 5);
            if is_rna {
                InferredAssay::Rna
            } else {
                classify_dna_subtype()
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn classify_sex_from_probes(
    assay: InferredAssay,
    reads_scanned: u64,
    class_frags: &[u64; ProbeClass::COUNT],
    class_probe_hits: &[u64; ProbeClass::COUNT],
    class_distinct: &[u32; ProbeClass::COUNT],
    probe_counts: &[u32; ProbeClass::COUNT],
    chrx_covered_snps: usize,
    chrx_het_snps: usize,
) -> FastqQcSexReport {
    let denom = reads_scanned.max(1) as f64;
    let xist_frags = class_frags[ProbeClass::XistExon as usize];
    let xist_distinct = class_distinct[ProbeClass::XistExon as usize];
    let chry_rna_frags = class_frags[ProbeClass::ChrYRnaExon as usize];
    let chry_rna_distinct = class_distinct[ProbeClass::ChrYRnaExon as usize];
    let hk_frags = class_frags[ProbeClass::AutoHousekeepingExon as usize];

    let xist_rpm = 1e6 * (xist_frags as f64) / denom;
    let chry_rpm = 1e6 * (chry_rna_frags as f64) / denom;
    let chrx_het_rate = if chrx_covered_snps > 0 {
        (chrx_het_snps as f64) / (chrx_covered_snps as f64)
    } else {
        0.0
    };

    if assay == InferredAssay::Rna {
        // Compute exonic chrX/auto and chrY/auto ratios for telemetry
        let auto_n = probe_counts[ProbeClass::AutoHousekeepingExon as usize].max(1) as f64;
        let x_n = probe_counts[ProbeClass::ChrXNonParExon as usize].max(1) as f64;
        let y_n = probe_counts[ProbeClass::ChrYRnaExon as usize].max(1) as f64;
        let auto_rate = (hk_frags as f64) / auto_n;
        let chrx_auto_ratio = if auto_rate > 1e-9 {
            ((class_frags[ProbeClass::ChrXNonParExon as usize] as f64) / x_n) / auto_rate
        } else {
            0.0
        };
        let chry_auto_ratio = if auto_rate > 1e-9 {
            ((chry_rna_frags as f64) / y_n) / auto_rate
        } else {
            0.0
        };

        let male_y = chry_rna_frags >= 10 && chry_rna_distinct >= 6 && chry_rpm >= 20.0;
        let female_xist = xist_frags >= 5 && xist_distinct >= 3 && xist_rpm >= 10.0;
        let female_x_het = chrx_covered_snps >= 4 && chrx_het_snps >= 2 && chrx_het_rate >= 0.15;

        // Guard against 1-2% flowcell index-hopping triggering false Ambiguous_XX_XY on a
        // strongly single-sex RNA-seq sample (e.g. XIST=660 RPM with 8-12 RPM male bleed).
        let male_y_strong = chry_rna_frags >= 15
            && chry_rna_distinct >= 8
            && chry_rpm >= 20.0
            && chry_rpm >= 0.05 * xist_rpm;
        let female_xist_strong = xist_frags >= 15
            && xist_distinct >= 5
            && xist_rpm >= 20.0
            && xist_rpm >= 0.05 * chry_rpm;

        let inferred_sex = if reads_scanned < 500 && !male_y && !female_xist {
            "Uncertain"
        } else if male_y && female_xist {
            if male_y_strong && female_xist_strong {
                "Ambiguous_XX_XY"
            } else if xist_rpm >= chry_rpm {
                "Female"
            } else {
                "Male"
            }
        } else if male_y {
            if female_x_het {
                "Ambiguous_XX_XY"
            } else {
                "Male"
            }
        } else if female_xist || female_x_het {
            "Female"
        } else if hk_frags >= 2_000 && chry_rpm < 2.0 && chrx_het_snps >= 2 {
            // XIST-silenced female line with negligible chrY (< 2 RPM) at high depth and >= 2 chrX hets
            "Female"
        } else {
            "Uncertain"
        };

        return FastqQcSexReport {
            inferred_sex,
            assay_inferred: assay,
            class_frags: *class_frags,
            class_probe_hits: *class_probe_hits,
            class_distinct_probes: *class_distinct,
            xist_rpm,
            chry_rpm,
            chrx_auto_ratio,
            chry_auto_ratio,
            chrx_covered_snps,
            chrx_het_snps,
        };
    }

    // DNA mode (WES uses exonic probes; WGS/ATAC/ChIP/Hi-C combines genomic + exonic probes)
    let (auto_frags, chrx_frags, chry_frags, auto_probes, chrx_probes, chry_probes) =
        if assay == InferredAssay::DnaWes {
            (
                class_frags[ProbeClass::AutoHousekeepingExon as usize],
                class_frags[ProbeClass::ChrXNonParExon as usize],
                class_frags[ProbeClass::ChrYRnaExon as usize],
                probe_counts[ProbeClass::AutoHousekeepingExon as usize],
                probe_counts[ProbeClass::ChrXNonParExon as usize],
                probe_counts[ProbeClass::ChrYRnaExon as usize],
            )
        } else {
            (
                class_frags[ProbeClass::AutoGenomic as usize]
                    + class_frags[ProbeClass::AutoHousekeepingExon as usize],
                class_frags[ProbeClass::ChrXNonParGenomic as usize]
                    + class_frags[ProbeClass::ChrXNonParExon as usize],
                class_frags[ProbeClass::ChrYMsyGenomic as usize]
                    + class_frags[ProbeClass::ChrYRnaExon as usize],
                probe_counts[ProbeClass::AutoGenomic as usize]
                    + probe_counts[ProbeClass::AutoHousekeepingExon as usize],
                probe_counts[ProbeClass::ChrXNonParGenomic as usize]
                    + probe_counts[ProbeClass::ChrXNonParExon as usize],
                probe_counts[ProbeClass::ChrYMsyGenomic as usize]
                    + probe_counts[ProbeClass::ChrYRnaExon as usize],
            )
        };

    let auto_eff_mb = (auto_probes.max(1) as f64) / 1000.0;
    let chrx_eff_mb = (chrx_probes.max(1) as f64) / 1000.0;
    let chry_eff_mb = (chry_probes.max(1) as f64) / 1000.0;

    // Preserve exact ratios in `classify_dna_sex` while allowing shallow k-mer probe counts
    // (`auto_frags >= 30`) without bypassing `classify_dna_sex`'s real `chry_msy_xdeg_frags >= 5` floor.
    let (adj_auto_frags, adj_auto_eff_mb) = if (30..500).contains(&auto_frags) {
        let scale = 500.0 / (auto_frags as f64);
        (500u64, auto_eff_mb * scale)
    } else {
        (auto_frags, auto_eff_mb)
    };

    let dna_rep = classify_dna_sex(&DnaSexInput {
        auto_frags: adj_auto_frags,
        chrx_non_par_frags: chrx_frags,
        chry_msy_xdeg_frags: chry_frags,
        auto_eff_mb: adj_auto_eff_mb,
        chrx_eff_mb,
        chry_eff_mb,
        chrx_het_snps,
        chrx_covered_snps,
        xist_tpm: None,
        chry_tpm_sum: None,
    });

    FastqQcSexReport {
        inferred_sex: dna_rep.inferred_sex,
        assay_inferred: assay,
        class_frags: *class_frags,
        class_probe_hits: *class_probe_hits,
        class_distinct_probes: *class_distinct,
        xist_rpm,
        chry_rpm,
        chrx_auto_ratio: dna_rep.chrx_auto_ratio,
        chry_auto_ratio: dna_rep.chry_auto_ratio,
        chrx_covered_snps,
        chrx_het_snps,
    }
}

/// Run the full alignment-free single-pass forensic QC scan over a FASTQ/FASTA input stream.
///
/// Guarantees strict bit-identical results across thread counts (`-t 1 == -t 4 == -t 8`) using
/// persistent per-slot accumulators merged once at EOF and double-buffered I/O overlapping
/// gzip/FASTQ reading with parallel Rayon scanning.
pub fn scan_fastq_qc(
    input: &FastqQcInput,
    cfg: &FastqQcConfig,
    panels: FastqQcExternalPanels<'_>,
) -> Result<FastqQcReport> {
    let scanner = FastqQcScanner::new(panels, cfg.min_bq);
    scan_fastq_qc_with_scanner(&scanner, input, cfg)
}

/// Run a forensic QC scan reusing an already-constructed [`FastqQcScanner`] (zero panel or Bloom
/// filter rebuild overhead across samples in `--batch` mode).
pub fn scan_fastq_qc_with_scanner(
    scanner: &FastqQcScanner<'_>,
    input: &FastqQcInput,
    cfg: &FastqQcConfig,
) -> Result<FastqQcReport> {
    let threads = cfg.threads.max(1);
    let wave_chunks = 8usize;
    let sub_chunk_size = (cfg.wave_size.max(64) / wave_chunks).max(64);
    let max_reads = if cfg.max_reads == 0 {
        usize::MAX
    } else {
        cfg.max_reads
    };

    // Always build a bounded pool sized to `threads` so both scanning AND `scanner.finalize(...)`
    // strictly honor `-t/--threads` (including `-t 1` in library callers!).
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(|e| QcError::InvalidParam(format!("failed to build rayon pool: {e}")))?;

    let mut total_acc = scanner.new_accum();
    let is_paired = !matches!(input, FastqQcInput::SingleEnd(_));
    let mut singletons_resynced = 0u64;

    match input {
        FastqQcInput::SingleEnd(path) => {
            let mut reader = FastqReader::open(path, UmiMode::None)?;
            scan_se_reader(
                scanner,
                &mut reader,
                wave_chunks,
                sub_chunk_size,
                max_reads,
                threads,
                &pool,
                &mut total_acc,
            )?;
        }
        FastqQcInput::PairedEnd { r1, r2 } => {
            let mut reader = PairedFastqReader::open_separate(r1, r2, UmiMode::None)?;
            scan_paired_reader(
                scanner,
                &mut reader,
                wave_chunks,
                sub_chunk_size,
                max_reads,
                threads,
                &pool,
                &mut total_acc,
            )?;
        }
        FastqQcInput::Interleaved(path) => {
            let mut reader = InterleavedResyncReader::open(path, UmiMode::None)?;
            scan_interleaved_resync_reader(
                scanner,
                &mut reader,
                wave_chunks,
                sub_chunk_size,
                max_reads,
                threads,
                &pool,
                &mut total_acc,
            )?;
            singletons_resynced = reader.singletons_resynced();
        }
    }

    let mut report = pool.install(|| scanner.finalize(total_acc, cfg, is_paired));
    report.singletons_resynced = singletons_resynced;
    Ok(report)
}

fn process_se_wave_into(
    scanner: &FastqQcScanner<'_>,
    chunks: &[QualFastqChunk],
    threads: usize,
    pool: &rayon::ThreadPool,
    slot_accs: &mut [FastqQcAccum],
) {
    if threads > 1 {
        pool.install(|| {
            chunks
                .par_iter()
                .zip(slot_accs.par_iter_mut())
                .for_each(|(chunk, acc)| {
                    for i in 0..chunk.len() {
                        scanner.scan_pair_into(chunk.seq(i), chunk.qual(i), &[], &[], acc);
                    }
                });
        });
    } else {
        let acc = &mut slot_accs[0];
        for chunk in chunks {
            for i in 0..chunk.len() {
                scanner.scan_pair_into(chunk.seq(i), chunk.qual(i), &[], &[], acc);
            }
        }
    }
}

fn process_pe_wave_into(
    scanner: &FastqQcScanner<'_>,
    chunks: &[PairedQualChunk],
    threads: usize,
    pool: &rayon::ThreadPool,
    slot_accs: &mut [FastqQcAccum],
) {
    if threads > 1 {
        pool.install(|| {
            chunks
                .par_iter()
                .zip(slot_accs.par_iter_mut())
                .for_each(|(chunk, acc)| {
                    for i in 0..chunk.len() {
                        scanner.scan_pair_into(
                            chunk.r1.seq(i),
                            chunk.r1.qual(i),
                            chunk.r2.seq(i),
                            chunk.r2.qual(i),
                            acc,
                        );
                    }
                });
        });
    } else {
        let acc = &mut slot_accs[0];
        for chunk in chunks {
            for i in 0..chunk.len() {
                scanner.scan_pair_into(
                    chunk.r1.seq(i),
                    chunk.r1.qual(i),
                    chunk.r2.seq(i),
                    chunk.r2.qual(i),
                    acc,
                );
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn scan_se_reader(
    scanner: &FastqQcScanner<'_>,
    reader: &mut FastqReader,
    wave_chunks: usize,
    sub_chunk_size: usize,
    max_reads: usize,
    threads: usize,
    pool: &rayon::ThreadPool,
    total_acc: &mut FastqQcAccum,
) -> Result<()> {
    let mut slot_accs: Vec<FastqQcAccum> = (0..if threads > 1 { wave_chunks } else { 1 })
        .map(|_| scanner.new_accum())
        .collect();
    let mut wave_a: Vec<QualFastqChunk> = (0..wave_chunks)
        .map(|_| QualFastqChunk::with_capacity(sub_chunk_size, false))
        .collect();
    let mut wave_b: Vec<QualFastqChunk> = if threads > 1 {
        (0..wave_chunks)
            .map(|_| QualFastqChunk::with_capacity(sub_chunk_size, false))
            .collect()
    } else {
        Vec::new()
    };
    let mut remaining = max_reads;

    let fill_se = |rdr: &mut FastqReader,
                   buf: &mut [QualFastqChunk],
                   rem: &mut usize|
     -> Result<usize> {
        let mut filled = 0usize;
        for slot in buf.iter_mut() {
            if *rem == 0 {
                break;
            }
            let take = (*rem).min(sub_chunk_size);
            if !rdr.fill_chunk(slot, take)? {
                break;
            }
            *rem -= slot.len();
            filled += 1;
        }
        Ok(filled)
    };

    if threads <= 1 {
        while remaining > 0 {
            let filled = fill_se(reader, &mut wave_a, &mut remaining)?;
            if filled == 0 {
                break;
            }
            process_se_wave_into(scanner, &wave_a[..filled], 1, pool, &mut slot_accs);
        }
    } else {
        let mut filled_a = fill_se(reader, &mut wave_a, &mut remaining)?;
        while filled_a > 0 {
            let mut next_res: Result<usize> = Ok(0);
            std::thread::scope(|s| {
                let scan_handle = s.spawn(|| {
                    process_se_wave_into(
                        scanner,
                        &wave_a[..filled_a],
                        threads,
                        pool,
                        &mut slot_accs[..filled_a],
                    );
                });
                next_res = if remaining > 0 {
                    fill_se(reader, &mut wave_b, &mut remaining)
                } else {
                    Ok(0)
                };
                scan_handle.join().expect("SE wave scan thread panicked");
            });
            filled_a = next_res?;
            std::mem::swap(&mut wave_a, &mut wave_b);
        }
    }

    for part in slot_accs {
        total_acc.merge_from(part);
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn scan_paired_reader(
    scanner: &FastqQcScanner<'_>,
    reader: &mut PairedFastqReader,
    wave_chunks: usize,
    sub_chunk_size: usize,
    max_reads: usize,
    threads: usize,
    pool: &rayon::ThreadPool,
    total_acc: &mut FastqQcAccum,
) -> Result<()> {
    let mut slot_accs: Vec<FastqQcAccum> = (0..if threads > 1 { wave_chunks } else { 1 })
        .map(|_| scanner.new_accum())
        .collect();
    let mut wave_a: Vec<PairedQualChunk> = (0..wave_chunks)
        .map(|_| PairedQualChunk::with_capacity(sub_chunk_size, false))
        .collect();
    let mut wave_b: Vec<PairedQualChunk> = if threads > 1 {
        (0..wave_chunks)
            .map(|_| PairedQualChunk::with_capacity(sub_chunk_size, false))
            .collect()
    } else {
        Vec::new()
    };
    let mut chunk_id = 0u64;
    let mut remaining = max_reads;
    let wave_cap = wave_chunks * sub_chunk_size;

    let fill_pe = |rdr: &mut PairedFastqReader,
                   buf: &mut [PairedQualChunk],
                   cid: &mut u64,
                   rem: &mut usize,
                   parallel_io: bool|
     -> Result<usize> {
        if *rem == 0 {
            return Ok(0);
        }
        let filled = if *rem >= wave_cap {
            if parallel_io {
                rdr.fill_wave(buf, cid, sub_chunk_size)?
            } else {
                let mut n = 0usize;
                for slot in buf.iter_mut() {
                    if !rdr.fill_chunk_single_thread(slot, *cid, sub_chunk_size)? {
                        break;
                    }
                    *cid += 1;
                    n += 1;
                }
                n
            }
        } else {
            let mut n = 0usize;
            let mut rem_wave = *rem;
            for slot in buf.iter_mut() {
                if rem_wave == 0 {
                    break;
                }
                let take = rem_wave.min(sub_chunk_size);
                let ok = if parallel_io {
                    rdr.fill_chunk(slot, *cid, take)?
                } else {
                    rdr.fill_chunk_single_thread(slot, *cid, take)?
                };
                if !ok {
                    break;
                }
                *cid += 1;
                rem_wave -= slot.len();
                n += 1;
            }
            n
        };
        let wave_pairs: usize = buf[..filled].iter().map(PairedQualChunk::len).sum();
        *rem = rem.saturating_sub(wave_pairs);
        Ok(filled)
    };

    if threads <= 1 {
        while remaining > 0 {
            let filled = fill_pe(reader, &mut wave_a, &mut chunk_id, &mut remaining, false)?;
            if filled == 0 {
                break;
            }
            process_pe_wave_into(scanner, &wave_a[..filled], 1, pool, &mut slot_accs);
        }
    } else {
        let mut filled_a = fill_pe(reader, &mut wave_a, &mut chunk_id, &mut remaining, true)?;
        while filled_a > 0 {
            let mut next_res: Result<usize> = Ok(0);
            std::thread::scope(|s| {
                let scan_handle = s.spawn(|| {
                    process_pe_wave_into(
                        scanner,
                        &wave_a[..filled_a],
                        threads,
                        pool,
                        &mut slot_accs[..filled_a],
                    );
                });
                next_res = fill_pe(reader, &mut wave_b, &mut chunk_id, &mut remaining, true);
                scan_handle.join().expect("PE wave scan thread panicked");
            });
            filled_a = next_res?;
            std::mem::swap(&mut wave_a, &mut wave_b);
        }
    }

    for part in slot_accs {
        total_acc.merge_from(part);
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn scan_interleaved_resync_reader(
    scanner: &FastqQcScanner<'_>,
    reader: &mut InterleavedResyncReader,
    wave_chunks: usize,
    sub_chunk_size: usize,
    max_reads: usize,
    threads: usize,
    pool: &rayon::ThreadPool,
    total_acc: &mut FastqQcAccum,
) -> Result<()> {
    let mut slot_accs: Vec<FastqQcAccum> = (0..if threads > 1 { wave_chunks } else { 1 })
        .map(|_| scanner.new_accum())
        .collect();
    let mut wave_a: Vec<PairedQualChunk> = (0..wave_chunks)
        .map(|_| PairedQualChunk::with_capacity(sub_chunk_size, false))
        .collect();
    let mut wave_b: Vec<PairedQualChunk> = if threads > 1 {
        (0..wave_chunks)
            .map(|_| PairedQualChunk::with_capacity(sub_chunk_size, false))
            .collect()
    } else {
        Vec::new()
    };
    let mut chunk_id = 0u64;
    let mut remaining = max_reads;

    let fill_il = |rdr: &mut InterleavedResyncReader,
                   buf: &mut [PairedQualChunk],
                   cid: &mut u64,
                   rem: &mut usize|
     -> Result<usize> {
        let mut filled = 0usize;
        for slot in buf.iter_mut() {
            if *rem == 0 {
                break;
            }
            let take = (*rem).min(sub_chunk_size);
            if !rdr.fill_chunk(slot, *cid, take)? {
                break;
            }
            *cid += 1;
            *rem = rem.saturating_sub(slot.len());
            filled += 1;
        }
        Ok(filled)
    };

    if threads <= 1 {
        while remaining > 0 {
            let filled = fill_il(reader, &mut wave_a, &mut chunk_id, &mut remaining)?;
            if filled == 0 {
                break;
            }
            process_pe_wave_into(scanner, &wave_a[..filled], 1, pool, &mut slot_accs);
        }
    } else {
        let mut filled_a = fill_il(reader, &mut wave_a, &mut chunk_id, &mut remaining)?;
        while filled_a > 0 {
            let mut next_res: Result<usize> = Ok(0);
            std::thread::scope(|s| {
                let scan_handle = s.spawn(|| {
                    process_pe_wave_into(
                        scanner,
                        &wave_a[..filled_a],
                        threads,
                        pool,
                        &mut slot_accs[..filled_a],
                    );
                });
                next_res = if remaining > 0 {
                    fill_il(reader, &mut wave_b, &mut chunk_id, &mut remaining)
                } else {
                    Ok(0)
                };
                scan_handle.join().expect("interleaved wave scan thread panicked");
            });
            filled_a = next_res?;
            std::mem::swap(&mut wave_a, &mut wave_b);
        }
    }

    for part in slot_accs {
        total_acc.merge_from(part);
    }
    Ok(())
}

/// Paths of all 4 standard output files emitted by [`write_fastq_qc_outputs`].
#[derive(Clone, Debug)]
pub struct FastqQcOutputPaths {
    pub qc_tsv: PathBuf,
    pub fp_sites_tsv_gz: PathBuf,
    pub fingerprint_tsv: PathBuf,
    pub microbial_tsv: PathBuf,
}

/// Write the 4 standard forensic QC files at `<out_prefix>`:
/// 1. `<out_prefix>.qc.tsv` (2-line horizontal TSV starting with all 10 [`CANONICAL_QC_COLUMNS`])
/// 2. `<out_prefix>.fp_sites.tsv.gz` (SAMv1 BGZF, compatible with [`crate::cohort::run_cohort_qc`])
/// 3. `<out_prefix>.fingerprint.tsv`
/// 4. `<out_prefix>.microbial.tsv`
pub fn write_fastq_qc_outputs(
    out_prefix: &Path,
    report: &FastqQcReport,
    fp_panel: Option<&dyn FingerprintPanel>,
) -> Result<FastqQcOutputPaths> {
    if let Some(parent) = out_prefix.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).map_err(|e| QcError::io_path(parent, e))?;
        }
    }

    let prefix_str = out_prefix.to_string_lossy();
    let qc_tsv = PathBuf::from(format!("{prefix_str}.qc.tsv"));
    let fp_sites_tsv_gz = PathBuf::from(format!("{prefix_str}.fp_sites.tsv.gz"));
    let fingerprint_tsv = PathBuf::from(format!("{prefix_str}.fingerprint.tsv"));
    let microbial_tsv = PathBuf::from(format!("{prefix_str}.microbial.tsv"));

    // 1. <out_prefix>.qc.tsv
    {
        let f = File::create(&qc_tsv).map_err(|e| QcError::io_path(&qc_tsv, e))?;
        let mut w = BufWriter::new(f);

        let extra_cols = [
            "Assay_Inferred",
            "Reads_Scanned",
            "FP_Covered_SNPs",
            "FP_Mean_DP",
            "FP_TopScore",
            "FP_RunnerUp",
            "FP_Mixture_Lines",
            "Contam_Sites",
            "Sex_XIST_RPM",
            "Sex_ChrY_RPM",
            "Sex_ChrX_Auto",
            "Sex_ChrY_Auto",
            "Vector_Status",
            "Vector_TopHit",
            "Microbial_TopHit",
            "Mouse_Pct",
        ];

        for (i, col) in CANONICAL_QC_COLUMNS
            .iter()
            .chain(extra_cols.iter())
            .enumerate()
        {
            if i > 0 {
                w.write_all(b"\t")?;
            }
            w.write_all(col.as_bytes())?;
        }
        w.write_all(b"\n")?;

        let fp_top_match = report
            .fingerprint
            .top_matches
            .first()
            .map(|m| m.name.as_str())
            .unwrap_or("None");
        let fp_top_score = report
            .fingerprint
            .top_matches
            .first()
            .map(|m| format!("{:.2}", m.lod_score))
            .unwrap_or_else(|| "NA".to_owned());
        let fp_runner_up = report
            .fingerprint
            .top_matches
            .get(1)
            .map(|m| m.name.as_str())
            .unwrap_or("None");
        let fp_mixture = report
            .fingerprint
            .mixture
            .as_ref()
            .map(|m| {
                format!(
                    "{}+{}({:.1}%)",
                    m.primary_name,
                    m.contaminant_name,
                    m.alpha * 100.0
                )
            })
            .unwrap_or_else(|| "None".to_owned());

        writeln!(
            w,
            "{}\t{}\tNA\tNA\t{}\t{:.4}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{}\t{}\t{}\t{}\t{:.2}\t{:.2}\t{:.3}\t{:.3}\t{}\t{}\t{}\t{:.3}",
            report.sample_name,
            report.reads_scanned,
            report.sex.inferred_sex,
            report.fingerprint.ref_free_contam.estimated_alpha,
            report.contam_status,
            report.fingerprint.status.as_str(),
            fp_top_match,
            report.microbial.mycoplasma_status,
            report.assay_inferred.as_str(),
            report.reads_scanned,
            report.fp_covered_snps,
            report.fp_mean_dp,
            fp_top_score,
            fp_runner_up,
            fp_mixture,
            report.fingerprint.ref_free_contam.hom_sites_tested,
            report.sex.xist_rpm,
            report.sex.chry_rpm,
            report.sex.chrx_auto_ratio,
            report.sex.chry_auto_ratio,
            report.vector_status,
            report.vector_top_hit,
            report.microbial_top_hit,
            report.mouse_pct,
        )?;
        w.flush()?;
    }

    // 2. <out_prefix>.fp_sites.tsv.gz (SAMv1 BGZF, compatible with cohort-qc)
    let builtin_fp = builtin_depmap_panel();
    let active_fp: &dyn FingerprintPanel = match fp_panel {
        Some(ext)
            if ext.num_snps() >= builtin_fp.num_snps()
                && ext.num_snps() == report.site_counts.len() =>
        {
            ext
        }
        _ => builtin_fp,
    };
    write_fp_sites_tsv_gz(&fp_sites_tsv_gz, active_fp, &report.site_counts, 1)?;

    // 3. <out_prefix>.fingerprint.tsv
    write_fingerprint_tsv(&fingerprint_tsv, &report.sample_name, &report.fingerprint)?;

    // 4. <out_prefix>.microbial.tsv
    write_microbial_tsv(&microbial_tsv, &report.microbial)?;

    Ok(FastqQcOutputPaths {
        qc_tsv,
        fp_sites_tsv_gz,
        fingerprint_tsv,
        microbial_tsv,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cohort::{parse_qc_tsv, run_cohort_qc, CohortQcConfig};
    use crate::fingerprint::FingerprintStatus;
    use crate::microbial::{builtin_microbial_panel, unpack_microbial_kmer, unpack_microbial_taxon};
    use crate::vector_cassettes::BUILTIN_VECTOR_CASSETTES;
    use flate2::write::GzEncoder;
    use flate2::Compression;
    use genomics_core::seq::{decode_base_2bit, revcomp};
    use std::io::Write;

    fn decode_25mer(mut km: u64) -> Vec<u8> {
        let mut out = vec![0u8; 25];
        for i in (0..25).rev() {
            out[i] = decode_base_2bit((km & 3) as u8);
            km >>= 2;
        }
        out
    }

    fn write_fq_record(w: &mut impl Write, name: &str, seq: &[u8], qual: &[u8]) {
        writeln!(w, "@{name}").unwrap();
        w.write_all(seq).unwrap();
        w.write_all(b"\n+\n").unwrap();
        w.write_all(qual).unwrap();
        w.write_all(b"\n").unwrap();
    }

    #[test]
    fn test_builtin_probes_decode_and_invariants() {
        let probes = builtin_kmer_qc_probes();
        assert_eq!(probes.k, 25);
        assert!(probes.snp_probes.len() >= 350, "expected >=350 SNP probes");
        assert_eq!(
            probes.class_probe_counts[ProbeClass::XistExon as usize],
            250
        );
        assert_eq!(
            probes.class_probe_counts[ProbeClass::ChrYRnaExon as usize],
            300
        );
        assert_eq!(
            probes.class_probe_counts[ProbeClass::ChrXNonParExon as usize],
            300
        );
        assert_eq!(
            probes.class_probe_counts[ProbeClass::AutoHousekeepingExon as usize],
            500
        );
        assert_eq!(
            probes.class_probe_counts[ProbeClass::AutoSpliceJunction as usize],
            250
        );
        assert_eq!(
            probes.class_probe_counts[ProbeClass::ChrYMsyGenomic as usize],
            500
        );
        assert_eq!(
            probes.class_probe_counts[ProbeClass::ChrXNonParGenomic as usize],
            500
        );
        assert_eq!(
            probes.class_probe_counts[ProbeClass::AutoGenomic as usize],
            1000
        );
    }

    #[test]
    fn test_rolling_rc21_equals_independent_k21() {
        let seq = b"ACGTACGTNNTTGGCCAAACCGGTTTACGTACGTACGTTTAGGCTAGCTAGCTAACGT";
        let mut fwd25 = 0u64;
        let mut rc25 = 0u64;
        let mut valid25 = 0usize;

        let mut fwd21_ref = 0u64;
        let mut rc21_ref = 0u64;
        let mut valid21_ref = 0usize;

        for &b in seq {
            let c = ASCII_TO_2BIT[b as usize];
            if c >= 4 {
                fwd25 = 0;
                rc25 = 0;
                valid25 = 0;
                fwd21_ref = 0;
                rc21_ref = 0;
                valid21_ref = 0;
                continue;
            }
            let c64 = c as u64;
            fwd25 = ((fwd25 << 2) | c64) & K25_MASK;
            rc25 = (rc25 >> 2) | ((c64 ^ 3) << 48);
            valid25 += 1;

            fwd21_ref = ((fwd21_ref << 2) | c64) & K21_MASK;
            rc21_ref = (rc21_ref >> 2) | ((c64 ^ 3) << 40);
            valid21_ref += 1;

            if valid25 >= 21 {
                assert_eq!(valid25, valid21_ref);
                assert_eq!(fwd25 & K21_MASK, fwd21_ref);
                assert_eq!(rc25 >> 8, rc21_ref);
                assert_eq!(
                    (fwd25 & K21_MASK).min(rc25 >> 8),
                    fwd21_ref.min(rc21_ref)
                );
            }
        }
    }

    #[test]
    fn test_synthetic_snp_genotyping_bq_filter_rc_shifted_and_overlap_dedup() {
        let probes = builtin_kmer_qc_probes();
        // Find one centered probe and one shifted probe (if present; otherwise second probe)
        let ref_probe = probes
            .snp_probes
            .iter()
            .find(|p| !p.is_alt && !p.is_spliced && p.snp_offset == 12)
            .copied()
            .unwrap();
        let alt_probe = probes
            .snp_probes
            .iter()
            .find(|p| p.snp_idx == ref_probe.snp_idx && p.is_alt && !p.is_spliced)
            .copied()
            .unwrap();
        let shifted_probe = probes
            .snp_probes
            .iter()
            .find(|p| !p.is_alt && !p.is_spliced && p.snp_offset != 12)
            .copied()
            .unwrap_or(ref_probe);

        let scanner = FastqQcScanner::new(FastqQcExternalPanels::default(), 20);
        let mut acc = scanner.new_accum();

        // Build padded read containing ref_probe in canonical orientation
        let mut seq_ref = b"NNNN".to_vec();
        seq_ref.extend_from_slice(&decode_25mer(ref_probe.canon_kmer));
        seq_ref.extend_from_slice(b"NNNN");
        let high_q = vec![b'I'; seq_ref.len()]; // Phred 40

        // 1. Forward high-BQ REF read
        scanner.scan_pair_into(&seq_ref, &high_q, &[], &[], &mut acc);
        assert_eq!(acc.site_counts[ref_probe.snp_idx as usize].ref_total(), 1);
        assert_eq!(acc.site_counts[ref_probe.snp_idx as usize].alt_total(), 0);

        // 2. Low-BQ at exact SNP base MUST be rejected
        let mut low_snp_q = high_q.clone();
        let snp_pos = 4 + (ref_probe.canon_snp_offset() as usize);
        low_snp_q[snp_pos] = 33 + 15; // Phred 15 < min_bq=20
        scanner.scan_pair_into(&seq_ref, &low_snp_q, &[], &[], &mut acc);
        assert_eq!(acc.site_counts[ref_probe.snp_idx as usize].ref_total(), 1);

        // 3. Reverse-complement ALT read with high BQ -> counts ALT once
        let mut seq_alt_rc = b"NNNN".to_vec();
        seq_alt_rc.extend_from_slice(&revcomp(&decode_25mer(alt_probe.canon_kmer)));
        seq_alt_rc.extend_from_slice(b"NNNN");
        scanner.scan_pair_into(&seq_alt_rc, &high_q, &[], &[], &mut acc);
        assert_eq!(acc.site_counts[ref_probe.snp_idx as usize].alt_total(), 1);

        // 4. Reverse-complement ALT read with low BQ at mirrored SNP base -> rejected
        let mut low_rc_q = high_q.clone();
        let rc_snp_pos = 4 + (24 - alt_probe.canon_snp_offset() as usize);
        low_rc_q[rc_snp_pos] = 33 + 10;
        scanner.scan_pair_into(&seq_alt_rc, &low_rc_q, &[], &[], &mut acc);
        assert_eq!(acc.site_counts[ref_probe.snp_idx as usize].alt_total(), 1);

        // 5. Overlapping R1+R2 both observing REF on the same SNP -> deduplicated to +1
        scanner.scan_pair_into(&seq_ref, &high_q, &seq_ref, &high_q, &mut acc);
        assert_eq!(acc.site_counts[ref_probe.snp_idx as usize].ref_total(), 2);

        // 6. Overlapping R1(REF Q40) vs R2(ALT Q40) discordant -> skipped (neither incremented)
        scanner.scan_pair_into(&seq_ref, &high_q, &seq_alt_rc, &high_q, &mut acc);
        assert_eq!(acc.site_counts[ref_probe.snp_idx as usize].ref_total(), 2);
        assert_eq!(acc.site_counts[ref_probe.snp_idx as usize].alt_total(), 1);

        // 7. Shifted-offset probe BQ check on exact shifted position (both fwd and rc)
        let mut seq_sh = b"NNN".to_vec();
        seq_sh.extend_from_slice(&decode_25mer(shifted_probe.canon_kmer));
        seq_sh.extend_from_slice(b"NNN");
        let q_sh_hi = vec![b'I'; seq_sh.len()];
        let mut q_sh_lo = q_sh_hi.clone();
        q_sh_lo[3 + shifted_probe.canon_snp_offset() as usize] = 33 + 12;
        let before = acc.site_counts[shifted_probe.snp_idx as usize].ref_total();
        scanner.scan_pair_into(&seq_sh, &q_sh_lo, &[], &[], &mut acc);
        assert_eq!(
            acc.site_counts[shifted_probe.snp_idx as usize].ref_total(),
            before
        );
        scanner.scan_pair_into(&seq_sh, &q_sh_hi, &[], &[], &mut acc);
        assert_eq!(
            acc.site_counts[shifted_probe.snp_idx as usize].ref_total(),
            before + 1
        );
    }

    #[test]
    fn test_synthetic_sex_classification_rna_dna_wes_and_auto_assay() {
        let probes = builtin_kmer_qc_probes();
        let by_class = |cls: ProbeClass| -> Vec<u64> {
            probes
                .sex_probes
                .iter()
                .filter(|p| p.class == cls)
                .map(|p| p.canon_kmer)
                .collect()
        };

        let xist = by_class(ProbeClass::XistExon);
        let chry_rna = by_class(ProbeClass::ChrYRnaExon);
        let chrx_exon = by_class(ProbeClass::ChrXNonParExon);
        let hk = by_class(ProbeClass::AutoHousekeepingExon);
        let sj = by_class(ProbeClass::AutoSpliceJunction);
        let chry_gen = by_class(ProbeClass::ChrYMsyGenomic);
        let chrx_gen = by_class(ProbeClass::ChrXNonParGenomic);
        let auto_gen = by_class(ProbeClass::AutoGenomic);

        let scanner = FastqQcScanner::new(FastqQcExternalPanels::default(), 20);
        let cfg = FastqQcConfig {
            sample_name: "SEX_TEST".to_owned(),
            assay: QcAssayMode::Auto,
            ..Default::default()
        };
        let q = vec![b'I'; 25];

        // 1. RNA Female (Auto -> RNA, Female)
        let mut acc = scanner.new_accum();
        for i in 0..80 {
            scanner.scan_pair_into(&decode_25mer(hk[i % hk.len()]), &q, &[], &[], &mut acc);
        }
        for i in 0..30 {
            scanner.scan_pair_into(&decode_25mer(sj[i % sj.len()]), &q, &[], &[], &mut acc);
        }
        for i in 0..25 {
            scanner.scan_pair_into(&decode_25mer(xist[i % xist.len()]), &q, &[], &[], &mut acc);
        }
        let rep = scanner.finalize(acc, &cfg, false);
        assert_eq!(rep.assay_inferred, InferredAssay::Rna);
        assert_eq!(rep.sex.inferred_sex, "Female");

        // 3c. XIST-silenced female with trace male bleed (11.0 RPM across only 4 distinct chrY probes)
        //     must remain Uncertain, NOT Male!
        let mut acc = scanner.new_accum();
        for i in 0..80 {
            scanner.scan_pair_into(&decode_25mer(hk[i % hk.len()]), &q, &[], &[], &mut acc);
        }
        for i in 0..30 {
            scanner.scan_pair_into(&decode_25mer(sj[i % sj.len()]), &q, &[], &[], &mut acc);
        }
        for i in 0..11 {
            scanner.scan_pair_into(&decode_25mer(chry_rna[i % 4]), &q, &[], &[], &mut acc);
        }
        acc.reads_scanned = 1_000_000; // 11.0 RPM across 4 distinct chrY probes
        let rep = scanner.finalize(acc, &cfg, false);
        assert_eq!(rep.assay_inferred, InferredAssay::Rna);
        assert_eq!(rep.sex.inferred_sex, "Uncertain");

        // 2. RNA Male (Auto -> RNA, Male)
        let mut acc = scanner.new_accum();
        for i in 0..80 {
            scanner.scan_pair_into(&decode_25mer(hk[i % hk.len()]), &q, &[], &[], &mut acc);
        }
        for i in 0..30 {
            scanner.scan_pair_into(&decode_25mer(sj[i % sj.len()]), &q, &[], &[], &mut acc);
        }
        for i in 0..25 {
            scanner.scan_pair_into(
                &decode_25mer(chry_rna[i % chry_rna.len()]),
                &q,
                &[],
                &[],
                &mut acc,
            );
        }
        let rep = scanner.finalize(acc, &cfg, false);
        assert_eq!(rep.assay_inferred, InferredAssay::Rna);
        assert_eq!(rep.sex.inferred_sex, "Male");

        // 3. RNA Ambiguous XX+XY mixed sample
        let mut acc = scanner.new_accum();
        for i in 0..80 {
            scanner.scan_pair_into(&decode_25mer(hk[i % hk.len()]), &q, &[], &[], &mut acc);
        }
        for i in 0..30 {
            scanner.scan_pair_into(&decode_25mer(sj[i % sj.len()]), &q, &[], &[], &mut acc);
        }
        for i in 0..25 {
            scanner.scan_pair_into(&decode_25mer(xist[i % xist.len()]), &q, &[], &[], &mut acc);
            scanner.scan_pair_into(
                &decode_25mer(chry_rna[i % chry_rna.len()]),
                &q,
                &[],
                &[],
                &mut acc,
            );
        }
        let rep = scanner.finalize(acc, &cfg, false);
        assert_eq!(rep.assay_inferred, InferredAssay::Rna);
        assert_eq!(rep.sex.inferred_sex, "Ambiguous_XX_XY");

        // 3b. RNA Female with 1.5% male flowcell index-hopping stays Female
        let mut acc = scanner.new_accum();
        for i in 0..80 {
            scanner.scan_pair_into(&decode_25mer(hk[i % hk.len()]), &q, &[], &[], &mut acc);
        }
        for i in 0..30 {
            scanner.scan_pair_into(&decode_25mer(sj[i % sj.len()]), &q, &[], &[], &mut acc);
        }
        for i in 0..400 {
            scanner.scan_pair_into(&decode_25mer(xist[i % xist.len()]), &q, &[], &[], &mut acc);
        }
        for i in 0..6 {
            scanner.scan_pair_into(
                &decode_25mer(chry_rna[i % chry_rna.len()]),
                &q,
                &[],
                &[],
                &mut acc,
            );
        }
        let rep = scanner.finalize(acc, &cfg, false);
        assert_eq!(rep.assay_inferred, InferredAssay::Rna);
        assert_eq!(rep.sex.inferred_sex, "Female");

        // 3c. XIST-silenced female with trace male bleed (11.0 RPM across only 4 distinct chrY probes)
        //     must remain Uncertain, NOT Male!
        let mut acc = scanner.new_accum();
        for i in 0..80 {
            scanner.scan_pair_into(&decode_25mer(hk[i % hk.len()]), &q, &[], &[], &mut acc);
        }
        for i in 0..30 {
            scanner.scan_pair_into(&decode_25mer(sj[i % sj.len()]), &q, &[], &[], &mut acc);
        }
        for i in 0..11 {
            scanner.scan_pair_into(&decode_25mer(chry_rna[i % 4]), &q, &[], &[], &mut acc);
        }
        acc.reads_scanned = 1_000_000; // 11.0 RPM across 4 distinct chrY probes
        let rep = scanner.finalize(acc, &cfg, false);
        assert_eq!(rep.assay_inferred, InferredAssay::Rna);
        assert_eq!(rep.sex.inferred_sex, "Uncertain");

        // 4. DNA WGS/ATAC Male (Auto -> DNA, XY)
        let mut acc = scanner.new_accum();
        for i in 0..300 {
            scanner.scan_pair_into(
                &decode_25mer(auto_gen[i % auto_gen.len()]),
                &q,
                &[],
                &[],
                &mut acc,
            );
        }
        for i in 0..75 {
            scanner.scan_pair_into(
                &decode_25mer(chrx_gen[i % chrx_gen.len()]),
                &q,
                &[],
                &[],
                &mut acc,
            );
            scanner.scan_pair_into(
                &decode_25mer(chry_gen[i % chry_gen.len()]),
                &q,
                &[],
                &[],
                &mut acc,
            );
        }
        let rep = scanner.finalize(acc, &cfg, false);
        assert_eq!(rep.assay_inferred, InferredAssay::Dna);
        assert_eq!(rep.sex.inferred_sex, "XY");

        // 5. DNA WGS/ATAC Female (Auto -> DNA, XX)
        let mut acc = scanner.new_accum();
        for i in 0..300 {
            scanner.scan_pair_into(
                &decode_25mer(auto_gen[i % auto_gen.len()]),
                &q,
                &[],
                &[],
                &mut acc,
            );
        }
        for i in 0..160 {
            scanner.scan_pair_into(
                &decode_25mer(chrx_gen[i % chrx_gen.len()]),
                &q,
                &[],
                &[],
                &mut acc,
            );
        }
        let rep = scanner.finalize(acc, &cfg, false);
        assert_eq!(rep.assay_inferred, InferredAssay::Dna);
        assert_eq!(rep.sex.inferred_sex, "XX");

        // 6. DNA WES Female (Auto -> DNA_WES, XX)
        let mut acc = scanner.new_accum();
        for i in 0..200 {
            scanner.scan_pair_into(&decode_25mer(hk[i % hk.len()]), &q, &[], &[], &mut acc);
        }
        for i in 0..120 {
            scanner.scan_pair_into(
                &decode_25mer(chrx_exon[i % chrx_exon.len()]),
                &q,
                &[],
                &[],
                &mut acc,
            );
        }
        let rep = scanner.finalize(acc, &cfg, false);
        assert_eq!(rep.assay_inferred, InferredAssay::DnaWes);
        assert_eq!(rep.sex.inferred_sex, "XX");
    }

    #[test]
    fn test_fused_mycoplasma_and_vector_detection() {
        let mpanel = builtin_microbial_panel();
        // Pick first Mycoplasma taxon (taxon 0) and extract 130 distinct k-mers from it
        let target_tid = mpanel
            .taxa
            .iter()
            .position(|t| t.category == crate::microbial::MicrobialCategory::Mycoplasma)
            .unwrap() as u16;
        let myco_kmers: Vec<u64> = mpanel
            .kmers
            .iter()
            .filter_map(|&e| {
                if unpack_microbial_taxon(e) == target_tid {
                    Some(unpack_microbial_kmer(e))
                } else {
                    None
                }
            })
            .take(240)
            .collect();
        assert!(myco_kmers.len() >= 240);

        let scanner = FastqQcScanner::new(FastqQcExternalPanels::default(), 20);
        let mut acc = scanner.new_accum();
        let q = [b'I'; 120];

        // Emit 120 synthetic paired Mycoplasma reads (each pair carries 2 distinct Mycoplasma 25-mers)
        for pair_i in 0..120 {
            let mut s1 = decode_25mer(myco_kmers[pair_i * 2]);
            s1.extend_from_slice(b"NNNN");
            s1.extend_from_slice(&decode_25mer(myco_kmers[pair_i * 2 + 1]));
            let q1 = vec![b'I'; s1.len()];
            scanner.scan_pair_into(&s1, &q1, &[], &[], &mut acc);
        }

        // Emit 30 synthetic Cas9 vector reads
        let cas9_seq = BUILTIN_VECTOR_CASSETTES
            .iter()
            .find(|&&(n, _, _)| n.contains("Cas9"))
            .unwrap()
            .2;
        for i in 0..30 {
            let off = (i * 20) % (cas9_seq.len() - 100);
            let sub = &cas9_seq[off..off + 100];
            scanner.scan_pair_into(sub, &q[..100], &[], &[], &mut acc);
        }

        let cfg = FastqQcConfig {
            sample_name: "CONTAM_VEC".to_owned(),
            ..Default::default()
        };
        let rep = scanner.finalize(acc, &cfg, false);
        assert_eq!(rep.microbial.mycoplasma_status, "Contaminated");
        assert_eq!(rep.vector_status, "Detected");
        assert!(
            rep.vector_top_hit.contains("Cas9"),
            "expected Cas9 top hit, got {}",
            rep.vector_top_hit
        );

        // Verify Mouse_Pct is gated on non-Trace status (0.07% narrow bleed -> 0.000%;
        // broad 1.93% mouse hit -> exact percentage)
        let mouse_panel = crate::microbial::MicrobialPanelView {
            k: 25,
            stride_shift: 3,
            taxa: vec![crate::microbial::MicrobialTaxonInfo {
                name: "Mus_musculus".to_owned(),
                accession: "GRCm39".to_owned(),
                category: crate::microbial::MicrobialCategory::CrossSpecies,
                indexed_kmers: 437_440,
            }],
            kmers: &[],
        };
        let mouse_screen = MicrobialScreenIndex::new(Some(mouse_panel), |_, _| None);
        let mouse_scanner = FastqQcScanner::new(
            FastqQcExternalPanels {
                fp_panel: None,
                microbial_index: Some(&mouse_screen),
            },
            20,
        );
        // (a) 420 RPM / 0.67% breadth (2,930 / 437,440 unique k-mers) RNA bleed -> Trace, mouse_pct == 0.0
        let mut acc_trace = mouse_scanner.new_accum();
        acc_trace.reads_scanned = 10_000_000;
        acc_trace.microbial.taxon_reads[0] = 4_200;
        for k in 0..2_930u32 {
            acc_trace.microbial.taxon_unique_kmers[0].insert(k);
        }
        let rep_trace = mouse_scanner.finalize(acc_trace, &cfg, true);
        assert_eq!(rep_trace.mouse_pct, 0.0);
        assert_eq!(rep_trace.microbial.cross_species_hits_summary, "None");

        // (b) 1,611 RPM / 22.7% breadth (99,300 unique k-mers) NovaSeq index-hop -> Low_Trace
        let mut acc_hop = mouse_scanner.new_accum();
        acc_hop.reads_scanned = 10_000_000;
        acc_hop.microbial.taxon_reads[0] = 16_110;
        for k in 0..99_300u32 {
            acc_hop.microbial.taxon_unique_kmers[0].insert(k);
        }
        let rep_hop = mouse_scanner.finalize(acc_hop, &cfg, true);
        assert_eq!(rep_hop.microbial.all_detected[0].status, "Low_Trace");
        assert!((rep_hop.mouse_pct - 0.1611).abs() < 1e-6);

        // (c) 5,500 RPM / 5.4% breadth (23,600 unique k-mers) real mouse ChIP-Rx / PDX -> Contaminated
        let mut acc_broad = mouse_scanner.new_accum();
        acc_broad.reads_scanned = 10_000_000;
        acc_broad.microbial.taxon_reads[0] = 55_000;
        for k in 0..23_600u32 {
            acc_broad.microbial.taxon_unique_kmers[0].insert(k);
        }
        let rep_broad = mouse_scanner.finalize(acc_broad, &cfg, true);
        assert_eq!(rep_broad.microbial.all_detected[0].status, "Contaminated");
        assert!((rep_broad.mouse_pct - 0.55).abs() < 1e-6);
    }

    #[test]
    fn test_synthetic_mixture_determinism_interleaved_max_reads_and_cohort_roundtrip() {
        let panel = builtin_depmap_panel();
        let probes = builtin_kmer_qc_probes();

        // Map snp_idx -> (ref_kmer, alt_kmer) for genomic probes
        let mut ref_k: FxHashMap<u16, Vec<u8>> = FxHashMap::default();
        let mut alt_k: FxHashMap<u16, Vec<u8>> = FxHashMap::default();
        for p in &probes.snp_probes {
            if !p.is_spliced {
                if p.is_alt {
                    alt_k.insert(p.snp_idx, decode_25mer(p.canon_kmer));
                } else {
                    ref_k.insert(p.snp_idx, decode_25mer(p.canon_kmer));
                }
            }
        }

        // Pick two well-genotyped distinct cell lines whose patient_id is unique across the panel
        let mut pt_counts: FxHashMap<&str, usize> = FxHashMap::default();
        for ci in 0..panel.num_cell_lines() {
            *pt_counts
                .entry(panel.cell_line_info(ci).patient_id)
                .or_insert(0) += 1;
        }
        let is_unique_donor = |ci: usize| -> bool {
            pt_counts
                .get(panel.cell_line_info(ci).patient_id)
                .copied()
                .unwrap_or(0)
                == 1
        };
        let find_unique_line = |preferred: &[&str], skip: Option<usize>| -> usize {
            for &want in preferred {
                if let Some(i) = (0..panel.num_cell_lines()).find(|&ci| {
                    Some(ci) != skip
                        && is_unique_donor(ci)
                        && panel.cell_line_info(ci).name.eq_ignore_ascii_case(want)
                }) {
                    return i;
                }
            }
            (0..panel.num_cell_lines())
                .find(|&ci| Some(ci) != skip && is_unique_donor(ci))
                .unwrap()
        };
        let cl_a = find_unique_line(&["A549", "HCC827"], None);
        let cl_b = find_unique_line(&["K-562", "K562", "HELA", "MCF7"], Some(cl_a));
        let dir = tempfile::tempdir().unwrap();
        let r1_path = dir.path().join("mix_R1.fq.gz");
        let r2_path = dir.path().join("mix_R2.fq.gz");
        let inter_path = dir.path().join("mix_inter.fq");
        let pure_path = dir.path().join("pure_R1.fq");

        let mut gz1 = GzEncoder::new(File::create(&r1_path).unwrap(), Compression::fast());
        let mut gz2 = GzEncoder::new(File::create(&r2_path).unwrap(), Compression::fast());
        let mut inter_f = BufWriter::new(File::create(&inter_path).unwrap());
        let mut pure_f = BufWriter::new(File::create(&pure_path).unwrap());

        let q25 = vec![b'I'; 25];
        let mut rid = 0usize;

        // Generate 90% cl_a + 10% cl_b at 100x per SNP across all probed SNPs
        for si in 0..panel.num_snps() {
            let si16 = si as u16;
            let (Some(rk), Some(ak)) = (ref_k.get(&si16), alt_k.get(&si16)) else {
                continue;
            };
            let da = panel.cell_line_genotype(cl_a, si).dosage().unwrap_or(0.5);
            let db = panel.cell_line_genotype(cl_b, si).dosage().unwrap_or(0.5);
            let p_mix = 0.90 * da + 0.10 * db;
            let alt_n = (p_mix * 100.0).round() as usize;
            let pure_alt_n = (da * 40.0).round() as usize;

            for k in 0..100 {
                let seq = if k < alt_n { ak.as_slice() } else { rk.as_slice() };
                let nm = format!("r{rid}");
                write_fq_record(&mut gz1, &nm, seq, &q25);
                write_fq_record(&mut gz2, &nm, seq, &q25);
                write_fq_record(&mut inter_f, &format!("{nm}/1"), seq, &q25);
                write_fq_record(&mut inter_f, &format!("{nm}/2"), seq, &q25);
                rid += 1;
            }
            for k in 0..40 {
                let seq = if k < pure_alt_n {
                    ak.as_slice()
                } else {
                    rk.as_slice()
                };
                write_fq_record(&mut pure_f, &format!("p{si}_{k}"), seq, &q25);
            }
        }
        gz1.finish().unwrap();
        gz2.finish().unwrap();
        inter_f.flush().unwrap();
        pure_f.flush().unwrap();

        // 1. Verify -t 1 == -t 4 bit-identical outputs AND 10% mixture detection
        let cfg1 = FastqQcConfig {
            sample_name: "MIX_10PCT".to_owned(),
            max_reads: 0,
            threads: 1,
            min_bq: 20,
            assay: QcAssayMode::Dna,
            wave_size: 512,
        };
        let cfg4 = FastqQcConfig {
            threads: 4,
            ..cfg1.clone()
        };
        let input_pe = FastqQcInput::PairedEnd {
            r1: r1_path.clone(),
            r2: r2_path.clone(),
        };
        let rep1 = scan_fastq_qc(&input_pe, &cfg1, FastqQcExternalPanels::default()).unwrap();
        let rep4 = scan_fastq_qc(&input_pe, &cfg4, FastqQcExternalPanels::default()).unwrap();
        assert_eq!(rep1.reads_scanned, rid as u64);
        assert_eq!(rep1.site_counts, rep4.site_counts);
        assert_eq!(rep1.fingerprint.status, FingerprintStatus::CrossContaminated);
        let mix = rep1
            .fingerprint
            .mixture
            .as_ref()
            .expect("expected 10% 2-line mixture call");
        assert_eq!(mix.primary_name, panel.cell_line_info(cl_a).name);
        assert_eq!(mix.contaminant_name, panel.cell_line_info(cl_b).name);
        assert!((mix.alpha - 0.10).abs() < 0.03);

        let out1 = dir.path().join("out_t1/sample");
        let out4 = dir.path().join("out_t4/sample");
        let paths1 = write_fastq_qc_outputs(&out1, &rep1, None).unwrap();
        let paths4 = write_fastq_qc_outputs(&out4, &rep4, None).unwrap();
        assert_eq!(
            std::fs::read(&paths1.qc_tsv).unwrap(),
            std::fs::read(&paths4.qc_tsv).unwrap()
        );
        assert_eq!(
            std::fs::read(&paths1.fp_sites_tsv_gz).unwrap(),
            std::fs::read(&paths4.fp_sites_tsv_gz).unwrap()
        );
        assert_eq!(
            std::fs::read(&paths1.fingerprint_tsv).unwrap(),
            std::fs::read(&paths4.fingerprint_tsv).unwrap()
        );
        assert_eq!(
            std::fs::read(&paths1.microbial_tsv).unwrap(),
            std::fs::read(&paths4.microbial_tsv).unwrap()
        );

        // 2. Verify interleaved stream produces exact same counts + max_reads truncation works
        let rep_inter = scan_fastq_qc(
            &FastqQcInput::Interleaved(inter_path.clone()),
            &cfg4,
            FastqQcExternalPanels::default(),
        )
        .unwrap();
        assert_eq!(rep_inter.site_counts, rep1.site_counts);

        let cfg_trunc = FastqQcConfig {
            max_reads: 1_234,
            ..cfg4.clone()
        };
        let rep_trunc = scan_fastq_qc(
            &FastqQcInput::Interleaved(inter_path),
            &cfg_trunc,
            FastqQcExternalPanels::default(),
        )
        .unwrap();
        assert_eq!(rep_trunc.reads_scanned, 1_234);

        // 3. Verify cohort-qc roundtrip ingestion of .qc.tsv + .fp_sites.tsv.gz
        let kv = parse_qc_tsv(&paths1.qc_tsv).unwrap();
        for col in CANONICAL_QC_COLUMNS {
            assert!(kv.contains_key(col), "missing canonical column {col}");
        }

        let cfg_pure = FastqQcConfig {
            sample_name: "PURE_A".to_owned(),
            max_reads: 0,
            threads: 2,
            min_bq: 20,
            assay: QcAssayMode::Dna,
            wave_size: 512,
        };
        let rep_pure = scan_fastq_qc(
            &FastqQcInput::SingleEnd(pure_path),
            &cfg_pure,
            FastqQcExternalPanels::default(),
        )
        .unwrap();
        assert_eq!(rep_pure.fingerprint.status, FingerprintStatus::ConfirmedMatch);
        assert_eq!(
            rep_pure.fingerprint.top_matches[0].name,
            panel.cell_line_info(cl_a).name
        );

        let out_pure = dir.path().join("cohort_in/pure_a");
        let out_pure_copy = dir.path().join("cohort_in/pure_a_rep2");
        write_fastq_qc_outputs(&out_pure, &rep_pure, None).unwrap();
        let mut rep_pure2 = rep_pure;
        rep_pure2.sample_name = "PURE_A_REP2".to_owned();
        write_fastq_qc_outputs(&out_pure_copy, &rep_pure2, None).unwrap();

        let cohort_out = dir.path().join("cohort_out/run");
        let stats = run_cohort_qc(
            &[dir.path().join("cohort_in")],
            &cohort_out,
            &CohortQcConfig::default(),
        )
        .unwrap();
        assert_eq!(stats.num_samples, 2);
        assert_eq!(stats.num_fp_samples, 2);
        assert_eq!(stats.num_same_donor_pairs, 1);
    }

    #[test]
    fn test_interleaved_singleton_resync_determinism_and_counts() {
        let probes = builtin_kmer_qc_probes();
        let panel = builtin_depmap_panel();
        let micro_panel = crate::microbial::builtin_microbial_panel();

        // Pick 2 distinct SNP probes (REF) and 1 Mycoplasma_hyorhinis k-mer read
        let p0 = probes.snp_probes.iter().find(|p| !p.is_alt).unwrap();
        let p1 = probes
            .snp_probes
            .iter()
            .find(|p| !p.is_alt && p.snp_idx != p0.snp_idx)
            .unwrap();
        let seq0 = decode_25mer(p0.canon_kmer);
        let seq1 = decode_25mer(p1.canon_kmer);
        let q25 = vec![b'I'; 25];

        let myco_tid = micro_panel
            .taxa
            .iter()
            .position(|t| t.name == "Mycoplasma_hyorhinis")
            .unwrap() as u16;
        let myco_kms: Vec<u64> = micro_panel
            .kmers
            .iter()
            .filter(|&&e| crate::microbial::unpack_microbial_taxon(e) == myco_tid)
            .take(2)
            .map(|&e| crate::microbial::unpack_microbial_kmer(e))
            .collect();
        let mut myco_seq = decode_25mer(myco_kms[0]);
        myco_seq.push(b'N');
        myco_seq.extend_from_slice(&decode_25mer(myco_kms[1]));
        let myco_q = vec![b'I'; myco_seq.len()];

        let dir = tempfile::tempdir().unwrap();
        let clean_path = dir.path().join("clean_interleaved.fq");
        let messy_path = dir.path().join("messy_interleaved.fq");

        // Build clean stream (10 pairs of p0 + 10 pairs of p1) and messy stream (same pairs PLUS
        // an unpaired singleton carrying a Mycoplasma read right in the middle!)
        let mut clean_f = BufWriter::new(File::create(&clean_path).unwrap());
        let mut messy_f = BufWriter::new(File::create(&messy_path).unwrap());
        for i in 0..10 {
            let n1 = format!("SRR12345.{}.1", i + 1);
            let n2 = format!("SRR12345.{}.2", i + 1);
            write_fq_record(&mut clean_f, &n1, &seq0, &q25);
            write_fq_record(&mut clean_f, &n2, &seq0, &q25);
            write_fq_record(&mut messy_f, &n1, &seq0, &q25);
            write_fq_record(&mut messy_f, &n2, &seq0, &q25);
        }
        // Inject unpaired singleton mid-stream!
        write_fq_record(&mut messy_f, "SRR12345.999.1", &myco_seq, &myco_q);
        for i in 10..20 {
            let n1 = format!("SRR12345.{}/1", i + 1);
            let n2 = format!("SRR12345.{}/2", i + 1);
            write_fq_record(&mut clean_f, &n1, &seq1, &q25);
            write_fq_record(&mut clean_f, &n2, &seq1, &q25);
            write_fq_record(&mut messy_f, &n1, &seq1, &q25);
            write_fq_record(&mut messy_f, &n2, &seq1, &q25);
        }
        clean_f.flush().unwrap();
        messy_f.flush().unwrap();

        let cfg1 = FastqQcConfig {
            sample_name: "RESYNC".to_owned(),
            max_reads: 0,
            threads: 1,
            min_bq: 20,
            assay: QcAssayMode::Dna,
            wave_size: 64,
        };
        let cfg4 = FastqQcConfig {
            threads: 4,
            ..cfg1.clone()
        };

        let rep_clean = scan_fastq_qc(
            &FastqQcInput::Interleaved(clean_path),
            &cfg1,
            FastqQcExternalPanels::default(),
        )
        .unwrap();
        let rep_messy_t1 = scan_fastq_qc(
            &FastqQcInput::Interleaved(messy_path.clone()),
            &cfg1,
            FastqQcExternalPanels::default(),
        )
        .unwrap();
        let rep_messy_t4 = scan_fastq_qc(
            &FastqQcInput::Interleaved(messy_path),
            &cfg4,
            FastqQcExternalPanels::default(),
        )
        .unwrap();

        assert_eq!(rep_clean.singletons_resynced, 0);
        assert_eq!(rep_clean.reads_scanned, 20);
        assert_eq!(rep_messy_t1.singletons_resynced, 1);
        assert_eq!(rep_messy_t4.singletons_resynced, 1);
        assert_eq!(rep_messy_t1.reads_scanned, 21);
        // Every paired SNP count matches clean stream identically (re-synced immediately on pair 10!)
        assert_eq!(rep_messy_t1.site_counts, rep_clean.site_counts);
        assert_eq!(rep_messy_t1.site_counts, rep_messy_t4.site_counts);
        assert_eq!(rep_messy_t1.site_counts[p0.snp_idx as usize].depth(), 10);
        assert_eq!(rep_messy_t1.site_counts[p1.snp_idx as usize].depth(), 10);
        // Singleton's Mycoplasma read was still scanned!
        assert_eq!(rep_messy_t1.microbial.mycoplasma_reads, 1);
        assert_eq!(rep_messy_t4.microbial.mycoplasma_reads, 1);
        let _ = panel;

        // Bit-identical outputs at -t 1 vs -t 4
        let p_t1 = write_fastq_qc_outputs(&dir.path().join("t1/s"), &rep_messy_t1, None).unwrap();
        let p_t4 = write_fastq_qc_outputs(&dir.path().join("t4/s"), &rep_messy_t4, None).unwrap();
        assert_eq!(
            std::fs::read(&p_t1.qc_tsv).unwrap(),
            std::fs::read(&p_t4.qc_tsv).unwrap()
        );
        assert_eq!(
            std::fs::read(&p_t1.fp_sites_tsv_gz).unwrap(),
            std::fs::read(&p_t4.fp_sites_tsv_gz).unwrap()
        );
    }

    #[test]
    fn test_external_smaller_fp_panel_retains_builtin_2k_panel() {
        use crate::fingerprint::{CellLineGenotype, FpSnpMeta, InMemoryFingerprintPanel, OwnedCellLine};
        use crate::microbial::{
            pack_microbial_entry, MicrobialCategory, MicrobialPanelView, MicrobialTaxonInfo,
        };

        // Construct a smaller 180-SNP external panel (mimicking legacy 180-SNP `.gann` DBs)
        // alongside a custom external microbial index.
        let builtin = builtin_depmap_panel();
        assert_eq!(builtin.num_snps(), 8000);
        let snps: Vec<FpSnpMeta> = (0..180)
            .map(|i| {
                let (c, p) = builtin.snp_chrom_pos(i);
                let (r, a) = builtin.snp_ref_alt_bases(i).unwrap();
                FpSnpMeta {
                    chrom: c.to_owned(),
                    pos: p,
                    ref_base: r,
                    alt_base: a,
                    maf: builtin.snp_maf(i),
                    is_chrx: builtin.snp_is_chrx(i),
                }
            })
            .collect();
        let legacy_ext_fp = InMemoryFingerprintPanel {
            snps,
            cell_lines: vec![OwnedCellLine {
                model_id: "ACH-LEGACY".to_owned(),
                name: "LEGACY_LINE".to_owned(),
                patient_id: "PT-LEG".to_owned(),
                lineage: "Test".to_owned(),
                synonyms: String::new(),
                flags: 0,
            }],
            genotypes: vec![CellLineGenotype::HomRef; 180],
        };

        let custom_kmer = 0x0001_2345_6789_A000u64; // divisible by 32 (stride_shift=5)
        let custom_kmers = [pack_microbial_entry(custom_kmer, 0)];
        let ext_micro_view = MicrobialPanelView {
            k: 25,
            stride_shift: 5,
            taxa: vec![MicrobialTaxonInfo {
                name: "Mus_musculus".to_owned(),
                accession: "GCF_000001635".to_owned(),
                category: MicrobialCategory::CrossSpecies,
                indexed_kmers: 1000,
            }],
            kmers: &custom_kmers,
        };
        let ext_micro = MicrobialScreenIndex::new(Some(ext_micro_view), |_, _| None);

        let scanner = FastqQcScanner::new(
            FastqQcExternalPanels {
                fp_panel: Some(&legacy_ext_fp),
                microbial_index: Some(&ext_micro),
            },
            20,
        );
        // Must retain the full built-in 2,000-SNP panel (~4,094 probes) AND use external microbial
        assert!(
            scanner.mapped_snp_probes() >= 3900,
            "expected full 2k SNP probes retained, got {}",
            scanner.mapped_snp_probes()
        );
        let acc = scanner.new_accum();
        assert_eq!(acc.site_counts.len(), builtin.num_snps());
        assert_eq!(acc.microbial.taxon_reads.len(), 1);
    }

    #[test]
    fn test_audit_short_read_36bp_vector_and_gqprb_oom_leb128_guards() {
        // GR-P0-5: 36 bp short reads in FastqQcScanner (Cas9 + adapter and EGFP w/ 1 error)
        let scanner = FastqQcScanner::new(FastqQcExternalPanels::default(), 20);
        let cas9_idx = crate::vector_cassettes::BUILTIN_VECTOR_CASSETTES
            .iter()
            .position(|&(n, _, _)| n == "SpCas9_core")
            .unwrap();
        let egfp_idx = crate::vector_cassettes::BUILTIN_VECTOR_CASSETTES
            .iter()
            .position(|&(n, _, _)| n == "EGFP")
            .unwrap();
        let cas9 = crate::vector_cassettes::BUILTIN_VECTOR_CASSETTES[cas9_idx].2;
        let egfp = crate::vector_cassettes::BUILTIN_VECTOR_CASSETTES[egfp_idx].2;
        let q36 = vec![b'I'; 36];
        let adapter = b"AGATCGGAAGA";

        let mut acc1 = scanner.new_accum();
        let mut acc2 = scanner.new_accum();
        for i in 0..50 {
            let off_c = (i * 20) % (cas9.len() - 30);
            let mut r1 = Vec::with_capacity(36);
            r1.extend_from_slice(&cas9[off_c..off_c + 25]);
            r1.extend_from_slice(adapter);
            scanner.scan_pair_into(&r1, &q36, &[], &[], &mut acc1);

            let off_e = (i * 10) % (egfp.len() - 40);
            let mut r2 = egfp[off_e..off_e + 36].to_vec();
            r2[25] = if r2[25] == b'A' { b'C' } else { b'A' };
            scanner.scan_pair_into(&r2, &q36, &[], &[], &mut acc2);
        }
        assert_eq!(acc1.microbial.vector_reads[cas9_idx], 50);
        assert_eq!(acc2.microbial.vector_reads[egfp_idx], 50);

        // GR-P2-1: OOM guard on huge num_snp/num_sex & non-zero high bits at shift == 63
        let mut oom_raw = Vec::new();
        oom_raw.extend_from_slice(b"GQPRB001");
        oom_raw.extend_from_slice(&1u32.to_le_bytes());
        oom_raw.push(25);
        oom_raw.extend_from_slice(&[0, 0, 0]);
        oom_raw.extend_from_slice(&u32::MAX.to_le_bytes());
        oom_raw.extend_from_slice(&0u32.to_le_bytes());
        assert!(OwnedKmerQcProbes::from_bytes(&oom_raw).is_err());

        // 10th byte with bit 1 set (0x02 at shift == 63) overflows u64 -> must be rejected!
        let bad_leb = [0x80u8, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x80, 0x02];
        let mut pos = 0;
        assert!(read_leb128_u64(&bad_leb, &mut pos).is_err());
        // Exact u64::MAX (0x01 at shift == 63) must succeed!
        let max_leb = [0xFFu8, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0xFF, 0x01];
        let mut pos2 = 0;
        assert_eq!(read_leb128_u64(&max_leb, &mut pos2).unwrap(), u64::MAX);
    }
}
