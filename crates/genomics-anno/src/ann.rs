//! Unified zero-copy companion annotation DB reader & builders for canonical
//! **`.gann v1` (`GENANN01`)** databases plus **100% backwards-compatible reading and writing
//! of legacy Loris `.lann v1` (`LORISAN1`) AND Spurfowl `.sann v1` (`SPURAN01`)** files on disk.
//!
//! # Canonical `.gann v1` (`GENANN01`) Format
//! Built directly on [`genomics_core::container`] (`SECTION_ALIGN = 64`, 128-byte [`GannHeader`]
//! with header+section-table CRC32, per-section CRC32s, unified bitflags, lossless 8-variant
//! [`MaskedRegionKind`] discriminants, and 72-byte [`GannChromRecord`] O(1) per-chromosome slice
//! directories across all 13 optional sections):
//! 1. `StringPool`
//! 2. `Chroms` ([`GannChromRecord`])
//! 3. `GnomadSnps` ([`GnomadSnpRecord`])
//! 4. `RediSites` ([`RediSiteRecord`])
//! 5. `Hotspots` ([`HotspotRecord`])
//! 6. `PonSites` ([`PonSiteRecord`])
//! 7. `FpSnps` ([`FpSnpRecord`])
//! 8. `CellLines` ([`CellLineRecord`], `tail0 = gt_byte_offset`, `tail1 = flags`)
//! 9. `CellLineGenotypes` (2-bit packed rows, 4-byte-aligned stride)
//! 10. `MaskedRegions` ([`MaskedRegionRecord`], canonical lossless `MaskedRegionKind` codes)
//! 11. `SpliceFlanks` ([`SpliceFlankRecord`])
//! 12. `MicrobialTaxa` ([`MicrobialTaxonRecord`])
//! 13. `MicrobialKmers` (`u64` sorted packed `(canon_kmer << 14) | taxon_code`)
//! 14. `GnomadIndels` ([`GnomadIndelRecord`], optional additive 14th section; absent in 13-section `.gann v1`)
//! 15. `MsiPon` ([`MsiPonRecord`], optional additive 15th section; absent in 13/14-section `.gann v1`)
//!
//! # Reconciled On-Disk Differences Between Legacy `.lann v1` and `.sann v1`
//! 1. **Header size & CRC32 scope:**
//!    - `LORISAN1` ([`LannHeader`], 96 bytes): `header_crc32` hashes the zeroed 96-byte header
//!      **plus** the `AnnSectionEntry` table.
//!    - `SPURAN01` ([`SannHeader`], 88 bytes): `header_crc32` hashes **only** the zeroed
//!      88-byte header (not the section table).
//! 2. **Header bitflag drift:**
//!    - Shared: `1 << 0` ([`FLAG_HAS_SECTION_CRC32`]), `1 << 1` ([`FLAG_HAS_CELL_LINES`]).
//!    - `LORISAN1`: `1 << 2` = [`LANN_FLAG_HAS_SPLICE_FLANKS`], `1 << 3` = [`LANN_FLAG_HAS_MICROBIAL`].
//!    - `SPURAN01`: `1 << 2` = [`SANN_FLAG_HAS_MICROBIAL`], `1 << 3` = [`SANN_FLAG_HAS_PON`].
//!    - Use [`MmapAnn::has_splice_flanks`], [`MmapAnn::has_microbial`], and [`MmapAnn::has_pon`]
//!      to query semantics safely across both formats.
//! 3. **Section tag numbering:**
//!    - `LORISAN1` (10 legacy or 12 full sections): `4=RediSites, 5=Hotspots, 10=SpliceFlanks, 11=MicrobialTaxa, 12=MicrobialKmers`.
//!    - `SPURAN01` (11 sections): `4=Hotspots, 5=PonSites, 10=MicrobialTaxa, 11=MicrobialKmers`.
//! 4. **`CellLineRecord` tail layout (both 48 bytes):**
//!    - `LORISAN1`: `tail0 = gt_byte_offset`, `tail1 = flags`.
//!    - `SPURAN01`: `tail0 = flags`, `tail1 = _pad` (row stride = `num_fp_snps.div_ceil(4)` or inferred from byte length).
//!    - Use [`MmapAnn::cell_line_flags`] and [`MmapAnn::cell_line_genotype`] for format-safe access.
//! 5. **`MaskedRegionKind` discriminant drift:**
//!    - `LORISAN1`: `1=Imprinted, 2=Hla, 3=IgTcr, 4=ChrXClonal, 5=LowMappability`.
//!    - `SPURAN01`: `0=Hla, 1=SegDupParalog, 2=LowComplexity, 3=Imprinted, 4=Custom`.
//!    - Use [`MmapAnn::masked_region_kind`] to decode into the unified [`MaskedRegionKind`] enum.

use crate::error::{AnnoError, Result};
use bytemuck::{Pod, Zeroable};
pub use genomics_core::container::{StrRef, SECTION_ALIGN};
use genomics_core::container::{
    align_up, check_str_ref, write_section_container, ContainerReader, ReadOnlyMmap, SectionEntry,
    SectionPayload,
};
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use genomics_core::seq::{base_to_2bit, canonical_chrom_bare, decode_base_2bit};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

/// Magic header for canonical unified `.gann v1` files.
pub const GANN_MAGIC: [u8; 8] = *b"GENANN01";
/// Magic header for legacy Loris / Drongo `.lann v1` files.
pub const LANN_MAGIC: [u8; 8] = *b"LORISAN1";
/// Magic header for legacy Spurfowl `.sann v1` files.
pub const SANN_MAGIC: [u8; 8] = *b"SPURAN01";
/// Supported on-disk format version for `.gann v1`, `.lann v1`, and `.sann v1`.
pub const ANN_VERSION: u32 = 1;

/// Shared header flag: per-section CRC32 values are populated in the section table.
pub const FLAG_HAS_SECTION_CRC32: u32 = 1 << 0;
/// Shared header flag: cell-line metadata and genotype sections are populated.
pub const FLAG_HAS_CELL_LINES: u32 = 1 << 1;

/// Canonical `.gann v1` (`GENANN01`) header flag: `SpliceFlanks` section is populated.
pub const GANN_FLAG_HAS_SPLICE_FLANKS: u32 = 1 << 2;
/// Canonical `.gann v1` (`GENANN01`) header flag: `MicrobialTaxa` and `MicrobialKmers` are populated.
pub const GANN_FLAG_HAS_MICROBIAL: u32 = 1 << 3;
/// Canonical `.gann v1` (`GENANN01`) header flag: `PonSites` section is populated.
pub const GANN_FLAG_HAS_PON: u32 = 1 << 4;
/// Canonical `.gann v1` (`GENANN01`) header flag: `RediSites` section is populated.
pub const GANN_FLAG_HAS_REDI_SITES: u32 = 1 << 5;
/// Canonical `.gann v1` (`GENANN01`) header flag: `GnomadIndels` section (`tag = 14`) is populated.
pub const GANN_FLAG_HAS_GNOMAD_INDELS: u32 = 1 << 6;
/// Canonical `.gann v1` (`GENANN01`) header flag: `MsiPon` section (`tag = 15`) is populated.
pub const GANN_FLAG_HAS_MSI_PON: u32 = 1 << 7;
/// Alias for [`GANN_FLAG_HAS_MSI_PON`] (`1 << 7`).
pub const FLAG_HAS_MSI_PON: u32 = GANN_FLAG_HAS_MSI_PON;

/// `LORISAN1`-specific header flag: `SpliceFlanks` section is populated.
pub const LANN_FLAG_HAS_SPLICE_FLANKS: u32 = 1 << 2;
/// `LORISAN1`-specific header flag: `MicrobialTaxa` and `MicrobialKmers` are populated.
pub const LANN_FLAG_HAS_MICROBIAL: u32 = 1 << 3;

/// `SPURAN01`-specific header flag: `MicrobialTaxa` and `MicrobialKmers` are populated.
pub const SANN_FLAG_HAS_MICROBIAL: u32 = 1 << 2;
/// `SPURAN01`-specific header flag: `PonSites` section is populated.
pub const SANN_FLAG_HAS_PON: u32 = 1 << 3;

pub use genomics_core::types::{
    pack_microbial_entry, unpack_microbial_kmer, unpack_microbial_taxon, CellLineGenotype,
    MicrobialCategory, MICROBIAL_TAXON_BITS, MICROBIAL_TAXON_MASK, TAXON_SHARED_BACTERIA,
    TAXON_SHARED_CROSS_SPECIES, TAXON_SHARED_MYCOPLASMA, TAXON_SHARED_VIRUS,
};

/// `GnomadSnpRecord::alleles_flags`: common BAF site (usable for CNV/cnLOH/ASE).
pub const GNOMAD_FLAG_COMMON_BAF: u32 = 1 << 4;
/// `GnomadSnpRecord::alleles_flags`: population-balanced SNP across major ancestries.
pub const GNOMAD_FLAG_POP_BALANCED: u32 = 1 << 5;
/// `GnomadSnpRecord::alleles_flags`: indel anchor site (Loris).
pub const GNOMAD_FLAG_INDEL_ANCHOR: u32 = 1 << 6;

/// `FpSnpRecord::alleles_flags`: site lies on non-PAR `chrX`.
pub const FP_FLAG_CHRX: u32 = 1 << 4;
/// `FpSnpRecord::alleles_flags`: site is 3'-UTR / poly(A)-enriched (Loris).
pub const FP_FLAG_3P_ENRICHED: u32 = 1 << 5;

/// `HotspotRecord::flags`: ClinVar Pathogenic / Likely Pathogenic.
pub const HOTSPOT_FLAG_CLINVAR_PATH: u32 = 1 << 0;
/// `HotspotRecord::flags`: CancerHotspots.org recurrent somatic hotspot.
pub const HOTSPOT_FLAG_CANCER_HOTSPOT: u32 = 1 << 1;
/// `HotspotRecord::flags`: CIViC clinically actionable variant.
pub const HOTSPOT_FLAG_CIVIC: u32 = 1 << 2;
/// `HotspotRecord::flags`: Tumor suppressor gene NMD rescue hotspot.
pub const HOTSPOT_FLAG_TSG_NMD_RESCUE: u32 = 1 << 3;
/// `HotspotRecord::flags`: Indel hotspot.
pub const HOTSPOT_FLAG_INDEL: u32 = 1 << 4;
/// `HotspotRecord::flags`: User-supplied custom hotspot.
pub const HOTSPOT_FLAG_CUSTOM: u32 = 1 << 5;

/// `CellLineRecord` flags mask for annotated donor sex (`0=Unknown, 1=XX, 2=XY`).
pub const CELLLINE_SEX_MASK: u32 = 0x03;
/// Annotated cell-line sex: unknown.
pub const CELLLINE_SEX_UNKNOWN: u32 = 0;
/// Annotated cell-line sex: XX (female).
pub const CELLLINE_SEX_XX: u32 = 1;
/// Annotated cell-line sex: XY (male).
pub const CELLLINE_SEX_XY: u32 = 2;
/// Annotated cell-line flag: MSI-high.
pub const CELLLINE_FLAG_MSI_HIGH: u32 = 1 << 2;



/// Exact on-disk companion DB container format detected from the 8-byte file magic.
///
/// Prefer [`MmapAnn::format`] over [`MmapAnn::kind`] in new code and CLI `inspect-db` output
/// so canonical `.gann v1` (`GENANN01`) files are distinguished from legacy `.lann v1` / `.sann v1`.
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash)]
pub enum AnnFormat {
    /// Canonical unified `.gann v1` (`GENANN01`).
    GannV1,
    /// Legacy Loris / Drongo `.lann v1` (`LORISAN1`).
    LannV1,
    /// Legacy Spurfowl `.sann v1` (`SPURAN01`).
    SannV1,
}

impl AnnFormat {
    /// Human-readable label for logging / CLI `inspect-db`.
    #[inline]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::GannV1 => "genomics-rs .gann v1",
            Self::LannV1 => "Loris .lann v1",
            Self::SannV1 => "Spurfowl .sann v1",
        }
    }

    /// 8-byte on-disk file magic for this format.
    #[inline]
    pub const fn magic(self) -> [u8; 8] {
        match self {
            Self::GannV1 => GANN_MAGIC,
            Self::LannV1 => LANN_MAGIC,
            Self::SannV1 => SANN_MAGIC,
        }
    }

    /// Canonical filename extension (without leading dot).
    #[inline]
    pub const fn extension(self) -> &'static str {
        match self {
            Self::GannV1 => "gann",
            Self::LannV1 => "lann",
            Self::SannV1 => "sann",
        }
    }
}

/// Legacy 2-variant DB container discriminator preserved for semver backward compatibility.
///
/// For canonical `.gann v1` (`GENANN01`) files, [`MmapAnn::kind`] returns [`AnnDbKind::LannV1`]
/// (matching the `tail0 = gt_byte_offset`, `tail1 = flags` cell-line tail layout). Use
/// [`MmapAnn::format`] to distinguish all three on-disk formats ([`AnnFormat`]).
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash)]
pub enum AnnDbKind {
    /// Loris / Drongo `.lann v1` (`LORISAN1`) — also returned for `.gann v1` compatibility.
    LannV1,
    /// Spurfowl `.sann v1` (`SPURAN01`).
    SannV1,
}

impl AnnDbKind {
    /// Human-readable label for logging / CLI `inspect-db`.
    #[inline]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::LannV1 => "Loris .lann v1",
            Self::SannV1 => "Spurfowl .sann v1",
        }
    }
}

/// Section tags for canonical `.gann v1` (`GENANN01`, 13 base sections + optional additive
/// `GnomadIndels` tag `14` and `MsiPon` tag `15`).
#[repr(u32)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash)]
pub enum GannSectionTag {
    StringPool = 1,
    Chroms = 2,
    GnomadSnps = 3,
    RediSites = 4,
    Hotspots = 5,
    PonSites = 6,
    FpSnps = 7,
    CellLines = 8,
    CellLineGenotypes = 9,
    MaskedRegions = 10,
    SpliceFlanks = 11,
    MicrobialTaxa = 12,
    MicrobialKmers = 13,
    GnomadIndels = 14,
    MsiPon = 15,
}

impl GannSectionTag {
    /// Section count for original 13-section `.gann v1` containers (without `GnomadIndels` / `MsiPon`).
    pub const LEGACY_13_COUNT: usize = 13;
    /// Maximum section count in `.gann v1` containers (including optional `GnomadIndels` tag `14`
    /// and `MsiPon` tag `15`).
    pub const COUNT: usize = 15;

    /// Decode a `.gann v1` section tag (`1..=15`).
    pub const fn from_u32(v: u32) -> Option<Self> {
        match v {
            1 => Some(Self::StringPool),
            2 => Some(Self::Chroms),
            3 => Some(Self::GnomadSnps),
            4 => Some(Self::RediSites),
            5 => Some(Self::Hotspots),
            6 => Some(Self::PonSites),
            7 => Some(Self::FpSnps),
            8 => Some(Self::CellLines),
            9 => Some(Self::CellLineGenotypes),
            10 => Some(Self::MaskedRegions),
            11 => Some(Self::SpliceFlanks),
            12 => Some(Self::MicrobialTaxa),
            13 => Some(Self::MicrobialKmers),
            14 => Some(Self::GnomadIndels),
            15 => Some(Self::MsiPon),
            _ => None,
        }
    }
}

/// Section tags for `.lann v1` (`LORISAN1`, 10 legacy or 12 full sections).
#[repr(u32)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash)]
pub enum LannSectionTag {
    StringPool = 1,
    Chroms = 2,
    GnomadSnps = 3,
    RediSites = 4,
    Hotspots = 5,
    FpSnps = 6,
    CellLines = 7,
    CellLineGenotypes = 8,
    MaskedRegions = 9,
    SpliceFlanks = 10,
    MicrobialTaxa = 11,
    MicrobialKmers = 12,
}

impl LannSectionTag {
    pub const COUNT: usize = 12;
    pub const LEGACY_V1_COUNT: usize = 10;

    /// Decode a `.lann v1` section tag.
    pub const fn from_u32(v: u32) -> Option<Self> {
        match v {
            1 => Some(Self::StringPool),
            2 => Some(Self::Chroms),
            3 => Some(Self::GnomadSnps),
            4 => Some(Self::RediSites),
            5 => Some(Self::Hotspots),
            6 => Some(Self::FpSnps),
            7 => Some(Self::CellLines),
            8 => Some(Self::CellLineGenotypes),
            9 => Some(Self::MaskedRegions),
            10 => Some(Self::SpliceFlanks),
            11 => Some(Self::MicrobialTaxa),
            12 => Some(Self::MicrobialKmers),
            _ => None,
        }
    }
}

/// Section tags for `.sann v1` (`SPURAN01`, 11 sections).
#[repr(u32)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash)]
pub enum SannSectionTag {
    StringPool = 1,
    Chroms = 2,
    GnomadSnps = 3,
    Hotspots = 4,
    PonSites = 5,
    FpSnps = 6,
    CellLines = 7,
    CellLineGenotypes = 8,
    MaskedRegions = 9,
    MicrobialTaxa = 10,
    MicrobialKmers = 11,
}

impl SannSectionTag {
    pub const COUNT: usize = 11;

    /// Decode a `.sann v1` section tag.
    pub const fn from_u32(v: u32) -> Option<Self> {
        match v {
            1 => Some(Self::StringPool),
            2 => Some(Self::Chroms),
            3 => Some(Self::GnomadSnps),
            4 => Some(Self::Hotspots),
            5 => Some(Self::PonSites),
            6 => Some(Self::FpSnps),
            7 => Some(Self::CellLines),
            8 => Some(Self::CellLineGenotypes),
            9 => Some(Self::MaskedRegions),
            10 => Some(Self::MicrobialTaxa),
            11 => Some(Self::MicrobialKmers),
            _ => None,
        }
    }
}

/// 32-byte section directory entry (identical on disk for both `.lann v1` and `.sann v1`).
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct AnnSectionEntry {
    pub tag: u32,
    pub crc32: u32,
    pub byte_offset: u64,
    pub byte_len: u64,
    pub elem_count: u64,
}

/// Canonical unified `.gann v1` (`GENANN01`) file header (128 bytes).
///
/// `header_crc32` hashes this 128-byte header (with `header_crc32 = 0`) followed by
/// the complete 13-entry [`SectionEntry`] table.
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct GannHeader {
    pub magic: [u8; 8],
    pub format_version: u32,
    pub flags: u32,
    pub section_count: u32,
    pub header_crc32: u32,
    pub num_chroms: u32,
    pub num_gnomad_snps: u32,
    pub num_redi_sites: u32,
    pub num_hotspots: u32,
    pub num_pon_sites: u32,
    pub num_fp_snps: u32,
    pub num_cell_lines: u32,
    pub gt_stride_bytes: u32,
    pub num_masked_regions: u32,
    pub num_splice_flanks: u32,
    pub num_microbial_taxa: u32,
    pub microbial_k: u8,
    pub microbial_stride_shift: u8,
    pub _pad0: u16,
    pub num_microbial_kmers: u64,
    pub _reserved: [u32; 12],
}

/// Loris `.lann v1` file header (96 bytes).
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct LannHeader {
    pub magic: [u8; 8],
    pub format_version: u32,
    pub flags: u32,
    pub section_count: u16,
    pub _pad0: u16,
    pub num_chroms: u32,
    pub num_gnomad_snps: u32,
    pub num_redi_sites: u32,
    pub num_hotspots: u32,
    pub num_fp_snps: u32,
    pub num_cell_lines: u32,
    pub num_masked_regions: u32,
    pub num_splice_flanks: u32,
    pub gt_stride_bytes: u32,
    pub header_crc32: u32,
    pub num_microbial_taxa: u32,
    pub num_microbial_kmers: u32,
    /// Bits `[0..8]` = `k` (default 25), bits `[8..16]` = `stride_shift` (default 3 => stride 8).
    pub microbial_params: u32,
    pub _reserved: [u32; 6],
}

/// Spurfowl `.sann v1` file header (88 bytes).
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct SannHeader {
    pub magic: [u8; 8],
    pub format_version: u32,
    pub flags: u32,
    pub section_count: u32,
    pub num_chroms: u32,
    pub num_gnomad_snps: u32,
    pub num_hotspots: u32,
    pub num_pon_sites: u32,
    pub num_fp_snps: u32,
    pub num_cell_lines: u32,
    pub num_masked_regions: u32,
    pub num_microbial_taxa: u32,
    pub microbial_k: u8,
    pub microbial_stride_shift: u8,
    pub _pad0: u16,
    pub num_microbial_kmers: u64,
    pub header_crc32: u32,
    pub _reserved: [u32; 5],
}

/// Per-chromosome directory record in canonical `.gann v1` (72 bytes).
///
/// Provides O(1) `(offset, count)` slice indexing into every chromosome-sorted section
/// (`GnomadSnps`, `RediSites`, `Hotspots`, `PonSites`, `FpSnps`, `MaskedRegions`, `SpliceFlanks`).
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct GannChromRecord {
    pub name: StrRef,
    pub canonical_name: StrRef,
    pub gnomad_offset: u32,
    pub gnomad_count: u32,
    pub redi_offset: u32,
    pub redi_count: u32,
    pub hotspot_offset: u32,
    pub hotspot_count: u32,
    pub pon_offset: u32,
    pub pon_count: u32,
    pub fp_offset: u32,
    pub fp_count: u32,
    pub mask_offset: u32,
    pub mask_count: u32,
    pub flank_offset: u32,
    pub flank_count: u32,
}

/// Per-chromosome directory record in `.lann v1` (64 bytes).
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct LannChromRecord {
    pub name: StrRef,
    pub canonical_name: StrRef,
    pub gnomad_offset: u32,
    pub gnomad_count: u32,
    pub redi_offset: u32,
    pub redi_count: u32,
    pub hotspot_offset: u32,
    pub hotspot_count: u32,
    pub fp_offset: u32,
    pub fp_count: u32,
    pub mask_offset: u32,
    pub mask_count: u32,
    pub flank_offset: u32,
    pub flank_count: u32,
}

/// Per-chromosome record in `.sann v1` (8 bytes).
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct SannChromRecord {
    pub name: StrRef,
}

/// Compact 16-byte gnomAD biallelic SNP record (sorted by `(chrom_id, pos, alleles)`).
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct GnomadSnpRecord {
    pub chrom_id: u32,
    /// 1-based genomic coordinate.
    pub pos: u32,
    /// Popmax allele frequency (`0.0..=1.0`).
    pub af_popmax: f32,
    /// Bits `[0..2]` = ref 2-bit, `[2..4]` = alt 2-bit, `[4..]` = `GNOMAD_FLAG_*`.
    pub alleles_flags: u32,
}

impl GnomadSnpRecord {
    #[inline]
    pub const fn new(
        chrom_id: u32,
        pos: u32,
        af_popmax: f32,
        ref_2b: u8,
        alt_2b: u8,
        flags: u32,
    ) -> Self {
        Self {
            chrom_id,
            pos,
            af_popmax,
            alleles_flags: ((ref_2b as u32) & 0x03)
                | (((alt_2b as u32) & 0x03) << 2)
                | (flags & !0x0F),
        }
    }

    #[inline]
    pub const fn ref_base(&self) -> u8 {
        decode_base_2bit((self.alleles_flags & 0x03) as u8)
    }

    #[inline]
    pub const fn alt_base(&self) -> u8 {
        decode_base_2bit(((self.alleles_flags >> 2) & 0x03) as u8)
    }

    #[inline]
    pub const fn is_common_baf(&self) -> bool {
        (self.alleles_flags & GNOMAD_FLAG_COMMON_BAF) != 0
    }

    #[inline]
    pub const fn is_pop_balanced(&self) -> bool {
        (self.alleles_flags & GNOMAD_FLAG_POP_BALANCED) != 0
    }
}

/// Compact 32-byte gnomAD germline indel / MNV record (`.gann v1` section `14`, sorted by
/// `(chrom_id, pos)` in minimal normalized VCF representation).
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct GnomadIndelRecord {
    pub chrom_id: u32,
    /// 1-based genomic coordinate (minimal normalized VCF representation).
    pub pos: u32,
    pub ref_seq: StrRef,
    pub alt_seq: StrRef,
    pub af_popmax: f32,
    /// Bitflags (`GNOMAD_FLAG_COMMON_BAF`, `GNOMAD_FLAG_POP_BALANCED`, etc.).
    pub flags: u32,
}

impl GnomadIndelRecord {
    #[inline]
    pub const fn is_common_baf(&self) -> bool {
        (self.flags & GNOMAD_FLAG_COMMON_BAF) != 0
    }

    #[inline]
    pub const fn is_pop_balanced(&self) -> bool {
        (self.flags & GNOMAD_FLAG_POP_BALANCED) != 0
    }
}

/// Fixed-point Q16 probability scale (`u16::MAX = 65535.0`), giving `< 8e-6` max quantization error.
pub const MSI_PON_Q16_SCALE: f64 = 65535.0;

/// Canonical tab-separated header line for `.msipon.tsv` / `.msipon.tsv.gz` files.
pub const MSI_PON_TSV_HEADER: &str = "Chrom\tStart_1Based\tEnd_1Based\tMotif_Len\tRef_Repeats\tN_Normals\tP_Ref_Mean\tP_Ref_SD\tP_Del1_Mean\tP_Del1_SD\tP_Del2_Mean\tP_Del2_SD\tP_Del3Plus_Mean\tP_Del3Plus_SD\tP_Del3Plus_P95\tGermline_Poly_Rate";

/// Quantize a probability / standard deviation / rate in `[0.0, 1.0]` to Q16 (`0..=65535`).
///
/// Non-finite inputs return `0`; out-of-range finite values are clamped to `[0.0, 1.0]`.
#[inline]
pub fn encode_q16_prob(p: f64) -> u16 {
    if !p.is_finite() {
        return 0;
    }
    (p.clamp(0.0, 1.0) * MSI_PON_Q16_SCALE).round() as u16
}

/// Decode a Q16 (`0..=65535`) probability / standard deviation / rate back to `[0.0, 1.0]`.
#[inline]
pub fn decode_q16_prob(q: u16) -> f64 {
    (q as f64) / MSI_PON_Q16_SCALE
}

/// Compact 36-byte, 4-byte-aligned per-locus normal MSI Panel-of-Normals record
/// (`.gann v1` optional additive section `15`, sorted strictly by
/// `(chrom_id, start_1based, end_1based)`).
///
/// All continuous statistics are stored as `u16` Q16 fixed-point values in `[0, 65535]`
/// (`< 8e-6` max quantization error, zero floating-point NaN/subnormal ambiguity).
#[repr(C)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Pod, Zeroable)]
pub struct MsiPonRecord {
    /// 0-based `.gann` chromosome index.
    pub chrom_id: u32,
    /// 1-based genomic start coordinate of the microsatellite / homopolymer tract.
    pub start_1based: u32,
    /// 1-based inclusive genomic end coordinate of the tract.
    pub end_1based: u32,
    /// Number of normal samples contributing at `DP >= min_dp`.
    pub n_normals: u16,
    /// Repeat motif length (`1` = homopolymer, `2` = dinucleotide, ...).
    pub motif_len: u8,
    /// Reference repeat count `L`.
    pub ref_repeats: u8,
    /// Mean reference-length read fraction across normals (Q16).
    pub p_ref_mean_q16: u16,
    /// Standard deviation of reference-length read fraction across normals (Q16).
    pub p_ref_sd_q16: u16,
    /// Mean leftward `-1 bp` stutter fraction across normals (Q16).
    pub p_del1_mean_q16: u16,
    /// Standard deviation of leftward `-1 bp` stutter fraction across normals (Q16).
    pub p_del1_sd_q16: u16,
    /// Mean leftward `-2 bp` stutter fraction across normals (Q16).
    pub p_del2_mean_q16: u16,
    /// Standard deviation of leftward `-2 bp` stutter fraction across normals (Q16).
    pub p_del2_sd_q16: u16,
    /// Mean leftward `<= -3 bp` shift fraction across normals (Q16).
    pub p_del3p_mean_q16: u16,
    /// Standard deviation of leftward `<= -3 bp` shift fraction across normals (Q16).
    pub p_del3p_sd_q16: u16,
    /// Empirical 95th-percentile ceiling of `<= -3 bp` leftward shift across normals (Q16).
    pub p_del3p_p95_q16: u16,
    /// Cross-ancestry germline indel/polymorphism carrier fraction across normals (Q16).
    pub germline_poly_q16: u16,
}

impl MsiPonRecord {
    /// Construct a packed [`MsiPonRecord`] from a decoded [`MsiPonEntry`] and resolved `chrom_id`.
    #[inline]
    pub fn from_entry(chrom_id: u32, e: &MsiPonEntry) -> Self {
        Self {
            chrom_id,
            start_1based: e.start_1based,
            end_1based: e.end_1based,
            n_normals: e.n_normals,
            motif_len: e.motif_len,
            ref_repeats: e.ref_repeats,
            p_ref_mean_q16: encode_q16_prob(e.p_ref_mean),
            p_ref_sd_q16: encode_q16_prob(e.p_ref_sd),
            p_del1_mean_q16: encode_q16_prob(e.p_del1_mean),
            p_del1_sd_q16: encode_q16_prob(e.p_del1_sd),
            p_del2_mean_q16: encode_q16_prob(e.p_del2_mean),
            p_del2_sd_q16: encode_q16_prob(e.p_del2_sd),
            p_del3p_mean_q16: encode_q16_prob(e.p_del3p_mean),
            p_del3p_sd_q16: encode_q16_prob(e.p_del3p_sd),
            p_del3p_p95_q16: encode_q16_prob(e.p_del3p_p95),
            germline_poly_q16: encode_q16_prob(e.germline_poly_rate),
        }
    }

    /// Mean reference-length read fraction across normals in `[0.0, 1.0]`.
    #[inline]
    pub fn p_ref_mean(&self) -> f64 {
        decode_q16_prob(self.p_ref_mean_q16)
    }

    /// Standard deviation of reference-length read fraction across normals in `[0.0, 1.0]`.
    #[inline]
    pub fn p_ref_sd(&self) -> f64 {
        decode_q16_prob(self.p_ref_sd_q16)
    }

    /// Mean leftward `-1 bp` stutter fraction across normals in `[0.0, 1.0]`.
    #[inline]
    pub fn p_del1_mean(&self) -> f64 {
        decode_q16_prob(self.p_del1_mean_q16)
    }

    /// Standard deviation of leftward `-1 bp` stutter fraction across normals in `[0.0, 1.0]`.
    #[inline]
    pub fn p_del1_sd(&self) -> f64 {
        decode_q16_prob(self.p_del1_sd_q16)
    }

    /// Mean leftward `-2 bp` stutter fraction across normals in `[0.0, 1.0]`.
    #[inline]
    pub fn p_del2_mean(&self) -> f64 {
        decode_q16_prob(self.p_del2_mean_q16)
    }

    /// Standard deviation of leftward `-2 bp` stutter fraction across normals in `[0.0, 1.0]`.
    #[inline]
    pub fn p_del2_sd(&self) -> f64 {
        decode_q16_prob(self.p_del2_sd_q16)
    }

    /// Mean leftward `<= -3 bp` shift fraction across normals in `[0.0, 1.0]`.
    #[inline]
    pub fn p_del3p_mean(&self) -> f64 {
        decode_q16_prob(self.p_del3p_mean_q16)
    }

    /// Standard deviation of leftward `<= -3 bp` shift fraction across normals in `[0.0, 1.0]`.
    #[inline]
    pub fn p_del3p_sd(&self) -> f64 {
        decode_q16_prob(self.p_del3p_sd_q16)
    }

    /// Empirical 95th-percentile ceiling of `<= -3 bp` leftward shift across normals in `[0.0, 1.0]`.
    #[inline]
    pub fn p_del3p_p95(&self) -> f64 {
        decode_q16_prob(self.p_del3p_p95_q16)
    }

    /// Cross-ancestry germline indel/polymorphism carrier fraction across normals in `[0.0, 1.0]`.
    #[inline]
    pub fn germline_poly_rate(&self) -> f64 {
        decode_q16_prob(self.germline_poly_q16)
    }
}

/// Decoded per-locus normal MSI Panel-of-Normals entry used for `.msipon.tsv[.gz]` I/O,
/// `.gann v1` `build-db` ingestion, and standalone `--msi-pon` CLI overrides.
#[derive(Clone, Debug, PartialEq)]
pub struct MsiPonEntry {
    /// Chromosome name (any UCSC or Ensembl form; canonicalized automatically on build/lookup).
    pub chrom: String,
    /// 1-based genomic start coordinate of the microsatellite / homopolymer tract.
    pub start_1based: u32,
    /// 1-based inclusive genomic end coordinate of the tract.
    pub end_1based: u32,
    /// Repeat motif length (`1` = homopolymer, `2` = dinucleotide, ...).
    pub motif_len: u8,
    /// Reference repeat count `L`.
    pub ref_repeats: u8,
    /// Number of normal samples contributing at `DP >= min_dp`.
    pub n_normals: u16,
    /// Mean reference-length read fraction across normals in `[0.0, 1.0]`.
    pub p_ref_mean: f64,
    /// Standard deviation of reference-length read fraction across normals in `[0.0, 1.0]`.
    pub p_ref_sd: f64,
    /// Mean leftward `-1 bp` stutter fraction across normals in `[0.0, 1.0]`.
    pub p_del1_mean: f64,
    /// Standard deviation of leftward `-1 bp` stutter fraction across normals in `[0.0, 1.0]`.
    pub p_del1_sd: f64,
    /// Mean leftward `-2 bp` stutter fraction across normals in `[0.0, 1.0]`.
    pub p_del2_mean: f64,
    /// Standard deviation of leftward `-2 bp` stutter fraction across normals in `[0.0, 1.0]`.
    pub p_del2_sd: f64,
    /// Mean leftward `<= -3 bp` shift fraction across normals in `[0.0, 1.0]`.
    pub p_del3p_mean: f64,
    /// Standard deviation of leftward `<= -3 bp` shift fraction across normals in `[0.0, 1.0]`.
    pub p_del3p_sd: f64,
    /// Empirical 95th-percentile ceiling of `<= -3 bp` leftward shift across normals in `[0.0, 1.0]`.
    pub p_del3p_p95: f64,
    /// Cross-ancestry germline indel/polymorphism carrier fraction across normals in `[0.0, 1.0]`.
    pub germline_poly_rate: f64,
}

impl MsiPonEntry {
    /// Decode a packed [`MsiPonRecord`] into an owned [`MsiPonEntry`] with the given chrom name.
    pub fn from_record(chrom: impl Into<String>, rec: &MsiPonRecord) -> Self {
        Self {
            chrom: chrom.into(),
            start_1based: rec.start_1based,
            end_1based: rec.end_1based,
            motif_len: rec.motif_len,
            ref_repeats: rec.ref_repeats,
            n_normals: rec.n_normals,
            p_ref_mean: rec.p_ref_mean(),
            p_ref_sd: rec.p_ref_sd(),
            p_del1_mean: rec.p_del1_mean(),
            p_del1_sd: rec.p_del1_sd(),
            p_del2_mean: rec.p_del2_mean(),
            p_del2_sd: rec.p_del2_sd(),
            p_del3p_mean: rec.p_del3p_mean(),
            p_del3p_sd: rec.p_del3p_sd(),
            p_del3p_p95: rec.p_del3p_p95(),
            germline_poly_rate: rec.germline_poly_rate(),
        }
    }

    /// Pack this entry into a 36-byte [`MsiPonRecord`] for the given `chrom_id`.
    #[inline]
    pub fn to_record(&self, chrom_id: u32) -> MsiPonRecord {
        MsiPonRecord::from_entry(chrom_id, self)
    }

    fn validate(&self, ctx: &str) -> Result<()> {
        let c = self.chrom.trim();
        if c.is_empty()
            || c.starts_with('#')
            || self.chrom.bytes().any(|b| matches!(b, b'\t' | b'\n' | b'\r'))
        {
            return Err(AnnoError::InvalidAnn(format!(
                "{ctx}: invalid chromosome name {:?}",
                self.chrom
            )));
        }
        if self.start_1based == 0 || self.end_1based < self.start_1based {
            return Err(AnnoError::InvalidAnn(format!(
                "{ctx}: invalid 1-based coordinates {}..={}",
                self.start_1based, self.end_1based
            )));
        }
        if self.motif_len == 0 {
            return Err(AnnoError::InvalidAnn(format!("{ctx}: motif_len must be >= 1")));
        }
        if self.ref_repeats == 0 {
            return Err(AnnoError::InvalidAnn(format!("{ctx}: ref_repeats must be >= 1")));
        }
        let probs = [
            ("P_Ref_Mean", self.p_ref_mean),
            ("P_Ref_SD", self.p_ref_sd),
            ("P_Del1_Mean", self.p_del1_mean),
            ("P_Del1_SD", self.p_del1_sd),
            ("P_Del2_Mean", self.p_del2_mean),
            ("P_Del2_SD", self.p_del2_sd),
            ("P_Del3Plus_Mean", self.p_del3p_mean),
            ("P_Del3Plus_SD", self.p_del3p_sd),
            ("P_Del3Plus_P95", self.p_del3p_p95),
            ("Germline_Poly_Rate", self.germline_poly_rate),
        ];
        for (name, val) in probs {
            if !val.is_finite() || !(0.0..=1.0).contains(&val) {
                return Err(AnnoError::InvalidAnn(format!(
                    "{ctx}: invalid {name} value {val} (expected finite float in [0.0, 1.0])"
                )));
            }
        }
        let mean_sum = self.p_ref_mean + self.p_del1_mean + self.p_del2_mean + self.p_del3p_mean;
        if mean_sum > 1.0 + 1e-3 {
            return Err(AnnoError::InvalidAnn(format!(
                "{ctx}: mean fraction simplex sum {mean_sum:.6} exceeds 1.001"
            )));
        }
        let sds = [
            ("P_Ref_SD", self.p_ref_sd),
            ("P_Del1_SD", self.p_del1_sd),
            ("P_Del2_SD", self.p_del2_sd),
            ("P_Del3Plus_SD", self.p_del3p_sd),
        ];
        for (name, sd) in sds {
            if sd > 0.5 + 1e-3 {
                return Err(AnnoError::InvalidAnn(format!(
                    "{ctx}: {name} value {sd:.6} exceeds Popoviciu bound 0.501 for [0, 1]"
                )));
            }
        }
        Ok(())
    }
}

#[inline]
fn canon_zero(val: f64) -> f64 {
    if val == 0.0 {
        0.0
    } else {
        val
    }
}

fn parse_msi_pon_prob(raw: &str, path: &Path, line_no: usize, col_name: &str) -> Result<f64> {
    let val: f64 = raw.trim().parse().map_err(|_| {
        AnnoError::InvalidAnn(format!(
            "{}:{}: invalid {col_name} float {:?}",
            path.display(),
            line_no,
            raw.trim()
        ))
    })?;
    if !val.is_finite() || !(0.0..=1.0).contains(&val) {
        return Err(AnnoError::InvalidAnn(format!(
            "{}:{}: out-of-range or non-finite {col_name} value {val} (expected finite float in [0.0, 1.0])",
            path.display(),
            line_no
        )));
    }
    Ok(canon_zero(val))
}

/// Read a canonical MSI Panel-of-Normals table from plain `.tsv` or gzipped / BGZF `.tsv.gz`.
///
/// Expects 16 tab-separated columns matching [`MSI_PON_TSV_HEADER`], strips a leading UTF-8 BOM
/// on line 1, ignores empty and `#` comment lines, skips an optional header row starting with
/// `Chrom`, and rejects truncated rows, invalid coordinates, and non-finite or out-of-`[0, 1]`
/// probabilities cleanly without panicking.
pub fn read_msi_pon_tsv(path: &Path) -> Result<Vec<MsiPonEntry>> {
    let mut probe = File::open(path).map_err(|e| AnnoError::io_path(path, e))?;
    let mut magic = [0u8; 2];
    let n = probe
        .read(&mut magic)
        .map_err(|e| AnnoError::io_path(path, e))?;
    let is_gz = n == 2 && magic == [0x1F, 0x8B];
    drop(probe);

    let f = File::open(path).map_err(|e| AnnoError::io_path(path, e))?;
    let mut rdr: Box<dyn BufRead> = if is_gz {
        Box::new(BufReader::with_capacity(
            256 * 1024,
            MultiGzDecoder::new(BufReader::with_capacity(256 * 1024, f)),
        ))
    } else {
        Box::new(BufReader::with_capacity(256 * 1024, f))
    };

    let mut entries = Vec::new();
    let mut line = String::new();
    let mut line_no = 0usize;
    let mut seen_non_comment = false;

    while rdr
        .read_line(&mut line)
        .map_err(|e| AnnoError::io_path(path, e))?
        > 0
    {
        line_no += 1;
        let raw = line.trim_end_matches(['\r', '\n']);
        let s = if line_no == 1 {
            raw.strip_prefix('\u{feff}').unwrap_or(raw)
        } else {
            raw
        };
        let trimmed = s.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            line.clear();
            continue;
        }
        let cols: Vec<&str> = s.split('\t').collect();
        if !seen_non_comment {
            seen_non_comment = true;
            if cols.first().is_some_and(|c| c.trim().eq_ignore_ascii_case("chrom")) {
                line.clear();
                continue;
            }
        }
        if cols.len() < 16 {
            return Err(AnnoError::InvalidAnn(format!(
                "{}:{}: expected 16 tab-separated columns in MSI PoN TSV, found {}",
                path.display(),
                line_no,
                cols.len()
            )));
        }
        let chrom = cols[0].trim();
        if chrom.is_empty() {
            return Err(AnnoError::InvalidAnn(format!(
                "{}:{}: empty chromosome name",
                path.display(),
                line_no
            )));
        }
        let start_1based: u32 = cols[1].trim().parse().map_err(|_| {
            AnnoError::InvalidAnn(format!(
                "{}:{}: invalid Start_1Based {:?}",
                path.display(),
                line_no,
                cols[1].trim()
            ))
        })?;
        let end_1based: u32 = cols[2].trim().parse().map_err(|_| {
            AnnoError::InvalidAnn(format!(
                "{}:{}: invalid End_1Based {:?}",
                path.display(),
                line_no,
                cols[2].trim()
            ))
        })?;
        if start_1based == 0 || end_1based < start_1based {
            return Err(AnnoError::InvalidAnn(format!(
                "{}:{}: invalid 1-based locus coordinates {}..={}",
                path.display(),
                line_no,
                start_1based,
                end_1based
            )));
        }
        let motif_len: u8 = cols[3].trim().parse().map_err(|_| {
            AnnoError::InvalidAnn(format!(
                "{}:{}: invalid Motif_Len {:?}",
                path.display(),
                line_no,
                cols[3].trim()
            ))
        })?;
        if motif_len == 0 {
            return Err(AnnoError::InvalidAnn(format!(
                "{}:{}: Motif_Len must be >= 1",
                path.display(),
                line_no
            )));
        }
        let ref_repeats: u8 = cols[4].trim().parse().map_err(|_| {
            AnnoError::InvalidAnn(format!(
                "{}:{}: invalid Ref_Repeats {:?}",
                path.display(),
                line_no,
                cols[4].trim()
            ))
        })?;
        if ref_repeats == 0 {
            return Err(AnnoError::InvalidAnn(format!(
                "{}:{}: Ref_Repeats must be >= 1",
                path.display(),
                line_no
            )));
        }
        let n_normals_u32: u32 = cols[5].trim().parse().map_err(|_| {
            AnnoError::InvalidAnn(format!(
                "{}:{}: invalid N_Normals {:?}",
                path.display(),
                line_no,
                cols[5].trim()
            ))
        })?;
        let n_normals = n_normals_u32.min(u16::MAX as u32) as u16;

        let entry = MsiPonEntry {
            chrom: chrom.to_owned(),
            start_1based,
            end_1based,
            motif_len,
            ref_repeats,
            n_normals,
            p_ref_mean: parse_msi_pon_prob(cols[6], path, line_no, "P_Ref_Mean")?,
            p_ref_sd: parse_msi_pon_prob(cols[7], path, line_no, "P_Ref_SD")?,
            p_del1_mean: parse_msi_pon_prob(cols[8], path, line_no, "P_Del1_Mean")?,
            p_del1_sd: parse_msi_pon_prob(cols[9], path, line_no, "P_Del1_SD")?,
            p_del2_mean: parse_msi_pon_prob(cols[10], path, line_no, "P_Del2_Mean")?,
            p_del2_sd: parse_msi_pon_prob(cols[11], path, line_no, "P_Del2_SD")?,
            p_del3p_mean: parse_msi_pon_prob(cols[12], path, line_no, "P_Del3Plus_Mean")?,
            p_del3p_sd: parse_msi_pon_prob(cols[13], path, line_no, "P_Del3Plus_SD")?,
            p_del3p_p95: parse_msi_pon_prob(cols[14], path, line_no, "P_Del3Plus_P95")?,
            germline_poly_rate: parse_msi_pon_prob(cols[15], path, line_no, "Germline_Poly_Rate")?,
        };
        entry.validate(&format!("{}:{}", path.display(), line_no))?;
        entries.push(entry);
        line.clear();
    }

    Ok(entries)
}

/// Write a deterministic, canonically sorted gzipped MSI Panel-of-Normals TSV (`.msipon.tsv.gz`)
/// using [`MSI_PON_TSV_HEADER`].
///
/// Rejects entries with invalid coordinates or non-finite / out-of-`[0, 1]` probabilities before
/// touching disk.
pub fn write_msi_pon_tsv_gz(path: &Path, entries: &[MsiPonEntry]) -> Result<()> {
    for (i, e) in entries.iter().enumerate() {
        e.validate(&format!("MSI PoN entry[{i}]"))?;
    }

    let mut order: Vec<(String, usize)> = entries
        .iter()
        .enumerate()
        .map(|(i, e)| (canonical_chrom_bare(&e.chrom), i))
        .collect();
    order.sort_by(|(ca, ia), (cb, ib)| {
        let a = &entries[*ia];
        let b = &entries[*ib];
        ca.cmp(cb)
            .then_with(|| a.start_1based.cmp(&b.start_1based))
            .then_with(|| a.end_1based.cmp(&b.end_1based))
            .then_with(|| a.motif_len.cmp(&b.motif_len))
            .then_with(|| a.ref_repeats.cmp(&b.ref_repeats))
            .then_with(|| a.chrom.cmp(&b.chrom))
            .then_with(|| b.n_normals.cmp(&a.n_normals))
            .then_with(|| canon_zero(a.p_ref_mean).total_cmp(&canon_zero(b.p_ref_mean)))
            .then_with(|| canon_zero(a.p_ref_sd).total_cmp(&canon_zero(b.p_ref_sd)))
            .then_with(|| canon_zero(a.p_del1_mean).total_cmp(&canon_zero(b.p_del1_mean)))
            .then_with(|| canon_zero(a.p_del1_sd).total_cmp(&canon_zero(b.p_del1_sd)))
            .then_with(|| canon_zero(a.p_del2_mean).total_cmp(&canon_zero(b.p_del2_mean)))
            .then_with(|| canon_zero(a.p_del2_sd).total_cmp(&canon_zero(b.p_del2_sd)))
            .then_with(|| canon_zero(a.p_del3p_mean).total_cmp(&canon_zero(b.p_del3p_mean)))
            .then_with(|| canon_zero(a.p_del3p_sd).total_cmp(&canon_zero(b.p_del3p_sd)))
            .then_with(|| canon_zero(a.p_del3p_p95).total_cmp(&canon_zero(b.p_del3p_p95)))
            .then_with(|| {
                canon_zero(a.germline_poly_rate).total_cmp(&canon_zero(b.germline_poly_rate))
            })
    });

    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent).map_err(|e| AnnoError::io_path(parent, e))?;
        }
    }

    let file = File::create(path).map_err(|e| AnnoError::io_path(path, e))?;
    let mut enc = GzEncoder::new(BufWriter::with_capacity(256 * 1024, file), Compression::default());
    writeln!(enc, "{MSI_PON_TSV_HEADER}").map_err(|e| AnnoError::io_path(path, e))?;

    for (_, idx) in order {
        let e = &entries[idx];
        writeln!(
            enc,
            "{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}",
            e.chrom.trim(),
            e.start_1based,
            e.end_1based,
            e.motif_len,
            e.ref_repeats,
            e.n_normals,
            canon_zero(e.p_ref_mean),
            canon_zero(e.p_ref_sd),
            canon_zero(e.p_del1_mean),
            canon_zero(e.p_del1_sd),
            canon_zero(e.p_del2_mean),
            canon_zero(e.p_del2_sd),
            canon_zero(e.p_del3p_mean),
            canon_zero(e.p_del3p_sd),
            canon_zero(e.p_del3p_p95),
            canon_zero(e.germline_poly_rate),
        )
        .map_err(|e| AnnoError::io_path(path, e))?;
    }

    let mut bw = enc.finish().map_err(|e| AnnoError::io_path(path, e))?;
    bw.flush().map_err(|e| AnnoError::io_path(path, e))?;
    Ok(())
}

/// Trim a VCF variant `(pos_1based, ref_seq, alt_seq)` to minimal normalized representation
/// (right-trim matching suffix down to >= 1 bp, then left-trim matching prefix down to >= 1 bp
/// while advancing `pos`). Returns `None` if either allele is empty or they are equal.
#[inline]
pub fn normalize_vcf_allele<'a>(
    mut pos: u32,
    mut ref_seq: &'a [u8],
    mut alt_seq: &'a [u8],
) -> Option<(u32, &'a [u8], &'a [u8])> {
    if ref_seq.is_empty() || alt_seq.is_empty() {
        return None;
    }
    while ref_seq.len() > 1
        && alt_seq.len() > 1
        && ref_seq[ref_seq.len() - 1].eq_ignore_ascii_case(&alt_seq[alt_seq.len() - 1])
    {
        ref_seq = &ref_seq[..ref_seq.len() - 1];
        alt_seq = &alt_seq[..alt_seq.len() - 1];
    }
    while ref_seq.len() > 1
        && alt_seq.len() > 1
        && ref_seq[0].eq_ignore_ascii_case(&alt_seq[0])
    {
        ref_seq = &ref_seq[1..];
        alt_seq = &alt_seq[1..];
        pos = pos.checked_add(1)?;
    }
    if ref_seq.eq_ignore_ascii_case(alt_seq) {
        return None;
    }
    Some((pos, ref_seq, alt_seq))
}

/// Compact 12-byte REDIportal RNA-editing site record (`.lann v1`, sorted by `(chrom_id, pos)`).
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct RediSiteRecord {
    pub chrom_id: u32,
    /// 1-based genomic coordinate.
    pub pos: u32,
    /// Bits `[0..2]` = ref 2-bit, `[2..4]` = alt 2-bit, `[4..6]` = strand (0=unk,1=+,2=-), bit 6 = Alu.
    pub edit_flags: u32,
}

impl RediSiteRecord {
    pub const STRAND_UNKNOWN: u32 = 0;
    pub const STRAND_POS: u32 = 1;
    pub const STRAND_NEG: u32 = 2;
    pub const FLAG_ALU: u32 = 1 << 6;

    #[inline]
    pub const fn new(
        chrom_id: u32,
        pos: u32,
        ref_2b: u8,
        alt_2b: u8,
        strand_code: u32,
        is_alu: bool,
    ) -> Self {
        let f = ((ref_2b as u32) & 0x03)
            | (((alt_2b as u32) & 0x03) << 2)
            | ((strand_code & 0x03) << 4)
            | (if is_alu { Self::FLAG_ALU } else { 0 });
        Self {
            chrom_id,
            pos,
            edit_flags: f,
        }
    }

    #[inline]
    pub const fn ref_base(&self) -> u8 {
        decode_base_2bit((self.edit_flags & 0x03) as u8)
    }

    #[inline]
    pub const fn alt_base(&self) -> u8 {
        decode_base_2bit(((self.edit_flags >> 2) & 0x03) as u8)
    }

    #[inline]
    pub const fn strand_code(&self) -> u32 {
        (self.edit_flags >> 4) & 0x03
    }

    #[inline]
    pub const fn is_alu(&self) -> bool {
        (self.edit_flags & Self::FLAG_ALU) != 0
    }
}

/// Curated hotspot / pathogenic variant record (48 bytes, identical in `.lann v1` and `.sann v1`).
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct HotspotRecord {
    pub chrom_id: u32,
    pub pos: u32,
    pub ref_seq: StrRef,
    pub alt_seq: StrRef,
    pub gene_name: StrRef,
    pub label: StrRef,
    pub flags: u32,
    pub _pad: u32,
}

/// Panel-of-Normals (PoN) recurrent artifact record (32 bytes, `.sann v1`).
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct PonSiteRecord {
    pub chrom_id: u32,
    pub pos: u32,
    pub ref_seq: StrRef,
    pub alt_seq: StrRef,
    pub pon_count: u32,
    pub _pad: u32,
}

/// Fingerprinting SNP record (16 bytes, identical in `.lann v1` and `.sann v1`).
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct FpSnpRecord {
    pub chrom_id: u32,
    pub pos: u32,
    pub maf: f32,
    /// Bits `[0..2]` = ref 2-bit, `[2..4]` = alt 2-bit, `[4..]` = `FP_FLAG_*`.
    pub alleles_flags: u32,
}

impl FpSnpRecord {
    #[inline]
    pub const fn new(
        chrom_id: u32,
        pos: u32,
        maf: f32,
        ref_2b: u8,
        alt_2b: u8,
        flags: u32,
    ) -> Self {
        Self {
            chrom_id,
            pos,
            maf,
            alleles_flags: ((ref_2b as u32) & 0x03)
                | (((alt_2b as u32) & 0x03) << 2)
                | (flags & !0x0F),
        }
    }

    #[inline]
    pub const fn ref_base(&self) -> u8 {
        decode_base_2bit((self.alleles_flags & 0x03) as u8)
    }

    #[inline]
    pub const fn alt_base(&self) -> u8 {
        decode_base_2bit(((self.alleles_flags >> 2) & 0x03) as u8)
    }

    #[inline]
    pub const fn is_chrx(&self) -> bool {
        (self.alleles_flags & FP_FLAG_CHRX) != 0
    }
}



/// Reference cell-line metadata record (48 bytes).
///
/// Note the tail field layout difference between formats:
/// - In `.lann v1`: `tail0 = gt_byte_offset`, `tail1 = flags`.
/// - In `.sann v1`: `tail0 = flags`, `tail1 = _pad` (0).
///
/// Use [`CellLineRecord::new_lann`] / [`CellLineRecord::new_sann`] when building and
/// [`MmapAnn::cell_line_flags`] / [`MmapAnn::cell_line_genotype`] when reading.
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct CellLineRecord {
    pub model_id: StrRef,
    pub name: StrRef,
    pub patient_id: StrRef,
    pub lineage: StrRef,
    pub synonyms: StrRef,
    /// `gt_byte_offset` in `.lann v1`; `flags` in `.sann v1`.
    pub tail0: u32,
    /// `flags` in `.lann v1`; `_pad` (0) in `.sann v1`.
    pub tail1: u32,
}

impl CellLineRecord {
    /// Construct a canonical `.gann v1` cell-line record (`tail0 = gt_byte_offset`, `tail1 = flags`).
    #[inline]
    pub const fn new_gann(
        model_id: StrRef,
        name: StrRef,
        patient_id: StrRef,
        lineage: StrRef,
        synonyms: StrRef,
        gt_byte_offset: u32,
        flags: u32,
    ) -> Self {
        Self {
            model_id,
            name,
            patient_id,
            lineage,
            synonyms,
            tail0: gt_byte_offset,
            tail1: flags,
        }
    }

    /// Construct a `.lann v1` cell-line record (`tail0 = gt_byte_offset`, `tail1 = flags`).
    #[inline]
    pub const fn new_lann(
        model_id: StrRef,
        name: StrRef,
        patient_id: StrRef,
        lineage: StrRef,
        synonyms: StrRef,
        gt_byte_offset: u32,
        flags: u32,
    ) -> Self {
        Self {
            model_id,
            name,
            patient_id,
            lineage,
            synonyms,
            tail0: gt_byte_offset,
            tail1: flags,
        }
    }

    /// Construct a `.sann v1` cell-line record (`tail0 = flags`, `tail1 = 0`).
    #[inline]
    pub const fn new_sann(
        model_id: StrRef,
        name: StrRef,
        patient_id: StrRef,
        lineage: StrRef,
        synonyms: StrRef,
        flags: u32,
    ) -> Self {
        Self {
            model_id,
            name,
            patient_id,
            lineage,
            synonyms,
            tail0: flags,
            tail1: 0,
        }
    }

    /// Format-aware flags accessor (legacy 2-variant [`AnnDbKind`]).
    #[inline]
    pub const fn flags_for(&self, kind: AnnDbKind) -> u32 {
        match kind {
            AnnDbKind::LannV1 => self.tail1,
            AnnDbKind::SannV1 => self.tail0,
        }
    }

    /// Format-aware flags accessor for all three formats ([`AnnFormat`]).
    #[inline]
    pub const fn flags_for_format(&self, format: AnnFormat) -> u32 {
        match format {
            AnnFormat::GannV1 | AnnFormat::LannV1 => self.tail1,
            AnnFormat::SannV1 => self.tail0,
        }
    }

    /// Genotype byte offset (`tail0`) for `.gann v1` and `.lann v1`.
    #[inline]
    pub const fn gt_byte_offset(&self) -> u32 {
        self.tail0
    }

    /// `.lann v1` genotype byte offset (`tail0`).
    #[inline]
    pub const fn lann_gt_byte_offset(&self) -> u32 {
        self.tail0
    }
}

/// Unified semantic category for masked / problematic genomic regions across `.lann v1` and `.sann v1`.
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash)]
pub enum MaskedRegionKind {
    Imprinted,
    Hla,
    IgTcr,
    ChrXClonal,
    LowMappability,
    SegDupParalog,
    LowComplexity,
    Custom,
}

impl MaskedRegionKind {
    /// Decode a canonical `.gann v1` lossless `MaskedRegionRecord::kind` discriminant (`0..=7`).
    ///
    /// Mapping: `1=Imprinted, 2=Hla, 3=IgTcr, 4=ChrXClonal, 5=LowMappability,
    /// 6=SegDupParalog, 7=LowComplexity, 0|_=Custom`.
    #[inline]
    pub const fn from_gann_u32(v: u32) -> Self {
        match v {
            1 => Self::Imprinted,
            2 => Self::Hla,
            3 => Self::IgTcr,
            4 => Self::ChrXClonal,
            5 => Self::LowMappability,
            6 => Self::SegDupParalog,
            7 => Self::LowComplexity,
            _ => Self::Custom,
        }
    }

    /// Encode to a canonical `.gann v1` lossless `MaskedRegionRecord::kind` discriminant (`0..=7`).
    #[inline]
    pub const fn to_gann_u32(self) -> u32 {
        match self {
            Self::Custom => 0,
            Self::Imprinted => 1,
            Self::Hla => 2,
            Self::IgTcr => 3,
            Self::ChrXClonal => 4,
            Self::LowMappability => 5,
            Self::SegDupParalog => 6,
            Self::LowComplexity => 7,
        }
    }

    /// Parse a free-text BED/TSV label into a [`MaskedRegionKind`].
    pub fn parse_label(s: &str) -> Self {
        let lower = s.trim().to_ascii_lowercase();
        if lower.contains("imprint") {
            Self::Imprinted
        } else if lower.contains("hla") || lower.contains("mhc") {
            Self::Hla
        } else if lower.contains("ig") || lower.contains("tcr") {
            Self::IgTcr
        } else if lower.contains("chrx") {
            Self::ChrXClonal
        } else if lower.contains("segdup") || lower.contains("paralog") {
            Self::SegDupParalog
        } else if lower.contains("lowcomp") || lower.contains("low_comp") || lower.contains("complexity")
        {
            Self::LowComplexity
        } else if lower.contains("mappab") || lower.contains("blacklist") || lower.contains("lowmap")
        {
            Self::LowMappability
        } else {
            Self::Custom
        }
    }

    /// Decode a `.lann v1` `MaskedRegionRecord::kind` discriminant (`1..=5`).
    #[inline]
    pub const fn from_lann_u32(v: u32) -> Self {
        match v {
            1 => Self::Imprinted,
            2 => Self::Hla,
            3 => Self::IgTcr,
            4 => Self::ChrXClonal,
            5 => Self::LowMappability,
            _ => Self::Custom,
        }
    }

    /// Encode to a `.lann v1` `MaskedRegionRecord::kind` discriminant (`1..=5`).
    #[inline]
    pub const fn to_lann_u32(self) -> u32 {
        match self {
            Self::Imprinted => 1,
            Self::Hla => 2,
            Self::IgTcr => 3,
            Self::ChrXClonal => 4,
            Self::LowMappability | Self::SegDupParalog | Self::LowComplexity | Self::Custom => 5,
        }
    }

    /// Decode a `.sann v1` `MaskedRegionRecord::kind` discriminant (`0..=4`).
    #[inline]
    pub const fn from_sann_u32(v: u32) -> Self {
        match v {
            0 => Self::Hla,
            1 => Self::SegDupParalog,
            2 => Self::LowComplexity,
            3 => Self::Imprinted,
            _ => Self::Custom,
        }
    }

    /// Encode to a `.sann v1` `MaskedRegionRecord::kind` discriminant (`0..=4`).
    #[inline]
    pub const fn to_sann_u32(self) -> u32 {
        match self {
            Self::Hla => 0,
            Self::SegDupParalog => 1,
            Self::LowComplexity | Self::LowMappability => 2,
            Self::Imprinted => 3,
            Self::IgTcr | Self::ChrXClonal | Self::Custom => 4,
        }
    }
}

/// Masked / problematic genomic interval record (24 bytes, identical struct in `.lann` & `.sann`).
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct MaskedRegionRecord {
    pub chrom_id: u32,
    /// 1-based inclusive start.
    pub start: u32,
    /// 1-based inclusive end.
    pub end: u32,
    /// Format-specific discriminant; decode via [`MmapAnn::masked_region_kind`].
    pub kind: u32,
    pub label: StrRef,
}

/// Optional `±20 bp` canonical intronic splice flank (`.lann v1`, 24 bytes).
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct SpliceFlankRecord {
    pub chrom_id: u32,
    /// 1-based genomic coordinate of the first intronic base (`+1` donor or `-1` acceptor).
    pub intron_pos: u32,
    /// Packed 2-bit sequence of up to 20 intronic bases (40 bits, LSB-first, outward sense strand).
    pub seq_2bit: u64,
    /// Bits `[0..8]` = length (`0..=20`), bit `8` = `is_pos_strand`, bit `9` = `is_donor`.
    pub meta: u32,
    pub _pad: u32,
}

impl SpliceFlankRecord {
    pub const FLAG_POS_STRAND: u32 = 1 << 8;
    pub const FLAG_IS_DONOR: u32 = 1 << 9;

    /// Pack up to 20 outward transcript-sense intronic bases (`>= 10` clean ACGT bases required).
    pub fn new(
        chrom_id: u32,
        intron_pos: u32,
        is_pos_strand: bool,
        is_donor: bool,
        outward_sense_seq: &[u8],
    ) -> Option<Self> {
        let len = outward_sense_seq.len().min(20);
        if len < 10 {
            return None;
        }
        let mut seq_2bit = 0u64;
        for (i, &b) in outward_sense_seq.iter().take(len).enumerate() {
            let code = base_to_2bit(b);
            if code >= 4 {
                return None;
            }
            seq_2bit |= (code as u64) << (2 * i);
        }
        let meta = (len as u32)
            | if is_pos_strand { Self::FLAG_POS_STRAND } else { 0 }
            | if is_donor { Self::FLAG_IS_DONOR } else { 0 };
        Some(Self {
            chrom_id,
            intron_pos,
            seq_2bit,
            meta,
            _pad: 0,
        })
    }

    #[inline]
    pub const fn seq_len(&self) -> usize {
        (self.meta & 0xFF) as usize
    }

    #[inline]
    pub const fn is_pos_strand(&self) -> bool {
        (self.meta & Self::FLAG_POS_STRAND) != 0
    }

    #[inline]
    pub const fn is_donor(&self) -> bool {
        (self.meta & Self::FLAG_IS_DONOR) != 0
    }

    /// Decode the outward sense-strand intronic sequence (`<= 20` bases).
    pub fn decode_outward_seq(&self) -> Vec<u8> {
        let len = self.seq_len().min(20);
        let mut out = Vec::with_capacity(len);
        for i in 0..len {
            out.push(decode_base_2bit(((self.seq_2bit >> (2 * i)) & 0x03) as u8));
        }
        out
    }
}

/// Microbial, viral, or cross-species contamination panel taxon record (24 bytes).
#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct MicrobialTaxonRecord {
    pub name: StrRef,
    pub accession: StrRef,
    pub category: u32,
    pub indexed_kmers: u32,
}

const _: () = assert!(std::mem::size_of::<GannHeader>() == 128);
const _: () = assert!(std::mem::size_of::<LannHeader>() == 96);
const _: () = assert!(std::mem::size_of::<SannHeader>() == 88);
const _: () = assert!(std::mem::size_of::<AnnSectionEntry>() == 32);
const _: () = assert!(std::mem::size_of::<GannChromRecord>() == 72);
const _: () = assert!(std::mem::size_of::<LannChromRecord>() == 64);
const _: () = assert!(std::mem::size_of::<SannChromRecord>() == 8);
const _: () = assert!(std::mem::size_of::<GnomadSnpRecord>() == 16);
const _: () = assert!(std::mem::size_of::<GnomadIndelRecord>() == 32);
const _: () = assert!(std::mem::size_of::<MsiPonRecord>() == 36);
const _: () = assert!(std::mem::align_of::<MsiPonRecord>() == 4);
const _: () = assert!(std::mem::size_of::<RediSiteRecord>() == 12);
const _: () = assert!(std::mem::size_of::<HotspotRecord>() == 48);
const _: () = assert!(std::mem::size_of::<PonSiteRecord>() == 32);
const _: () = assert!(std::mem::size_of::<FpSnpRecord>() == 16);
const _: () = assert!(std::mem::size_of::<CellLineRecord>() == 48);
const _: () = assert!(std::mem::size_of::<MaskedRegionRecord>() == 24);
const _: () = assert!(std::mem::size_of::<SpliceFlankRecord>() == 24);
const _: () = assert!(std::mem::size_of::<MicrobialTaxonRecord>() == 24);

/// Compute the canonical `.gann v1` header CRC32 (`GannHeader` with `header_crc32=0` followed by
/// the [`SectionEntry`] table).
pub fn compute_gann_header_crc32(hdr: &GannHeader, table: &[SectionEntry]) -> u32 {
    let mut hdr_zero = *hdr;
    hdr_zero.header_crc32 = 0;
    let mut h = crc32fast::Hasher::new();
    h.update(bytemuck::bytes_of(&hdr_zero));
    h.update(bytemuck::cast_slice(table));
    h.finalize()
}

/// Compute the `.lann v1` header CRC32 (`header` with `header_crc32=0` followed by section table).
pub fn compute_lann_header_crc32(hdr: &LannHeader, table: &[AnnSectionEntry]) -> u32 {
    let mut hdr_zero = *hdr;
    hdr_zero.header_crc32 = 0;
    let mut h = crc32fast::Hasher::new();
    h.update(bytemuck::bytes_of(&hdr_zero));
    h.update(bytemuck::cast_slice(table));
    h.finalize()
}

/// Compute the `.sann v1` header CRC32 (`header` only, with `header_crc32=0`).
pub fn compute_sann_header_crc32(hdr: &SannHeader) -> u32 {
    let mut hdr_zero = *hdr;
    hdr_zero.header_crc32 = 0;
    crc32fast::hash(bytemuck::bytes_of(&hdr_zero))
}

/// Summary metadata produced by [`MmapAnn::summary`].
#[derive(Clone, Debug)]
pub struct AnnSummary {
    pub kind: AnnDbKind,
    pub file_size_bytes: usize,
    pub raw_flags: u32,
    pub num_chroms: usize,
    pub num_gnomad_snps: usize,
    pub num_gnomad_indels: usize,
    pub num_redi_sites: usize,
    pub num_hotspots: usize,
    pub num_pon_sites: usize,
    pub num_fp_snps: usize,
    pub num_cell_lines: usize,
    pub num_masked_regions: usize,
    pub num_splice_flanks: usize,
    pub num_microbial_taxa: usize,
    pub num_microbial_kmers: usize,
    pub num_msi_pon_loci: usize,
    pub microbial_k: usize,
    pub microbial_stride_shift: u8,
}

impl std::fmt::Display for AnnSummary {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        writeln!(f, "Format: {} ({} bytes)", self.kind.as_str(), self.file_size_bytes)?;
        writeln!(f, "Chroms: {}", self.num_chroms)?;
        writeln!(f, "gnomAD SNPs: {}", self.num_gnomad_snps)?;
        writeln!(f, "gnomAD Indels: {}", self.num_gnomad_indels)?;
        writeln!(f, "REDIportal sites: {}", self.num_redi_sites)?;
        writeln!(f, "Hotspots: {}", self.num_hotspots)?;
        writeln!(f, "PoN sites: {}", self.num_pon_sites)?;
        writeln!(f, "FP SNPs: {}", self.num_fp_snps)?;
        writeln!(f, "Cell lines: {}", self.num_cell_lines)?;
        writeln!(f, "Masked regions: {}", self.num_masked_regions)?;
        writeln!(f, "Splice flanks: {}", self.num_splice_flanks)?;
        writeln!(
            f,
            "Microbial: {} taxa / {} k-mers (k={}, stride_shift={})",
            self.num_microbial_taxa,
            self.num_microbial_kmers,
            self.microbial_k,
            self.microbial_stride_shift
        )?;
        write!(f, "MSI PoN loci: {}", self.num_msi_pon_loci)
    }
}

enum AnnBacking {
    Raw(ReadOnlyMmap),
    Gann(ContainerReader<GannHeader>),
}

impl AnnBacking {
    #[inline]
    fn as_bytes(&self) -> &[u8] {
        match self {
            Self::Raw(m) => m.as_bytes(),
            Self::Gann(c) => c.as_bytes(),
        }
    }

    #[inline]
    fn len(&self) -> usize {
        match self {
            Self::Raw(m) => m.len(),
            Self::Gann(c) => c.file_size_bytes(),
        }
    }
}

/// Zero-copy unified mmap reader supporting canonical **`.gann v1` (`GENANN01`)** as well as
/// legacy Loris `.lann v1` (`LORISAN1`) and Spurfowl `.sann v1` (`SPURAN01`) companion DBs
/// without any `unsafe` code in this crate.
pub struct MmapAnn {
    backing: AnnBacking,
    format: AnnFormat,
    kind: AnnDbKind,
    raw_flags: u32,
    header_crc32: u32,
    sections_all: Vec<AnnSectionEntry>,
    sec_string_pool: AnnSectionEntry,
    sec_chroms: AnnSectionEntry,
    sec_gnomad: AnnSectionEntry,
    sec_gnomad_indels: AnnSectionEntry,
    sec_redi: AnnSectionEntry,
    sec_hotspots: AnnSectionEntry,
    sec_pon: AnnSectionEntry,
    sec_fp_snps: AnnSectionEntry,
    sec_cell_lines: AnnSectionEntry,
    sec_cell_line_gts: AnnSectionEntry,
    sec_masked_regions: AnnSectionEntry,
    sec_splice_flanks: AnnSectionEntry,
    sec_microbial_taxa: AnnSectionEntry,
    sec_microbial_kmers: AnnSectionEntry,
    sec_msi_pon: AnnSectionEntry,
    gt_stride_bytes: usize,
    microbial_k: usize,
    microbial_stride_shift: u8,
    chrom_names: Vec<String>,
    chrom_canonical: Vec<String>,
    chrom_canon_to_id: FxHashMap<String, u32>,
}

impl MmapAnn {
    /// Open and validate a `.gann v1` (`GENANN01`), `.lann v1` (`LORISAN1`), or `.sann v1`
    /// (`SPURAN01`) file on disk.
    ///
    /// Automatically detects the magic header, verifies the format-specific header CRC32,
    /// validates every section offset/alignment/length, and pre-caches chromosome names.
    pub fn open(path: &Path) -> Result<Self> {
        let mut magic = [0u8; 8];
        {
            let mut f = File::open(path).map_err(|e| AnnoError::io_path(path, e))?;
            let n = f.read(&mut magic).map_err(|e| AnnoError::io_path(path, e))?;
            if n < 8 {
                return Err(AnnoError::InvalidAnn(
                    "truncated annotation DB header".to_owned(),
                ));
            }
        }
        if magic == GANN_MAGIC {
            Self::open_gann(path)
        } else if magic == LANN_MAGIC {
            let mmap = ReadOnlyMmap::open(path)?;
            Self::open_lann(mmap)
        } else if magic == SANN_MAGIC {
            let mmap = ReadOnlyMmap::open(path)?;
            Self::open_sann(mmap)
        } else {
            Err(AnnoError::InvalidAnn(format!(
                "unrecognized DB magic {magic:?} (expected GENANN01, LORISAN1, or SPURAN01)"
            )))
        }
    }

    fn open_gann(path: &Path) -> Result<Self> {
        let reader = ContainerReader::<GannHeader>::open_with_sections(
            path,
            |hdr| {
                if hdr.magic != GANN_MAGIC {
                    return Err(genomics_core::CoreError::InvalidContainer(format!(
                        "unexpected .gann magic {:?}",
                        hdr.magic
                    )));
                }
                if hdr.format_version != ANN_VERSION {
                    return Err(genomics_core::CoreError::InvalidContainer(format!(
                        "unsupported .gann version {} (expected {ANN_VERSION})",
                        hdr.format_version
                    )));
                }
                let sec_count = hdr.section_count as usize;
                if !(GannSectionTag::LEGACY_13_COUNT..=GannSectionTag::COUNT).contains(&sec_count) {
                    return Err(genomics_core::CoreError::InvalidContainer(format!(
                        "unexpected .gann section_count {sec_count} (expected {}..={})",
                        GannSectionTag::LEGACY_13_COUNT,
                        GannSectionTag::COUNT
                    )));
                }
                // Defer per-section CRC32 hashing to parallel `verify_section_crcs()` so
                // `MmapAnn::open` stays lazy and consistent with `.lann` / `.sann`.
                Ok((sec_count, false))
            },
            |hdr, table| {
                let expected = compute_gann_header_crc32(hdr, table);
                if expected != hdr.header_crc32 {
                    return Err(genomics_core::CoreError::InvalidContainer(format!(
                        ".gann header CRC32 mismatch: expected {:#010x}, got {:#010x}",
                        hdr.header_crc32, expected
                    )));
                }
                Ok(())
            },
        )
        .map_err(|e| match e {
            genomics_core::CoreError::Io(io) => AnnoError::Io(io),
            genomics_core::CoreError::IoPath { path, source } => AnnoError::IoPath { path, source },
            other => AnnoError::InvalidAnn(other.to_string()),
        })?;

        let header = *reader.header();
        let to_ann_entry = |e: SectionEntry| AnnSectionEntry {
            tag: e.tag,
            crc32: e.crc32,
            byte_offset: e.byte_offset,
            byte_len: e.byte_len,
            elem_count: e.elem_count,
        };
        let get = |tag: GannSectionTag| {
            reader
                .section_entry(tag as u32)
                .map(to_ann_entry)
                .unwrap_or_else(AnnSectionEntry::zeroed)
        };
        let sections_all: Vec<AnnSectionEntry> =
            reader.entries().iter().copied().map(to_ann_entry).collect();

        let sec_string_pool = get(GannSectionTag::StringPool);
        let sec_chroms = get(GannSectionTag::Chroms);
        let sec_gnomad = get(GannSectionTag::GnomadSnps);
        let sec_gnomad_indels = get(GannSectionTag::GnomadIndels);
        let sec_redi = get(GannSectionTag::RediSites);
        let sec_hotspots = get(GannSectionTag::Hotspots);
        let sec_pon = get(GannSectionTag::PonSites);
        let sec_fp_snps = get(GannSectionTag::FpSnps);
        let sec_cell_lines = get(GannSectionTag::CellLines);
        let sec_gts = get(GannSectionTag::CellLineGenotypes);
        let sec_masked_regions = get(GannSectionTag::MaskedRegions);
        let sec_splice_flanks = get(GannSectionTag::SpliceFlanks);
        let sec_microbial_taxa = get(GannSectionTag::MicrobialTaxa);
        let sec_microbial_kmers = get(GannSectionTag::MicrobialKmers);
        let sec_msi_pon = get(GannSectionTag::MsiPon);

        let n_cl = header.num_cell_lines as usize;
        let min_stride = (header.num_fp_snps as usize).div_ceil(4);
        let gt_stride = if header.gt_stride_bytes > 0 {
            header.gt_stride_bytes as usize
        } else if n_cl > 0
            && sec_gts.byte_len > 0
            && (sec_gts.byte_len as usize).is_multiple_of(n_cl)
        {
            ((sec_gts.byte_len as usize) / n_cl).max(min_stride)
        } else {
            min_stride
        };

        let mut ann = Self {
            backing: AnnBacking::Gann(reader),
            format: AnnFormat::GannV1,
            kind: AnnDbKind::LannV1,
            raw_flags: header.flags,
            header_crc32: header.header_crc32,
            sections_all,
            sec_string_pool,
            sec_chroms,
            sec_gnomad,
            sec_gnomad_indels,
            sec_redi,
            sec_hotspots,
            sec_pon,
            sec_fp_snps,
            sec_cell_lines,
            sec_cell_line_gts: sec_gts,
            sec_masked_regions,
            sec_splice_flanks,
            sec_microbial_taxa,
            sec_microbial_kmers,
            sec_msi_pon,
            gt_stride_bytes: gt_stride,
            microbial_k: if header.microbial_k == 0 {
                25
            } else {
                header.microbial_k as usize
            },
            microbial_stride_shift: header.microbial_stride_shift,
            chrom_names: Vec::new(),
            chrom_canonical: Vec::new(),
            chrom_canon_to_id: FxHashMap::default(),
        };

        check_section_layout::<GannChromRecord>(ann.sec_chroms, ".gann Chroms")?;
        check_section_layout::<GnomadSnpRecord>(ann.sec_gnomad, ".gann GnomadSnps")?;
        check_section_layout::<GnomadIndelRecord>(ann.sec_gnomad_indels, ".gann GnomadIndels")?;
        check_section_layout::<RediSiteRecord>(ann.sec_redi, ".gann RediSites")?;
        check_section_layout::<HotspotRecord>(ann.sec_hotspots, ".gann Hotspots")?;
        check_section_layout::<PonSiteRecord>(ann.sec_pon, ".gann PonSites")?;
        check_section_layout::<FpSnpRecord>(ann.sec_fp_snps, ".gann FpSnps")?;
        check_section_layout::<CellLineRecord>(ann.sec_cell_lines, ".gann CellLines")?;
        check_section_layout::<MaskedRegionRecord>(ann.sec_masked_regions, ".gann MaskedRegions")?;
        check_section_layout::<SpliceFlankRecord>(ann.sec_splice_flanks, ".gann SpliceFlanks")?;
        check_section_layout::<MicrobialTaxonRecord>(
            ann.sec_microbial_taxa,
            ".gann MicrobialTaxa",
        )?;
        check_section_layout::<u64>(ann.sec_microbial_kmers, ".gann MicrobialKmers")?;
        check_section_layout::<MsiPonRecord>(ann.sec_msi_pon, ".gann MsiPon")?;

        // Validate every GannChromRecord slice bound so O(1) chrom indexing cannot panic.
        let gnomad_len = ann.gnomad_snps().len();
        let redi_len = ann.redi_sites().len();
        let hotspot_len = ann.hotspots().len();
        let pon_len = ann.pon_sites().len();
        let fp_len = ann.fp_snps().len();
        let mask_len = ann.masked_regions().len();
        let flank_len = ann.splice_flanks().len();

        let pool_len = ann.bytes_of(ann.sec_string_pool).len();
        let recs: &[GannChromRecord] = ann.cast_section(ann.sec_chroms);
        let mut names = Vec::with_capacity(recs.len());
        let mut canons = Vec::with_capacity(recs.len());
        let mut canon_to_id = FxHashMap::with_capacity_and_hasher(recs.len(), Default::default());
        for (i, r) in recs.iter().enumerate() {
            check_chrom_range(r.gnomad_offset, r.gnomad_count, gnomad_len, i, "gnomad")?;
            check_chrom_range(r.redi_offset, r.redi_count, redi_len, i, "redi")?;
            check_chrom_range(r.hotspot_offset, r.hotspot_count, hotspot_len, i, "hotspot")?;
            check_chrom_range(r.pon_offset, r.pon_count, pon_len, i, "pon")?;
            check_chrom_range(r.fp_offset, r.fp_count, fp_len, i, "fp")?;
            check_chrom_range(r.mask_offset, r.mask_count, mask_len, i, "mask")?;
            check_chrom_range(r.flank_offset, r.flank_count, flank_len, i, "flank")?;
            check_str_ref(r.name, pool_len)
                .map_err(|e| AnnoError::InvalidAnn(format!(".gann chrom {i} name: {e}")))?;
            let nm = ann.get_str(r.name).to_owned();
            let cn = canonical_chrom_bare(&nm);
            canon_to_id.entry(cn.clone()).or_insert(i as u32);
            names.push(nm);
            canons.push(cn);
        }
        let n_chroms = recs.len() as u32;
        let mut prev_msi_key: Option<(u32, u32, u32)> = None;
        for (i, m) in ann.msi_pon_records().iter().enumerate() {
            if m.chrom_id >= n_chroms {
                return Err(AnnoError::InvalidAnn(format!(
                    ".gann MsiPon[{i}] chrom_id {} >= num_chroms {n_chroms}",
                    m.chrom_id
                )));
            }
            if m.start_1based == 0 || m.end_1based < m.start_1based {
                return Err(AnnoError::InvalidAnn(format!(
                    ".gann MsiPon[{i}] invalid coordinates {}..={}",
                    m.start_1based, m.end_1based
                )));
            }
            if m.motif_len == 0 || m.ref_repeats == 0 {
                return Err(AnnoError::InvalidAnn(format!(
                    ".gann MsiPon[{i}] invalid motif_len={} / ref_repeats={} (both must be >= 1)",
                    m.motif_len, m.ref_repeats
                )));
            }
            let key = (m.chrom_id, m.start_1based, m.end_1based);
            if let Some(prev) = prev_msi_key {
                if prev >= key {
                    return Err(AnnoError::InvalidAnn(format!(
                        ".gann MsiPon[{i}] not strictly ascending: prev {:?} >= cur {:?}",
                        prev, key
                    )));
                }
            }
            prev_msi_key = Some(key);
        }
        ann.chrom_names = names;
        ann.chrom_canonical = canons;
        ann.chrom_canon_to_id = canon_to_id;
        Ok(ann)
    }

    fn open_lann(mmap: ReadOnlyMmap) -> Result<Self> {
        let bytes = mmap.as_bytes();
        let hdr_len = std::mem::size_of::<LannHeader>();
        if bytes.len() < hdr_len {
            return Err(AnnoError::InvalidAnn(
                "truncated .lann v1 header".to_owned(),
            ));
        }
        let header: LannHeader = *bytemuck::try_from_bytes(&bytes[..hdr_len])
            .map_err(|e| AnnoError::InvalidAnn(format!(".lann header cast error: {e}")))?;
        if header.format_version != ANN_VERSION {
            return Err(AnnoError::InvalidAnn(format!(
                "unsupported .lann version {} (expected {ANN_VERSION})",
                header.format_version
            )));
        }
        let sec_count = header.section_count as usize;
        if sec_count != LannSectionTag::COUNT && sec_count != LannSectionTag::LEGACY_V1_COUNT {
            return Err(AnnoError::InvalidAnn(format!(
                "unexpected .lann section_count {sec_count} (expected {} or {})",
                LannSectionTag::LEGACY_V1_COUNT,
                LannSectionTag::COUNT
            )));
        }
        let table_end = hdr_len + sec_count * std::mem::size_of::<AnnSectionEntry>();
        if bytes.len() < table_end {
            return Err(AnnoError::InvalidAnn(
                "truncated .lann section table".to_owned(),
            ));
        }
        let table: &[AnnSectionEntry] = bytemuck::try_cast_slice(&bytes[hdr_len..table_end])
            .map_err(|e| AnnoError::InvalidAnn(format!(".lann section table cast error: {e}")))?;

        let expected_crc = compute_lann_header_crc32(&header, table);
        if expected_crc != header.header_crc32 {
            return Err(AnnoError::InvalidAnn(format!(
                ".lann header CRC32 mismatch: expected {:#010x}, got {:#010x}",
                header.header_crc32, expected_crc
            )));
        }

        let by_tag = validate_section_bounds(table, bytes.len() as u64)?;
        let get = |tag: LannSectionTag| {
            by_tag
                .get(&(tag as u32))
                .copied()
                .unwrap_or_else(AnnSectionEntry::zeroed)
        };

        let mk = (header.microbial_params & 0xFF) as usize;
        let ms = ((header.microbial_params >> 8) & 0xFF) as u8;
        let sections_all = table.to_vec();

        let mut ann = Self {
            backing: AnnBacking::Raw(mmap),
            format: AnnFormat::LannV1,
            kind: AnnDbKind::LannV1,
            raw_flags: header.flags,
            header_crc32: header.header_crc32,
            sections_all,
            sec_string_pool: get(LannSectionTag::StringPool),
            sec_chroms: get(LannSectionTag::Chroms),
            sec_gnomad: get(LannSectionTag::GnomadSnps),
            sec_gnomad_indels: AnnSectionEntry::zeroed(),
            sec_redi: get(LannSectionTag::RediSites),
            sec_hotspots: get(LannSectionTag::Hotspots),
            sec_pon: AnnSectionEntry::zeroed(),
            sec_fp_snps: get(LannSectionTag::FpSnps),
            sec_cell_lines: get(LannSectionTag::CellLines),
            sec_cell_line_gts: get(LannSectionTag::CellLineGenotypes),
            sec_masked_regions: get(LannSectionTag::MaskedRegions),
            sec_splice_flanks: get(LannSectionTag::SpliceFlanks),
            sec_microbial_taxa: get(LannSectionTag::MicrobialTaxa),
            sec_microbial_kmers: get(LannSectionTag::MicrobialKmers),
            sec_msi_pon: AnnSectionEntry::zeroed(),
            gt_stride_bytes: header.gt_stride_bytes as usize,
            microbial_k: if mk == 0 { 25 } else { mk },
            microbial_stride_shift: if mk == 0 { 3 } else { ms },
            chrom_names: Vec::new(),
            chrom_canonical: Vec::new(),
            chrom_canon_to_id: FxHashMap::default(),
        };

        check_section_layout::<LannChromRecord>(ann.sec_chroms, ".lann Chroms")?;
        check_section_layout::<GnomadSnpRecord>(ann.sec_gnomad, ".lann GnomadSnps")?;
        check_section_layout::<RediSiteRecord>(ann.sec_redi, ".lann RediSites")?;
        check_section_layout::<HotspotRecord>(ann.sec_hotspots, ".lann Hotspots")?;
        check_section_layout::<FpSnpRecord>(ann.sec_fp_snps, ".lann FpSnps")?;
        check_section_layout::<CellLineRecord>(ann.sec_cell_lines, ".lann CellLines")?;
        check_section_layout::<MaskedRegionRecord>(ann.sec_masked_regions, ".lann MaskedRegions")?;
        check_section_layout::<SpliceFlankRecord>(ann.sec_splice_flanks, ".lann SpliceFlanks")?;
        check_section_layout::<MicrobialTaxonRecord>(
            ann.sec_microbial_taxa,
            ".lann MicrobialTaxa",
        )?;
        check_section_layout::<u64>(ann.sec_microbial_kmers, ".lann MicrobialKmers")?;

        let pool_len = ann.bytes_of(ann.sec_string_pool).len();
        let recs: &[LannChromRecord] = ann.cast_section(ann.sec_chroms);
        let mut names = Vec::with_capacity(recs.len());
        let mut canons = Vec::with_capacity(recs.len());
        let mut canon_to_id = FxHashMap::with_capacity_and_hasher(recs.len(), Default::default());
        for (i, r) in recs.iter().enumerate() {
            check_str_ref(r.name, pool_len)
                .map_err(|e| AnnoError::InvalidAnn(format!(".lann chrom {i} name: {e}")))?;
            let nm = ann.get_str(r.name).to_owned();
            let cn = canonical_chrom_bare(&nm);
            canon_to_id.entry(cn.clone()).or_insert(i as u32);
            names.push(nm);
            canons.push(cn);
        }
        ann.chrom_names = names;
        ann.chrom_canonical = canons;
        ann.chrom_canon_to_id = canon_to_id;
        Ok(ann)
    }

    fn open_sann(mmap: ReadOnlyMmap) -> Result<Self> {
        let bytes = mmap.as_bytes();
        let hdr_len = std::mem::size_of::<SannHeader>();
        if bytes.len() < hdr_len {
            return Err(AnnoError::InvalidAnn(
                "truncated .sann v1 header".to_owned(),
            ));
        }
        let header: SannHeader = *bytemuck::try_from_bytes(&bytes[..hdr_len])
            .map_err(|e| AnnoError::InvalidAnn(format!(".sann header cast error: {e}")))?;
        if header.format_version != ANN_VERSION {
            return Err(AnnoError::InvalidAnn(format!(
                "unsupported .sann version {} (expected {ANN_VERSION})",
                header.format_version
            )));
        }
        let sec_count = header.section_count as usize;
        let table_end = hdr_len + sec_count * std::mem::size_of::<AnnSectionEntry>();
        if bytes.len() < table_end {
            return Err(AnnoError::InvalidAnn(
                "truncated .sann section table".to_owned(),
            ));
        }
        let table: &[AnnSectionEntry] = bytemuck::try_cast_slice(&bytes[hdr_len..table_end])
            .map_err(|e| AnnoError::InvalidAnn(format!(".sann section table cast error: {e}")))?;

        // Spurfowl `.sann v1` hashes ONLY the 88-byte header (not the section table).
        let expected_crc = compute_sann_header_crc32(&header);
        if expected_crc != header.header_crc32 {
            return Err(AnnoError::InvalidAnn(format!(
                ".sann header CRC32 mismatch: expected {:#010x}, got {:#010x}",
                header.header_crc32, expected_crc
            )));
        }

        let by_tag = validate_section_bounds(table, bytes.len() as u64)?;
        let get = |tag: SannSectionTag| {
            by_tag
                .get(&(tag as u32))
                .copied()
                .unwrap_or_else(AnnSectionEntry::zeroed)
        };

        let sec_gts = get(SannSectionTag::CellLineGenotypes);
        let n_cl = header.num_cell_lines as usize;
        let min_stride = (header.num_fp_snps as usize).div_ceil(4);
        let gt_len = sec_gts.byte_len as usize;
        let stride = if n_cl > 0 && gt_len > 0 && gt_len.is_multiple_of(n_cl) {
            let inferred = gt_len / n_cl;
            inferred.max(min_stride)
        } else {
            min_stride
        };

        let sections_all = table.to_vec();
        let mut ann = Self {
            backing: AnnBacking::Raw(mmap),
            format: AnnFormat::SannV1,
            kind: AnnDbKind::SannV1,
            raw_flags: header.flags,
            header_crc32: header.header_crc32,
            sections_all,
            sec_string_pool: get(SannSectionTag::StringPool),
            sec_chroms: get(SannSectionTag::Chroms),
            sec_gnomad: get(SannSectionTag::GnomadSnps),
            sec_gnomad_indels: AnnSectionEntry::zeroed(),
            sec_redi: AnnSectionEntry::zeroed(),
            sec_hotspots: get(SannSectionTag::Hotspots),
            sec_pon: get(SannSectionTag::PonSites),
            sec_fp_snps: get(SannSectionTag::FpSnps),
            sec_cell_lines: get(SannSectionTag::CellLines),
            sec_cell_line_gts: sec_gts,
            sec_masked_regions: get(SannSectionTag::MaskedRegions),
            sec_splice_flanks: AnnSectionEntry::zeroed(),
            sec_microbial_taxa: get(SannSectionTag::MicrobialTaxa),
            sec_microbial_kmers: get(SannSectionTag::MicrobialKmers),
            sec_msi_pon: AnnSectionEntry::zeroed(),
            gt_stride_bytes: stride,
            microbial_k: if header.microbial_k == 0 {
                25
            } else {
                header.microbial_k as usize
            },
            microbial_stride_shift: header.microbial_stride_shift,
            chrom_names: Vec::new(),
            chrom_canonical: Vec::new(),
            chrom_canon_to_id: FxHashMap::default(),
        };

        check_section_layout::<SannChromRecord>(ann.sec_chroms, ".sann Chroms")?;
        check_section_layout::<GnomadSnpRecord>(ann.sec_gnomad, ".sann GnomadSnps")?;
        check_section_layout::<HotspotRecord>(ann.sec_hotspots, ".sann Hotspots")?;
        check_section_layout::<PonSiteRecord>(ann.sec_pon, ".sann PonSites")?;
        check_section_layout::<FpSnpRecord>(ann.sec_fp_snps, ".sann FpSnps")?;
        check_section_layout::<CellLineRecord>(ann.sec_cell_lines, ".sann CellLines")?;
        check_section_layout::<MaskedRegionRecord>(ann.sec_masked_regions, ".sann MaskedRegions")?;
        check_section_layout::<MicrobialTaxonRecord>(
            ann.sec_microbial_taxa,
            ".sann MicrobialTaxa",
        )?;
        check_section_layout::<u64>(ann.sec_microbial_kmers, ".sann MicrobialKmers")?;

        let pool_len = ann.bytes_of(ann.sec_string_pool).len();
        let recs: &[SannChromRecord] = ann.cast_section(ann.sec_chroms);
        let mut names = Vec::with_capacity(recs.len());
        let mut canons = Vec::with_capacity(recs.len());
        let mut canon_to_id = FxHashMap::with_capacity_and_hasher(recs.len(), Default::default());
        for (i, r) in recs.iter().enumerate() {
            check_str_ref(r.name, pool_len)
                .map_err(|e| AnnoError::InvalidAnn(format!(".sann chrom {i} name: {e}")))?;
            let nm = ann.get_str(r.name).to_owned();
            let cn = canonical_chrom_bare(&nm);
            canon_to_id.entry(cn.clone()).or_insert(i as u32);
            names.push(nm);
            canons.push(cn);
        }
        ann.chrom_names = names;
        ann.chrom_canonical = canons;
        ann.chrom_canon_to_id = canon_to_id;
        Ok(ann)
    }

    #[inline]
    fn bytes_of(&self, e: AnnSectionEntry) -> &[u8] {
        let s = e.byte_offset as usize;
        let len = e.byte_len as usize;
        if len == 0 {
            &[]
        } else {
            &self.backing.as_bytes()[s..s + len]
        }
    }

    #[inline]
    fn cast_section<T: Pod>(&self, e: AnnSectionEntry) -> &[T] {
        let b = self.bytes_of(e);
        if b.is_empty() {
            &[]
        } else {
            bytemuck::cast_slice(b)
        }
    }

    /// Exact detected on-disk format ([`AnnFormat::GannV1`], [`AnnFormat::LannV1`], or
    /// [`AnnFormat::SannV1`]).
    #[inline]
    pub fn format(&self) -> AnnFormat {
        self.format
    }

    /// 8-byte on-disk file magic (`GENANN01`, `LORISAN1`, or `SPURAN01`).
    #[inline]
    pub fn magic(&self) -> [u8; 8] {
        self.format.magic()
    }

    /// Legacy 2-variant detected format ([`AnnDbKind::LannV1`] or [`AnnDbKind::SannV1`]).
    ///
    /// Returns [`AnnDbKind::LannV1`] for canonical `.gann v1` files for semver compatibility.
    /// Prefer [`MmapAnn::format`] in new code.
    #[inline]
    pub fn kind(&self) -> AnnDbKind {
        self.kind
    }

    /// Access the raw [`GannHeader`] when opened from a canonical `.gann v1` (`GENANN01`) file.
    #[inline]
    pub fn gann_header(&self) -> Option<&GannHeader> {
        match &self.backing {
            AnnBacking::Gann(c) => Some(c.header()),
            AnnBacking::Raw(_) => None,
        }
    }

    /// Raw header `flags` bitmask (format-specific; prefer the semantic `has_*` methods).
    #[inline]
    pub fn raw_flags(&self) -> u32 {
        self.raw_flags
    }

    /// Verified header CRC32 checksum stored in the `.gann` / `.lann` / `.sann` file header.
    #[inline]
    pub fn header_crc32(&self) -> u32 {
        self.header_crc32
    }

    /// Whether per-section CRC32 checksums are populated.
    #[inline]
    pub fn has_section_crc32(&self) -> bool {
        (self.raw_flags & FLAG_HAS_SECTION_CRC32) != 0
    }

    /// Format-reconciled check: whether cell-line genotypes are present.
    #[inline]
    pub fn has_cell_lines(&self) -> bool {
        (self.raw_flags & FLAG_HAS_CELL_LINES) != 0 && !self.cell_lines().is_empty()
    }

    /// Format-reconciled check: whether `±20 bp` intronic splice flanks are present.
    #[inline]
    pub fn has_splice_flanks(&self) -> bool {
        let flag_ok = match self.format {
            AnnFormat::GannV1 => (self.raw_flags & GANN_FLAG_HAS_SPLICE_FLANKS) != 0,
            AnnFormat::LannV1 => (self.raw_flags & LANN_FLAG_HAS_SPLICE_FLANKS) != 0,
            AnnFormat::SannV1 => false,
        };
        flag_ok && !self.splice_flanks().is_empty()
    }

    /// Format-reconciled check: whether the microbial/viral contamination k-mer panel is present.
    #[inline]
    pub fn has_microbial(&self) -> bool {
        let flag_bit = match self.format {
            AnnFormat::GannV1 => GANN_FLAG_HAS_MICROBIAL,
            AnnFormat::LannV1 => LANN_FLAG_HAS_MICROBIAL,
            AnnFormat::SannV1 => SANN_FLAG_HAS_MICROBIAL,
        };
        (self.raw_flags & flag_bit) != 0
            && !self.microbial_taxa().is_empty()
            && !self.microbial_kmers().is_empty()
    }

    /// Format-reconciled check: whether Panel-of-Normals sites are present.
    #[inline]
    pub fn has_pon(&self) -> bool {
        let flag_ok = match self.format {
            AnnFormat::GannV1 => (self.raw_flags & GANN_FLAG_HAS_PON) != 0,
            AnnFormat::LannV1 => false,
            AnnFormat::SannV1 => (self.raw_flags & SANN_FLAG_HAS_PON) != 0,
        };
        flag_ok && !self.pon_sites().is_empty()
    }

    /// Format-reconciled check: whether REDIportal RNA editing sites are present.
    #[inline]
    pub fn has_redi_sites(&self) -> bool {
        match self.format {
            AnnFormat::GannV1 => {
                (self.raw_flags & GANN_FLAG_HAS_REDI_SITES) != 0 && !self.redi_sites().is_empty()
            }
            AnnFormat::LannV1 => !self.redi_sites().is_empty(),
            AnnFormat::SannV1 => false,
        }
    }

    /// Format-reconciled check: whether gnomAD germline indels/MNVs (`tag = 14`) are present.
    #[inline]
    pub fn has_gnomad_indels(&self) -> bool {
        !self.gnomad_indels().is_empty()
    }

    /// Format-reconciled check: whether per-locus normal MSI Panel-of-Normals (`tag = 15`) is present.
    #[inline]
    pub fn has_msi_pon(&self) -> bool {
        !self.msi_pon_records().is_empty()
    }

    /// Total mapped file size in bytes.
    #[inline]
    pub fn file_size_bytes(&self) -> usize {
        self.backing.len()
    }

    /// Verify per-section CRC32 checksums across all sections in the file (in parallel).
    pub fn verify_section_crcs(&self) -> Result<()> {
        if !self.has_section_crc32() {
            return Ok(());
        }
        if let AnnBacking::Gann(reader) = &self.backing {
            return reader
                .verify_all_section_crcs()
                .map_err(|e| AnnoError::InvalidAnn(e.to_string()));
        }
        self.sections_all.par_iter().try_for_each(|&e| {
            let actual = crc32fast::hash(self.bytes_of(e));
            if actual != e.crc32 {
                return Err(AnnoError::InvalidAnn(format!(
                    "section tag {} CRC32 mismatch: expected {:#010x}, got {:#010x}",
                    e.tag, e.crc32, actual
                )));
            }
            Ok(())
        })
    }

    /// Resolve a [`StrRef`] into the UTF-8 string pool.
    #[inline]
    pub fn get_str(&self, sref: StrRef) -> &str {
        let pool = self.bytes_of(self.sec_string_pool);
        let s = (sref.offset as usize).min(pool.len());
        let e = s.saturating_add(sref.len as usize).min(pool.len());
        std::str::from_utf8(&pool[s..e]).unwrap_or("")
    }

    /// Raw chromosome names as stored in the DB.
    #[inline]
    pub fn chrom_names(&self) -> &[String] {
        &self.chrom_names
    }

    /// Bare canonical chromosome names (`1`..`22`, `X`, `Y`, `MT`) for cross-file matching.
    #[inline]
    pub fn chrom_canonical_names(&self) -> &[String] {
        &self.chrom_canonical
    }

    /// O(1) chromosome ID lookup by any UCSC or Ensembl chromosome name (`"chr1"` / `"1"`,
    /// `"chrX"` / `"X"`, `"chrM"` / `"MT"`).
    #[inline]
    pub fn chrom_id_by_name(&self, chrom: &str) -> Option<u32> {
        self.chrom_canon_to_id
            .get(&canonical_chrom_bare(chrom))
            .copied()
    }

    /// Canonical `.gann v1` per-chromosome directory slice (`&[]` when opened from `.lann`/`.sann`).
    #[inline]
    pub fn gann_chroms(&self) -> &[GannChromRecord] {
        if self.format == AnnFormat::GannV1 {
            self.cast_section(self.sec_chroms)
        } else {
            &[]
        }
    }

    /// Legacy `.lann v1` per-chromosome directory slice (`&[]` when opened from `.gann`/`.sann`).
    #[inline]
    pub fn lann_chroms(&self) -> &[LannChromRecord] {
        if self.format == AnnFormat::LannV1 {
            self.cast_section(self.sec_chroms)
        } else {
            &[]
        }
    }

    /// Legacy `.sann v1` per-chromosome slice (`&[]` when opened from `.gann`/`.lann`).
    #[inline]
    pub fn sann_chroms(&self) -> &[SannChromRecord] {
        if self.format == AnnFormat::SannV1 {
            self.cast_section(self.sec_chroms)
        } else {
            &[]
        }
    }

    /// Per-chromosome gnomAD SNP slice (O(1) on `.gann`/`.lann`, O(log N) on `.sann`).
    #[inline]
    pub fn chrom_gnomad_snps(&self, chrom_id: u32) -> &[GnomadSnpRecord] {
        let all = self.gnomad_snps();
        match self.format {
            AnnFormat::GannV1 => self
                .gann_chroms()
                .get(chrom_id as usize)
                .and_then(|c| slice_range(all, c.gnomad_offset, c.gnomad_count))
                .unwrap_or(&[]),
            AnnFormat::LannV1 => self
                .lann_chroms()
                .get(chrom_id as usize)
                .and_then(|c| slice_range(all, c.gnomad_offset, c.gnomad_count))
                .unwrap_or(&[]),
            AnnFormat::SannV1 => chrom_slice_binary(all, chrom_id, |r| r.chrom_id),
        }
    }

    /// Per-chromosome REDIportal RNA-editing slice (O(1) on `.gann`/`.lann`).
    #[inline]
    pub fn chrom_redi_sites(&self, chrom_id: u32) -> &[RediSiteRecord] {
        let all = self.redi_sites();
        match self.format {
            AnnFormat::GannV1 => self
                .gann_chroms()
                .get(chrom_id as usize)
                .and_then(|c| slice_range(all, c.redi_offset, c.redi_count))
                .unwrap_or(&[]),
            AnnFormat::LannV1 => self
                .lann_chroms()
                .get(chrom_id as usize)
                .and_then(|c| slice_range(all, c.redi_offset, c.redi_count))
                .unwrap_or(&[]),
            AnnFormat::SannV1 => &[],
        }
    }

    /// Per-chromosome hotspot slice (O(1) on `.gann`/`.lann`, O(log N) on `.sann`).
    #[inline]
    pub fn chrom_hotspots(&self, chrom_id: u32) -> &[HotspotRecord] {
        let all = self.hotspots();
        match self.format {
            AnnFormat::GannV1 => self
                .gann_chroms()
                .get(chrom_id as usize)
                .and_then(|c| slice_range(all, c.hotspot_offset, c.hotspot_count))
                .unwrap_or(&[]),
            AnnFormat::LannV1 => self
                .lann_chroms()
                .get(chrom_id as usize)
                .and_then(|c| slice_range(all, c.hotspot_offset, c.hotspot_count))
                .unwrap_or(&[]),
            AnnFormat::SannV1 => chrom_slice_binary(all, chrom_id, |r| r.chrom_id),
        }
    }

    /// Per-chromosome Panel-of-Normals slice (O(1) on `.gann`, O(log N) on `.sann`).
    #[inline]
    pub fn chrom_pon_sites(&self, chrom_id: u32) -> &[PonSiteRecord] {
        let all = self.pon_sites();
        match self.format {
            AnnFormat::GannV1 => self
                .gann_chroms()
                .get(chrom_id as usize)
                .and_then(|c| slice_range(all, c.pon_offset, c.pon_count))
                .unwrap_or(&[]),
            AnnFormat::LannV1 => &[],
            AnnFormat::SannV1 => chrom_slice_binary(all, chrom_id, |r| r.chrom_id),
        }
    }

    /// Per-chromosome fingerprint SNP slice (O(1) on `.gann`/`.lann`, O(log N) on `.sann`).
    #[inline]
    pub fn chrom_fp_snps(&self, chrom_id: u32) -> &[FpSnpRecord] {
        let all = self.fp_snps();
        match self.format {
            AnnFormat::GannV1 => self
                .gann_chroms()
                .get(chrom_id as usize)
                .and_then(|c| slice_range(all, c.fp_offset, c.fp_count))
                .unwrap_or(&[]),
            AnnFormat::LannV1 => self
                .lann_chroms()
                .get(chrom_id as usize)
                .and_then(|c| slice_range(all, c.fp_offset, c.fp_count))
                .unwrap_or(&[]),
            AnnFormat::SannV1 => chrom_slice_binary(all, chrom_id, |r| r.chrom_id),
        }
    }

    /// Per-chromosome masked-region slice (O(1) on `.gann`/`.lann`, O(log N) on `.sann`).
    #[inline]
    pub fn chrom_masked_regions(&self, chrom_id: u32) -> &[MaskedRegionRecord] {
        let all = self.masked_regions();
        match self.format {
            AnnFormat::GannV1 => self
                .gann_chroms()
                .get(chrom_id as usize)
                .and_then(|c| slice_range(all, c.mask_offset, c.mask_count))
                .unwrap_or(&[]),
            AnnFormat::LannV1 => self
                .lann_chroms()
                .get(chrom_id as usize)
                .and_then(|c| slice_range(all, c.mask_offset, c.mask_count))
                .unwrap_or(&[]),
            AnnFormat::SannV1 => chrom_slice_binary(all, chrom_id, |r| r.chrom_id),
        }
    }

    /// Per-chromosome `±20 bp` splice-flank slice (O(1) on `.gann`/`.lann`).
    #[inline]
    pub fn chrom_splice_flanks(&self, chrom_id: u32) -> &[SpliceFlankRecord] {
        let all = self.splice_flanks();
        match self.format {
            AnnFormat::GannV1 => self
                .gann_chroms()
                .get(chrom_id as usize)
                .and_then(|c| slice_range(all, c.flank_offset, c.flank_count))
                .unwrap_or(&[]),
            AnnFormat::LannV1 => self
                .lann_chroms()
                .get(chrom_id as usize)
                .and_then(|c| slice_range(all, c.flank_offset, c.flank_count))
                .unwrap_or(&[]),
            AnnFormat::SannV1 => &[],
        }
    }

    #[inline]
    pub fn gnomad_snps(&self) -> &[GnomadSnpRecord] {
        self.cast_section(self.sec_gnomad)
    }

    /// All gnomAD germline indel / MNV records (`.gann v1` section `14`; `&[]` on 13-section
    /// `.gann v1`, legacy `.lann v1`, and legacy `.sann v1` files).
    #[inline]
    pub fn gnomad_indels(&self) -> &[GnomadIndelRecord] {
        self.cast_section(self.sec_gnomad_indels)
    }

    /// Per-chromosome gnomAD indel / MNV slice (`O(log N)` binary search on sorted `chrom_id`).
    #[inline]
    pub fn chrom_gnomad_indels(&self, chrom_id: u32) -> &[GnomadIndelRecord] {
        chrom_slice_binary(self.gnomad_indels(), chrom_id, |r| r.chrom_id)
    }

    /// All per-locus normal MSI Panel-of-Normals records (`.gann v1` section `15`, sorted by
    /// `(chrom_id, start_1based, end_1based)`; `&[]` when absent or on legacy `.lann`/`.sann`).
    #[inline]
    pub fn msi_pon_records(&self) -> &[MsiPonRecord] {
        self.cast_section(self.sec_msi_pon)
    }

    /// Number of stored MSI Panel-of-Normals loci (`0` when `SECTION_MSI_PON` is absent).
    #[inline]
    pub fn msi_pon_len(&self) -> usize {
        self.msi_pon_records().len()
    }

    /// Per-chromosome MSI Panel-of-Normals slice (`O(log N)` binary search on sorted `chrom_id`).
    #[inline]
    pub fn chrom_msi_pon_records(&self, chrom_id: u32) -> &[MsiPonRecord] {
        chrom_slice_binary(self.msi_pon_records(), chrom_id, |r| r.chrom_id)
    }

    /// O(log N) binary search for an MSI Panel-of-Normals locus by `(chrom_id, start_1based, end_1based)`.
    #[inline]
    pub fn lookup_msi_pon(
        &self,
        chrom_id: u32,
        start_1based: u32,
        end_1based: u32,
    ) -> Option<&MsiPonRecord> {
        let recs = self.msi_pon_records();
        recs.binary_search_by_key(&(chrom_id, start_1based, end_1based), |r| {
            (r.chrom_id, r.start_1based, r.end_1based)
        })
        .ok()
        .map(|idx| &recs[idx])
    }

    /// Lookup an MSI Panel-of-Normals locus by chromosome name (handling `chr`-prefix and
    /// `chrM`/`MT` normalization automatically) and 1-based inclusive `[start_1based, end_1based]`.
    #[inline]
    pub fn lookup_msi_pon_by_name(
        &self,
        chrom: &str,
        start_1based: u32,
        end_1based: u32,
    ) -> Option<&MsiPonRecord> {
        let chrom_id = self.chrom_id_by_name(chrom)?;
        self.lookup_msi_pon(chrom_id, start_1based, end_1based)
    }

    #[inline]
    pub fn redi_sites(&self) -> &[RediSiteRecord] {
        self.cast_section(self.sec_redi)
    }

    #[inline]
    pub fn hotspots(&self) -> &[HotspotRecord] {
        self.cast_section(self.sec_hotspots)
    }

    #[inline]
    pub fn pon_sites(&self) -> &[PonSiteRecord] {
        self.cast_section(self.sec_pon)
    }

    #[inline]
    pub fn fp_snps(&self) -> &[FpSnpRecord] {
        self.cast_section(self.sec_fp_snps)
    }

    #[inline]
    pub fn cell_lines(&self) -> &[CellLineRecord] {
        self.cast_section(self.sec_cell_lines)
    }

    #[inline]
    pub fn cell_line_genotypes(&self) -> &[u8] {
        self.bytes_of(self.sec_cell_line_gts)
    }

    #[inline]
    pub fn masked_regions(&self) -> &[MaskedRegionRecord] {
        self.cast_section(self.sec_masked_regions)
    }

    #[inline]
    pub fn splice_flanks(&self) -> &[SpliceFlankRecord] {
        self.cast_section(self.sec_splice_flanks)
    }

    #[inline]
    pub fn microbial_taxa(&self) -> &[MicrobialTaxonRecord] {
        self.cast_section(self.sec_microbial_taxa)
    }

    #[inline]
    pub fn microbial_kmers(&self) -> &[u64] {
        self.cast_section(self.sec_microbial_kmers)
    }

    #[inline]
    pub fn microbial_k(&self) -> usize {
        self.microbial_k
    }

    #[inline]
    pub fn microbial_stride_shift(&self) -> u8 {
        self.microbial_stride_shift
    }

    #[inline]
    pub fn gt_stride_bytes(&self) -> usize {
        self.gt_stride_bytes
    }

    /// Format-safe cell-line `flags` accessor (`CELLLINE_SEX_*`, `CELLLINE_FLAG_MSI_HIGH`).
    #[inline]
    pub fn cell_line_flags(&self, cl_idx: usize) -> u32 {
        self.cell_lines()
            .get(cl_idx)
            .map_or(0, |r| r.flags_for_format(self.format))
    }

    /// Format-safe cell-line annotated sex code (`0=Unknown, 1=XX, 2=XY`).
    #[inline]
    pub fn cell_line_sex_code(&self, cl_idx: usize) -> u32 {
        self.cell_line_flags(cl_idx) & CELLLINE_SEX_MASK
    }

    /// Format-safe cell-line MSI-high flag.
    #[inline]
    pub fn cell_line_is_msi_high(&self, cl_idx: usize) -> bool {
        (self.cell_line_flags(cl_idx) & CELLLINE_FLAG_MSI_HIGH) != 0
    }

    /// Format-safe packed 2-bit genotype byte slice for cell line `cl_idx`.
    #[inline]
    pub fn cell_line_gt_slice(&self, cl_idx: usize) -> &[u8] {
        let gts = self.cell_line_genotypes();
        let row_off = match self.format {
            AnnFormat::GannV1 | AnnFormat::LannV1 => match self.cell_lines().get(cl_idx) {
                Some(cl) => cl.gt_byte_offset() as usize,
                None => return &[],
            },
            AnnFormat::SannV1 => {
                if cl_idx >= self.cell_lines().len() {
                    return &[];
                }
                cl_idx.saturating_mul(self.gt_stride_bytes)
            }
        };
        let end = row_off.saturating_add(self.gt_stride_bytes).min(gts.len());
        if row_off <= end {
            &gts[row_off..end]
        } else {
            &[]
        }
    }

    /// Format-safe 2-bit packed genotype lookup for cell line `cl_idx` at fingerprinting SNP `fp_idx`.
    #[inline]
    pub fn cell_line_genotype(&self, cl_idx: usize, fp_idx: usize) -> CellLineGenotype {
        let gts = self.cell_line_genotypes();
        let row_off = match self.format {
            AnnFormat::GannV1 | AnnFormat::LannV1 => match self.cell_lines().get(cl_idx) {
                Some(cl) => cl.gt_byte_offset() as usize,
                None => return CellLineGenotype::Missing,
            },
            AnnFormat::SannV1 => cl_idx.saturating_mul(self.gt_stride_bytes),
        };
        let Some(byte_idx) = row_off.checked_add(fp_idx >> 2) else {
            return CellLineGenotype::Missing;
        };
        if byte_idx >= gts.len() {
            return CellLineGenotype::Missing;
        }
        let shift = (fp_idx & 3) * 2;
        CellLineGenotype::from_2bit((gts[byte_idx] >> shift) & 0x03)
    }

    /// Format-safe decoder for [`MaskedRegionRecord::kind`].
    #[inline]
    pub fn masked_region_kind(&self, rec: &MaskedRegionRecord) -> MaskedRegionKind {
        match self.format {
            AnnFormat::GannV1 => MaskedRegionKind::from_gann_u32(rec.kind),
            AnnFormat::LannV1 => MaskedRegionKind::from_lann_u32(rec.kind),
            AnnFormat::SannV1 => MaskedRegionKind::from_sann_u32(rec.kind),
        }
    }

    /// Binary search for all gnomAD SNP records at `(chrom_id, pos_1based)`.
    pub fn find_gnomad_at(&self, chrom_id: u32, pos: u32) -> &[GnomadSnpRecord] {
        let snps = self.chrom_gnomad_snps(chrom_id);
        let lo = snps.partition_point(|r| r.pos < pos);
        let mut hi = lo;
        while hi < snps.len() && snps[hi].pos == pos {
            hi += 1;
        }
        &snps[lo..hi]
    }

    /// Binary search for a gnomAD SNP at `(chrom_id, pos_1based, ref_base, alt_base)`.
    pub fn find_gnomad(
        &self,
        chrom_id: u32,
        pos: u32,
        ref_base: u8,
        alt_base: u8,
    ) -> Option<&GnomadSnpRecord> {
        self.find_gnomad_at(chrom_id, pos)
            .iter()
            .find(|r| r.ref_base() == ref_base && r.alt_base() == alt_base)
    }

    /// Binary search for all gnomAD indel / MNV records at `(chrom_id, pos_1based)`.
    pub fn find_gnomad_indels_at(&self, chrom_id: u32, pos: u32) -> &[GnomadIndelRecord] {
        let indels = self.gnomad_indels();
        let lo = indels.partition_point(|r| (r.chrom_id, r.pos) < (chrom_id, pos));
        let mut hi = lo;
        while hi < indels.len() && indels[hi].chrom_id == chrom_id && indels[hi].pos == pos {
            hi += 1;
        }
        &indels[lo..hi]
    }

    /// Binary search for a gnomAD germline indel / MNV at `(chrom_id, pos_1based, ref_seq, alt_seq)`.
    ///
    /// Normalizes `(pos, ref_seq, alt_seq)` to minimal VCF representation (case-insensitive) and
    /// returns the matching record with the highest `af_popmax` if multiple entries exist.
    pub fn find_gnomad_indel(
        &self,
        chrom_id: u32,
        pos: u32,
        ref_seq: &[u8],
        alt_seq: &[u8],
    ) -> Option<&GnomadIndelRecord> {
        let (npos, nref, nalt) = normalize_vcf_allele(pos, ref_seq, alt_seq)?;
        self.find_gnomad_indels_at(chrom_id, npos)
            .iter()
            .filter(|r| {
                self.get_str(r.ref_seq).as_bytes().eq_ignore_ascii_case(nref)
                    && self.get_str(r.alt_seq).as_bytes().eq_ignore_ascii_case(nalt)
            })
            .max_by(|a, b| a.af_popmax.total_cmp(&b.af_popmax))
    }

    /// Unified gnomAD population allele frequency (`af_popmax`) lookup for any variant
    /// (SNV, indel, or MNV) at `(chrom_id, pos_1based, ref_seq, alt_seq)`.
    ///
    /// Normalizes `(pos, ref_seq, alt_seq)` to minimal VCF representation and dispatches to
    /// [`Self::find_gnomad`] for 1-bp SNVs and [`Self::find_gnomad_indel`] for indels and MNVs.
    pub fn find_gnomad_variant_af(
        &self,
        chrom_id: u32,
        pos: u32,
        ref_seq: &[u8],
        alt_seq: &[u8],
    ) -> Option<f32> {
        let (npos, nref, nalt) = normalize_vcf_allele(pos, ref_seq, alt_seq)?;
        if nref.len() == 1 && nalt.len() == 1 {
            self.find_gnomad(
                chrom_id,
                npos,
                nref[0].to_ascii_uppercase(),
                nalt[0].to_ascii_uppercase(),
            )
            .map(|r| r.af_popmax)
        } else {
            self.find_gnomad_indel(chrom_id, npos, nref, nalt)
                .map(|r| r.af_popmax)
        }
    }

    /// Binary search for a REDIportal RNA-editing site at `(chrom_id, pos_1based)`.
    pub fn find_redi(&self, chrom_id: u32, pos: u32) -> &[RediSiteRecord] {
        let sites = self.chrom_redi_sites(chrom_id);
        let lo = sites.partition_point(|r| r.pos < pos);
        let mut hi = lo;
        while hi < sites.len() && sites[hi].pos == pos {
            hi += 1;
        }
        &sites[lo..hi]
    }

    /// Binary search for curated hotspots at `(chrom_id, pos_1based)`.
    pub fn find_hotspots(&self, chrom_id: u32, pos: u32) -> &[HotspotRecord] {
        let hs = self.chrom_hotspots(chrom_id);
        let lo = hs.partition_point(|r| r.pos < pos);
        let mut hi = lo;
        while hi < hs.len() && hs[hi].pos == pos {
            hi += 1;
        }
        &hs[lo..hi]
    }

    /// Binary search for all Panel-of-Normals artifact records at `(chrom_id, pos_1based)`.
    pub fn find_pon_at(&self, chrom_id: u32, pos: u32) -> &[PonSiteRecord] {
        let pons = self.chrom_pon_sites(chrom_id);
        let lo = pons.partition_point(|r| r.pos < pos);
        let mut hi = lo;
        while hi < pons.len() && pons[hi].pos == pos {
            hi += 1;
        }
        &pons[lo..hi]
    }

    /// Binary search for a Panel-of-Normals artifact site at `(chrom_id, pos_1based, ref_seq, alt_seq)`.
    pub fn find_pon(
        &self,
        chrom_id: u32,
        pos: u32,
        ref_seq: &str,
        alt_seq: &str,
    ) -> Option<&PonSiteRecord> {
        self.find_pon_at(chrom_id, pos)
            .iter()
            .find(|r| self.get_str(r.ref_seq) == ref_seq && self.get_str(r.alt_seq) == alt_seq)
    }

    /// Check whether `(chrom_id, pos_1based)` falls inside a masked region, returning the first match.
    pub fn find_masked_region(&self, chrom_id: u32, pos: u32) -> Option<&MaskedRegionRecord> {
        for r in self.chrom_masked_regions(chrom_id) {
            if r.start > pos {
                break;
            }
            if pos <= r.end {
                return Some(r);
            }
        }
        None
    }

    /// Binary search for a canonical microbial k-mer in the sorted `MicrobialKmers` table.
    #[inline]
    pub fn find_microbial_taxon(&self, canon_kmer: u64) -> Option<u16> {
        let kmers = self.microbial_kmers();
        let key = canon_kmer << MICROBIAL_TAXON_BITS;
        let idx = kmers.partition_point(|&entry| (entry & !MICROBIAL_TAXON_MASK) < key);
        if idx < kmers.len() && unpack_microbial_kmer(kmers[idx]) == canon_kmer {
            Some(unpack_microbial_taxon(kmers[idx]))
        } else {
            None
        }
    }

    /// Produce a structured summary for CLI `inspect-db` output.
    pub fn summary(&self) -> AnnSummary {
        AnnSummary {
            kind: self.kind,
            file_size_bytes: self.file_size_bytes(),
            raw_flags: self.raw_flags,
            num_chroms: self.chrom_names.len(),
            num_gnomad_snps: self.gnomad_snps().len(),
            num_gnomad_indels: self.gnomad_indels().len(),
            num_redi_sites: self.redi_sites().len(),
            num_hotspots: self.hotspots().len(),
            num_pon_sites: self.pon_sites().len(),
            num_fp_snps: self.fp_snps().len(),
            num_cell_lines: self.cell_lines().len(),
            num_masked_regions: self.masked_regions().len(),
            num_splice_flanks: self.splice_flanks().len(),
            num_microbial_taxa: self.microbial_taxa().len(),
            num_microbial_kmers: self.microbial_kmers().len(),
            num_msi_pon_loci: self.msi_pon_len(),
            microbial_k: self.microbial_k,
            microbial_stride_shift: self.microbial_stride_shift,
        }
    }
}

fn slice_range<T>(all: &[T], offset: u32, count: u32) -> Option<&[T]> {
    let s = offset as usize;
    let e = s.checked_add(count as usize)?;
    all.get(s..e)
}

fn chrom_slice_binary<T>(all: &[T], chrom_id: u32, key: impl Fn(&T) -> u32) -> &[T] {
    let lo = all.partition_point(|r| key(r) < chrom_id);
    let hi = lo + all[lo..].partition_point(|r| key(r) == chrom_id);
    &all[lo..hi]
}

fn check_chrom_range(
    offset: u32,
    count: u32,
    section_len: usize,
    chrom_idx: usize,
    label: &str,
) -> Result<()> {
    let end = (offset as usize)
        .checked_add(count as usize)
        .ok_or_else(|| {
            AnnoError::InvalidAnn(format!(
                ".gann chrom[{chrom_idx}] {label} offset+count overflow"
            ))
        })?;
    if end > section_len {
        return Err(AnnoError::InvalidAnn(format!(
            ".gann chrom[{chrom_idx}] {label} range [{offset}, {end}) exceeds section len {section_len}"
        )));
    }
    Ok(())
}

fn validate_section_bounds(
    table: &[AnnSectionEntry],
    file_len: u64,
) -> Result<FxHashMap<u32, AnnSectionEntry>> {
    let mut by_tag: FxHashMap<u32, AnnSectionEntry> =
        FxHashMap::with_capacity_and_hasher(table.len(), Default::default());
    for &e in table {
        let end = e
            .byte_offset
            .checked_add(e.byte_len)
            .ok_or_else(|| AnnoError::InvalidAnn("section offset+len overflow".to_owned()))?;
        if end > file_len {
            return Err(AnnoError::InvalidAnn(format!(
                "section tag {} extends past EOF ({end} > {file_len})",
                e.tag
            )));
        }
        by_tag.insert(e.tag, e);
    }
    Ok(by_tag)
}

fn check_section_layout<T: Pod>(e: AnnSectionEntry, label: &str) -> Result<()> {
    if e.byte_len == 0 {
        return Ok(());
    }
    let align = std::mem::align_of::<T>();
    let size = std::mem::size_of::<T>();
    if !(e.byte_offset as usize).is_multiple_of(align) {
        return Err(AnnoError::InvalidAnn(format!(
            "section {label} offset {} is not {align}-byte aligned",
            e.byte_offset
        )));
    }
    if !(e.byte_len as usize).is_multiple_of(size) {
        return Err(AnnoError::InvalidAnn(format!(
            "section {label} byte_len {} is not a multiple of {size}",
            e.byte_len
        )));
    }
    Ok(())
}

/// Complete owned buffers ready to serialize into a canonical `.gann v1` (`GENANN01`) file.
#[derive(Clone, Debug, Default)]
pub struct GannBuffers {
    pub flags: u32,
    /// Optional explicit 2-bit genotype row stride in bytes. When `0`, inferred automatically
    /// from `cell_line_genotypes` / `fp_snps`.
    pub gt_stride_bytes: u32,
    pub string_pool: Vec<u8>,
    pub chroms: Vec<GannChromRecord>,
    pub gnomad_snps: Vec<GnomadSnpRecord>,
    /// Optional sorted gnomAD germline indels / MNVs (emitted as `.gann v1` section `14` when non-empty).
    pub gnomad_indels: Vec<GnomadIndelRecord>,
    pub redi_sites: Vec<RediSiteRecord>,
    pub hotspots: Vec<HotspotRecord>,
    pub pon_sites: Vec<PonSiteRecord>,
    pub fp_snps: Vec<FpSnpRecord>,
    pub cell_lines: Vec<CellLineRecord>,
    pub cell_line_genotypes: Vec<u8>,
    pub masked_regions: Vec<MaskedRegionRecord>,
    pub splice_flanks: Vec<SpliceFlankRecord>,
    pub microbial_k: u8,
    pub microbial_stride_shift: u8,
    pub microbial_taxa: Vec<MicrobialTaxonRecord>,
    pub microbial_kmers: Vec<u64>,
    /// Optional sorted per-locus normal MSI Panel-of-Normals records (emitted as `.gann v1`
    /// section `15` when non-empty).
    pub msi_pon: Vec<MsiPonRecord>,
}

/// Write a validated, 64-byte-aligned canonical `.gann v1` (`GENANN01`) file atomically via
/// [`genomics_core::container::write_section_container`].
///
/// Emits unified bitflags (`FLAG_HAS_SECTION_CRC32`, `FLAG_HAS_CELL_LINES`,
/// `GANN_FLAG_HAS_SPLICE_FLANKS`, `GANN_FLAG_HAS_MICROBIAL`, `GANN_FLAG_HAS_PON`,
/// `GANN_FLAG_HAS_REDI_SITES`, `GANN_FLAG_HAS_GNOMAD_INDELS`, `GANN_FLAG_HAS_MSI_PON`),
/// 128-byte [`GannHeader`] + section-table CRC32, and per-section CRC32 checksums across 13 base
/// sections plus optional additive `GnomadIndels` (`tag = 14`) and `MsiPon` (`tag = 15`) when
/// non-empty, preserving full compatibility with 13-section readers when omitted.
pub fn write_gann(path: &Path, buf: &GannBuffers) -> Result<u64> {
    let mut sections: Vec<SectionPayload<'_>> = Vec::with_capacity(GannSectionTag::COUNT);
    sections.extend_from_slice(&[
        SectionPayload {
            tag: GannSectionTag::StringPool as u32,
            bytes: &buf.string_pool,
            elem_count: buf.string_pool.len() as u64,
        },
        SectionPayload {
            tag: GannSectionTag::Chroms as u32,
            bytes: bytemuck::cast_slice(&buf.chroms),
            elem_count: buf.chroms.len() as u64,
        },
        SectionPayload {
            tag: GannSectionTag::GnomadSnps as u32,
            bytes: bytemuck::cast_slice(&buf.gnomad_snps),
            elem_count: buf.gnomad_snps.len() as u64,
        },
        SectionPayload {
            tag: GannSectionTag::RediSites as u32,
            bytes: bytemuck::cast_slice(&buf.redi_sites),
            elem_count: buf.redi_sites.len() as u64,
        },
        SectionPayload {
            tag: GannSectionTag::Hotspots as u32,
            bytes: bytemuck::cast_slice(&buf.hotspots),
            elem_count: buf.hotspots.len() as u64,
        },
        SectionPayload {
            tag: GannSectionTag::PonSites as u32,
            bytes: bytemuck::cast_slice(&buf.pon_sites),
            elem_count: buf.pon_sites.len() as u64,
        },
        SectionPayload {
            tag: GannSectionTag::FpSnps as u32,
            bytes: bytemuck::cast_slice(&buf.fp_snps),
            elem_count: buf.fp_snps.len() as u64,
        },
        SectionPayload {
            tag: GannSectionTag::CellLines as u32,
            bytes: bytemuck::cast_slice(&buf.cell_lines),
            elem_count: buf.cell_lines.len() as u64,
        },
        SectionPayload {
            tag: GannSectionTag::CellLineGenotypes as u32,
            bytes: &buf.cell_line_genotypes,
            elem_count: buf.cell_line_genotypes.len() as u64,
        },
        SectionPayload {
            tag: GannSectionTag::MaskedRegions as u32,
            bytes: bytemuck::cast_slice(&buf.masked_regions),
            elem_count: buf.masked_regions.len() as u64,
        },
        SectionPayload {
            tag: GannSectionTag::SpliceFlanks as u32,
            bytes: bytemuck::cast_slice(&buf.splice_flanks),
            elem_count: buf.splice_flanks.len() as u64,
        },
        SectionPayload {
            tag: GannSectionTag::MicrobialTaxa as u32,
            bytes: bytemuck::cast_slice(&buf.microbial_taxa),
            elem_count: buf.microbial_taxa.len() as u64,
        },
        SectionPayload {
            tag: GannSectionTag::MicrobialKmers as u32,
            bytes: bytemuck::cast_slice(&buf.microbial_kmers),
            elem_count: buf.microbial_kmers.len() as u64,
        },
    ]);
    if !buf.gnomad_indels.is_empty() {
        sections.push(SectionPayload {
            tag: GannSectionTag::GnomadIndels as u32,
            bytes: bytemuck::cast_slice(&buf.gnomad_indels),
            elem_count: buf.gnomad_indels.len() as u64,
        });
    }
    if !buf.msi_pon.is_empty() {
        let mut prev_key: Option<(u32, u32, u32)> = None;
        for (i, m) in buf.msi_pon.iter().enumerate() {
            if m.start_1based == 0 || m.end_1based < m.start_1based {
                return Err(AnnoError::InvalidAnn(format!(
                    "write_gann MsiPon[{i}] invalid coordinates {}..={}",
                    m.start_1based, m.end_1based
                )));
            }
            if m.motif_len == 0 || m.ref_repeats == 0 {
                return Err(AnnoError::InvalidAnn(format!(
                    "write_gann MsiPon[{i}] invalid motif_len={} / ref_repeats={} (both must be >= 1)",
                    m.motif_len, m.ref_repeats
                )));
            }
            let key = (m.chrom_id, m.start_1based, m.end_1based);
            if let Some(prev) = prev_key {
                if prev >= key {
                    return Err(AnnoError::InvalidAnn(format!(
                        "write_gann MsiPon[{i}] must be strictly ascending without duplicates: prev {:?} >= cur {:?}",
                        prev, key
                    )));
                }
            }
            prev_key = Some(key);
        }
        sections.push(SectionPayload {
            tag: GannSectionTag::MsiPon as u32,
            bytes: bytemuck::cast_slice(&buf.msi_pon),
            elem_count: buf.msi_pon.len() as u64,
        });
    }

    let mut flags = buf.flags | FLAG_HAS_SECTION_CRC32;
    if !buf.cell_lines.is_empty() {
        flags |= FLAG_HAS_CELL_LINES;
    }
    if !buf.splice_flanks.is_empty() {
        flags |= GANN_FLAG_HAS_SPLICE_FLANKS;
    }
    if !buf.microbial_taxa.is_empty() && !buf.microbial_kmers.is_empty() {
        flags |= GANN_FLAG_HAS_MICROBIAL;
    }
    if !buf.pon_sites.is_empty() {
        flags |= GANN_FLAG_HAS_PON;
    }
    if !buf.redi_sites.is_empty() {
        flags |= GANN_FLAG_HAS_REDI_SITES;
    }
    if !buf.gnomad_indels.is_empty() {
        flags |= GANN_FLAG_HAS_GNOMAD_INDELS;
    }
    if !buf.msi_pon.is_empty() {
        flags |= GANN_FLAG_HAS_MSI_PON;
    }

    let gt_stride_bytes = if buf.gt_stride_bytes > 0 {
        buf.gt_stride_bytes
    } else if !buf.cell_lines.is_empty()
        && !buf.cell_line_genotypes.is_empty()
        && buf
            .cell_line_genotypes
            .len()
            .is_multiple_of(buf.cell_lines.len())
    {
        (buf.cell_line_genotypes.len() / buf.cell_lines.len()) as u32
    } else {
        buf.fp_snps.len().div_ceil(4) as u32
    };

    let header = GannHeader {
        magic: GANN_MAGIC,
        format_version: ANN_VERSION,
        flags,
        section_count: sections.len() as u32,
        header_crc32: 0,
        num_chroms: buf.chroms.len() as u32,
        num_gnomad_snps: buf.gnomad_snps.len() as u32,
        num_redi_sites: buf.redi_sites.len() as u32,
        num_hotspots: buf.hotspots.len() as u32,
        num_pon_sites: buf.pon_sites.len() as u32,
        num_fp_snps: buf.fp_snps.len() as u32,
        num_cell_lines: buf.cell_lines.len() as u32,
        gt_stride_bytes,
        num_masked_regions: buf.masked_regions.len() as u32,
        num_splice_flanks: buf.splice_flanks.len() as u32,
        num_microbial_taxa: buf.microbial_taxa.len() as u32,
        microbial_k: buf.microbial_k,
        microbial_stride_shift: buf.microbial_stride_shift,
        _pad0: 0,
        num_microbial_kmers: buf.microbial_kmers.len() as u64,
        _reserved: [0u32; 12],
    };

    let written = write_section_container(path, header, &sections, |hdr, table| {
        hdr.header_crc32 = compute_gann_header_crc32(hdr, table);
    })?;
    Ok(written)
}

/// Complete owned buffers ready to serialize into a Loris/Drongo `.lann v1` (`LORISAN1`) file.
#[derive(Clone, Debug, Default)]
pub struct LannBuffers {
    pub flags: u32,
    pub gt_stride_bytes: u32,
    pub string_pool: Vec<u8>,
    pub chroms: Vec<LannChromRecord>,
    pub gnomad_snps: Vec<GnomadSnpRecord>,
    pub redi_sites: Vec<RediSiteRecord>,
    pub hotspots: Vec<HotspotRecord>,
    pub fp_snps: Vec<FpSnpRecord>,
    pub cell_lines: Vec<CellLineRecord>,
    pub cell_line_genotypes: Vec<u8>,
    pub masked_regions: Vec<MaskedRegionRecord>,
    pub splice_flanks: Vec<SpliceFlankRecord>,
    pub microbial_k: u8,
    pub microbial_stride_shift: u8,
    pub microbial_taxa: Vec<MicrobialTaxonRecord>,
    pub microbial_kmers: Vec<u64>,
}

/// Write a validated, 64-byte-aligned `.lann v1` (`LORISAN1`) file atomically (via `.tmp` + rename).
///
/// Emits exact Loris-compatible flags (`LANN_FLAG_*`), header+table CRC32, and per-section CRC32s.
pub fn write_lann(path: &Path, buf: &LannBuffers) -> Result<u64> {
    let sections: [(LannSectionTag, &[u8], u64); LannSectionTag::COUNT] = [
        (
            LannSectionTag::StringPool,
            &buf.string_pool,
            buf.string_pool.len() as u64,
        ),
        (
            LannSectionTag::Chroms,
            bytemuck::cast_slice(&buf.chroms),
            buf.chroms.len() as u64,
        ),
        (
            LannSectionTag::GnomadSnps,
            bytemuck::cast_slice(&buf.gnomad_snps),
            buf.gnomad_snps.len() as u64,
        ),
        (
            LannSectionTag::RediSites,
            bytemuck::cast_slice(&buf.redi_sites),
            buf.redi_sites.len() as u64,
        ),
        (
            LannSectionTag::Hotspots,
            bytemuck::cast_slice(&buf.hotspots),
            buf.hotspots.len() as u64,
        ),
        (
            LannSectionTag::FpSnps,
            bytemuck::cast_slice(&buf.fp_snps),
            buf.fp_snps.len() as u64,
        ),
        (
            LannSectionTag::CellLines,
            bytemuck::cast_slice(&buf.cell_lines),
            buf.cell_lines.len() as u64,
        ),
        (
            LannSectionTag::CellLineGenotypes,
            &buf.cell_line_genotypes,
            buf.cell_line_genotypes.len() as u64,
        ),
        (
            LannSectionTag::MaskedRegions,
            bytemuck::cast_slice(&buf.masked_regions),
            buf.masked_regions.len() as u64,
        ),
        (
            LannSectionTag::SpliceFlanks,
            bytemuck::cast_slice(&buf.splice_flanks),
            buf.splice_flanks.len() as u64,
        ),
        (
            LannSectionTag::MicrobialTaxa,
            bytemuck::cast_slice(&buf.microbial_taxa),
            buf.microbial_taxa.len() as u64,
        ),
        (
            LannSectionTag::MicrobialKmers,
            bytemuck::cast_slice(&buf.microbial_kmers),
            buf.microbial_kmers.len() as u64,
        ),
    ];

    let hdr_size = std::mem::size_of::<LannHeader>() as u64;
    let table_size = (LannSectionTag::COUNT * std::mem::size_of::<AnnSectionEntry>()) as u64;
    let mut cur_off = align_up(hdr_size + table_size, SECTION_ALIGN);

    let mut entries = [AnnSectionEntry::zeroed(); LannSectionTag::COUNT];
    for (i, &(tag, bytes, elem_count)) in sections.iter().enumerate() {
        entries[i] = AnnSectionEntry {
            tag: tag as u32,
            crc32: crc32fast::hash(bytes),
            byte_offset: cur_off,
            byte_len: bytes.len() as u64,
            elem_count,
        };
        cur_off = align_up(cur_off + bytes.len() as u64, SECTION_ALIGN);
    }

    let mut flags = buf.flags | FLAG_HAS_SECTION_CRC32;
    if !buf.cell_lines.is_empty() {
        flags |= FLAG_HAS_CELL_LINES;
    }
    if !buf.splice_flanks.is_empty() {
        flags |= LANN_FLAG_HAS_SPLICE_FLANKS;
    }
    if !buf.microbial_taxa.is_empty() && !buf.microbial_kmers.is_empty() {
        flags |= LANN_FLAG_HAS_MICROBIAL;
    }

    let microbial_params = (buf.microbial_k as u32) | ((buf.microbial_stride_shift as u32) << 8);
    let mut header = LannHeader {
        magic: LANN_MAGIC,
        format_version: ANN_VERSION,
        flags,
        section_count: LannSectionTag::COUNT as u16,
        _pad0: 0,
        num_chroms: buf.chroms.len() as u32,
        num_gnomad_snps: buf.gnomad_snps.len() as u32,
        num_redi_sites: buf.redi_sites.len() as u32,
        num_hotspots: buf.hotspots.len() as u32,
        num_fp_snps: buf.fp_snps.len() as u32,
        num_cell_lines: buf.cell_lines.len() as u32,
        num_masked_regions: buf.masked_regions.len() as u32,
        num_splice_flanks: buf.splice_flanks.len() as u32,
        gt_stride_bytes: buf.gt_stride_bytes,
        header_crc32: 0,
        num_microbial_taxa: buf.microbial_taxa.len() as u32,
        num_microbial_kmers: buf.microbial_kmers.len() as u32,
        microbial_params,
        _reserved: [0u32; 6],
    };
    header.header_crc32 = compute_lann_header_crc32(&header, &entries);

    write_aligned_atomic(
        path,
        bytemuck::bytes_of(&header),
        &entries,
        &sections.iter().map(|&(_, b, _)| b).collect::<Vec<_>>(),
    )
}

/// Complete owned buffers ready to serialize into a Spurfowl `.sann v1` (`SPURAN01`) file.
#[derive(Clone, Debug, Default)]
pub struct SannBuffers {
    pub flags: u32,
    pub string_pool: Vec<u8>,
    pub chroms: Vec<SannChromRecord>,
    pub gnomad_snps: Vec<GnomadSnpRecord>,
    pub hotspots: Vec<HotspotRecord>,
    pub pon_sites: Vec<PonSiteRecord>,
    pub fp_snps: Vec<FpSnpRecord>,
    pub cell_lines: Vec<CellLineRecord>,
    pub cell_line_genotypes: Vec<u8>,
    pub masked_regions: Vec<MaskedRegionRecord>,
    pub microbial_k: u8,
    pub microbial_stride_shift: u8,
    pub microbial_taxa: Vec<MicrobialTaxonRecord>,
    pub microbial_kmers: Vec<u64>,
}

/// Write a validated, 64-byte-aligned `.sann v1` (`SPURAN01`) file atomically (via `.tmp` + rename).
///
/// Emits exact Spurfowl-compatible flags (`SANN_FLAG_*`), header-only CRC32, and per-section CRC32s.
pub fn write_sann(path: &Path, buf: &SannBuffers) -> Result<u64> {
    let sections: [(SannSectionTag, &[u8], u64); SannSectionTag::COUNT] = [
        (
            SannSectionTag::StringPool,
            &buf.string_pool,
            buf.string_pool.len() as u64,
        ),
        (
            SannSectionTag::Chroms,
            bytemuck::cast_slice(&buf.chroms),
            buf.chroms.len() as u64,
        ),
        (
            SannSectionTag::GnomadSnps,
            bytemuck::cast_slice(&buf.gnomad_snps),
            buf.gnomad_snps.len() as u64,
        ),
        (
            SannSectionTag::Hotspots,
            bytemuck::cast_slice(&buf.hotspots),
            buf.hotspots.len() as u64,
        ),
        (
            SannSectionTag::PonSites,
            bytemuck::cast_slice(&buf.pon_sites),
            buf.pon_sites.len() as u64,
        ),
        (
            SannSectionTag::FpSnps,
            bytemuck::cast_slice(&buf.fp_snps),
            buf.fp_snps.len() as u64,
        ),
        (
            SannSectionTag::CellLines,
            bytemuck::cast_slice(&buf.cell_lines),
            buf.cell_lines.len() as u64,
        ),
        (
            SannSectionTag::CellLineGenotypes,
            &buf.cell_line_genotypes,
            buf.cell_line_genotypes.len() as u64,
        ),
        (
            SannSectionTag::MaskedRegions,
            bytemuck::cast_slice(&buf.masked_regions),
            buf.masked_regions.len() as u64,
        ),
        (
            SannSectionTag::MicrobialTaxa,
            bytemuck::cast_slice(&buf.microbial_taxa),
            buf.microbial_taxa.len() as u64,
        ),
        (
            SannSectionTag::MicrobialKmers,
            bytemuck::cast_slice(&buf.microbial_kmers),
            buf.microbial_kmers.len() as u64,
        ),
    ];

    let hdr_size = std::mem::size_of::<SannHeader>() as u64;
    let table_size = (SannSectionTag::COUNT * std::mem::size_of::<AnnSectionEntry>()) as u64;
    let mut cur_off = align_up(hdr_size + table_size, SECTION_ALIGN);

    let mut entries = [AnnSectionEntry::zeroed(); SannSectionTag::COUNT];
    for (i, &(tag, bytes, elem_count)) in sections.iter().enumerate() {
        entries[i] = AnnSectionEntry {
            tag: tag as u32,
            crc32: crc32fast::hash(bytes),
            byte_offset: cur_off,
            byte_len: bytes.len() as u64,
            elem_count,
        };
        cur_off = align_up(cur_off + bytes.len() as u64, SECTION_ALIGN);
    }

    let mut flags = buf.flags | FLAG_HAS_SECTION_CRC32;
    if !buf.cell_lines.is_empty() {
        flags |= FLAG_HAS_CELL_LINES;
    }
    if !buf.microbial_kmers.is_empty() {
        flags |= SANN_FLAG_HAS_MICROBIAL;
    }
    if !buf.pon_sites.is_empty() {
        flags |= SANN_FLAG_HAS_PON;
    }

    let mut header = SannHeader {
        magic: SANN_MAGIC,
        format_version: ANN_VERSION,
        flags,
        section_count: SannSectionTag::COUNT as u32,
        num_chroms: buf.chroms.len() as u32,
        num_gnomad_snps: buf.gnomad_snps.len() as u32,
        num_hotspots: buf.hotspots.len() as u32,
        num_pon_sites: buf.pon_sites.len() as u32,
        num_fp_snps: buf.fp_snps.len() as u32,
        num_cell_lines: buf.cell_lines.len() as u32,
        num_masked_regions: buf.masked_regions.len() as u32,
        num_microbial_taxa: buf.microbial_taxa.len() as u32,
        microbial_k: buf.microbial_k,
        microbial_stride_shift: buf.microbial_stride_shift,
        _pad0: 0,
        num_microbial_kmers: buf.microbial_kmers.len() as u64,
        header_crc32: 0,
        _reserved: [0u32; 5],
    };
    header.header_crc32 = compute_sann_header_crc32(&header);

    write_aligned_atomic(
        path,
        bytemuck::bytes_of(&header),
        &entries,
        &sections.iter().map(|&(_, b, _)| b).collect::<Vec<_>>(),
    )
}

fn write_aligned_atomic(
    path: &Path,
    hdr_bytes: &[u8],
    entries: &[AnnSectionEntry],
    payloads: &[&[u8]],
) -> Result<u64> {
    let tmp_path = path.with_extension("tmp.ann");
    let file = File::create(&tmp_path).map_err(|e| AnnoError::io_path(&tmp_path, e))?;
    let mut w = BufWriter::with_capacity(256 * 1024, file);
    let zeros = [0u8; SECTION_ALIGN as usize];

    w.write_all(hdr_bytes)
        .map_err(|e| AnnoError::io_path(&tmp_path, e))?;
    w.write_all(bytemuck::cast_slice(entries))
        .map_err(|e| AnnoError::io_path(&tmp_path, e))?;
    let mut pos = (hdr_bytes.len() + std::mem::size_of_val(entries)) as u64;

    for (entry, bytes) in entries.iter().zip(payloads.iter()) {
        if entry.byte_offset > pos {
            let pad = (entry.byte_offset - pos) as usize;
            w.write_all(&zeros[..pad])
                .map_err(|e| AnnoError::io_path(&tmp_path, e))?;
            pos = entry.byte_offset;
        }
        w.write_all(bytes)
            .map_err(|e| AnnoError::io_path(&tmp_path, e))?;
        pos += bytes.len() as u64;
    }
    let aligned_end = align_up(pos, SECTION_ALIGN);
    if aligned_end > pos {
        let pad = (aligned_end - pos) as usize;
        w.write_all(&zeros[..pad])
            .map_err(|e| AnnoError::io_path(&tmp_path, e))?;
        pos = aligned_end;
    }

    w.flush().map_err(|e| AnnoError::io_path(&tmp_path, e))?;
    drop(w);
    std::fs::rename(&tmp_path, path).map_err(|e| AnnoError::io_path(path, e))?;
    Ok(pos)
}

#[cfg(test)]
mod tests {
    use super::*;
    use genomics_core::container::StringPoolBuilder;

    #[test]
    fn lann_v1_roundtrip_flags_and_lookups() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("test.lann");

        let mut pool = StringPoolBuilder::new();
        let c_name = pool.push("chr7");
        let c_canon = pool.push("7");
        let ref_s = pool.push("A");
        let alt_s = pool.push("T");
        let gene_s = pool.push("BRAF");
        let label_s = pool.push("V600E");
        let mid_s = pool.push("ACH-000001");
        let cname_s = pool.push("A375");
        let pid_s = pool.push("PT-001");
        let lin_s = pool.push("Skin");
        let syn_s = pool.push("A-375");
        let mask_lbl = pool.push("HLA-A");
        let tax_name = pool.push("Mycoplasma_hyorhinis");
        let tax_acc = pool.push("NC_014448.1");

        // 4 FP SNPs -> stride = 4 bytes (4-byte aligned)
        let gt_row: [u8; 4] = [0b11_10_01_00, 0, 0, 0]; // [HomRef, Het, HomAlt, Missing]
        let flank = SpliceFlankRecord::new(0, 140753337, true, true, b"GTAAGTACGTACGTAC").unwrap();

        let buf = LannBuffers {
            flags: 0,
            gt_stride_bytes: 4,
            string_pool: pool.into_bytes(),
            chroms: vec![LannChromRecord {
                name: c_name,
                canonical_name: c_canon,
                gnomad_offset: 0,
                gnomad_count: 1,
                redi_offset: 0,
                redi_count: 1,
                hotspot_offset: 0,
                hotspot_count: 1,
                fp_offset: 0,
                fp_count: 4,
                mask_offset: 0,
                mask_count: 1,
                flank_offset: 0,
                flank_count: 1,
            }],
            gnomad_snps: vec![GnomadSnpRecord::new(
                0,
                140753336,
                0.25,
                0,
                2,
                GNOMAD_FLAG_COMMON_BAF,
            )],
            redi_sites: vec![RediSiteRecord::new(
                0,
                140753400,
                0,
                2,
                RediSiteRecord::STRAND_POS,
                true,
            )],
            hotspots: vec![HotspotRecord {
                chrom_id: 0,
                pos: 140753336,
                ref_seq: ref_s,
                alt_seq: alt_s,
                gene_name: gene_s,
                label: label_s,
                flags: HOTSPOT_FLAG_CANCER_HOTSPOT,
                _pad: 0,
            }],
            fp_snps: vec![
                FpSnpRecord::new(0, 100, 0.45, 0, 2, 0),
                FpSnpRecord::new(0, 200, 0.40, 1, 3, 0),
                FpSnpRecord::new(0, 300, 0.35, 2, 0, 0),
                FpSnpRecord::new(0, 400, 0.30, 3, 1, FP_FLAG_CHRX),
            ],
            cell_lines: vec![CellLineRecord::new_lann(
                mid_s,
                cname_s,
                pid_s,
                lin_s,
                syn_s,
                0,
                CELLLINE_SEX_XX | CELLLINE_FLAG_MSI_HIGH,
            )],
            cell_line_genotypes: gt_row.to_vec(),
            masked_regions: vec![MaskedRegionRecord {
                chrom_id: 0,
                start: 1000,
                end: 2000,
                kind: MaskedRegionKind::Hla.to_lann_u32(),
                label: mask_lbl,
            }],
            splice_flanks: vec![flank],
            microbial_k: 21,
            microbial_stride_shift: 2,
            microbial_taxa: vec![MicrobialTaxonRecord {
                name: tax_name,
                accession: tax_acc,
                category: MicrobialCategory::Mycoplasma as u32,
                indexed_kmers: 1,
            }],
            microbial_kmers: vec![pack_microbial_entry(0x123456, 0)],
        };

        let nbytes = write_lann(&path, &buf).unwrap();
        assert_eq!(nbytes % SECTION_ALIGN, 0);

        let ann = MmapAnn::open(&path).unwrap();
        ann.verify_section_crcs().unwrap();
        assert_eq!(ann.kind(), AnnDbKind::LannV1);
        assert!(ann.has_section_crc32());
        assert!(ann.has_cell_lines());
        assert!(ann.has_splice_flanks());
        assert!(ann.has_microbial());
        assert!(!ann.has_pon());
        assert!(ann.has_redi_sites());
        // Verify exact bit positions on disk for LORISAN1
        assert_ne!(ann.raw_flags() & LANN_FLAG_HAS_SPLICE_FLANKS, 0);
        assert_ne!(ann.raw_flags() & LANN_FLAG_HAS_MICROBIAL, 0);

        assert_eq!(ann.chrom_names(), &["chr7"]);
        assert_eq!(ann.chrom_canonical_names(), &["7"]);
        assert_eq!(ann.microbial_k(), 21);
        assert_eq!(ann.microbial_stride_shift(), 2);

        // Lookups
        assert!(ann.find_gnomad(0, 140753336, b'A', b'G').is_some());
        assert_eq!(ann.find_redi(0, 140753400).len(), 1);
        assert!(ann.find_redi(0, 140753400)[0].is_alu());
        assert_eq!(ann.find_hotspots(0, 140753336).len(), 1);
        assert_eq!(ann.find_microbial_taxon(0x123456), Some(0));
        assert_eq!(ann.find_microbial_taxon(0x999999), None);

        // Cell-line tail & genotype verification
        assert_eq!(ann.cell_line_sex_code(0), CELLLINE_SEX_XX);
        assert!(ann.cell_line_is_msi_high(0));
        assert_eq!(ann.cell_line_genotype(0, 0), CellLineGenotype::HomRef);
        assert_eq!(ann.cell_line_genotype(0, 1), CellLineGenotype::Het);
        assert_eq!(ann.cell_line_genotype(0, 2), CellLineGenotype::HomAlt);
        assert_eq!(ann.cell_line_genotype(0, 3), CellLineGenotype::Missing);

        // Masked region discriminant reconciliation
        let mr = ann.find_masked_region(0, 1500).unwrap();
        assert_eq!(ann.masked_region_kind(mr), MaskedRegionKind::Hla);
    }

    #[test]
    fn sann_v1_roundtrip_reconciles_flags_crc_and_cellline_tail() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("test.sann");

        let mut pool = StringPoolBuilder::new();
        let c_name = pool.push("chr17");
        let pon_ref = pool.push("C");
        let pon_alt = pool.push("T");
        let mid_s = pool.push("ACH-000002");
        let cname_s = pool.push("K562");
        let pid_s = pool.push("PT-002");
        let lin_s = pool.push("Myeloid");
        let syn_s = pool.push("");
        let mask_lbl = pool.push("HLA-B");
        let tax_name = pool.push("Cas9_Vector");
        let tax_acc = pool.push("VEC_001");

        // 2 FP SNPs -> row stride = 1 byte
        let buf = SannBuffers {
            flags: 0,
            string_pool: pool.into_bytes(),
            chroms: vec![SannChromRecord { name: c_name }],
            gnomad_snps: vec![GnomadSnpRecord::new(0, 7675088, 0.0001, 1, 3, 0)],
            hotspots: Vec::new(),
            pon_sites: vec![PonSiteRecord {
                chrom_id: 0,
                pos: 7675100,
                ref_seq: pon_ref,
                alt_seq: pon_alt,
                pon_count: 14,
                _pad: 0,
            }],
            fp_snps: vec![
                FpSnpRecord::new(0, 500, 0.48, 0, 2, 0),
                FpSnpRecord::new(0, 600, 0.42, 1, 3, 0),
            ],
            cell_lines: vec![CellLineRecord::new_sann(
                mid_s,
                cname_s,
                pid_s,
                lin_s,
                syn_s,
                CELLLINE_SEX_XY,
            )],
            cell_line_genotypes: vec![0b00_00_10_01], // [Het, HomAlt]
            masked_regions: vec![MaskedRegionRecord {
                chrom_id: 0,
                start: 100,
                end: 200,
                kind: MaskedRegionKind::Hla.to_sann_u32(), // 0 in .sann vs 2 in .lann!
                label: mask_lbl,
            }],
            microbial_k: 25,
            microbial_stride_shift: 3,
            microbial_taxa: vec![MicrobialTaxonRecord {
                name: tax_name,
                accession: tax_acc,
                category: MicrobialCategory::VectorCassette as u32,
                indexed_kmers: 1,
            }],
            microbial_kmers: vec![pack_microbial_entry(0xABCDEF, 0)],
        };

        write_sann(&path, &buf).unwrap();

        let ann = MmapAnn::open(&path).unwrap();
        ann.verify_section_crcs().unwrap();
        assert_eq!(ann.kind(), AnnDbKind::SannV1);
        // Reconciled flags: in SPURAN01, bit 2 = MICROBIAL and bit 3 = PON!
        assert_ne!(ann.raw_flags() & SANN_FLAG_HAS_MICROBIAL, 0);
        assert_ne!(ann.raw_flags() & SANN_FLAG_HAS_PON, 0);
        assert!(ann.has_microbial());
        assert!(ann.has_pon());
        assert!(!ann.has_splice_flanks());
        assert!(!ann.has_redi_sites());

        // PoN lookup & header CRC32 accessor
        assert_ne!(ann.header_crc32(), 0);
        assert_eq!(ann.find_gnomad_at(0, 7675088).len(), 1);
        assert_eq!(ann.find_pon_at(0, 7675100).len(), 1);
        let pon = ann.find_pon(0, 7675100, "C", "T").unwrap();
        assert_eq!(pon.pon_count, 14);

        // CellLineRecord tail0=flags in .sann v1!
        assert_eq!(ann.cell_line_sex_code(0), CELLLINE_SEX_XY);
        assert!(!ann.cell_line_is_msi_high(0));
        assert_eq!(ann.cell_line_genotype(0, 0), CellLineGenotype::Het);
        assert_eq!(ann.cell_line_genotype(0, 1), CellLineGenotype::HomAlt);

        // MaskedRegionKind discriminant 0 in .sann decodes to unified Hla
        let mr = ann.find_masked_region(0, 150).unwrap();
        assert_eq!(ann.masked_region_kind(mr), MaskedRegionKind::Hla);

        // MicrobialCategory::VectorCassette = 4 survives cleanly
        assert_eq!(
            MicrobialCategory::from_u32(ann.microbial_taxa()[0].category),
            MicrobialCategory::VectorCassette
        );
    }

    #[test]
    fn detects_corrupted_section_and_header_crc() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("corrupt.sann");

        let mut pool = StringPoolBuilder::new();
        let c_name = pool.push("chr1");
        let buf = SannBuffers {
            string_pool: pool.into_bytes(),
            chroms: vec![SannChromRecord { name: c_name }],
            gnomad_snps: vec![GnomadSnpRecord::new(0, 1000, 0.5, 0, 2, 0)],
            ..Default::default()
        };
        write_sann(&path, &buf).unwrap();

        // Corrupt a byte in the payload -> open succeeds, verify_section_crcs fails.
        let mut raw = std::fs::read(&path).unwrap();
        let last = raw.len() - 65; // inside the last non-padding payload area or string pool
        raw[last] ^= 0xFF;
        // Ensure we flip inside a section by flipping byte at string_pool offset
        let mut raw_sec = std::fs::read(&path).unwrap();
        let table_off = std::mem::size_of::<SannHeader>();
        let first_entry: AnnSectionEntry =
            *bytemuck::from_bytes(&raw_sec[table_off..table_off + 32]);
        raw_sec[first_entry.byte_offset as usize] ^= 0x01;
        let bad_sec = dir.path().join("bad_sec.sann");
        std::fs::write(&bad_sec, &raw_sec).unwrap();
        let ann = MmapAnn::open(&bad_sec).unwrap();
        assert!(ann.verify_section_crcs().is_err());

        // Corrupt a header byte -> open itself fails with CRC32 mismatch.
        let mut raw_hdr = std::fs::read(&path).unwrap();
        raw_hdr[12] ^= 0x01;
        let bad_hdr = dir.path().join("bad_hdr.sann");
        std::fs::write(&bad_hdr, &raw_hdr).unwrap();
        assert!(MmapAnn::open(&bad_hdr).is_err());
    }

    #[test]
    fn opens_legacy_10_section_lann_v1_without_microbial() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("legacy10.lann");

        let mut pool = StringPoolBuilder::new();
        let c_name = pool.push("chr1");
        let c_canon = pool.push("1");
        let pool_bytes = pool.into_bytes();
        let chroms = vec![LannChromRecord {
            name: c_name,
            canonical_name: c_canon,
            gnomad_offset: 0,
            gnomad_count: 1,
            redi_offset: 0,
            redi_count: 0,
            hotspot_offset: 0,
            hotspot_count: 0,
            fp_offset: 0,
            fp_count: 0,
            mask_offset: 0,
            mask_count: 0,
            flank_offset: 0,
            flank_count: 0,
        }];
        let gnomad = vec![GnomadSnpRecord::new(0, 12345, 0.12, 0, 2, 0)];

        let hdr_size = std::mem::size_of::<LannHeader>() as u64;
        let table_size =
            (LannSectionTag::LEGACY_V1_COUNT * std::mem::size_of::<AnnSectionEntry>()) as u64;
        let mut cur_off = align_up(hdr_size + table_size, SECTION_ALIGN);
        let payloads: [(LannSectionTag, &[u8], u64); 10] = [
            (LannSectionTag::StringPool, &pool_bytes, pool_bytes.len() as u64),
            (LannSectionTag::Chroms, bytemuck::cast_slice(&chroms), 1),
            (LannSectionTag::GnomadSnps, bytemuck::cast_slice(&gnomad), 1),
            (LannSectionTag::RediSites, &[], 0),
            (LannSectionTag::Hotspots, &[], 0),
            (LannSectionTag::FpSnps, &[], 0),
            (LannSectionTag::CellLines, &[], 0),
            (LannSectionTag::CellLineGenotypes, &[], 0),
            (LannSectionTag::MaskedRegions, &[], 0),
            (LannSectionTag::SpliceFlanks, &[], 0),
        ];
        let mut entries = [AnnSectionEntry::zeroed(); 10];
        for (i, &(tag, bytes, count)) in payloads.iter().enumerate() {
            entries[i] = AnnSectionEntry {
                tag: tag as u32,
                crc32: crc32fast::hash(bytes),
                byte_offset: cur_off,
                byte_len: bytes.len() as u64,
                elem_count: count,
            };
            cur_off = align_up(cur_off + bytes.len() as u64, SECTION_ALIGN);
        }
        let mut hdr = LannHeader {
            magic: LANN_MAGIC,
            format_version: ANN_VERSION,
            flags: FLAG_HAS_SECTION_CRC32,
            section_count: LannSectionTag::LEGACY_V1_COUNT as u16,
            _pad0: 0,
            num_chroms: 1,
            num_gnomad_snps: 1,
            num_redi_sites: 0,
            num_hotspots: 0,
            num_fp_snps: 0,
            num_cell_lines: 0,
            num_masked_regions: 0,
            num_splice_flanks: 0,
            gt_stride_bytes: 0,
            header_crc32: 0,
            num_microbial_taxa: 0,
            num_microbial_kmers: 0,
            microbial_params: 0,
            _reserved: [0u32; 6],
        };
        hdr.header_crc32 = compute_lann_header_crc32(&hdr, &entries);
        write_aligned_atomic(
            &path,
            bytemuck::bytes_of(&hdr),
            &entries,
            &payloads.iter().map(|&(_, b, _)| b).collect::<Vec<_>>(),
        )
        .unwrap();

        let ann = MmapAnn::open(&path).unwrap();
        ann.verify_section_crcs().unwrap();
        assert_eq!(ann.kind(), AnnDbKind::LannV1);
        assert_eq!(ann.format(), AnnFormat::LannV1);
        assert_eq!(ann.magic(), LANN_MAGIC);
        assert!(ann.gann_header().is_none());
        assert!(!ann.has_microbial());
        assert!(ann.find_gnomad(0, 12345, b'A', b'G').is_some());
        assert!(!ann.has_gnomad_indels());
        assert!(ann.gnomad_indels().is_empty());
        assert_eq!(ann.find_gnomad_variant_af(0, 12345, b"A", b"G"), Some(0.12));
        assert_eq!(ann.find_gnomad_variant_af(0, 12345, b"AT", b"A"), None);
    }

    #[test]
    fn gann_v1_roundtrip_all_13_sections_and_lossless_masks() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("unified.gann");

        let mut pool = StringPoolBuilder::new();
        let c1_name = pool.push("chr7");
        let c1_canon = pool.push("7");
        let c2_name = pool.push("chr17");
        let c2_canon = pool.push("17");
        let ref_a = pool.push("A");
        let alt_t = pool.push("T");
        let ref_c = pool.push("C");
        let gene_braf = pool.push("BRAF");
        let lbl_v600e = pool.push("V600E");
        let mid1 = pool.push("ACH-000001");
        let cname1 = pool.push("A375");
        let pid1 = pool.push("PT-001");
        let lin1 = pool.push("Skin");
        let syn1 = pool.push("A-375");
        let mid2 = pool.push("ACH-000002");
        let cname2 = pool.push("K562");
        let pid2 = pool.push("PT-002");
        let lin2 = pool.push("Myeloid");
        let syn2 = pool.push("K-562");
        let tax_name = pool.push("Mycoplasma_hyorhinis");
        let tax_acc = pool.push("NC_014448.1");

        let all_mask_kinds = [
            MaskedRegionKind::Imprinted,
            MaskedRegionKind::Hla,
            MaskedRegionKind::IgTcr,
            MaskedRegionKind::ChrXClonal,
            MaskedRegionKind::LowMappability,
            MaskedRegionKind::SegDupParalog,
            MaskedRegionKind::LowComplexity,
            MaskedRegionKind::Custom,
        ];
        let mut masked_regions = Vec::new();
        for (i, &mk) in all_mask_kinds.iter().enumerate() {
            let s = (i as u32 + 1) * 1_000;
            let lbl = pool.push(&format!("MASK_{i}"));
            masked_regions.push(MaskedRegionRecord {
                chrom_id: 0,
                start: s,
                end: s + 500,
                kind: mk.to_gann_u32(),
                label: lbl,
            });
        }

        // 4 FP SNPs -> 4-byte aligned row stride = 4 bytes per cell line
        let mut gt_blob = Vec::new();
        gt_blob.extend_from_slice(&[0b11_10_01_00, 0, 0, 0]); // line 0: [HomRef, Het, HomAlt, Missing]
        gt_blob.extend_from_slice(&[0b00_01_10_11, 0, 0, 0]); // line 1: [Missing, HomAlt, Het, HomRef]

        let flank =
            SpliceFlankRecord::new(0, 140_753_337, true, true, b"GTAAGTACGTACGTAC").unwrap();

        let buf = GannBuffers {
            flags: 0,
            gt_stride_bytes: 4,
            string_pool: pool.into_bytes(),
            chroms: vec![
                GannChromRecord {
                    name: c1_name,
                    canonical_name: c1_canon,
                    gnomad_offset: 0,
                    gnomad_count: 1,
                    redi_offset: 0,
                    redi_count: 1,
                    hotspot_offset: 0,
                    hotspot_count: 1,
                    pon_offset: 0,
                    pon_count: 0,
                    fp_offset: 0,
                    fp_count: 2,
                    mask_offset: 0,
                    mask_count: masked_regions.len() as u32,
                    flank_offset: 0,
                    flank_count: 1,
                },
                GannChromRecord {
                    name: c2_name,
                    canonical_name: c2_canon,
                    gnomad_offset: 1,
                    gnomad_count: 1,
                    redi_offset: 1,
                    redi_count: 0,
                    hotspot_offset: 1,
                    hotspot_count: 0,
                    pon_offset: 0,
                    pon_count: 1,
                    fp_offset: 2,
                    fp_count: 2,
                    mask_offset: masked_regions.len() as u32,
                    mask_count: 0,
                    flank_offset: 1,
                    flank_count: 0,
                },
            ],
            gnomad_snps: vec![
                GnomadSnpRecord::new(0, 140_753_336, 0.25, 0, 2, GNOMAD_FLAG_COMMON_BAF),
                GnomadSnpRecord::new(1, 7_675_088, 0.0005, 1, 3, 0),
            ],
            gnomad_indels: Vec::new(),
            redi_sites: vec![RediSiteRecord::new(
                0,
                140_753_400,
                0,
                2,
                RediSiteRecord::STRAND_POS,
                true,
            )],
            hotspots: vec![HotspotRecord {
                chrom_id: 0,
                pos: 140_753_336,
                ref_seq: ref_a,
                alt_seq: alt_t,
                gene_name: gene_braf,
                label: lbl_v600e,
                flags: HOTSPOT_FLAG_CANCER_HOTSPOT | HOTSPOT_FLAG_CLINVAR_PATH,
                _pad: 0,
            }],
            pon_sites: vec![PonSiteRecord {
                chrom_id: 1,
                pos: 7_675_100,
                ref_seq: ref_c,
                alt_seq: alt_t,
                pon_count: 17,
                _pad: 0,
            }],
            fp_snps: vec![
                FpSnpRecord::new(0, 100, 0.45, 0, 2, 0),
                FpSnpRecord::new(0, 200, 0.40, 1, 3, FP_FLAG_3P_ENRICHED),
                FpSnpRecord::new(1, 300, 0.35, 2, 0, 0),
                FpSnpRecord::new(1, 400, 0.30, 3, 1, FP_FLAG_CHRX),
            ],
            cell_lines: vec![
                CellLineRecord::new_gann(
                    mid1,
                    cname1,
                    pid1,
                    lin1,
                    syn1,
                    0,
                    CELLLINE_SEX_XX | CELLLINE_FLAG_MSI_HIGH,
                ),
                CellLineRecord::new_gann(mid2, cname2, pid2, lin2, syn2, 4, CELLLINE_SEX_XY),
            ],
            cell_line_genotypes: gt_blob,
            masked_regions,
            splice_flanks: vec![flank],
            microbial_k: 25,
            microbial_stride_shift: 2,
            microbial_taxa: vec![MicrobialTaxonRecord {
                name: tax_name,
                accession: tax_acc,
                category: MicrobialCategory::Mycoplasma as u32,
                indexed_kmers: 1,
            }],
            microbial_kmers: vec![pack_microbial_entry(0xCAFEBABE, 0)],
            msi_pon: Vec::new(),
        };

        let nbytes = write_gann(&path, &buf).unwrap();
        assert_eq!(nbytes % SECTION_ALIGN, 0);

        let ann = MmapAnn::open(&path).unwrap();
        ann.verify_section_crcs().unwrap();

        assert_eq!(ann.format(), AnnFormat::GannV1);
        assert_eq!(ann.format().as_str(), "genomics-rs .gann v1");
        assert_eq!(ann.format().extension(), "gann");
        assert_eq!(ann.magic(), GANN_MAGIC);
        assert_eq!(ann.kind(), AnnDbKind::LannV1);
        assert!(ann.gann_header().is_some());
        assert_eq!(ann.gann_chroms().len(), 2);
        assert!(ann.lann_chroms().is_empty());
        assert!(ann.sann_chroms().is_empty());

        // Unified flags
        assert!(ann.has_section_crc32());
        assert!(ann.has_cell_lines());
        assert!(ann.has_splice_flanks());
        assert!(ann.has_microbial());
        assert!(ann.has_pon());
        assert!(ann.has_redi_sites());
        assert_ne!(ann.raw_flags() & GANN_FLAG_HAS_SPLICE_FLANKS, 0);
        assert_ne!(ann.raw_flags() & GANN_FLAG_HAS_MICROBIAL, 0);
        assert_ne!(ann.raw_flags() & GANN_FLAG_HAS_PON, 0);
        assert_ne!(ann.raw_flags() & GANN_FLAG_HAS_REDI_SITES, 0);

        // Per-chrom O(1) directory slices
        assert_eq!(ann.chrom_names(), &["chr7", "chr17"]);
        assert_eq!(ann.chrom_canonical_names(), &["7", "17"]);
        assert_eq!(ann.chrom_gnomad_snps(0).len(), 1);
        assert_eq!(ann.chrom_gnomad_snps(1).len(), 1);
        assert_eq!(ann.chrom_redi_sites(0).len(), 1);
        assert_eq!(ann.chrom_redi_sites(1).len(), 0);
        assert_eq!(ann.chrom_hotspots(0).len(), 1);
        assert_eq!(ann.chrom_pon_sites(0).len(), 0);
        assert_eq!(ann.chrom_pon_sites(1).len(), 1);
        assert_eq!(ann.chrom_fp_snps(0).len(), 2);
        assert_eq!(ann.chrom_fp_snps(1).len(), 2);
        assert_eq!(ann.chrom_masked_regions(0).len(), 8);
        assert_eq!(ann.chrom_splice_flanks(0).len(), 1);

        // Point lookups
        assert!(ann.find_gnomad(0, 140_753_336, b'A', b'G').is_some());
        assert!(ann.find_gnomad(1, 7_675_088, b'C', b'T').is_some());
        assert_eq!(ann.find_redi(0, 140_753_400).len(), 1);
        assert_eq!(ann.find_hotspots(0, 140_753_336).len(), 1);
        assert_eq!(ann.find_pon(1, 7_675_100, "C", "T").unwrap().pon_count, 17);
        assert_eq!(ann.find_microbial_taxon(0xCAFEBABE), Some(0));
        assert_eq!(ann.microbial_k(), 25);
        assert_eq!(ann.microbial_stride_shift(), 2);

        // Cell lines + genotypes
        assert_eq!(ann.cell_line_sex_code(0), CELLLINE_SEX_XX);
        assert!(ann.cell_line_is_msi_high(0));
        assert_eq!(ann.cell_line_sex_code(1), CELLLINE_SEX_XY);
        assert!(!ann.cell_line_is_msi_high(1));
        assert_eq!(ann.cell_line_gt_slice(0), &[0b11_10_01_00, 0, 0, 0]);
        assert_eq!(ann.cell_line_gt_slice(1), &[0b00_01_10_11, 0, 0, 0]);
        assert_eq!(ann.cell_line_genotype(0, 0), CellLineGenotype::HomRef);
        assert_eq!(ann.cell_line_genotype(0, 1), CellLineGenotype::Het);
        assert_eq!(ann.cell_line_genotype(0, 2), CellLineGenotype::HomAlt);
        assert_eq!(ann.cell_line_genotype(0, 3), CellLineGenotype::Missing);
        assert_eq!(ann.cell_line_genotype(1, 0), CellLineGenotype::Missing);
        assert_eq!(ann.cell_line_genotype(1, 1), CellLineGenotype::HomAlt);
        assert_eq!(ann.cell_line_genotype(1, 2), CellLineGenotype::Het);
        assert_eq!(ann.cell_line_genotype(1, 3), CellLineGenotype::HomRef);

        // All 8 MaskedRegionKind variants survive losslessly
        for (i, &expected) in all_mask_kinds.iter().enumerate() {
            let pos = (i as u32 + 1) * 1_000 + 250;
            let rec = ann.find_masked_region(0, pos).unwrap();
            assert_eq!(ann.masked_region_kind(rec), expected);
        }

        // Legacy 13-section compatibility: gnomad_indels empty -> 13 sections written & read back cleanly
        assert_eq!(ann.gann_header().unwrap().section_count, 13);
        assert!(!ann.has_gnomad_indels());
        assert!(ann.gnomad_indels().is_empty());

        // Summary sanity
        let s = ann.summary();
        assert_eq!(s.num_chroms, 2);
        assert_eq!(s.num_gnomad_snps, 2);
        assert_eq!(s.num_gnomad_indels, 0);
        assert_eq!(s.num_redi_sites, 1);
        assert_eq!(s.num_hotspots, 1);
        assert_eq!(s.num_pon_sites, 1);
        assert_eq!(s.num_fp_snps, 4);
        assert_eq!(s.num_cell_lines, 2);
        assert_eq!(s.num_masked_regions, 8);
        assert_eq!(s.num_splice_flanks, 1);
        assert_eq!(s.num_microbial_taxa, 1);
        assert_eq!(s.num_microbial_kmers, 1);
    }

    #[test]
    fn gann_v1_section14_gnomad_indels_roundtrip_and_legacy_compat() {
        let dir = tempfile::tempdir().unwrap();
        let path14 = dir.path().join("with_indels.gann");

        let mut pool = StringPoolBuilder::new();
        let c0 = pool.push("chr1");
        let c0_b = pool.push("1");
        let c1 = pool.push("chr7");
        let c1_b = pool.push("7");
        let r_at = pool.push("AT");
        let a_a = pool.push("A");
        let r_c = pool.push("C");
        let a_cgta = pool.push("CGTA");
        let r_ac = pool.push("AC");
        let a_gt = pool.push("GT");

        let buf = GannBuffers {
            string_pool: pool.into_bytes(),
            chroms: vec![
                GannChromRecord {
                    name: c0,
                    canonical_name: c0_b,
                    gnomad_offset: 0,
                    gnomad_count: 1,
                    ..GannChromRecord::zeroed()
                },
                GannChromRecord {
                    name: c1,
                    canonical_name: c1_b,
                    gnomad_offset: 1,
                    gnomad_count: 1,
                    ..GannChromRecord::zeroed()
                },
            ],
            gnomad_snps: vec![
                GnomadSnpRecord::new(0, 1000, 0.15, 0, 2, GNOMAD_FLAG_COMMON_BAF),
                GnomadSnpRecord::new(1, 5000, 0.02, 1, 3, GNOMAD_FLAG_COMMON_BAF),
            ],
            gnomad_indels: vec![
                GnomadIndelRecord {
                    chrom_id: 0,
                    pos: 2000,
                    ref_seq: r_at,
                    alt_seq: a_a,
                    af_popmax: 0.012,
                    flags: GNOMAD_FLAG_COMMON_BAF,
                },
                // Duplicate coordinate/allele with higher AF tests max_by selection
                GnomadIndelRecord {
                    chrom_id: 0,
                    pos: 2000,
                    ref_seq: r_at,
                    alt_seq: a_a,
                    af_popmax: 0.045,
                    flags: GNOMAD_FLAG_COMMON_BAF,
                },
                GnomadIndelRecord {
                    chrom_id: 0,
                    pos: 2500,
                    ref_seq: r_c,
                    alt_seq: a_cgta,
                    af_popmax: 0.003,
                    flags: 0,
                },
                GnomadIndelRecord {
                    chrom_id: 1,
                    pos: 6000,
                    ref_seq: r_ac,
                    alt_seq: a_gt,
                    af_popmax: 0.08,
                    flags: GNOMAD_FLAG_COMMON_BAF | GNOMAD_FLAG_POP_BALANCED,
                },
            ],
            ..Default::default()
        };

        write_gann(&path14, &buf).unwrap();
        let ann = MmapAnn::open(&path14).unwrap();
        ann.verify_section_crcs().unwrap();
        assert_eq!(ann.gann_header().unwrap().section_count, 14);
        assert_ne!(ann.raw_flags() & GANN_FLAG_HAS_GNOMAD_INDELS, 0);
        assert!(ann.has_gnomad_indels());
        assert_eq!(ann.gnomad_indels().len(), 4);
        assert_eq!(ann.chrom_gnomad_indels(0).len(), 3);
        assert_eq!(ann.chrom_gnomad_indels(1).len(), 1);
        assert_eq!(ann.summary().num_gnomad_indels, 4);

        // Exact deletion lookup returns highest AF; un-trimmed right-padded query normalizes cleanly!
        let del = ann.find_gnomad_indel(0, 2000, b"AT", b"A").unwrap();
        assert!((del.af_popmax - 0.045).abs() < 1e-6);
        let del_padded = ann.find_gnomad_indel(0, 2000, b"ATC", b"AC").unwrap();
        assert!((del_padded.af_popmax - 0.045).abs() < 1e-6);

        // Insertion & MNV lookup (case-insensitive)
        let ins = ann.find_gnomad_indel(0, 2500, b"c", b"cgta").unwrap();
        assert!((ins.af_popmax - 0.003).abs() < 1e-6);
        let mnv = ann.find_gnomad_indel(1, 6000, b"ACG", b"GTG").unwrap();
        assert!((mnv.af_popmax - 0.08).abs() < 1e-6);
        assert!(mnv.is_common_baf());
        assert!(mnv.is_pop_balanced());

        // Unified find_gnomad_variant_af dispatches SNVs (including padded SNVs), indels, and MNVs
        assert_eq!(ann.find_gnomad_variant_af(0, 1000, b"A", b"G"), Some(0.15));
        assert_eq!(ann.find_gnomad_variant_af(0, 1000, b"AC", b"GC"), Some(0.15));
        assert_eq!(ann.find_gnomad_variant_af(0, 999, b"TA", b"TG"), Some(0.15));
        assert_eq!(ann.find_gnomad_variant_af(0, 2000, b"AT", b"A"), Some(0.045));
        assert_eq!(ann.find_gnomad_variant_af(1, 6000, b"AC", b"GT"), Some(0.08));
        assert_eq!(ann.find_gnomad_variant_af(1, 6000, b"AC", b"TT"), None);
    }

    #[test]
    fn gann_v1_rejects_corrupted_header_section_crc_and_oob_chrom_range() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("check.gann");

        let mut pool = StringPoolBuilder::new();
        let cname = pool.push("chr1");
        let ccanon = pool.push("1");
        let buf = GannBuffers {
            string_pool: pool.into_bytes(),
            chroms: vec![GannChromRecord {
                name: cname,
                canonical_name: ccanon,
                gnomad_offset: 0,
                gnomad_count: 1,
                ..GannChromRecord::zeroed()
            }],
            gnomad_snps: vec![GnomadSnpRecord::new(0, 1000, 0.25, 0, 2, 0)],
            ..Default::default()
        };
        write_gann(&path, &buf).unwrap();

        // 1. Corrupt a byte in string_pool -> open succeeds, verify_section_crcs fails.
        let mut raw_sec = std::fs::read(&path).unwrap();
        let tbl_off = std::mem::size_of::<GannHeader>();
        let first_entry: SectionEntry = *bytemuck::from_bytes(&raw_sec[tbl_off..tbl_off + 32]);
        raw_sec[first_entry.byte_offset as usize] ^= 0x01;
        let bad_sec = dir.path().join("bad_sec.gann");
        std::fs::write(&bad_sec, &raw_sec).unwrap();
        let ann = MmapAnn::open(&bad_sec).unwrap();
        assert!(ann.verify_section_crcs().is_err());

        // 2. Corrupt header flags -> open fails immediately with CRC mismatch.
        let mut raw_hdr = std::fs::read(&path).unwrap();
        raw_hdr[12] ^= 0x01;
        let bad_hdr = dir.path().join("bad_hdr.gann");
        std::fs::write(&bad_hdr, &raw_hdr).unwrap();
        assert!(MmapAnn::open(&bad_hdr).is_err());

        // 3. Out-of-bounds GannChromRecord range -> open rejects even with valid CRCs!
        let mut bad_buf = buf.clone();
        bad_buf.chroms[0].gnomad_count = 99;
        let bad_oob = dir.path().join("bad_oob.gann");
        write_gann(&bad_oob, &bad_buf).unwrap();
        assert!(MmapAnn::open(&bad_oob).is_err());
    }

    #[test]
    fn opens_optional_external_db_from_env() {
        let Ok(path_str) = std::env::var("GENOMICS_ANNO_TEST_DB") else {
            return;
        };
        let ann = MmapAnn::open(Path::new(&path_str)).unwrap();
        ann.verify_section_crcs().unwrap();
        let s = ann.summary();
        assert!(s.num_chroms > 0);
        assert!(s.file_size_bytes > 0);
    }

    #[test]
    fn test_audit_oob_strref_rejected_in_all_formats_and_gt_overflow_safe() {
        let dir = tempfile::tempdir().unwrap();
        let oob = StrRef {
            offset: 9999,
            len: 4,
        };
        let pool = b"chr1".to_vec();

        // 1. .gann with OOB Chroms StrRef -> clean Err
        let gann_path = dir.path().join("oob.gann");
        let gbuf = GannBuffers {
            string_pool: pool.clone(),
            chroms: vec![GannChromRecord {
                name: oob,
                canonical_name: StrRef { offset: 0, len: 4 },
                ..GannChromRecord::zeroed()
            }],
            ..Default::default()
        };
        write_gann(&gann_path, &gbuf).unwrap();
        assert!(MmapAnn::open(&gann_path).is_err());

        // 2. .lann with OOB Chroms StrRef -> clean Err
        let lann_path = dir.path().join("oob.lann");
        let lbuf = LannBuffers {
            string_pool: pool.clone(),
            chroms: vec![LannChromRecord {
                name: oob,
                ..LannChromRecord::zeroed()
            }],
            ..Default::default()
        };
        write_lann(&lann_path, &lbuf).unwrap();
        assert!(MmapAnn::open(&lann_path).is_err());

        // 3. .sann with OOB Chroms StrRef -> clean Err
        let sann_path = dir.path().join("oob.sann");
        let sbuf = SannBuffers {
            string_pool: pool.clone(),
            chroms: vec![SannChromRecord { name: oob }],
            ..Default::default()
        };
        write_sann(&sann_path, &sbuf).unwrap();
        assert!(MmapAnn::open(&sann_path).is_err());

        // 4. Valid .gann: OOB get_str never panics, and huge fp_idx in cell_line_genotype returns Missing.
        let ok_path = dir.path().join("ok.gann");
        let ok_buf = GannBuffers {
            string_pool: pool,
            chroms: vec![GannChromRecord {
                name: StrRef { offset: 0, len: 4 },
                canonical_name: StrRef { offset: 0, len: 4 },
                ..GannChromRecord::zeroed()
            }],
            cell_lines: vec![CellLineRecord::new_gann(
                StrRef { offset: 0, len: 4 },
                StrRef { offset: 0, len: 4 },
                StrRef { offset: 0, len: 4 },
                StrRef { offset: 0, len: 4 },
                StrRef { offset: 0, len: 4 },
                0,
                0,
            )],
            cell_line_genotypes: vec![0x55; 4],
            gt_stride_bytes: 4,
            ..Default::default()
        };
        write_gann(&ok_path, &ok_buf).unwrap();
        let ann = MmapAnn::open(&ok_path).unwrap();
        assert_eq!(ann.get_str(oob), "");
        assert_eq!(
            ann.get_str(StrRef {
                offset: u32::MAX,
                len: u32::MAX
            }),
            ""
        );
        assert_eq!(ann.cell_line_genotype(0, usize::MAX), CellLineGenotype::Missing);
    }

    #[test]
    fn gann_v1_section15_msi_pon_roundtrip_crc_compat_and_errors() {
        let dir = tempfile::tempdir().unwrap();

        let mut pool = StringPoolBuilder::new();
        let c0 = pool.push("chr1");
        let c0_b = pool.push("1");
        let c1 = pool.push("chrX");
        let c1_b = pool.push("X");
        let c2 = pool.push("chrM");
        let c2_b = pool.push("MT");
        let r_at = pool.push("AT");
        let a_a = pool.push("A");
        let pool_bytes = pool.into_bytes();

        let chroms = vec![
            GannChromRecord {
                name: c0,
                canonical_name: c0_b,
                ..GannChromRecord::zeroed()
            },
            GannChromRecord {
                name: c1,
                canonical_name: c1_b,
                ..GannChromRecord::zeroed()
            },
            GannChromRecord {
                name: c2,
                canonical_name: c2_b,
                ..GannChromRecord::zeroed()
            },
        ];

        // 1. Backward compatibility: 13-section .gann without MsiPon
        let path13 = dir.path().join("no_msi.gann");
        let buf13 = GannBuffers {
            string_pool: pool_bytes.clone(),
            chroms: chroms.clone(),
            ..Default::default()
        };
        write_gann(&path13, &buf13).unwrap();
        let ann13 = MmapAnn::open(&path13).unwrap();
        ann13.verify_section_crcs().unwrap();
        assert_eq!(ann13.gann_header().unwrap().section_count, 13);
        assert_eq!(ann13.raw_flags() & FLAG_HAS_MSI_PON, 0);
        assert!(!ann13.has_msi_pon());
        assert_eq!(ann13.msi_pon_len(), 0);
        assert!(ann13.msi_pon_records().is_empty());
        assert!(ann13.lookup_msi_pon(0, 1000, 1012).is_none());
        assert!(ann13.lookup_msi_pon_by_name("1", 1000, 1012).is_none());
        assert_eq!(ann13.summary().num_msi_pon_loci, 0);
        assert!(ann13.summary().to_string().contains("MSI PoN loci: 0"));

        // 2. 14-section .gann WITH MsiPon ONLY (no GnomadIndels)
        let e0 = MsiPonEntry {
            chrom: "chr1".to_owned(),
            start_1based: 10_000,
            end_1based: 10_014,
            motif_len: 1,
            ref_repeats: 15,
            n_normals: 120,
            p_ref_mean: 0.873421,
            p_ref_sd: 0.021500,
            p_del1_mean: 0.091234,
            p_del1_sd: 0.014200,
            p_del2_mean: 0.024100,
            p_del2_sd: 0.006100,
            p_del3p_mean: 0.003150,
            p_del3p_sd: 0.001800,
            p_del3p_p95: 0.009500,
            germline_poly_rate: 0.008333,
        };
        let e1 = MsiPonEntry {
            chrom: "X".to_owned(),
            start_1based: 50_000,
            end_1based: 50_019,
            motif_len: 2,
            ref_repeats: 10,
            n_normals: 85,
            p_ref_mean: 0.912500,
            p_ref_sd: 0.018000,
            p_del1_mean: 0.052000,
            p_del1_sd: 0.009000,
            p_del2_mean: 0.019000,
            p_del2_sd: 0.005000,
            p_del3p_mean: 0.001200,
            p_del3p_sd: 0.000900,
            p_del3p_p95: 0.004000,
            germline_poly_rate: 0.011765,
        };
        let e2 = MsiPonEntry {
            chrom: "MT".to_owned(),
            start_1based: 303,
            end_1based: 315,
            motif_len: 1,
            ref_repeats: 13,
            n_normals: 200,
            p_ref_mean: 0.780000,
            p_ref_sd: 0.045000,
            p_del1_mean: 0.140000,
            p_del1_sd: 0.025000,
            p_del2_mean: 0.040000,
            p_del2_sd: 0.012000,
            p_del3p_mean: 0.010000,
            p_del3p_sd: 0.004000,
            p_del3p_p95: 0.022000,
            germline_poly_rate: 0.125000,
        };
        let recs = vec![e0.to_record(0), e1.to_record(1), e2.to_record(2)];

        let path14_msi = dir.path().join("only_msi.gann");
        let buf14_msi = GannBuffers {
            string_pool: pool_bytes.clone(),
            chroms: chroms.clone(),
            msi_pon: recs.clone(),
            ..Default::default()
        };
        write_gann(&path14_msi, &buf14_msi).unwrap();
        let ann14 = MmapAnn::open(&path14_msi).unwrap();
        ann14.verify_section_crcs().unwrap();
        assert_eq!(ann14.gann_header().unwrap().section_count, 14);
        assert_ne!(ann14.raw_flags() & GANN_FLAG_HAS_MSI_PON, 0);
        assert_eq!(ann14.raw_flags() & GANN_FLAG_HAS_GNOMAD_INDELS, 0);
        assert!(ann14.has_msi_pon());
        assert!(!ann14.has_gnomad_indels());
        assert_eq!(ann14.msi_pon_len(), 3);
        assert_eq!(ann14.summary().num_msi_pon_loci, 3);
        assert!(ann14.summary().to_string().contains("MSI PoN loci: 3"));

        // Exact Q16 precision (< 2e-5) + chr-prefix & MT/chrM normalization
        let hit0 = ann14.lookup_msi_pon_by_name("1", 10_000, 10_014).unwrap();
        assert_eq!(hit0.n_normals, 120);
        assert_eq!(hit0.motif_len, 1);
        assert_eq!(hit0.ref_repeats, 15);
        assert!((hit0.p_ref_mean() - e0.p_ref_mean).abs() < 2e-5);
        assert!((hit0.p_ref_sd() - e0.p_ref_sd).abs() < 2e-5);
        assert!((hit0.p_del1_mean() - e0.p_del1_mean).abs() < 2e-5);
        assert!((hit0.p_del1_sd() - e0.p_del1_sd).abs() < 2e-5);
        assert!((hit0.p_del2_mean() - e0.p_del2_mean).abs() < 2e-5);
        assert!((hit0.p_del2_sd() - e0.p_del2_sd).abs() < 2e-5);
        assert!((hit0.p_del3p_mean() - e0.p_del3p_mean).abs() < 2e-5);
        assert!((hit0.p_del3p_sd() - e0.p_del3p_sd).abs() < 2e-5);
        assert!((hit0.p_del3p_p95() - e0.p_del3p_p95).abs() < 2e-5);
        assert!((hit0.germline_poly_rate() - e0.germline_poly_rate).abs() < 2e-5);

        assert!(ann14.lookup_msi_pon_by_name("chrX", 50_000, 50_019).is_some());
        assert!(ann14.lookup_msi_pon_by_name("X", 50_000, 50_019).is_some());
        assert!(ann14.lookup_msi_pon_by_name("chrM", 303, 315).is_some());
        assert!(ann14.lookup_msi_pon_by_name("MT", 303, 315).is_some());
        assert!(ann14.lookup_msi_pon_by_name("chr1", 10_000, 10_015).is_none());
        assert!(ann14.lookup_msi_pon_by_name("chr22", 10_000, 10_014).is_none());

        // 3. 15-section .gann WITH BOTH GnomadIndels AND MsiPon
        let path15 = dir.path().join("both_14_15.gann");
        let buf15 = GannBuffers {
            string_pool: pool_bytes,
            chroms,
            gnomad_indels: vec![GnomadIndelRecord {
                chrom_id: 0,
                pos: 2000,
                ref_seq: r_at,
                alt_seq: a_a,
                af_popmax: 0.05,
                flags: 0,
            }],
            msi_pon: recs,
            ..Default::default()
        };
        write_gann(&path15, &buf15).unwrap();
        let ann15 = MmapAnn::open(&path15).unwrap();
        ann15.verify_section_crcs().unwrap();
        assert_eq!(ann15.gann_header().unwrap().section_count, 15);
        assert!(ann15.has_gnomad_indels());
        assert!(ann15.has_msi_pon());
        assert_eq!(ann15.msi_pon_len(), 3);

        // 4. CRC32 catches single-bit corruption inside SECTION_MSI_PON
        let mut raw = std::fs::read(&path15).unwrap();
        let msi_entry = ann15
            .sections_all
            .iter()
            .find(|e| e.tag == GannSectionTag::MsiPon as u32)
            .copied()
            .unwrap();
        raw[msi_entry.byte_offset as usize + 16] ^= 0x01;
        let bad_crc_path = dir.path().join("bad_msi_crc.gann");
        std::fs::write(&bad_crc_path, &raw).unwrap();
        let ann_bad = MmapAnn::open(&bad_crc_path).unwrap();
        assert!(ann_bad.verify_section_crcs().is_err());

        // 5. OOB chrom_id in MsiPonRecord is rejected cleanly on open
        let mut bad_cid_buf = buf15.clone();
        bad_cid_buf.msi_pon = vec![e0.to_record(99)];
        let bad_cid_path = dir.path().join("bad_msi_cid.gann");
        write_gann(&bad_cid_path, &bad_cid_buf).unwrap();
        assert!(MmapAnn::open(&bad_cid_path).is_err());

        // 6. Malformed / NaN / out-of-range / truncated TSV error handling (zero panics)
        let bad_nan = dir.path().join("bad_nan.tsv");
        std::fs::write(
            &bad_nan,
            format!("{MSI_PON_TSV_HEADER}\nchr1\t100\t110\t1\t11\t50\tNaN\t0.01\t0.05\t0.01\t0.01\t0.01\t0.001\t0.001\t0.002\t0.0\n"),
        )
        .unwrap();
        assert!(read_msi_pon_tsv(&bad_nan).is_err());

        let bad_range = dir.path().join("bad_range.tsv");
        std::fs::write(
            &bad_range,
            format!("{MSI_PON_TSV_HEADER}\nchr1\t100\t110\t1\t11\t50\t1.20\t0.01\t0.05\t0.01\t0.01\t0.01\t0.001\t0.001\t0.002\t0.0\n"),
        )
        .unwrap();
        assert!(read_msi_pon_tsv(&bad_range).is_err());

        let bad_trunc = dir.path().join("bad_trunc.tsv");
        std::fs::write(&bad_trunc, format!("{MSI_PON_TSV_HEADER}\nchr1\t100\t110\t1\t11\n"))
            .unwrap();
        assert!(read_msi_pon_tsv(&bad_trunc).is_err());

        let bad_coords = dir.path().join("bad_coords.tsv");
        std::fs::write(
            &bad_coords,
            format!("{MSI_PON_TSV_HEADER}\nchr1\t200\t100\t1\t11\t50\t0.9\t0.01\t0.05\t0.01\t0.01\t0.01\t0.001\t0.001\t0.002\t0.0\n"),
        )
        .unwrap();
        assert!(read_msi_pon_tsv(&bad_coords).is_err());

        // write_msi_pon_tsv_gz rejects NaN cleanly without panicking
        let mut nan_entry = e0.clone();
        nan_entry.p_del3p_p95 = f64::NAN;
        assert!(write_msi_pon_tsv_gz(&dir.path().join("should_fail.tsv.gz"), &[nan_entry]).is_err());
    }

    #[test]
    fn msi_pon_tsv_gz_roundtrip_determinism_and_3000_loci_under_100kb() {
        let dir = tempfile::tempdir().unwrap();
        let chroms = [
            "chr1", "chr2", "chr3", "chr4", "chr5", "chr6", "chr7", "chr8", "chr9", "chr10",
            "chr11", "chr12", "chr13", "chr14", "chr15", "chr16", "chr17", "chr18", "chr19",
            "chr20", "chr21", "chr22", "chrX",
        ];
        let mut entries = Vec::with_capacity(3_000);
        for i in 0..3_000usize {
            let chrom = chroms[i % chroms.len()].to_owned();
            let start = 1_000_000u32 + (i as u32) * 10_000;
            let repeats = 10u8 + (i % 12) as u8;
            let motif_len = if i % 10 == 0 { 2 } else { 1 };
            let end = start + (repeats as u32) * (motif_len as u32) - 1;
            let frac = (i % 50) as f64 * 0.001;
            entries.push(MsiPonEntry {
                chrom,
                start_1based: start,
                end_1based: end,
                motif_len,
                ref_repeats: repeats,
                n_normals: 100 + (i % 60) as u16,
                p_ref_mean: (0.92 - frac).clamp(0.5, 0.99),
                p_ref_sd: 0.015 + frac * 0.2,
                p_del1_mean: 0.05 + frac * 0.5,
                p_del1_sd: 0.010 + frac * 0.1,
                p_del2_mean: 0.012 + frac * 0.2,
                p_del2_sd: 0.004 + frac * 0.05,
                p_del3p_mean: 0.002 + frac * 0.05,
                p_del3p_sd: 0.001 + frac * 0.02,
                p_del3p_p95: 0.006 + frac * 0.1,
                germline_poly_rate: if i % 25 == 0 { 0.02 } else { 0.0 },
            });
        }

        let gz_a = dir.path().join("pon_a.msipon.tsv.gz");
        let gz_b = dir.path().join("pon_b.msipon.tsv.gz");
        write_msi_pon_tsv_gz(&gz_a, &entries).unwrap();

        let mut reversed = entries.clone();
        reversed.reverse();
        write_msi_pon_tsv_gz(&gz_b, &reversed).unwrap();

        // Deterministic output independent of input order, and < 100 KB gzipped for 3,000 loci
        let bytes_a = std::fs::read(&gz_a).unwrap();
        let bytes_b = std::fs::read(&gz_b).unwrap();
        assert_eq!(bytes_a, bytes_b, "MSI PoN .tsv.gz must be order-independent");
        assert!(
            bytes_a.len() < 100 * 1024,
            "expected 3,000 MSI PoN loci < 100 KB gzipped, got {} bytes",
            bytes_a.len()
        );

        let parsed = read_msi_pon_tsv(&gz_a).unwrap();
        assert_eq!(parsed.len(), 3_000);
        // Verify sorted canonical order
        for w in parsed.windows(2) {
            let ka = (
                canonical_chrom_bare(&w[0].chrom),
                w[0].start_1based,
                w[0].end_1based,
            );
            let kb = (
                canonical_chrom_bare(&w[1].chrom),
                w[1].start_1based,
                w[1].end_1based,
            );
            assert!(ka <= kb);
        }

        // Plain TSV with UTF-8 BOM and comment lines also parses cleanly
        let plain = dir.path().join("bom_plain.msipon.tsv");
        let e = &parsed[0];
        std::fs::write(
            &plain,
            format!(
                "\u{feff}# MSI Panel-of-Normals\n{MSI_PON_TSV_HEADER}\n{}\t{}\t{}\t{}\t{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\n",
                e.chrom, e.start_1based, e.end_1based, e.motif_len, e.ref_repeats, e.n_normals,
                e.p_ref_mean, e.p_ref_sd, e.p_del1_mean, e.p_del1_sd,
                e.p_del2_mean, e.p_del2_sd, e.p_del3p_mean, e.p_del3p_sd,
                e.p_del3p_p95, e.germline_poly_rate,
            ),
        )
        .unwrap();
        let parsed_plain = read_msi_pon_tsv(&plain).unwrap();
        assert_eq!(parsed_plain.len(), 1);
        assert_eq!(parsed_plain[0].start_1based, e.start_1based);
    }

    #[test]
    fn test_msi_pon_phase2_audit_fixes() {
        let dir = tempfile::tempdir().unwrap();
        let mut pool = StringPoolBuilder::new();
        let c0 = pool.push("chr1");
        let c0_b = pool.push("1");
        let c1 = pool.push("chr2");
        let c1_b = pool.push("2");
        let pool_bytes = pool.into_bytes();
        let chroms = vec![
            GannChromRecord {
                name: c0,
                canonical_name: c0_b,
                ..GannChromRecord::zeroed()
            },
            GannChromRecord {
                name: c1,
                canonical_name: c1_b,
                ..GannChromRecord::zeroed()
            },
        ];

        let base_entry = MsiPonEntry {
            chrom: "chr1".to_owned(),
            start_1based: 1000,
            end_1based: 1012,
            motif_len: 1,
            ref_repeats: 13,
            n_normals: 100,
            p_ref_mean: 0.85,
            p_ref_sd: 0.02,
            p_del1_mean: 0.10,
            p_del1_sd: 0.01,
            p_del2_mean: 0.03,
            p_del2_sd: 0.005,
            p_del3p_mean: 0.01,
            p_del3p_sd: 0.002,
            p_del3p_p95: 0.02,
            germline_poly_rate: 0.01,
        };
        let r0 = base_entry.to_record(0);
        let mut r1 = base_entry.to_record(0);
        r1.start_1based = 2000;
        r1.end_1based = 2012;

        // P2-P1-1: write_gann rejects unsorted, duplicate, zero motif_len, zero ref_repeats
        let mk_buf = |msi_pon: Vec<MsiPonRecord>| GannBuffers {
            string_pool: pool_bytes.clone(),
            chroms: chroms.clone(),
            msi_pon,
            ..Default::default()
        };
        assert!(write_gann(&dir.path().join("unsorted.gann"), &mk_buf(vec![r1, r0])).is_err());
        assert!(write_gann(&dir.path().join("dup.gann"), &mk_buf(vec![r0, r0])).is_err());
        let mut bad_motif = r0;
        bad_motif.motif_len = 0;
        assert!(write_gann(&dir.path().join("zero_motif.gann"), &mk_buf(vec![bad_motif])).is_err());
        let mut bad_rep = r0;
        bad_rep.ref_repeats = 0;
        assert!(write_gann(&dir.path().join("zero_rep.gann"), &mk_buf(vec![bad_rep])).is_err());

        // P2-P1-1 + P2-P2-3: open_gann rejects unsorted / duplicate / zero-motif binary sections
        // even with valid header+section CRCs, and has_msi_pon() matches !msi_pon_records().is_empty().
        let valid_path = dir.path().join("valid_two.gann");
        write_gann(&valid_path, &mk_buf(vec![r0, r1])).unwrap();
        let valid_bytes = std::fs::read(&valid_path).unwrap();
        let valid_ann = MmapAnn::open(&valid_path).unwrap();
        let msi_sec = valid_ann
            .sections_all
            .iter()
            .find(|e| e.tag == GannSectionTag::MsiPon as u32)
            .copied()
            .unwrap();
        let msi_off = msi_sec.byte_offset as usize;
        let hdr_len = std::mem::size_of::<GannHeader>();
        let sec_count = valid_ann.gann_header().unwrap().section_count as usize;
        let tbl_end = hdr_len + sec_count * std::mem::size_of::<SectionEntry>();

        let patch_and_open = |name: &str, recs_override: &[MsiPonRecord], clear_flag: bool| {
            let mut raw = valid_bytes.clone();
            let rec_bytes = bytemuck::cast_slice(recs_override);
            raw[msi_off..msi_off + rec_bytes.len()].copy_from_slice(rec_bytes);
            let mut hdr: GannHeader = *bytemuck::from_bytes(&raw[..hdr_len]);
            if clear_flag {
                hdr.flags &= !GANN_FLAG_HAS_MSI_PON;
            }
            let mut table: Vec<SectionEntry> =
                bytemuck::cast_slice(&raw[hdr_len..tbl_end]).to_vec();
            for e in &mut table {
                if e.tag == GannSectionTag::MsiPon as u32 {
                    e.crc32 = crc32fast::hash(rec_bytes);
                }
            }
            hdr.header_crc32 = compute_gann_header_crc32(&hdr, &table);
            raw[..hdr_len].copy_from_slice(bytemuck::bytes_of(&hdr));
            raw[hdr_len..tbl_end].copy_from_slice(bytemuck::cast_slice(&table));
            let p = dir.path().join(name);
            std::fs::write(&p, &raw).unwrap();
            MmapAnn::open(&p)
        };

        assert!(patch_and_open("tamper_unsorted.gann", &[r1, r0], false).is_err());
        assert!(patch_and_open("tamper_dup.gann", &[r0, r0], false).is_err());
        assert!(patch_and_open("tamper_motif0.gann", &[bad_motif, r1], false).is_err());
        assert!(patch_and_open("tamper_rep0.gann", &[bad_rep, r1], false).is_err());

        // P2-P2-3: even if GANN_FLAG_HAS_MSI_PON flag bit is cleared, has_msi_pon() matches msi_pon_len() > 0
        let ann_cleared_flag = patch_and_open("cleared_flag.gann", &[r0, r1], true).unwrap();
        assert_eq!(ann_cleared_flag.raw_flags() & GANN_FLAG_HAS_MSI_PON, 0);
        assert_eq!(ann_cleared_flag.msi_pon_len(), 2);
        assert!(ann_cleared_flag.has_msi_pon());

        // P2-P1-2: write_msi_pon_tsv_gz is order-independent when n_normals tie
        let mut tie_a = base_entry.clone();
        tie_a.p_ref_mean = 0.80;
        let mut tie_b = base_entry.clone();
        tie_b.p_ref_mean = 0.84;
        let tie_ab = dir.path().join("tie_ab.tsv.gz");
        let tie_ba = dir.path().join("tie_ba.tsv.gz");
        write_msi_pon_tsv_gz(&tie_ab, &[tie_a.clone(), tie_b.clone()]).unwrap();
        write_msi_pon_tsv_gz(&tie_ba, &[tie_b, tie_a]).unwrap();
        assert_eq!(std::fs::read(&tie_ab).unwrap(), std::fs::read(&tie_ba).unwrap());

        // P2-P1-3: simplex-sum & Popoviciu SD bounds + Q16 (0.25, 0.25, 0.25, 0.25) round-trip
        let mut bad_sum = base_entry.clone();
        bad_sum.p_ref_mean = 0.60;
        bad_sum.p_del1_mean = 0.30;
        bad_sum.p_del2_mean = 0.10;
        bad_sum.p_del3p_mean = 0.05; // sum = 1.05 > 1.001
        assert!(write_msi_pon_tsv_gz(&dir.path().join("bad_sum.tsv.gz"), &[bad_sum]).is_err());

        let bad_sum_tsv = dir.path().join("bad_sum.tsv");
        std::fs::write(
            &bad_sum_tsv,
            format!("{MSI_PON_TSV_HEADER}\nchr1\t100\t110\t1\t11\t50\t0.60\t0.01\t0.30\t0.01\t0.10\t0.01\t0.05\t0.01\t0.05\t0.0\n"),
        )
        .unwrap();
        assert!(read_msi_pon_tsv(&bad_sum_tsv).is_err());

        let mut bad_sd = base_entry.clone();
        bad_sd.p_ref_sd = 0.55; // > 0.501 Popoviciu bound
        assert!(write_msi_pon_tsv_gz(&dir.path().join("bad_sd.tsv.gz"), &[bad_sd]).is_err());

        let bad_sd_tsv = dir.path().join("bad_sd.tsv");
        std::fs::write(
            &bad_sd_tsv,
            format!("{MSI_PON_TSV_HEADER}\nchr1\t100\t110\t1\t11\t50\t0.50\t0.55\t0.10\t0.01\t0.05\t0.01\t0.01\t0.01\t0.02\t0.0\n"),
        )
        .unwrap();
        assert!(read_msi_pon_tsv(&bad_sd_tsv).is_err());

        // Q16 round-trip at (0.25, 0.25, 0.25, 0.25): sum after Q16 decode is 4*(16384/65535) = 1.00001526
        let q16_quad = MsiPonEntry {
            p_ref_mean: 0.25,
            p_ref_sd: 0.5,
            p_del1_mean: 0.25,
            p_del1_sd: 0.5,
            p_del2_mean: 0.25,
            p_del2_sd: 0.5,
            p_del3p_mean: 0.25,
            p_del3p_sd: 0.5,
            p_del3p_p95: 0.25,
            germline_poly_rate: 0.0,
            ..base_entry.clone()
        };
        let q16_decoded = MsiPonEntry::from_record("chr1", &q16_quad.to_record(0));
        let q16_path = dir.path().join("q16_quad.tsv.gz");
        write_msi_pon_tsv_gz(&q16_path, &[q16_decoded]).unwrap();
        let q16_back = read_msi_pon_tsv(&q16_path).unwrap();
        assert_eq!(q16_back.len(), 1);
        assert!((q16_back[0].p_ref_mean - 0.25).abs() < 2e-5);

        // P2-P2-1: -0.0 canonicalized to +0.0 on both parse and write (never emits "-0.000000")
        let mut neg_zero = base_entry.clone();
        neg_zero.germline_poly_rate = -0.0;
        neg_zero.p_del3p_mean = -0.0;
        let nz_gz = dir.path().join("neg_zero.tsv.gz");
        write_msi_pon_tsv_gz(&nz_gz, &[neg_zero]).unwrap();
        let mut gz_text = String::new();
        MultiGzDecoder::new(File::open(&nz_gz).unwrap())
            .read_to_string(&mut gz_text)
            .unwrap();
        assert!(!gz_text.contains("-0.000000"), "unexpected -0.000000 in output: {gz_text}");
        let nz_tsv = dir.path().join("neg_zero_in.tsv");
        std::fs::write(
            &nz_tsv,
            format!("{MSI_PON_TSV_HEADER}\nchr1\t100\t110\t1\t11\t50\t0.90\t-0.0\t0.05\t-0.0\t0.02\t-0.0\t-0.0\t-0.0\t-0.0\t-0.0\n"),
        )
        .unwrap();
        let nz_parsed = read_msi_pon_tsv(&nz_tsv).unwrap();
        assert!(!nz_parsed[0].p_ref_sd.is_sign_negative());
        assert!(!nz_parsed[0].germline_poly_rate.is_sign_negative());

        // P2-P2-2: reject '#' prefix and control chars (\t, \n, \r) in chrom
        for bad_chrom in ["#chr1", " #chr1", "chr1\tbad", "chr1\nbad", "chr1\rbad"] {
            let mut bad_e = base_entry.clone();
            bad_e.chrom = bad_chrom.to_owned();
            assert!(
                write_msi_pon_tsv_gz(&dir.path().join("bad_chrom.tsv.gz"), &[bad_e]).is_err(),
                "expected chrom {:?} to be rejected",
                bad_chrom
            );
        }
    }
}
