//! Unified zero-copy companion annotation DB reader & builders supporting **100%
//! backwards-compatible reading and writing of BOTH Loris `.lann v1` (`LORISAN1`) AND
//! Spurfowl `.sann v1` (`SPURAN01`)** files on disk.
//!
//! # Reconciled On-Disk Differences Between `.lann v1` and `.sann v1`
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
use genomics_core::container::{align_up, ReadOnlyMmap};
use genomics_core::seq::{base_to_2bit, canonical_chrom_bare, decode_base_2bit};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;

/// Magic header for Loris / Drongo `.lann v1` files.
pub const LANN_MAGIC: [u8; 8] = *b"LORISAN1";
/// Magic header for Spurfowl `.sann v1` files.
pub const SANN_MAGIC: [u8; 8] = *b"SPURAN01";
/// Supported on-disk format version for both `.lann v1` and `.sann v1`.
pub const ANN_VERSION: u32 = 1;

/// Shared header flag: per-section CRC32 values are populated in the section table.
pub const FLAG_HAS_SECTION_CRC32: u32 = 1 << 0;
/// Shared header flag: cell-line metadata and genotype sections are populated.
pub const FLAG_HAS_CELL_LINES: u32 = 1 << 1;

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



/// Companion DB container format detected from the 8-byte file magic.
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash)]
pub enum AnnDbKind {
    /// Loris / Drongo `.lann v1` (`LORISAN1`).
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

    /// Format-aware flags accessor.
    #[inline]
    pub const fn flags_for(&self, kind: AnnDbKind) -> u32 {
        match kind {
            AnnDbKind::LannV1 => self.tail1,
            AnnDbKind::SannV1 => self.tail0,
        }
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

const _: () = assert!(std::mem::size_of::<LannHeader>() == 96);
const _: () = assert!(std::mem::size_of::<SannHeader>() == 88);
const _: () = assert!(std::mem::size_of::<AnnSectionEntry>() == 32);
const _: () = assert!(std::mem::size_of::<LannChromRecord>() == 64);
const _: () = assert!(std::mem::size_of::<SannChromRecord>() == 8);
const _: () = assert!(std::mem::size_of::<GnomadSnpRecord>() == 16);
const _: () = assert!(std::mem::size_of::<RediSiteRecord>() == 12);
const _: () = assert!(std::mem::size_of::<HotspotRecord>() == 48);
const _: () = assert!(std::mem::size_of::<PonSiteRecord>() == 32);
const _: () = assert!(std::mem::size_of::<FpSnpRecord>() == 16);
const _: () = assert!(std::mem::size_of::<CellLineRecord>() == 48);
const _: () = assert!(std::mem::size_of::<MaskedRegionRecord>() == 24);
const _: () = assert!(std::mem::size_of::<SpliceFlankRecord>() == 24);
const _: () = assert!(std::mem::size_of::<MicrobialTaxonRecord>() == 24);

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
    pub num_redi_sites: usize,
    pub num_hotspots: usize,
    pub num_pon_sites: usize,
    pub num_fp_snps: usize,
    pub num_cell_lines: usize,
    pub num_masked_regions: usize,
    pub num_splice_flanks: usize,
    pub num_microbial_taxa: usize,
    pub num_microbial_kmers: usize,
    pub microbial_k: usize,
    pub microbial_stride_shift: u8,
}

/// Zero-copy unified mmap reader supporting BOTH Loris `.lann v1` (`LORISAN1`) and
/// Spurfowl `.sann v1` (`SPURAN01`) companion DBs without any `unsafe` code in this crate.
pub struct MmapAnn {
    mmap: ReadOnlyMmap,
    kind: AnnDbKind,
    raw_flags: u32,
    header_crc32: u32,
    sections_all: Vec<AnnSectionEntry>,
    sec_string_pool: AnnSectionEntry,
    sec_chroms: AnnSectionEntry,
    sec_gnomad: AnnSectionEntry,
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
    gt_stride_bytes: usize,
    microbial_k: usize,
    microbial_stride_shift: u8,
    chrom_names: Vec<String>,
    chrom_canonical: Vec<String>,
}

impl MmapAnn {
    /// Open and validate a `.lann v1` (`LORISAN1`) or `.sann v1` (`SPURAN01`) file on disk.
    ///
    /// Automatically detects the magic header, verifies the format-specific header CRC32,
    /// validates every section offset/alignment/length, and pre-caches chromosome names.
    pub fn open(path: &Path) -> Result<Self> {
        let mmap = ReadOnlyMmap::open(path)?;
        if mmap.len() < std::mem::size_of::<SannHeader>() {
            return Err(AnnoError::InvalidAnn(
                "truncated annotation DB header".to_owned(),
            ));
        }
        let magic: [u8; 8] = mmap.as_bytes()[0..8].try_into().unwrap();
        if magic == LANN_MAGIC {
            Self::open_lann(mmap)
        } else if magic == SANN_MAGIC {
            Self::open_sann(mmap)
        } else {
            Err(AnnoError::InvalidAnn(format!(
                "unrecognized DB magic {magic:?} (expected LORISAN1 or SPURAN01)"
            )))
        }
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
            mmap,
            kind: AnnDbKind::LannV1,
            raw_flags: header.flags,
            header_crc32: header.header_crc32,
            sections_all,
            sec_string_pool: get(LannSectionTag::StringPool),
            sec_chroms: get(LannSectionTag::Chroms),
            sec_gnomad: get(LannSectionTag::GnomadSnps),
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
            gt_stride_bytes: header.gt_stride_bytes as usize,
            microbial_k: if mk == 0 { 25 } else { mk },
            microbial_stride_shift: if mk == 0 { 3 } else { ms },
            chrom_names: Vec::new(),
            chrom_canonical: Vec::new(),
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

        let recs: &[LannChromRecord] = ann.cast_section(ann.sec_chroms);
        let mut names = Vec::with_capacity(recs.len());
        let mut canons = Vec::with_capacity(recs.len());
        for r in recs {
            let nm = ann.get_str(r.name).to_owned();
            let cn = canonical_chrom_bare(&nm);
            names.push(nm);
            canons.push(cn);
        }
        ann.chrom_names = names;
        ann.chrom_canonical = canons;
        Ok(ann)
    }

    fn open_sann(mmap: ReadOnlyMmap) -> Result<Self> {
        let bytes = mmap.as_bytes();
        let hdr_len = std::mem::size_of::<SannHeader>();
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
            mmap,
            kind: AnnDbKind::SannV1,
            raw_flags: header.flags,
            header_crc32: header.header_crc32,
            sections_all,
            sec_string_pool: get(SannSectionTag::StringPool),
            sec_chroms: get(SannSectionTag::Chroms),
            sec_gnomad: get(SannSectionTag::GnomadSnps),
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
            gt_stride_bytes: stride,
            microbial_k: if header.microbial_k == 0 {
                25
            } else {
                header.microbial_k as usize
            },
            microbial_stride_shift: header.microbial_stride_shift,
            chrom_names: Vec::new(),
            chrom_canonical: Vec::new(),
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

        let recs: &[SannChromRecord] = ann.cast_section(ann.sec_chroms);
        let mut names = Vec::with_capacity(recs.len());
        let mut canons = Vec::with_capacity(recs.len());
        for r in recs {
            let nm = ann.get_str(r.name).to_owned();
            let cn = canonical_chrom_bare(&nm);
            names.push(nm);
            canons.push(cn);
        }
        ann.chrom_names = names;
        ann.chrom_canonical = canons;
        Ok(ann)
    }

    #[inline]
    fn bytes_of(&self, e: AnnSectionEntry) -> &[u8] {
        let s = e.byte_offset as usize;
        let len = e.byte_len as usize;
        if len == 0 {
            &[]
        } else {
            &self.mmap.as_bytes()[s..s + len]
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

    /// Detected on-disk format ([`AnnDbKind::LannV1`] or [`AnnDbKind::SannV1`]).
    #[inline]
    pub fn kind(&self) -> AnnDbKind {
        self.kind
    }

    /// Raw header `flags` bitmask (format-specific; prefer the semantic `has_*` methods).
    #[inline]
    pub fn raw_flags(&self) -> u32 {
        self.raw_flags
    }

    /// Verified header CRC32 checksum stored in the `.lann` / `.sann` file header.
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

    /// Format-reconciled check: whether `±20 bp` intronic splice flanks are present (`.lann v1` only).
    #[inline]
    pub fn has_splice_flanks(&self) -> bool {
        self.kind == AnnDbKind::LannV1
            && (self.raw_flags & LANN_FLAG_HAS_SPLICE_FLANKS) != 0
            && !self.splice_flanks().is_empty()
    }

    /// Format-reconciled check: whether the microbial/viral contamination k-mer panel is present.
    #[inline]
    pub fn has_microbial(&self) -> bool {
        let flag_bit = match self.kind {
            AnnDbKind::LannV1 => LANN_FLAG_HAS_MICROBIAL,
            AnnDbKind::SannV1 => SANN_FLAG_HAS_MICROBIAL,
        };
        (self.raw_flags & flag_bit) != 0
            && !self.microbial_taxa().is_empty()
            && !self.microbial_kmers().is_empty()
    }

    /// Format-reconciled check: whether Panel-of-Normals sites are present (`.sann v1` only).
    #[inline]
    pub fn has_pon(&self) -> bool {
        self.kind == AnnDbKind::SannV1
            && (self.raw_flags & SANN_FLAG_HAS_PON) != 0
            && !self.pon_sites().is_empty()
    }

    /// Format-reconciled check: whether REDIportal RNA editing sites are present (`.lann v1` only).
    #[inline]
    pub fn has_redi_sites(&self) -> bool {
        self.kind == AnnDbKind::LannV1 && !self.redi_sites().is_empty()
    }

    /// Total mapped file size in bytes.
    #[inline]
    pub fn file_size_bytes(&self) -> usize {
        self.mmap.len()
    }

    /// Verify per-section CRC32 checksums across all sections in the file (in parallel).
    pub fn verify_section_crcs(&self) -> Result<()> {
        if !self.has_section_crc32() {
            return Ok(());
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
        let s = sref.offset as usize;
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

    /// `.lann v1` per-chromosome directory slice (`&[]` when opened from a `.sann v1` file).
    #[inline]
    pub fn lann_chroms(&self) -> &[LannChromRecord] {
        if self.kind == AnnDbKind::LannV1 {
            self.cast_section(self.sec_chroms)
        } else {
            &[]
        }
    }

    /// `.sann v1` per-chromosome slice (`&[]` when opened from a `.lann v1` file).
    #[inline]
    pub fn sann_chroms(&self) -> &[SannChromRecord] {
        if self.kind == AnnDbKind::SannV1 {
            self.cast_section(self.sec_chroms)
        } else {
            &[]
        }
    }

    #[inline]
    pub fn gnomad_snps(&self) -> &[GnomadSnpRecord] {
        self.cast_section(self.sec_gnomad)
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
            .map_or(0, |r| r.flags_for(self.kind))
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

    /// Format-safe 2-bit packed genotype lookup for cell line `cl_idx` at fingerprinting SNP `fp_idx`.
    #[inline]
    pub fn cell_line_genotype(&self, cl_idx: usize, fp_idx: usize) -> CellLineGenotype {
        let gts = self.cell_line_genotypes();
        let row_off = match self.kind {
            AnnDbKind::LannV1 => match self.cell_lines().get(cl_idx) {
                Some(cl) => cl.lann_gt_byte_offset() as usize,
                None => return CellLineGenotype::Missing,
            },
            AnnDbKind::SannV1 => cl_idx.saturating_mul(self.gt_stride_bytes),
        };
        let byte_idx = row_off + (fp_idx >> 2);
        if byte_idx >= gts.len() {
            return CellLineGenotype::Missing;
        }
        let shift = (fp_idx & 3) * 2;
        CellLineGenotype::from_2bit((gts[byte_idx] >> shift) & 0x03)
    }

    /// Format-safe decoder for [`MaskedRegionRecord::kind`].
    #[inline]
    pub fn masked_region_kind(&self, rec: &MaskedRegionRecord) -> MaskedRegionKind {
        match self.kind {
            AnnDbKind::LannV1 => MaskedRegionKind::from_lann_u32(rec.kind),
            AnnDbKind::SannV1 => MaskedRegionKind::from_sann_u32(rec.kind),
        }
    }

    /// Binary search for all gnomAD SNP records at `(chrom_id, pos_1based)`.
    pub fn find_gnomad_at(&self, chrom_id: u32, pos: u32) -> &[GnomadSnpRecord] {
        let snps = self.gnomad_snps();
        let lo = snps.partition_point(|r| (r.chrom_id, r.pos) < (chrom_id, pos));
        let mut hi = lo;
        while hi < snps.len() && snps[hi].chrom_id == chrom_id && snps[hi].pos == pos {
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

    /// Binary search for a REDIportal RNA-editing site at `(chrom_id, pos_1based)`.
    pub fn find_redi(&self, chrom_id: u32, pos: u32) -> &[RediSiteRecord] {
        let sites = self.redi_sites();
        let lo = sites.partition_point(|r| (r.chrom_id, r.pos) < (chrom_id, pos));
        let mut hi = lo;
        while hi < sites.len() && sites[hi].chrom_id == chrom_id && sites[hi].pos == pos {
            hi += 1;
        }
        &sites[lo..hi]
    }

    /// Binary search for curated hotspots at `(chrom_id, pos_1based)`.
    pub fn find_hotspots(&self, chrom_id: u32, pos: u32) -> &[HotspotRecord] {
        let hs = self.hotspots();
        let lo = hs.partition_point(|r| (r.chrom_id, r.pos) < (chrom_id, pos));
        let mut hi = lo;
        while hi < hs.len() && hs[hi].chrom_id == chrom_id && hs[hi].pos == pos {
            hi += 1;
        }
        &hs[lo..hi]
    }

    /// Binary search for all Panel-of-Normals artifact records at `(chrom_id, pos_1based)`.
    pub fn find_pon_at(&self, chrom_id: u32, pos: u32) -> &[PonSiteRecord] {
        let pons = self.pon_sites();
        let lo = pons.partition_point(|r| (r.chrom_id, r.pos) < (chrom_id, pos));
        let mut hi = lo;
        while hi < pons.len() && pons[hi].chrom_id == chrom_id && pons[hi].pos == pos {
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
        let regs = self.masked_regions();
        let start_idx = regs.partition_point(|r| r.chrom_id < chrom_id);
        for r in &regs[start_idx..] {
            if r.chrom_id != chrom_id || r.start > pos {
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
            num_redi_sites: self.redi_sites().len(),
            num_hotspots: self.hotspots().len(),
            num_pon_sites: self.pon_sites().len(),
            num_fp_snps: self.fp_snps().len(),
            num_cell_lines: self.cell_lines().len(),
            num_masked_regions: self.masked_regions().len(),
            num_splice_flanks: self.splice_flanks().len(),
            num_microbial_taxa: self.microbial_taxa().len(),
            num_microbial_kmers: self.microbial_kmers().len(),
            microbial_k: self.microbial_k,
            microbial_stride_shift: self.microbial_stride_shift,
        }
    }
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
        assert!(!ann.has_microbial());
        assert!(ann.find_gnomad(0, 12345, b'A', b'G').is_some());
    }
}
