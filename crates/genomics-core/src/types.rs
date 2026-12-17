//! Shared lightweight `#[repr]` value enums and packed-entry helpers unified across
//! `genomics-core`, `genomics-qc`, and `genomics-anno`.
//!
//! Keeping these tiny value types in `genomics-core` ensures downstream tools (`Spurfowl`,
//! `Loris`, `Drongo`) use one canonical [`CellLineGenotype`] and [`MicrobialCategory`] type
//! without any conversion glue, while keeping `genomics-qc` and `genomics-anno` completely
//! decoupled from each other.

/// Reserved 14-bit taxon code for intra-category conserved Mycoplasma k-mers.
pub const TAXON_SHARED_MYCOPLASMA: u16 = 0x3FF0;
/// Reserved 14-bit taxon code for intra-category conserved viral k-mers.
pub const TAXON_SHARED_VIRUS: u16 = 0x3FF1;
/// Reserved 14-bit taxon code for intra-category conserved cross-species k-mers.
pub const TAXON_SHARED_CROSS_SPECIES: u16 = 0x3FF2;
/// Reserved 14-bit taxon code for intra-category conserved other-bacterial k-mers.
pub const TAXON_SHARED_BACTERIA: u16 = 0x3FF3;
/// Low 14-bit taxon mask inside a packed microbial k-mer entry.
pub const MICROBIAL_TAXON_MASK: u64 = 0x3FFF;
/// Number of low bits occupied by the taxon code in a packed microbial k-mer entry.
pub const MICROBIAL_TAXON_BITS: u32 = 14;

/// Pack a canonical k-mer (`k <= 25`, `<= 50` bits) and 14-bit taxon code into one sortable `u64`.
#[inline(always)]
pub const fn pack_microbial_entry(canon_kmer: u64, taxon_code: u16) -> u64 {
    (canon_kmer << MICROBIAL_TAXON_BITS) | ((taxon_code as u64) & MICROBIAL_TAXON_MASK)
}

/// Extract the canonical k-mer from a packed microbial k-mer entry.
#[inline(always)]
pub const fn unpack_microbial_kmer(entry: u64) -> u64 {
    entry >> MICROBIAL_TAXON_BITS
}

/// Extract the 14-bit taxon code from a packed microbial k-mer entry.
#[inline(always)]
pub const fn unpack_microbial_taxon(entry: u64) -> u16 {
    (entry & MICROBIAL_TAXON_MASK) as u16
}

/// 2-bit packed reference cell-line genotype value (`HomRef=0`, `Het=1`, `HomAlt=2`, `Missing=3`).
#[repr(u8)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash)]
pub enum CellLineGenotype {
    HomRef = 0,
    Het = 1,
    HomAlt = 2,
    Missing = 3,
}

impl CellLineGenotype {
    /// Decode the low 2 bits into a [`CellLineGenotype`].
    #[inline]
    pub const fn from_2bit(v: u8) -> Self {
        match v & 0x03 {
            0 => Self::HomRef,
            1 => Self::Het,
            2 => Self::HomAlt,
            _ => Self::Missing,
        }
    }

    /// Reference alternate-allele dosage (`0.0`, `0.5`, `1.0`, or `None` when missing).
    #[inline]
    pub const fn dosage(self) -> Option<f64> {
        match self {
            Self::HomRef => Some(0.0),
            Self::Het => Some(0.5),
            Self::HomAlt => Some(1.0),
            Self::Missing => None,
        }
    }
}

/// Category of an indexed microbial, viral, cross-species, or engineering-vector cassette entry.
///
/// Discriminants `0..=3` match both `.lann v1` and `.sann v1` on disk; discriminant `4`
/// ([`MicrobialCategory::VectorCassette`]) is supported cleanly for Loris/Drongo vector
/// cassette classification without breaking legacy `0..=3` readers.
#[repr(u32)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash)]
pub enum MicrobialCategory {
    Mycoplasma = 0,
    Virus = 1,
    CrossSpecies = 2,
    BacteriaOther = 3,
    VectorCassette = 4,
}

impl MicrobialCategory {
    /// Decode a raw `u32` category discriminant (`0..=4`; unknown values map to `BacteriaOther`).
    #[inline]
    pub const fn from_u32(v: u32) -> Self {
        match v {
            0 => Self::Mycoplasma,
            1 => Self::Virus,
            2 => Self::CrossSpecies,
            4 => Self::VectorCassette,
            _ => Self::BacteriaOther,
        }
    }

    /// Convert to a legacy-safe on-disk `u32` (`0..=3`) for strict `.sann`/`.lann`
    /// compatibility where legacy readers only expect `0..=3`.
    #[inline]
    pub const fn to_legacy_disk_u32(self) -> u32 {
        match self {
            Self::Mycoplasma => 0,
            Self::Virus => 1,
            Self::CrossSpecies => 2,
            Self::BacteriaOther | Self::VectorCassette => 3,
        }
    }

    /// Canonical TSV string label.
    #[inline]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Mycoplasma => "Mycoplasma",
            Self::Virus => "Virus",
            Self::CrossSpecies => "Cross_Species",
            Self::BacteriaOther => "Bacteria_Other",
            Self::VectorCassette => "Vector_Cassette",
        }
    }

    /// Shared conserved LCA taxon code for this category.
    #[inline]
    pub const fn shared_taxon_code(self) -> u16 {
        match self {
            Self::Mycoplasma => TAXON_SHARED_MYCOPLASMA,
            Self::Virus => TAXON_SHARED_VIRUS,
            Self::CrossSpecies => TAXON_SHARED_CROSS_SPECIES,
            Self::BacteriaOther | Self::VectorCassette => TAXON_SHARED_BACTERIA,
        }
    }

    /// Bucket index in `0..4` for intra-category conserved LCA counting.
    #[inline]
    pub const fn lca_bucket(self) -> usize {
        match self {
            Self::Mycoplasma => 0,
            Self::Virus => 1,
            Self::CrossSpecies => 2,
            Self::BacteriaOther | Self::VectorCassette => 3,
        }
    }

    /// Parse a free-text manifest label into a [`MicrobialCategory`].
    pub fn parse_label(s: &str) -> Option<Self> {
        let lower = s.trim().to_ascii_lowercase();
        if lower.starts_with("myco") || lower.contains("mollicut") || lower.contains("acholeplasma")
        {
            Some(Self::Mycoplasma)
        } else if lower.starts_with("vir") {
            Some(Self::Virus)
        } else if lower.starts_with("cross")
            || lower.contains("mouse")
            || lower.contains("mus")
            || lower.contains("dros")
            || lower.contains("species")
            || lower.contains("host")
            || lower.contains("pdx")
        {
            Some(Self::CrossSpecies)
        } else if lower.starts_with("vector")
            || lower.contains("cassette")
            || lower.contains("plasmid")
        {
            Some(Self::VectorCassette)
        } else if lower.starts_with("bact")
            || lower.starts_with("other")
            || lower.starts_with("spike")
            || lower.contains("ecoli")
            || lower.contains("yeast")
        {
            Some(Self::BacteriaOther)
        } else {
            None
        }
    }
}
