//! Single-pass unmapped-read contamination, vector cassette, and spike-in screening:
//! 1. **Built-in 17 PerturbAtlas 21-mer cassettes** fronted by an L1/L2-cache-resident 64 KiB
//!    5-probe blocked Bloom filter (`BlockedBloom5`), with exact GRCh38 subtraction and
//!    cross-cassette disambiguation.
//! 2. **Optional companion-DB microbial/viral/cross-species panel** (`MicrobialPanelView`) fronted
//!    by a 5-probe blocked Bloom filter + 16-bit prefix directory over sorted packed `u64` k-mers.
//! 3. **Loris genome-breadth Mycoplasma guard** preventing conserved 16S/23S rRNA or single-locus
//!    PCR bursts from triggering false `Contaminated` calls.
//! 4. **Extensible spike-in classification hook** (`SpikeInSpecies`, default classifier + custom
//!    closure support) for deduplicated chromatin spike-in normalization (`10_000 / unique_reads`).

use crate::error::{QcError, Result};
use crate::vector_cassettes::{BUILTIN_VECTOR_CASSETTES, GRCH38_COLLIDING_VECTOR_K21};
use flate2::read::MultiGzDecoder;
use genomics_core::bloom::BlockedBloom5;
use genomics_core::seq::{for_each_sampled_canonical_kmer, mix64, ASCII_TO_2BIT};
use rustc_hash::{FxHashMap, FxHashSet};
use smallvec::SmallVec;
use std::fs::File;
use std::io::{BufWriter, Read, Write};
use std::path::Path;
use std::sync::OnceLock;

pub use genomics_core::types::{
    pack_microbial_entry, unpack_microbial_kmer, unpack_microbial_taxon, MicrobialCategory,
    MICROBIAL_TAXON_BITS, MICROBIAL_TAXON_MASK, TAXON_SHARED_BACTERIA, TAXON_SHARED_CROSS_SPECIES,
    TAXON_SHARED_MYCOPLASMA, TAXON_SHARED_VIRUS,
};

/// Intentional chromatin spike-in species selector.
#[derive(Copy, Clone, Debug, Eq, PartialEq, Default)]
pub enum SpikeInSpecies {
    #[default]
    Auto,
    Ecoli,
    Yeast,
    Drosophila,
    None,
}

impl SpikeInSpecies {
    pub fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "auto" => Some(Self::Auto),
            "ecoli" | "e.coli" | "e_coli" | "escherichia" => Some(Self::Ecoli),
            "yeast" | "scerevisiae" | "s_cerevisiae" | "cerevisiae" => Some(Self::Yeast),
            "drosophila" | "fly" | "dm6" | "dmel" => Some(Self::Drosophila),
            "none" | "off" => Some(Self::None),
            _ => None,
        }
    }

    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Auto => "Auto",
            Self::Ecoli => "E_coli",
            Self::Yeast => "S_cerevisiae",
            Self::Drosophila => "D_melanogaster",
            Self::None => "None",
        }
    }
}

/// Default heuristic identifying intentional chromatin spike-in organisms by taxon name/accession.
pub fn default_classify_spikein(name: &str, accession: &str) -> Option<SpikeInSpecies> {
    let ln = name.to_ascii_lowercase();
    let la = accession.to_ascii_lowercase();
    if ln.contains("drosophila") || ln.contains("melanogaster") || la.contains("drosophila") {
        Some(SpikeInSpecies::Drosophila)
    } else if ln.contains("cerevisiae") || ln.contains("yeast") || la.contains("yeast") {
        Some(SpikeInSpecies::Yeast)
    } else if ln.contains("escherichia")
        || ln.contains("e_coli")
        || ln.contains("ecoli")
        || la.starts_with("spikein:ecoli")
    {
        Some(SpikeInSpecies::Ecoli)
    } else {
        None
    }
}

/// Heuristic identifying immortalization / T-antigen / E1A-E1B / plasmid viral vectors (such as
/// SV40 and HEK293-integrated Ad5) that should be separated from pathogenic/oncogenic `#Viral_Hits`
/// (EBV, HPV16, HPV18, HBV, Sendai, XMRV_MLV, SMRV, etc.).
pub fn is_immortalization_vector_taxon(name: &str) -> bool {
    let ln = name.trim().to_ascii_lowercase();
    ln == "sv40"
        || ln.starts_with("sv40_")
        || ln.starts_with("sv40-")
        || ln.contains("simian_virus_40")
        || ln.contains("simian virus 40")
        || ln == "ad5"
        || ln.starts_with("ad5_")
        || ln.starts_with("ad5-")
        || ln.contains("adenovirus_5")
        || ln.contains("adenovirus 5")
}

/// Heuristic identifying engineering/selection vector taxa inside a companion DB.
pub fn is_vector_taxon(name: &str, accession: &str) -> bool {
    let ln = name.to_ascii_lowercase();
    let la = accession.to_ascii_lowercase();
    la.starts_with("vector:")
        || ln.starts_with("vector_")
        || ln.contains("puror")
        || ln.contains("blastr")
        || ln.contains("hygror")
        || ln.contains("g418")
        || ln.contains("cas9")
        || ln.contains("wpre")
        || ln.contains("luc2")
        || ln.contains("rtta")
        || ln.contains("maid")
        || ln.contains("mtagbfp")
}

/// Decoupled descriptor for one indexed microbial/viral/cross-species taxon (passed from `.lann`/`.sann`).
#[derive(Clone, Debug)]
pub struct MicrobialTaxonInfo {
    pub name: String,
    pub accession: String,
    pub category: MicrobialCategory,
    pub indexed_kmers: u32,
}

/// Decoupled borrowed view of a companion DB's microbial panel (keeps `genomics-qc` independent of `genomics-anno`).
#[derive(Clone, Debug)]
pub struct MicrobialPanelView<'a> {
    pub k: usize,
    pub stride_shift: u8,
    pub taxa: Vec<MicrobialTaxonInfo>,
    pub kmers: &'a [u64],
}

/// Owned in-memory microbial/viral k-mer panel (such as the embedded built-in GRCh38
/// Mycoplasma + virus panel returned by [`builtin_microbial_panel`]).
#[derive(Clone, Debug)]
pub struct OwnedMicrobialPanel {
    pub k: usize,
    pub stride_shift: u8,
    pub taxa: Vec<MicrobialTaxonInfo>,
    /// Sorted packed `(canon_kmer << MICROBIAL_TAXON_BITS) | taxon_code` entries.
    pub kmers: Vec<u64>,
}

const GQMCR_MAGIC: [u8; 8] = *b"GQMCR001";
const GQMCR_VERSION_V1: u32 = 1;
const GQMCR_VERSION_V2: u32 = 2;

impl OwnedMicrobialPanel {
    /// Borrow as a [`MicrobialPanelView`] for building a custom [`MicrobialScreenIndex`].
    pub fn as_view(&self) -> MicrobialPanelView<'_> {
        MicrobialPanelView {
            k: self.k,
            stride_shift: self.stride_shift,
            taxa: self.taxa.clone(),
            kmers: &self.kmers,
        }
    }

    /// Decode a compact `GQMCR001` gzipped microbial k-mer panel binary.
    pub fn from_gz_bytes(gz_bytes: &[u8]) -> Result<Self> {
        let mut dec = MultiGzDecoder::new(gz_bytes);
        let mut raw = Vec::new();
        dec.read_to_end(&mut raw)?;
        Self::from_bytes(&raw)
    }

    /// Decode an uncompressed `GQMCR001` compact microbial k-mer panel binary.
    pub fn from_bytes(raw: &[u8]) -> Result<Self> {
        let mut pos = 0usize;
        let read_exact = |p: &mut usize, n: usize| -> Result<&[u8]> {
            let end = p
                .checked_add(n)
                .ok_or_else(|| QcError::InvalidParam("GQMCR offset overflow".into()))?;
            if end > raw.len() {
                return Err(QcError::InvalidParam("truncated GQMCR payload".into()));
            }
            let slice = &raw[*p..end];
            *p = end;
            Ok(slice)
        };

        let magic = read_exact(&mut pos, 8)?;
        if magic != GQMCR_MAGIC {
            return Err(QcError::InvalidParam(format!(
                "invalid GQMCR magic {magic:?}"
            )));
        }
        let version = u32::from_le_bytes(read_exact(&mut pos, 4)?.try_into().unwrap());
        if version != GQMCR_VERSION_V1 && version != GQMCR_VERSION_V2 {
            return Err(QcError::InvalidParam(format!(
                "unsupported GQMCR version {version}"
            )));
        }
        let k = read_exact(&mut pos, 1)?[0] as usize;
        if !(15..=25).contains(&k) {
            return Err(QcError::InvalidParam(format!(
                "unsupported GQMCR k={k} (expected 15..=25)"
            )));
        }
        let stride_shift = read_exact(&mut pos, 1)?[0];
        if stride_shift > 12 {
            return Err(QcError::InvalidParam(format!(
                "unsupported GQMCR stride_shift={stride_shift} (expected <= 12)"
            )));
        }
        let num_taxa = u16::from_le_bytes(read_exact(&mut pos, 2)?.try_into().unwrap()) as usize;
        let num_kmers = u32::from_le_bytes(read_exact(&mut pos, 4)?.try_into().unwrap()) as usize;

        let mut taxa = Vec::with_capacity(num_taxa.min(raw.len().saturating_sub(pos) / 9 + 1));
        for _ in 0..num_taxa {
            let nlen = u16::from_le_bytes(read_exact(&mut pos, 2)?.try_into().unwrap()) as usize;
            let name = std::str::from_utf8(read_exact(&mut pos, nlen)?)
                .map_err(|e| QcError::InvalidParam(format!("invalid taxon UTF-8: {e}")))?
                .to_owned();
            let alen = u16::from_le_bytes(read_exact(&mut pos, 2)?.try_into().unwrap()) as usize;
            let accession = std::str::from_utf8(read_exact(&mut pos, alen)?)
                .map_err(|e| QcError::InvalidParam(format!("invalid accession UTF-8: {e}")))?
                .to_owned();
            let category = MicrobialCategory::from_u32(read_exact(&mut pos, 1)?[0] as u32);
            let indexed_kmers = u32::from_le_bytes(read_exact(&mut pos, 4)?.try_into().unwrap());
            taxa.push(MicrobialTaxonInfo {
                name,
                accession,
                category,
                indexed_kmers,
            });
        }

        let low32_len = num_kmers
            .checked_mul(4)
            .ok_or_else(|| QcError::InvalidParam("GQMCR num_kmers overflow".into()))?;
        let low32_bytes = read_exact(&mut pos, low32_len)?;
        let quot_len = u32::from_le_bytes(read_exact(&mut pos, 4)?.try_into().unwrap()) as usize;
        let quot_bits = read_exact(&mut pos, quot_len)?;
        let taxon_payload = if version == GQMCR_VERSION_V1 {
            read_exact(&mut pos, num_kmers.div_ceil(2))?
        } else {
            read_exact(&mut pos, num_kmers)?
        };

        let max_kmer: u64 = 1u64 << (2 * k);
        let max_q: u64 = if 2 * k > 32 {
            1u64 << (2 * k - 32)
        } else {
            1u64
        };
        let mut kmers = Vec::with_capacity(num_kmers);
        let mut prev = 0u64;
        let mut q_byte_idx = 0usize;
        let mut q_bit_pos = 0u8;

        for i in 0..num_kmers {
            let lo = u32::from_le_bytes(low32_bytes[i * 4..i * 4 + 4].try_into().unwrap()) as u64;
            let mut q = 0u64;
            loop {
                if q_byte_idx >= quot_bits.len() {
                    return Err(QcError::InvalidParam(
                        "truncated GQMCR Golomb-Rice bitstream".into(),
                    ));
                }
                let bit = (quot_bits[q_byte_idx] >> q_bit_pos) & 1;
                q_bit_pos += 1;
                if q_bit_pos == 8 {
                    q_bit_pos = 0;
                    q_byte_idx += 1;
                }
                if bit == 0 {
                    break;
                }
                q += 1;
                if q >= max_q {
                    return Err(QcError::InvalidParam(
                        "GQMCR Golomb-Rice quotient exceeds 2*k-bit k-mer range".into(),
                    ));
                }
            }
            let delta = (q << 32) | lo;
            let km = prev
                .checked_add(delta)
                .ok_or_else(|| QcError::InvalidParam("GQMCR k-mer delta overflow".into()))?;
            if km >= max_kmer {
                return Err(QcError::InvalidParam(format!(
                    "GQMCR decoded k-mer {km:#x} exceeds {}-bit range for k={k}",
                    2 * k
                )));
            }
            prev = km;

            let tc: u16 = if version == GQMCR_VERSION_V1 {
                let nib = if (i & 1) == 0 {
                    taxon_payload[i >> 1] & 0x0F
                } else {
                    (taxon_payload[i >> 1] >> 4) & 0x0F
                };
                match nib {
                    14 => TAXON_SHARED_MYCOPLASMA,
                    15 => TAXON_SHARED_VIRUS,
                    other => other as u16,
                }
            } else {
                match taxon_payload[i] {
                    252 => TAXON_SHARED_MYCOPLASMA,
                    253 => TAXON_SHARED_VIRUS,
                    254 => TAXON_SHARED_CROSS_SPECIES,
                    255 => TAXON_SHARED_BACTERIA,
                    other => other as u16,
                }
            };
            let tc_valid = (tc as usize) < num_taxa
                || matches!(
                    tc,
                    TAXON_SHARED_MYCOPLASMA
                        | TAXON_SHARED_VIRUS
                        | TAXON_SHARED_CROSS_SPECIES
                        | TAXON_SHARED_BACTERIA
                );
            if !tc_valid {
                return Err(QcError::InvalidParam(format!(
                    "invalid GQMCR taxon code {tc} (num_taxa={num_taxa})"
                )));
            }
            kmers.push(pack_microbial_entry(km, tc));
        }

        Ok(Self {
            k,
            stride_shift,
            taxa,
            kmers,
        })
    }
}

static BUILTIN_MICROBIAL_BIN_GZ: &[u8] = include_bytes!("../data/builtin_microbial_grch38.bin.gz");

/// Lazy-loaded (`OnceLock`) built-in GRCh38 microbial, viral & cross-species contamination panel
/// (35 taxa: 11 lab *Mycoplasma*/*Acholeplasma* species + 18 oncogenic/lab viruses & retroviruses
/// including `XMRV_MLV`, `SMRV`, `Ad5`, MIEP-masked `CMV`, `KSHV`, `HTLV1`, `BKV`, `JCV`, `AAV2`,
/// `BVDV`, plasmid-masked `HIV1`, and `Baculovirus_AcMNPV` + 3 stratified human-clean cross-species
/// organisms [`Mus_musculus`, `Drosophila_melanogaster`, `Spodoptera_frugiperda` / Sf9] + 3 curated
/// rRNA-masked wet-lab contaminants [`E_coli`, `S_cerevisiae`, `C_acnes`], GRCh38 + GENCODE v50 +
/// 1-bp-Hamming subtracted, `k = 25`, `stride_shift = 5` / stride 32, ~2.28 MiB compressed).
///
/// See `crates/genomics-qc/NOTICE` for Public Domain NCBI RefSeq / Ensembl / UCSC attribution.
pub fn builtin_microbial_panel() -> &'static OwnedMicrobialPanel {
    static CACHE: OnceLock<OwnedMicrobialPanel> = OnceLock::new();
    CACHE.get_or_init(|| {
        OwnedMicrobialPanel::from_gz_bytes(BUILTIN_MICROBIAL_BIN_GZ)
            .expect("embedded builtin_microbial_grch38.bin.gz must decode cleanly")
    })
}

/// Lazy-loaded (`OnceLock`) built-in [`MicrobialScreenIndex`] combining the embedded
/// 35-taxon panel (11 *Mycoplasma*/*Acholeplasma* + 18 viruses/retroviruses + 3 cross-species
/// organisms + 3 bacterial/yeast contaminants) with all 17 built-in PerturbAtlas 21-mer vector
/// cassettes.
///
/// Zero allocation after first initialization; pass directly to
/// [`MicrobialScreenIndex::screen_unmapped_pair`] and [`summarize_microbial`].
pub fn builtin_microbial_screen() -> &'static MicrobialScreenIndex<'static> {
    static CACHE: OnceLock<MicrobialScreenIndex<'static>> = OnceLock::new();
    CACHE.get_or_init(|| {
        let panel = builtin_microbial_panel();
        MicrobialScreenIndex::new(Some(panel.as_view()), default_classify_spikein)
    })
}

const AMBIGUOUS_VECTOR_CASSETTE: u16 = u16::MAX;
const VECTOR_BLOOM_WORDS: usize = 8_192;

#[inline]
fn taxon_code_category(tc: u16, cats: &[MicrobialCategory]) -> Option<MicrobialCategory> {
    if (tc as usize) < cats.len() {
        Some(cats[tc as usize])
    } else {
        match tc {
            TAXON_SHARED_MYCOPLASMA => Some(MicrobialCategory::Mycoplasma),
            TAXON_SHARED_VIRUS => Some(MicrobialCategory::Virus),
            TAXON_SHARED_CROSS_SPECIES => Some(MicrobialCategory::CrossSpecies),
            TAXON_SHARED_BACTERIA => Some(MicrobialCategory::BacteriaOther),
            _ => None,
        }
    }
}

struct BuiltinVectorIndex {
    bloom: BlockedBloom5,
    k21: FxHashMap<u64, u16>,
    indexed_kmers: Vec<u32>,
}

fn builtin_vector_index() -> &'static BuiltinVectorIndex {
    static CACHE: OnceLock<BuiltinVectorIndex> = OnceLock::new();
    CACHE.get_or_init(|| {
        let mut k21: FxHashMap<u64, u16> = FxHashMap::default();
        for (vi, &(_, _, seq)) in BUILTIN_VECTOR_CASSETTES.iter().enumerate() {
            let tag = vi as u16;
            for_each_sampled_canonical_kmer(seq, 21, 0, |canon| {
                if GRCH38_COLLIDING_VECTOR_K21.binary_search(&canon).is_ok() {
                    return;
                }
                k21.entry(canon)
                    .and_modify(|existing| {
                        if *existing != tag {
                            *existing = AMBIGUOUS_VECTOR_CASSETTE;
                        }
                    })
                    .or_insert(tag);
            });
        }
        k21.retain(|_, &mut vi| vi != AMBIGUOUS_VECTOR_CASSETTE);

        let mut bloom = BlockedBloom5::with_words(VECTOR_BLOOM_WORDS);
        let mut indexed_kmers = vec![0u32; BUILTIN_VECTOR_CASSETTES.len()];
        for (&canon, &vi) in &k21 {
            indexed_kmers[vi as usize] += 1;
            bloom.insert_mixed(mix64(canon));
        }
        BuiltinVectorIndex {
            bloom,
            k21,
            indexed_kmers,
        }
    })
}

/// Fast runtime index combining the 17 built-in PerturbAtlas 21-mer cassettes and an optional
/// companion DB microbial/viral/spike-in k-mer panel.
pub struct MicrobialScreenIndex<'a> {
    k: usize,
    stride_shift: u32,
    stride_mask: u64,
    kmer_shift_to_bucket: u32,
    kmers: &'a [u64],
    taxa: Vec<MicrobialTaxonInfo>,
    taxa_categories: Vec<MicrobialCategory>,
    taxa_spikein: Vec<Option<SpikeInSpecies>>,
    bloom: BlockedBloom5,
    bucket_offsets: Vec<u32>,
    vector_idx: &'static BuiltinVectorIndex,
}

impl<'a> MicrobialScreenIndex<'a> {
    /// Build a standalone index with only the 17 built-in PerturbAtlas 21-mer vector cassettes.
    pub fn vector_only() -> Self {
        Self::new(None, default_classify_spikein)
    }

    /// Build a combined vector-cassette + microbial panel index with a custom spike-in classifier hook
    /// (pass [`default_classify_spikein`] for chromatin spike-in detection, or `|_, _| None` to
    /// treat all organisms strictly as contaminants as in RNA-seq/WES).
    ///
    /// Passing a [`MicrobialPanelView`] with non-empty `taxa` and empty `kmers: &[]` preserves
    /// full taxon metadata for [`summarize_microbial`] without allocating or building the k-mer
    /// Bloom filter or bucket directory.
    pub fn new<F>(panel: Option<MicrobialPanelView<'a>>, mut spikein_classifier: F) -> Self
    where
        F: FnMut(&str, &str) -> Option<SpikeInSpecies>,
    {
        let vector_idx = builtin_vector_index();

        let Some(panel) = panel.filter(|p| !p.taxa.is_empty()) else {
            return Self {
                k: 25,
                stride_shift: 3,
                stride_mask: 7,
                kmer_shift_to_bucket: 34,
                kmers: &[],
                taxa: Vec::new(),
                taxa_categories: Vec::new(),
                taxa_spikein: Vec::new(),
                bloom: BlockedBloom5::with_words(1),
                bucket_offsets: Vec::new(),
                vector_idx,
            };
        };

        let k = panel.k.clamp(15, 25);
        let stride_shift = (panel.stride_shift.min(12)) as u32;
        let stride_mask = (1u64 << stride_shift) - 1;
        let kmer_shift_to_bucket = ((2 * k) as u32).saturating_sub(16);

        let taxa_categories: Vec<MicrobialCategory> =
            panel.taxa.iter().map(|t| t.category).collect();
        let taxa_spikein: Vec<Option<SpikeInSpecies>> = panel
            .taxa
            .iter()
            .map(|t| spikein_classifier(&t.name, &t.accession))
            .collect();

        if panel.kmers.is_empty() {
            return Self {
                k,
                stride_shift,
                stride_mask,
                kmer_shift_to_bucket,
                kmers: &[],
                taxa: panel.taxa,
                taxa_categories,
                taxa_spikein,
                bloom: BlockedBloom5::with_words(1),
                bucket_offsets: Vec::new(),
                vector_idx,
            };
        }

        let mut bloom = BlockedBloom5::with_capacity(panel.kmers.len(), 16, 1 << 13, 1 << 20);
        let mut bucket_counts = vec![0u32; 65_536];
        for &entry in panel.kmers {
            let km = unpack_microbial_kmer(entry);
            bloom.insert_mixed(mix64(km) >> stride_shift);
            let b = ((km >> kmer_shift_to_bucket) & 0xFFFF) as usize;
            bucket_counts[b] += 1;
        }
        let mut bucket_offsets = Vec::with_capacity(65_537);
        let mut acc = 0u32;
        bucket_offsets.push(0);
        for c in bucket_counts {
            acc += c;
            bucket_offsets.push(acc);
        }

        Self {
            k,
            stride_shift,
            stride_mask,
            kmer_shift_to_bucket,
            kmers: panel.kmers,
            taxa: panel.taxa,
            taxa_categories,
            taxa_spikein,
            bloom,
            bucket_offsets,
            vector_idx,
        }
    }

    #[inline]
    pub fn num_taxa(&self) -> usize {
        self.taxa.len()
    }

    #[inline]
    pub fn vector_indexed_kmers(&self) -> &[u32] {
        &self.vector_idx.indexed_kmers
    }

    #[inline]
    pub(crate) fn k(&self) -> usize {
        self.k
    }

    #[inline]
    pub(crate) fn stride_mask(&self) -> u64 {
        self.stride_mask
    }

    #[inline]
    pub(crate) fn has_microbial_kmers(&self) -> bool {
        !self.kmers.is_empty()
    }

    #[inline]
    pub(crate) fn vector_bloom_contains(&self, canon21: u64) -> bool {
        self.vector_idx.bloom.contains_mixed(mix64(canon21))
    }

    /// Cold bucket binary search invoked only on `< 0.1%` Bloom filter hits.
    #[cold]
    #[inline(never)]
    fn lookup_kmer_bucket(&self, canon: u64) -> Option<(u32, u16)> {
        let b = ((canon >> self.kmer_shift_to_bucket) & 0xFFFF) as usize;
        let s = self.bucket_offsets[b] as usize;
        let e = self.bucket_offsets[b + 1] as usize;
        let target = canon << MICROBIAL_TAXON_BITS;
        let slice = &self.kmers[s..e];
        let rel = slice.partition_point(|&v| v < target);
        if rel < slice.len() && unpack_microbial_kmer(slice[rel]) == canon {
            Some(((s + rel) as u32, unpack_microbial_taxon(slice[rel])))
        } else {
            None
        }
    }

    /// Exact companion-DB k-mer lookup using a precomputed `mix64(canon)` hash.
    #[inline(always)]
    pub(crate) fn lookup_kmer_premixed(&self, canon: u64, mixed_hash: u64) -> Option<(u32, u16)> {
        if self.kmers.is_empty() {
            return None;
        }
        let x = mixed_hash >> self.stride_shift;
        if !self.bloom.contains_mixed(x) {
            return None;
        }
        self.lookup_kmer_bucket(canon)
    }

    /// Fast 5-probe blocked Bloom pre-check for a canonical microbial k-mer (for mapped-read
    /// cross-species filtering without duplicating the Bloom filter).
    #[inline]
    pub fn contains_bloom(&self, canon: u64) -> bool {
        if self.kmers.is_empty() {
            return false;
        }
        self.bloom.contains_mixed(mix64(canon) >> self.stride_shift)
    }

    /// Exact companion-DB k-mer lookup returning `(kmer_index, taxon_code)` if present.
    #[inline]
    pub fn lookup_kmer(&self, canon: u64) -> Option<(u32, u16)> {
        if self.kmers.is_empty() {
            return None;
        }
        let x = mix64(canon) >> self.stride_shift;
        if !self.bloom.contains_mixed(x) {
            return None;
        }
        self.lookup_kmer_bucket(canon)
    }

    #[cold]
    #[inline(never)]
    pub(crate) fn probe_vector_21mers(&self, seq: &[u8], out: &mut SmallVec<[(u16, u64); 16]>) {
        if seq.len() < 21 {
            return;
        }
        const K21_MASK: u64 = (1u64 << 42) - 1;
        let mut fwd = 0u64;
        let mut rc = 0u64;
        let mut valid = 0usize;
        let mut i = 0usize;
        let len = seq.len();

        #[inline(always)]
        fn check_canon(
            canon: u64,
            bloom: &BlockedBloom5,
            map: &FxHashMap<u64, u16>,
            out: &mut SmallVec<[(u16, u64); 16]>,
        ) {
            if bloom.contains_mixed(mix64(canon)) {
                if let Some(&vi) = map.get(&canon) {
                    out.push((vi, canon));
                }
            }
        }

        while i < len {
            if valid >= 20 && i + 8 <= len {
                let c0 = ASCII_TO_2BIT[seq[i] as usize];
                let c1 = ASCII_TO_2BIT[seq[i + 1] as usize];
                let c2 = ASCII_TO_2BIT[seq[i + 2] as usize];
                let c3 = ASCII_TO_2BIT[seq[i + 3] as usize];
                let c4 = ASCII_TO_2BIT[seq[i + 4] as usize];
                let c5 = ASCII_TO_2BIT[seq[i + 5] as usize];
                let c6 = ASCII_TO_2BIT[seq[i + 6] as usize];
                let c7 = ASCII_TO_2BIT[seq[i + 7] as usize];
                if (c0 | c1 | c2 | c3 | c4 | c5 | c6 | c7) < 4 {
                    for code in [c0, c1, c2, c3, c4, c5, c6, c7] {
                        let c = code as u64;
                        fwd = ((fwd << 2) | c) & K21_MASK;
                        rc = (rc >> 2) | ((c ^ 3) << 40);
                        check_canon(
                            fwd.min(rc),
                            &self.vector_idx.bloom,
                            &self.vector_idx.k21,
                            out,
                        );
                    }
                    valid += 8;
                    i += 8;
                    continue;
                }
            }
            let code = ASCII_TO_2BIT[seq[i] as usize];
            i += 1;
            if code >= 4 {
                fwd = 0;
                rc = 0;
                valid = 0;
                continue;
            }
            let c = code as u64;
            fwd = ((fwd << 2) | c) & K21_MASK;
            rc = (rc >> 2) | ((c ^ 3) << 40);
            valid += 1;
            if valid >= 21 {
                check_canon(
                    fwd.min(rc),
                    &self.vector_idx.bloom,
                    &self.vector_idx.k21,
                    out,
                );
            }
        }
    }

    #[inline(always)]
    fn pack_8_bases(chunk: [u8; 8]) -> Option<(u64, u64)> {
        let c0 = ASCII_TO_2BIT[chunk[0] as usize];
        let c1 = ASCII_TO_2BIT[chunk[1] as usize];
        let c2 = ASCII_TO_2BIT[chunk[2] as usize];
        let c3 = ASCII_TO_2BIT[chunk[3] as usize];
        let c4 = ASCII_TO_2BIT[chunk[4] as usize];
        let c5 = ASCII_TO_2BIT[chunk[5] as usize];
        let c6 = ASCII_TO_2BIT[chunk[6] as usize];
        let c7 = ASCII_TO_2BIT[chunk[7] as usize];
        if (c0 | c1 | c2 | c3 | c4 | c5 | c6 | c7) >= 4 {
            return None;
        }
        let p_fwd_hi = (((c0 as u64) << 6) | ((c1 as u64) << 4))
            | (((c2 as u64) << 2) | (c3 as u64));
        let p_fwd_lo = (((c4 as u64) << 6) | ((c5 as u64) << 4))
            | (((c6 as u64) << 2) | (c7 as u64));
        let p_fwd = (p_fwd_hi << 8) | p_fwd_lo;

        let p_rc_lo = (((c0 ^ 3) as u64) | (((c1 ^ 3) as u64) << 2))
            | ((((c2 ^ 3) as u64) << 4) | (((c3 ^ 3) as u64) << 6));
        let p_rc_hi = (((c4 ^ 3) as u64) | (((c5 ^ 3) as u64) << 2))
            | ((((c6 ^ 3) as u64) << 4) | (((c7 ^ 3) as u64) << 6));
        let p_rc = p_rc_lo | (p_rc_hi << 8);
        Some((p_fwd, p_rc))
    }

    #[inline(always)]
    fn flush_cands_8(
        &self,
        cand: &[u64; 8],
        n_cand: &mut usize,
        stride_shift: u32,
        hits: &mut SmallVec<[(u32, u16); 16]>,
    ) {
        let n = (*n_cand).min(8);
        let bloom = &self.bloom;
        for &k in &cand[..n] {
            if bloom.contains_mixed(mix64(k) >> stride_shift) {
                if let Some(hit) = self.lookup_kmer_bucket(k) {
                    hits.push(hit);
                }
            }
        }
        *n_cand = 0;
    }

    /// Fused single-pass `k = 25` microbial + coarse-to-fine 21-mer vector scanner for one mate.
    ///
    /// Packs 8 valid bases into a single 64-bit 32-base window (`24 prev + 8 new = 64 bits`) for
    /// both forward and reverse-complement strands, scatters stride-sampled microbial 25-mers
    /// (`(h & stride_mask) == 0`) branchlessly into dual 8-entry power-of-two stack buffers (zero
    /// bounds checks, zero random branch mispredictions, 4-deep ILP, cold overflow flush), and
    /// probes `vector_idx.bloom` on a coarse stride (every 16th base for reads `>= 75 bp`, every
    /// 8th base for `50..75 bp`, every 4th base for `< 50 bp`, plus the first and final 21-mer).
    /// If ANY coarse probe hits `vector_idx.bloom` (`< 0.1%` of clean reads), falls back to full
    /// stride-1 [`Self::probe_vector_21mers`] on the mate for 100% bit-identical cassette counts.
    #[inline]
    fn screen_mate_fused_k25(
        &self,
        seq: &[u8],
        vec_hits: &mut SmallVec<[(u16, u64); 16]>,
        hits: &mut SmallVec<[(u32, u16); 16]>,
    ) {
        const K25_MASK: u64 = (1u64 << 50) - 1;
        const K21_MASK: u64 = (1u64 << 42) - 1;
        const PREV24_MASK: u64 = (1u64 << 48) - 1;

        let len = seq.len();
        if len < 21 {
            return;
        }
        let has_micro = !self.kmers.is_empty();
        let stride_mask = self.stride_mask;
        let stride_shift = self.stride_shift;
        let micro_bloom = &self.bloom;
        let vec_bloom = &self.vector_idx.bloom;
        let short_read = len < 50;
        let long_read = len >= 75;
        let scalar_vec_mask = if short_read {
            3usize
        } else if long_read {
            15usize
        } else {
            7usize
        };

        let mut fwd = 0u64;
        let mut rc = 0u64;
        let mut valid = 0usize;
        let mut i = 0usize;
        let mut vec_hit_bloom = false;
        let mut probed_end = false;

        // Fast 3x8-base warmup prologue for clean reads >= 24 bp (avoids 24 scalar iterations/mate).
        if len >= 24 {
            if let (Some((pf0, pr0)), Some((pf1, pr1)), Some((pf2, pr2))) = (
                Self::pack_8_bases(seq[0..8].try_into().unwrap()),
                Self::pack_8_bases(seq[8..16].try_into().unwrap()),
                Self::pack_8_bases(seq[16..24].try_into().unwrap()),
            ) {
                fwd = (pf0 << 32) | (pf1 << 16) | pf2;
                rc = pr0 | (pr1 << 16) | (pr2 << 32);
                valid = 24;
                i = 24;
                let c21_first = ((fwd >> 6) & K21_MASK).min(rc & K21_MASK);
                vec_hit_bloom |= vec_bloom.contains_mixed(mix64(c21_first));
            }
        }

        // Dual 8-entry (power-of-two) branchless scatter buffers (128 B total stack footprint):
        // each 8-base chunk writes at most +4 per buffer, so checking `(na | nb) >= 4` is 100%
        // overflow-safe and keeps the hot loop compact with cold overflow flushing.
        let mut cand_a = [0u64; 8];
        let mut cand_b = [0u64; 8];
        let mut na = 0usize;
        let mut nb = 0usize;

        // Hot fast-path for typical reads (`>= 75 bp` with microbial panel active): 16 bases/iter,
        // zero `short_read`/`long_read`/`chunk_parity`/`has_micro` branches inside the loop.
        if has_micro && long_read {
            while valid >= 24 && i + 16 <= len {
                let Some((pf0, pr0)) = Self::pack_8_bases(seq[i..i + 8].try_into().unwrap()) else {
                    break;
                };
                if na >= 4 {
                    self.flush_cands_8(&cand_a, &mut na, stride_shift, hits);
                }
                if nb >= 4 {
                    self.flush_cands_8(&cand_b, &mut nb, stride_shift, hits);
                }

                let fwd0 = (fwd << 16) | pf0;
                let rc0 = rc | (pr0 << 48);

                let k0 = ((fwd0 >> 14) & K25_MASK).min(rc0 & K25_MASK);
                let k1 = ((fwd0 >> 12) & K25_MASK).min((rc0 >> 2) & K25_MASK);
                let k2 = ((fwd0 >> 10) & K25_MASK).min((rc0 >> 4) & K25_MASK);
                let k3 = ((fwd0 >> 8) & K25_MASK).min((rc0 >> 6) & K25_MASK);
                let k4 = ((fwd0 >> 6) & K25_MASK).min((rc0 >> 8) & K25_MASK);
                let k5 = ((fwd0 >> 4) & K25_MASK).min((rc0 >> 10) & K25_MASK);
                let k6 = ((fwd0 >> 2) & K25_MASK).min((rc0 >> 12) & K25_MASK);
                let k7 = (fwd0 & K25_MASK).min(rc0 >> 14);

                let h0 = mix64(k0);
                let h1 = mix64(k1);
                let h2 = mix64(k2);
                let h3 = mix64(k3);
                let h4 = mix64(k4);
                let h5 = mix64(k5);
                let h6 = mix64(k6);
                let h7 = mix64(k7);

                cand_a[na & 7] = k0;
                na += ((h0 & stride_mask) == 0) as usize;
                cand_a[na & 7] = k1;
                na += ((h1 & stride_mask) == 0) as usize;
                cand_a[na & 7] = k2;
                na += ((h2 & stride_mask) == 0) as usize;
                cand_a[na & 7] = k3;
                na += ((h3 & stride_mask) == 0) as usize;

                cand_b[nb & 7] = k4;
                nb += ((h4 & stride_mask) == 0) as usize;
                cand_b[nb & 7] = k5;
                nb += ((h5 & stride_mask) == 0) as usize;
                cand_b[nb & 7] = k6;
                nb += ((h6 & stride_mask) == 0) as usize;
                cand_b[nb & 7] = k7;
                nb += ((h7 & stride_mask) == 0) as usize;

                fwd = fwd0;
                rc = rc0 >> 16;
                valid += 8;
                i += 8;

                let Some((pf1, pr1)) = Self::pack_8_bases(seq[i..i + 8].try_into().unwrap()) else {
                    break;
                };
                if na >= 4 {
                    self.flush_cands_8(&cand_a, &mut na, stride_shift, hits);
                }
                if nb >= 4 {
                    self.flush_cands_8(&cand_b, &mut nb, stride_shift, hits);
                }

                let fwd1 = (fwd << 16) | pf1;
                let rc1 = rc | (pr1 << 48);

                // Coarse stride-16 vector Bloom probe on the second 8-base chunk.
                let c21_end = (fwd1 & K21_MASK).min(rc1 >> 22);
                vec_hit_bloom |= vec_bloom.contains_mixed(mix64(c21_end));

                let k0 = ((fwd1 >> 14) & K25_MASK).min(rc1 & K25_MASK);
                let k1 = ((fwd1 >> 12) & K25_MASK).min((rc1 >> 2) & K25_MASK);
                let k2 = ((fwd1 >> 10) & K25_MASK).min((rc1 >> 4) & K25_MASK);
                let k3 = ((fwd1 >> 8) & K25_MASK).min((rc1 >> 6) & K25_MASK);
                let k4 = ((fwd1 >> 6) & K25_MASK).min((rc1 >> 8) & K25_MASK);
                let k5 = ((fwd1 >> 4) & K25_MASK).min((rc1 >> 10) & K25_MASK);
                let k6 = ((fwd1 >> 2) & K25_MASK).min((rc1 >> 12) & K25_MASK);
                let k7 = (fwd1 & K25_MASK).min(rc1 >> 14);

                let h0 = mix64(k0);
                let h1 = mix64(k1);
                let h2 = mix64(k2);
                let h3 = mix64(k3);
                let h4 = mix64(k4);
                let h5 = mix64(k5);
                let h6 = mix64(k6);
                let h7 = mix64(k7);

                cand_a[na & 7] = k0;
                na += ((h0 & stride_mask) == 0) as usize;
                cand_a[na & 7] = k1;
                na += ((h1 & stride_mask) == 0) as usize;
                cand_a[na & 7] = k2;
                na += ((h2 & stride_mask) == 0) as usize;
                cand_a[na & 7] = k3;
                na += ((h3 & stride_mask) == 0) as usize;

                cand_b[nb & 7] = k4;
                nb += ((h4 & stride_mask) == 0) as usize;
                cand_b[nb & 7] = k5;
                nb += ((h5 & stride_mask) == 0) as usize;
                cand_b[nb & 7] = k6;
                nb += ((h6 & stride_mask) == 0) as usize;
                cand_b[nb & 7] = k7;
                nb += ((h7 & stride_mask) == 0) as usize;

                fwd = fwd1;
                rc = rc1 >> 16;
                valid += 8;
                i += 8;
            }
        }

        let mut chunk_parity = 0u32;
        while i < len {
            if valid >= 24 && i + 8 <= len {
                if let Some((p_fwd, p_rc)) = Self::pack_8_bases(seq[i..i + 8].try_into().unwrap())
                {
                    let fwd_all = (fwd << 16) | p_fwd;
                    let rc_all = rc | (p_rc << 48);

                    if short_read {
                        // Probe at +1 (exact stride-4 from valid=21) and +4 within the 8-base chunk.
                        let c21_first = ((fwd_all >> 14) & K21_MASK).min((rc_all >> 8) & K21_MASK);
                        let c21_mid = ((fwd_all >> 8) & K21_MASK).min((rc_all >> 14) & K21_MASK);
                        vec_hit_bloom |= vec_bloom.contains_mixed(mix64(c21_first));
                        vec_hit_bloom |= vec_bloom.contains_mixed(mix64(c21_mid));
                    }
                    chunk_parity = chunk_parity.wrapping_add(1);
                    if !long_read || (chunk_parity & 1) == 1 {
                        let c21_end = (fwd_all & K21_MASK).min(rc_all >> 22);
                        vec_hit_bloom |= vec_bloom.contains_mixed(mix64(c21_end));
                    }

                    if has_micro {
                        if na >= 4 {
                            self.flush_cands_8(&cand_a, &mut na, stride_shift, hits);
                        }
                        if nb >= 4 {
                            self.flush_cands_8(&cand_b, &mut nb, stride_shift, hits);
                        }
                        let k0 = ((fwd_all >> 14) & K25_MASK).min(rc_all & K25_MASK);
                        let k1 = ((fwd_all >> 12) & K25_MASK).min((rc_all >> 2) & K25_MASK);
                        let k2 = ((fwd_all >> 10) & K25_MASK).min((rc_all >> 4) & K25_MASK);
                        let k3 = ((fwd_all >> 8) & K25_MASK).min((rc_all >> 6) & K25_MASK);
                        let k4 = ((fwd_all >> 6) & K25_MASK).min((rc_all >> 8) & K25_MASK);
                        let k5 = ((fwd_all >> 4) & K25_MASK).min((rc_all >> 10) & K25_MASK);
                        let k6 = ((fwd_all >> 2) & K25_MASK).min((rc_all >> 12) & K25_MASK);
                        let k7 = (fwd_all & K25_MASK).min(rc_all >> 14);

                        let h0 = mix64(k0);
                        let h1 = mix64(k1);
                        let h2 = mix64(k2);
                        let h3 = mix64(k3);
                        let h4 = mix64(k4);
                        let h5 = mix64(k5);
                        let h6 = mix64(k6);
                        let h7 = mix64(k7);

                        cand_a[na & 7] = k0;
                        na += ((h0 & stride_mask) == 0) as usize;
                        cand_a[na & 7] = k1;
                        na += ((h1 & stride_mask) == 0) as usize;
                        cand_a[na & 7] = k2;
                        na += ((h2 & stride_mask) == 0) as usize;
                        cand_a[na & 7] = k3;
                        na += ((h3 & stride_mask) == 0) as usize;

                        cand_b[nb & 7] = k4;
                        nb += ((h4 & stride_mask) == 0) as usize;
                        cand_b[nb & 7] = k5;
                        nb += ((h5 & stride_mask) == 0) as usize;
                        cand_b[nb & 7] = k6;
                        nb += ((h6 & stride_mask) == 0) as usize;
                        cand_b[nb & 7] = k7;
                        nb += ((h7 & stride_mask) == 0) as usize;
                    }

                    fwd = fwd_all;
                    rc = rc_all >> 16;
                    valid += 8;
                    i += 8;
                    continue;
                }
            }

            let code = ASCII_TO_2BIT[seq[i] as usize];
            i += 1;
            if code >= 4 {
                fwd = 0;
                rc = 0;
                valid = 0;
                continue;
            }
            let c = code as u64;
            let fwd_25 = ((fwd << 2) | c) & K25_MASK;
            let rc_25 = rc | ((c ^ 3) << 48);
            fwd = fwd_25;
            rc = (rc_25 >> 2) & PREV24_MASK;
            valid += 1;

            if valid >= 21 && (((valid - 21) & scalar_vec_mask) == 0 || i == len) {
                let c21 = (fwd_25 & K21_MASK).min(rc_25 >> 8);
                vec_hit_bloom |= vec_bloom.contains_mixed(mix64(c21));
                if i == len {
                    probed_end = true;
                }
            }
            if has_micro && valid >= 25 {
                let canon25 = fwd_25.min(rc_25);
                let h = mix64(canon25);
                if (h & stride_mask) == 0 && micro_bloom.contains_mixed(h >> stride_shift) {
                    if let Some(hit) = self.lookup_kmer_bucket(canon25) {
                        hits.push(hit);
                    }
                }
            }
        }

        // Always probe the final 21-mer if valid (covers lengths divisible by 8).
        if valid >= 21 && !probed_end && !vec_hit_bloom {
            let c21_last = (fwd & K21_MASK).min(rc >> 6);
            vec_hit_bloom |= vec_bloom.contains_mixed(mix64(c21_last));
        }

        if na > 0 {
            self.flush_cands_8(&cand_a, &mut na, stride_shift, hits);
        }
        if nb > 0 {
            self.flush_cands_8(&cand_b, &mut nb, stride_shift, hits);
        }

        if vec_hit_bloom {
            self.probe_vector_21mers(seq, vec_hits);
        }
    }

    /// Screen one unmapped read pair (or single-end read when `s2` is empty).
    ///
    /// Automatically resizes `acc` vectors if `acc` was constructed via `MicrobialAccum::default()`.
    pub fn screen_unmapped_pair(&self, s1: &[u8], s2: &[u8], acc: &mut MicrobialAccum) {
        let mut vec_hits: SmallVec<[(u16, u64); 16]> = SmallVec::new();
        let mut hits: SmallVec<[(u32, u16); 16]> = SmallVec::new();

        if self.k == 25 {
            self.screen_mate_fused_k25(s1, &mut vec_hits, &mut hits);
            if !s2.is_empty() {
                self.screen_mate_fused_k25(s2, &mut vec_hits, &mut hits);
            }
        } else {
            self.probe_vector_21mers(s1, &mut vec_hits);
            if !s2.is_empty() {
                self.probe_vector_21mers(s2, &mut vec_hits);
            }
            if !self.kmers.is_empty() {
                for_each_sampled_canonical_kmer(s1, self.k, self.stride_mask, |canon| {
                    if let Some(hit) = self.lookup_kmer(canon) {
                        hits.push(hit);
                    }
                });
                if !s2.is_empty() {
                    for_each_sampled_canonical_kmer(s2, self.k, self.stride_mask, |canon| {
                        if let Some(hit) = self.lookup_kmer(canon) {
                            hits.push(hit);
                        }
                    });
                }
            }
        }

        if vec_hits.is_empty() && hits.is_empty() {
            acc.unmapped_screened += 1;
            return;
        }
        self.record_fused_pair_hits(s1, s2, &mut vec_hits, &mut hits, acc);
    }

    /// Record pre-collected vector 21-mer and microbial k-mer hits for a single read pair
    /// (used by the fused rolling k-mer scanner in [`crate::fastq_qc`]).
    pub(crate) fn record_fused_pair_hits(
        &self,
        s1: &[u8],
        s2: &[u8],
        vec_hits: &mut SmallVec<[(u16, u64); 16]>,
        hits: &mut SmallVec<[(u32, u16); 16]>,
        acc: &mut MicrobialAccum,
    ) {
        let n_vec = BUILTIN_VECTOR_CASSETTES.len();
        if acc.vector_reads.len() < n_vec {
            acc.vector_reads.resize(n_vec, 0);
            acc.vector_unique_kmers.resize_with(n_vec, FxHashSet::default);
        }
        let n_taxa = self.taxa.len();
        if acc.taxon_reads.len() < n_taxa {
            acc.taxon_reads.resize(n_taxa, 0);
            acc.taxon_unique_kmers
                .resize_with(n_taxa, FxHashSet::default);
            acc.spikein_dedup_hashes
                .resize_with(n_taxa, FxHashSet::default);
        }

        acc.unmapped_screened += 1;

        // 1. Built-in 17-cassette 21-mer screen
        if vec_hits.len() >= 2 {
            let mut vec_best: Option<(u16, u32)> = None;
            vec_hits.sort_unstable();
            vec_hits.dedup();
            let mut i = 0usize;
            while i < vec_hits.len() {
                let vi = vec_hits[i].0;
                let s = i;
                while i < vec_hits.len() && vec_hits[i].0 == vi {
                    i += 1;
                }
                let cnt = (i - s) as u32;
                if vec_best.is_none_or(|(_, bc)| cnt > bc) {
                    vec_best = Some((vi, cnt));
                }
            }
            if let Some((vi, cnt)) = vec_best {
                if cnt >= 2 {
                    acc.vector_reads[vi as usize] += 1;
                    for &(v, km) in vec_hits.iter() {
                        if v == vi {
                            acc.vector_unique_kmers[vi as usize]
                                .insert((mix64(km) & 0xFFFF_FFFF) as u32);
                        }
                    }
                }
            }
        }

        // 2. Companion DB microbial / viral / spike-in / cross-species k-mer screen
        if self.kmers.is_empty() || hits.len() < 2 {
            return;
        }
        hits.sort_unstable();
        hits.dedup();
        if hits.len() < 2 {
            return;
        }

        // Category consensus (>= 75%)
        let mut cat_cnt = [0usize; 4];
        for &(_, tc) in hits.iter() {
            if let Some(c) = taxon_code_category(tc, &self.taxa_categories) {
                cat_cnt[c.lca_bucket()] += 1;
            }
        }
        let (best_cat_i, best_cat_n) = cat_cnt
            .iter()
            .copied()
            .enumerate()
            .max_by_key(|&(_, c)| c)
            .unwrap_or((0, 0));
        if best_cat_n * 4 < hits.len() * 3 {
            return;
        }
        let best_cat = MicrobialCategory::from_u32(best_cat_i as u32);

        // Dominant species within category (>= 2 specific k-mer hits & > 50% of species hits)
        let mut sp_best: Option<(u16, usize)> = None;
        let mut sp_total = 0usize;
        for &(_, tc) in hits.iter() {
            if (tc as usize) < self.taxa_categories.len()
                && self.taxa_categories[tc as usize].lca_bucket() == best_cat_i
            {
                sp_total += 1;
                let cnt = hits.iter().filter(|&&(_, t)| t == tc).count();
                if sp_best.is_none_or(|(bt, bc)| cnt > bc || (cnt == bc && tc < bt)) {
                    sp_best = Some((tc, cnt));
                }
            }
        }

        if let Some((tid, cnt)) = sp_best {
            if cnt >= 2 && cnt * 2 > sp_total {
                let ti = tid as usize;
                acc.taxon_reads[ti] += 1;
                for &(kidx, tc) in hits.iter() {
                    if tc == tid {
                        acc.taxon_unique_kmers[ti].insert(kidx);
                    }
                }
                if self.taxa_spikein[ti].is_some() {
                    acc.spikein_dedup_hashes[ti].insert(hash_pair_for_dedup(s1, s2));
                }
                return;
            }
        }

        acc.shared_reads[best_cat_i] += 1;
        for &(kidx, tc) in hits.iter() {
            if taxon_code_category(tc, &self.taxa_categories)
                .is_some_and(|c| c.lca_bucket() == best_cat.lca_bucket())
            {
                acc.shared_unique_kmers[best_cat_i].insert(kidx);
            }
        }
    }
}

#[inline]
fn hash_pair_for_dedup(s1: &[u8], s2: &[u8]) -> u64 {
    let mut h = 0x9E37_79B9_7F4A_7C15u64;
    for &b in s1.iter().take(40) {
        h = mix64(h ^ (b.to_ascii_uppercase() as u64));
    }
    h ^= 0x5555_AAAA_5555_AAAA;
    for &b in s2.iter().take(40) {
        h = mix64(h ^ (b.to_ascii_uppercase() as u64));
    }
    h
}

/// Deterministic per-thread accumulator merged across parallel worker waves.
#[derive(Clone, Debug, Default)]
pub struct MicrobialAccum {
    pub unmapped_screened: u64,
    pub taxon_reads: Vec<u64>,
    pub taxon_unique_kmers: Vec<FxHashSet<u32>>,
    pub spikein_dedup_hashes: Vec<FxHashSet<u64>>,
    pub shared_reads: [u64; 4],
    pub shared_unique_kmers: [FxHashSet<u32>; 4],
    pub vector_reads: Vec<u64>,
    pub vector_unique_kmers: Vec<FxHashSet<u32>>,
}

impl MicrobialAccum {
    pub fn new(num_taxa: usize) -> Self {
        let nv = BUILTIN_VECTOR_CASSETTES.len();
        Self {
            unmapped_screened: 0,
            taxon_reads: vec![0u64; num_taxa],
            taxon_unique_kmers: vec![FxHashSet::default(); num_taxa],
            spikein_dedup_hashes: vec![FxHashSet::default(); num_taxa],
            shared_reads: [0u64; 4],
            shared_unique_kmers: std::array::from_fn(|_| FxHashSet::default()),
            vector_reads: vec![0u64; nv],
            vector_unique_kmers: vec![FxHashSet::default(); nv],
        }
    }

    pub fn merge_from(&mut self, other: Self) {
        self.unmapped_screened = self
            .unmapped_screened
            .saturating_add(other.unmapped_screened);
        if other.taxon_reads.len() > self.taxon_reads.len() {
            self.taxon_reads.resize(other.taxon_reads.len(), 0);
            self.taxon_unique_kmers
                .resize_with(other.taxon_reads.len(), FxHashSet::default);
            self.spikein_dedup_hashes
                .resize_with(other.taxon_reads.len(), FxHashSet::default);
        }
        for (d, s) in self.taxon_reads.iter_mut().zip(other.taxon_reads) {
            *d = d.saturating_add(s);
        }
        for (d, s) in self
            .taxon_unique_kmers
            .iter_mut()
            .zip(other.taxon_unique_kmers)
        {
            if !s.is_empty() {
                d.extend(s);
            }
        }
        for (d, s) in self
            .spikein_dedup_hashes
            .iter_mut()
            .zip(other.spikein_dedup_hashes)
        {
            if !s.is_empty() {
                d.extend(s);
            }
        }
        for i in 0..4 {
            self.shared_reads[i] = self.shared_reads[i].saturating_add(other.shared_reads[i]);
            if !other.shared_unique_kmers[i].is_empty() {
                self.shared_unique_kmers[i].extend(other.shared_unique_kmers[i].iter().copied());
            }
        }
        if other.vector_reads.len() > self.vector_reads.len() {
            self.vector_reads.resize(other.vector_reads.len(), 0);
            self.vector_unique_kmers
                .resize_with(other.vector_reads.len(), FxHashSet::default);
        }
        for (d, s) in self.vector_reads.iter_mut().zip(other.vector_reads) {
            *d = d.saturating_add(s);
        }
        for (d, s) in self
            .vector_unique_kmers
            .iter_mut()
            .zip(other.vector_unique_kmers)
        {
            if !s.is_empty() {
                d.extend(s);
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct MicrobialTaxonSummary {
    pub name: String,
    pub role: &'static str,
    pub category: &'static str,
    pub accession: String,
    pub reads: u64,
    pub unique_reads: u64,
    pub rpm: f64,
    pub unique_kmers: usize,
    pub indexed_kmers: u32,
    pub breadth_pct: f64,
    pub status: &'static str,
}

#[derive(Clone, Debug)]
pub struct MicrobialQcReport {
    pub mycoplasma_status: &'static str,
    pub mycoplasma_reads: u64,
    pub mycoplasma_rpm: f64,
    pub mycoplasma_unique_kmers: usize,
    pub top_mycoplasma_species: String,
    pub viral_hits_summary: String,
    pub immortalization_vector_hits_summary: String,
    pub cross_species_hits_summary: String,
    pub vector_hits_summary: String,
    pub spikein_species: String,
    pub spikein_unique_reads: u64,
    pub spikein_scale_factor: Option<f64>,
    pub all_detected: Vec<MicrobialTaxonSummary>,
}

/// Summarize [`MicrobialAccum`] into structured Mycoplasma (with Loris genome-breadth guard),
/// viral, cross-species, PerturbAtlas vector cassette, and spike-in calls.
pub fn summarize_microbial(
    screen: &MicrobialScreenIndex<'_>,
    accum: &MicrobialAccum,
    total_pairs: u64,
    requested_spikein: SpikeInSpecies,
    min_spikein_reads: u64,
) -> MicrobialQcReport {
    let denom = total_pairs.max(1) as f64;
    let mut all_detected: Vec<MicrobialTaxonSummary> = Vec::new();
    let mut myco_reads = accum.shared_reads[MicrobialCategory::Mycoplasma.lca_bucket()];
    let mut myco_uk = accum.shared_unique_kmers[MicrobialCategory::Mycoplasma.lca_bucket()].len();
    let mut best_myco_sp: Option<(String, u64, usize)> = None;
    let mut has_broad_myco_contam = false;
    let mut has_broad_myco_trace = false;

    let mut viral_hits: Vec<(String, u64, f64)> = Vec::new();
    let mut immort_vec_hits: Vec<(String, u64, f64)> = Vec::new();
    let mut xsp_hits: Vec<(String, u64, f64, &'static str)> = Vec::new();
    let mut vec_hits: Vec<(String, u64, f64)> = Vec::new();
    let mut spike_candidates: Vec<(SpikeInSpecies, String, u64, usize, f64)> = Vec::new();

    for (tid, t) in screen.taxa.iter().enumerate() {
        let reads = accum.taxon_reads.get(tid).copied().unwrap_or(0);
        let uk = accum.taxon_unique_kmers.get(tid).map_or(0, FxHashSet::len);
        if reads == 0 && uk == 0 {
            continue;
        }
        let rpm = 1e6 * (reads as f64) / denom;
        let breadth_pct = if t.indexed_kmers > 0 {
            100.0 * (uk as f64) / (t.indexed_kmers as f64)
        } else {
            0.0
        };
        let spike_kind = if requested_spikein == SpikeInSpecies::None {
            None
        } else {
            screen.taxa_spikein[tid]
        };
        let is_vec =
            t.category == MicrobialCategory::VectorCassette || is_vector_taxon(&t.name, &t.accession);
        let unique_reads = if spike_kind.is_some() {
            accum
                .spikein_dedup_hashes
                .get(tid)
                .map_or(reads, |s| s.len() as u64)
        } else {
            reads
        };

        let (role, status) = if let Some(sk) = spike_kind {
            let st = if unique_reads >= min_spikein_reads && uk >= 50 {
                spike_candidates.push((sk, t.name.clone(), unique_reads, uk, breadth_pct));
                "SpikeIn_Active"
            } else if unique_reads >= 20 && uk >= 15 {
                "SpikeIn_Low"
            } else {
                "Trace"
            };
            ("SpikeIn", st)
        } else if is_vec {
            let st = if rpm >= 1.0 && reads >= 10 && uk >= 10 {
                vec_hits.push((t.name.clone(), reads, rpm));
                "Detected"
            } else {
                "Trace"
            };
            ("Vector", st)
        } else {
            match t.category {
                MicrobialCategory::Mycoplasma => {
                    myco_reads += reads;
                    myco_uk += uk;
                    let broad_c = uk >= 100 && (t.indexed_kmers == 0 || breadth_pct >= 0.15);
                    let broad_t = uk >= 25 && (t.indexed_kmers == 0 || breadth_pct >= 0.05);
                    if rpm >= 10.0 && broad_c {
                        has_broad_myco_contam = true;
                    }
                    if rpm >= 1.0 && broad_t {
                        has_broad_myco_trace = true;
                    }
                    if reads >= 5
                        && uk >= 10
                        && best_myco_sp
                            .as_ref()
                            .is_none_or(|(_, br, bu)| (reads, uk) > (*br, *bu))
                    {
                        best_myco_sp = Some((t.name.clone(), reads, uk));
                    }
                    let st = if rpm >= 100.0 && broad_c {
                        "Contaminated"
                    } else if rpm >= 10.0 && broad_t {
                        "Low_Trace"
                    } else {
                        "Trace"
                    };
                    ("Contaminant", st)
                }
                MicrobialCategory::Virus => {
                    let is_immort = is_immortalization_vector_taxon(&t.name);
                    let st = if (reads >= 10 && uk >= 10 && rpm >= 0.5)
                        || (reads >= 5 && rpm >= 5.0 && uk >= 10)
                    {
                        if is_immort {
                            immort_vec_hits.push((t.name.clone(), reads, rpm));
                        } else {
                            viral_hits.push((t.name.clone(), reads, rpm));
                        }
                        "Detected"
                    } else {
                        "Trace"
                    };
                    if is_immort {
                        ("Immortalization_Vector", st)
                    } else {
                        ("Virus", st)
                    }
                }
                MicrobialCategory::CrossSpecies => {
                    // Genome-breadth & unique-k-mer tiers calibrated against 13,732 multi-assay
                    // SRA libraries: narrow conserved RNA bleed-through stays Trace, NovaSeq
                    // cross-lane index hopping lands in Low_Trace, and real PDX / ChIP-Rx hits
                    // require >= 5,000 RPM, >= 2.0% breadth, and proportional unique k-mers.
                    // For external `stride_shift <= 3` DBs (~400k k-mers), floors stay exact
                    // (`5_000` / `2_000`); for sparser built-in panels (`stride_shift = 5`,
                    // ~50k-100k k-mers), scale unique-k-mer floors proportionally so breadth
                    // remains the primary guard.
                    let stride_scale = (1u32 << screen.stride_shift.saturating_sub(3)) as usize;
                    let idx_cap_contam = if t.indexed_kmers > 0 {
                        (t.indexed_kmers as usize / 50).max(500)
                    } else {
                        5_000
                    };
                    let idx_cap_low = if t.indexed_kmers > 0 {
                        (t.indexed_kmers as usize / 100).max(250)
                    } else {
                        2_000
                    };
                    let min_uk_contam = (5_000 / stride_scale).min(idx_cap_contam).max(500);
                    let min_uk_low = (2_000 / stride_scale).min(idx_cap_low).max(250);
                    let broad_contam =
                        uk >= min_uk_contam && (t.indexed_kmers == 0 || breadth_pct >= 2.0);
                    let broad_low =
                        uk >= min_uk_low && (t.indexed_kmers == 0 || breadth_pct >= 1.0);
                    let st = if rpm >= 5_000.0 && broad_contam {
                        xsp_hits.push((t.name.clone(), reads, rpm, "Contaminated"));
                        "Contaminated"
                    } else if rpm >= 500.0 && broad_low {
                        xsp_hits.push((t.name.clone(), reads, rpm, "Low_Trace"));
                        "Low_Trace"
                    } else {
                        "Trace"
                    };
                    ("CrossSpecies", st)
                }
                MicrobialCategory::BacteriaOther | MicrobialCategory::VectorCassette => {
                    let broad = uk >= 100 && (t.indexed_kmers == 0 || breadth_pct >= 0.5);
                    let st = if rpm >= 100.0 && broad {
                        "Detected"
                    } else {
                        "Trace"
                    };
                    let ln = t.name.to_ascii_lowercase();
                    let role = if ln.contains("cerevisiae") || ln.contains("yeast") {
                        "Fungi"
                    } else {
                        "Bacteria"
                    };
                    (role, st)
                }
            }
        };

        all_detected.push(MicrobialTaxonSummary {
            name: t.name.clone(),
            role,
            category: t.category.as_str(),
            accession: t.accession.clone(),
            reads,
            unique_reads,
            rpm,
            unique_kmers: uk,
            indexed_kmers: t.indexed_kmers,
            breadth_pct,
            status,
        });
    }

    // Built-in 17 PerturbAtlas vector cassettes (with RPM >= 1.0 index-hopping floor)
    for (vi, &(vname, vacc, vseq)) in BUILTIN_VECTOR_CASSETTES.iter().enumerate() {
        let reads = accum.vector_reads.get(vi).copied().unwrap_or(0);
        let uk = accum
            .vector_unique_kmers
            .get(vi)
            .map_or(0, FxHashSet::len);
        if reads == 0 {
            continue;
        }
        let idx_k = screen.vector_indexed_kmers()[vi];
        let rpm = 1e6 * (reads as f64) / denom;
        let breadth = if idx_k > 0 {
            100.0 * (uk as f64) / (idx_k as f64)
        } else {
            0.0
        };
        let detected = if vseq.len() < 150 {
            rpm >= 1.0 && reads >= 5 && uk >= 8
        } else {
            rpm >= 1.0 && reads >= 10 && uk >= 10
        };
        let st = if detected {
            vec_hits.push((vname.to_owned(), reads, rpm));
            "Detected"
        } else {
            "Trace"
        };
        all_detected.push(MicrobialTaxonSummary {
            name: vname.to_owned(),
            role: "Vector",
            category: MicrobialCategory::VectorCassette.as_str(),
            accession: vacc.to_owned(),
            reads,
            unique_reads: reads,
            rpm,
            unique_kmers: uk,
            indexed_kmers: idx_k,
            breadth_pct: breadth,
            status: st,
        });
    }

    all_detected.sort_unstable_by(|a, b| b.reads.cmp(&a.reads).then_with(|| a.name.cmp(&b.name)));
    viral_hits.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    immort_vec_hits.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    xsp_hits.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    vec_hits.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));

    let prec = |sk: SpikeInSpecies| match sk {
        SpikeInSpecies::Drosophila => 0u8,
        SpikeInSpecies::Yeast => 1,
        SpikeInSpecies::Ecoli => 2,
        _ => 3,
    };
    spike_candidates.sort_by(|a, b| {
        (prec(a.0), std::cmp::Reverse(a.2), &a.1).cmp(&(prec(b.0), std::cmp::Reverse(b.2), &b.1))
    });
    let chosen_spike = if requested_spikein == SpikeInSpecies::None {
        None
    } else if requested_spikein != SpikeInSpecies::Auto {
        spike_candidates
            .iter()
            .find(|c| c.0 == requested_spikein)
            .cloned()
    } else {
        spike_candidates.first().cloned()
    };

    let (spikein_species, spikein_unique_reads, spikein_scale_factor) = match chosen_spike {
        Some((_, name, ureads, _, _)) if ureads > 0 => {
            (name, ureads, Some(10_000.0 / (ureads as f64)))
        }
        _ => ("None".to_owned(), 0, None),
    };

    let myco_rpm = 1e6 * (myco_reads as f64) / denom;
    let shared_myco_reads = accum.shared_reads[MicrobialCategory::Mycoplasma.lca_bucket()];
    let shared_myco_uk = accum.shared_unique_kmers[MicrobialCategory::Mycoplasma.lca_bucket()].len();
    if shared_myco_uk >= 150 && myco_rpm >= 100.0 {
        has_broad_myco_contam = true;
        if best_myco_sp.is_none() {
            best_myco_sp = Some((
                "Mycoplasma_spp_conserved".to_owned(),
                shared_myco_reads,
                shared_myco_uk,
            ));
        }
        all_detected.push(MicrobialTaxonSummary {
            name: "Mycoplasma_spp_conserved".to_owned(),
            role: "Contaminant",
            category: MicrobialCategory::Mycoplasma.as_str(),
            accession: "LCA_SHARED".to_owned(),
            reads: shared_myco_reads,
            unique_reads: shared_myco_reads,
            rpm: 1e6 * (shared_myco_reads as f64) / denom,
            unique_kmers: shared_myco_uk,
            indexed_kmers: 0,
            breadth_pct: 0.0,
            status: "Contaminated",
        });
        all_detected.sort_unstable_by(|a, b| b.reads.cmp(&a.reads).then_with(|| a.name.cmp(&b.name)));
    }
    let mycoplasma_status = if myco_rpm >= 100.0 && myco_uk >= 100 && has_broad_myco_contam {
        "Contaminated"
    } else if myco_rpm >= 10.0 && myco_uk >= 25 && has_broad_myco_trace {
        "Low_Trace"
    } else {
        "Clean"
    };

    let fmt_list = |items: &[(String, u64, f64)]| -> String {
        if items.is_empty() {
            "None".to_owned()
        } else {
            items
                .iter()
                .map(|(n, r, rpm)| format!("{n}({r},{rpm:.1}RPM)"))
                .collect::<Vec<_>>()
                .join(";")
        }
    };
    let xsp_summary = if xsp_hits.is_empty() {
        "None".to_owned()
    } else {
        xsp_hits
            .iter()
            .map(|(n, r, rpm, st)| format!("{n}:{st}({r},{rpm:.1}RPM)"))
            .collect::<Vec<_>>()
            .join(";")
    };

    MicrobialQcReport {
        mycoplasma_status,
        mycoplasma_reads: myco_reads,
        mycoplasma_rpm: myco_rpm,
        mycoplasma_unique_kmers: myco_uk,
        top_mycoplasma_species: best_myco_sp
            .map(|(n, _, _)| n)
            .unwrap_or_else(|| "None".to_owned()),
        viral_hits_summary: fmt_list(&viral_hits),
        immortalization_vector_hits_summary: fmt_list(&immort_vec_hits),
        cross_species_hits_summary: xsp_summary,
        vector_hits_summary: fmt_list(&vec_hits),
        spikein_species,
        spikein_unique_reads,
        spikein_scale_factor,
        all_detected,
    }
}

/// Write a standardized `<prefix>.microbial.tsv` report.
pub fn write_microbial_tsv(path: &Path, rep: &MicrobialQcReport) -> Result<()> {
    let f = File::create(path).map_err(|e| QcError::io_path(path, e))?;
    let mut w = BufWriter::new(f);
    writeln!(w, "#Mycoplasma_Status\t{}", rep.mycoplasma_status)?;
    writeln!(
        w,
        "#Mycoplasma_Reads\t{} (RPM={:.2}, Unique_Kmers={}, Top={})",
        rep.mycoplasma_reads,
        rep.mycoplasma_rpm,
        rep.mycoplasma_unique_kmers,
        rep.top_mycoplasma_species
    )?;
    writeln!(w, "#Viral_Hits\t{}", rep.viral_hits_summary)?;
    writeln!(w, "#Cross_Species_Hits\t{}", rep.cross_species_hits_summary)?;
    writeln!(w, "#Vector_Cassette_Hits\t{}", rep.vector_hits_summary)?;
    writeln!(
        w,
        "#Immortalization_Vector_Hits\t{}",
        rep.immortalization_vector_hits_summary
    )?;
    if let Some(sf) = rep.spikein_scale_factor {
        writeln!(
            w,
            "#SpikeIn_Species\t{} (Unique_Reads={}, Scale_Factor={sf:.6})",
            rep.spikein_species, rep.spikein_unique_reads
        )?;
    } else {
        writeln!(w, "#SpikeIn_Species\tNone")?;
    }
    writeln!(
        w,
        "Taxon\tRole\tCategory\tAccession\tReads\tUnique_Reads\tRPM\tUnique_Kmers\tIndexed_Kmers\tBreadth_Pct\tStatus"
    )?;
    for row in &rep.all_detected {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{:.2}\t{}\t{}\t{:.2}\t{}",
            row.name,
            row.role,
            row.category,
            row.accession,
            row.reads,
            row.unique_reads,
            row.rpm,
            row.unique_kmers,
            row.indexed_kmers,
            row.breadth_pct,
            row.status
        )?;
    }
    w.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_vector_cassette_detection_and_mycoplasma_breadth_guard() {
        // Build a synthetic microbial panel with 1 Mycoplasma taxon (2000 indexed k-mers)
        let mut rng = 0x1234_ABCD_5678_EF01u64;
        let bases = *b"ACGT";
        let myco_genome: Vec<u8> = (0..12_000)
            .map(|_| {
                rng = mix64(rng);
                bases[(rng & 3) as usize]
            })
            .collect();
        let mut kmers: Vec<u64> = Vec::new();
        for_each_sampled_canonical_kmer(&myco_genome, 25, 3, |km| {
            kmers.push(pack_microbial_entry(km, 0));
        });
        kmers.sort_unstable();
        kmers.dedup();
        let indexed_n = kmers.len() as u32;

        let panel = MicrobialPanelView {
            k: 25,
            stride_shift: 2,
            taxa: vec![MicrobialTaxonInfo {
                name: "Mycoplasma_hyorhinis".to_owned(),
                accession: "NC_014448".to_owned(),
                category: MicrobialCategory::Mycoplasma,
                indexed_kmers: indexed_n,
            }],
            kmers: &kmers,
        };
        let screen = MicrobialScreenIndex::new(Some(panel), default_classify_spikein);

        // 1. Single-locus PCR burst (500 identical reads from one 120-bp window -> low unique_kmers):
        //    Loris genome-breadth guard MUST NOT call "Contaminated"!
        let mut acc_burst = MicrobialAccum::new(screen.num_taxa());
        for _ in 0..500 {
            screen.screen_unmapped_pair(&myco_genome[100..220], b"", &mut acc_burst);
        }
        let rep_burst = summarize_microbial(&screen, &acc_burst, 100_000, SpikeInSpecies::None, 500);
        assert_eq!(rep_burst.mycoplasma_status, "Clean");

        // 2. Broad genome-wide Mycoplasma reads + EGFP vector cassette reads
        let mut acc_broad = MicrobialAccum::new(screen.num_taxa());
        for off in (0..10_000).step_by(35) {
            screen.screen_unmapped_pair(&myco_genome[off..off + 120], b"", &mut acc_broad);
        }
        let egfp_seq = BUILTIN_VECTOR_CASSETTES[4].2;
        for off in (0..egfp_seq.len() - 80).step_by(20) {
            screen.screen_unmapped_pair(&egfp_seq[off..off + 80], b"", &mut acc_broad);
        }
        let rep_broad = summarize_microbial(&screen, &acc_broad, 100_000, SpikeInSpecies::None, 500);
        assert_eq!(rep_broad.mycoplasma_status, "Contaminated");
        assert!(rep_broad.vector_hits_summary.contains("EGFP"));

        // 3. Default MicrobialAccum::default() auto-grows cleanly without OOB panic,
        //    and metadata-only panel (`kmers: &[]`) summarizes without rebuilding Bloom!
        let mut acc_default = MicrobialAccum::default();
        screen.screen_unmapped_pair(&myco_genome[100..220], &egfp_seq[0..80], &mut acc_default);
        assert!(acc_default.taxon_reads[0] >= 1);
        assert!(acc_default.vector_reads[4] >= 1);

        let meta_panel = MicrobialPanelView {
            k: 25,
            stride_shift: 2,
            taxa: vec![MicrobialTaxonInfo {
                name: "Mycoplasma_hyorhinis".to_owned(),
                accession: "NC_014448".to_owned(),
                category: MicrobialCategory::Mycoplasma,
                indexed_kmers: indexed_n,
            }],
            kmers: &[],
        };
        let meta_screen = MicrobialScreenIndex::new(Some(meta_panel), default_classify_spikein);
        assert_eq!(meta_screen.num_taxa(), 1);
        let rep_meta =
            summarize_microbial(&meta_screen, &acc_broad, 100_000, SpikeInSpecies::None, 500);
        assert_eq!(rep_meta.mycoplasma_status, "Contaminated");

        // 4. Exposed Bloom & exact lookup_kmer
        let probe_km = unpack_microbial_kmer(kmers[0]);
        assert!(screen.contains_bloom(probe_km));
        assert_eq!(screen.lookup_kmer(probe_km).map(|(_, t)| t), Some(0));
    }

    #[test]
    fn test_builtin_microbial_screen_myco_virus_vector_and_latency() {
        let t0 = std::time::Instant::now();
        let panel = builtin_microbial_panel();
        let screen = builtin_microbial_screen();
        let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;

        assert_eq!(panel.k, 25);
        assert_eq!(panel.stride_shift, 5);
        assert_eq!(panel.taxa.len(), 35);
        assert_eq!(screen.num_taxa(), 35);
        assert!(panel.kmers.len() > 500_000);
        assert!(
            elapsed_ms < 500.0,
            "unexpectedly slow builtin microbial init: {elapsed_ms:.2} ms"
        );

        let decode_25mer = |canon: u64| -> Vec<u8> {
            let bases = *b"ACGT";
            let mut out = vec![0u8; 25];
            for (i, slot) in out.iter_mut().enumerate() {
                let shift = 2 * (24 - i);
                *slot = bases[((canon >> shift) & 3) as usize];
            }
            out
        };

        let myco_tid = panel
            .taxa
            .iter()
            .position(|t| t.name == "Mycoplasma_hyorhinis")
            .unwrap() as u16;
        let ebv_tid = panel.taxa.iter().position(|t| t.name == "EBV").unwrap() as u16;
        let mouse_tid = panel
            .taxa
            .iter()
            .position(|t| t.name == "Mus_musculus")
            .unwrap() as u16;
        let fly_tid = panel
            .taxa
            .iter()
            .position(|t| t.name == "Drosophila_melanogaster")
            .unwrap() as u16;
        let myco_count = panel
            .taxa
            .iter()
            .filter(|t| t.category == MicrobialCategory::Mycoplasma)
            .count();
        let virus_count = panel
            .taxa
            .iter()
            .filter(|t| t.category == MicrobialCategory::Virus)
            .count();
        let xsp_count = panel
            .taxa
            .iter()
            .filter(|t| t.category == MicrobialCategory::CrossSpecies)
            .count();
        let bact_count = panel
            .taxa
            .iter()
            .filter(|t| t.category == MicrobialCategory::BacteriaOther)
            .count();
        assert_eq!(myco_count, 11);
        assert_eq!(virus_count, 18);
        assert_eq!(xsp_count, 3);
        assert_eq!(bact_count, 3);
        for req in [
            "XMRV_MLV",
            "SMRV",
            "Ad5",
            "CMV",
            "KSHV",
            "HTLV1",
            "BKV",
            "JCV",
            "AAV2",
            "BVDV",
            "HIV1",
            "Baculovirus_AcMNPV",
            "Spodoptera_frugiperda",
            "E_coli",
            "S_cerevisiae",
            "C_acnes",
        ] {
            let t = panel
                .taxa
                .iter()
                .find(|t| t.name == req)
                .unwrap_or_else(|| panic!("missing built-in taxon {req}"));
            assert!(t.indexed_kmers >= 100, "too few kmers for {req}");
        }
        assert!(panel.taxa[mouse_tid as usize].indexed_kmers >= 90_000);
        assert!(panel.taxa[fly_tid as usize].indexed_kmers >= 45_000);

        let myco_kms: Vec<u64> = panel
            .kmers
            .iter()
            .filter(|&&e| unpack_microbial_taxon(e) == myco_tid)
            .take(4)
            .map(|&e| unpack_microbial_kmer(e))
            .collect();
        let ebv_kms: Vec<u64> = panel
            .kmers
            .iter()
            .filter(|&&e| unpack_microbial_taxon(e) == ebv_tid)
            .take(4)
            .map(|&e| unpack_microbial_kmer(e))
            .collect();
        let mouse_kms: Vec<u64> = panel
            .kmers
            .iter()
            .filter(|&&e| unpack_microbial_taxon(e) == mouse_tid)
            .take(4)
            .map(|&e| unpack_microbial_kmer(e))
            .collect();
        let fly_kms: Vec<u64> = panel
            .kmers
            .iter()
            .filter(|&&e| unpack_microbial_taxon(e) == fly_tid)
            .take(4)
            .map(|&e| unpack_microbial_kmer(e))
            .collect();
        assert_eq!(myco_kms.len(), 4);
        assert_eq!(ebv_kms.len(), 4);
        assert_eq!(mouse_kms.len(), 4);
        assert_eq!(fly_kms.len(), 4);

        let mut myco_read = decode_25mer(myco_kms[0]);
        myco_read.push(b'N');
        myco_read.extend_from_slice(&decode_25mer(myco_kms[1]));

        let mut ebv_read = decode_25mer(ebv_kms[0]);
        ebv_read.push(b'N');
        ebv_read.extend_from_slice(&decode_25mer(ebv_kms[1]));

        let mut mouse_read = decode_25mer(mouse_kms[0]);
        mouse_read.push(b'N');
        mouse_read.extend_from_slice(&decode_25mer(mouse_kms[1]));

        let mut fly_read = decode_25mer(fly_kms[0]);
        fly_read.push(b'N');
        fly_read.extend_from_slice(&decode_25mer(fly_kms[1]));

        // Cas9 built-in PerturbAtlas vector cassette read
        let cas9_idx = BUILTIN_VECTOR_CASSETTES
            .iter()
            .position(|&(n, _, _)| n.contains("Cas9"))
            .unwrap();
        let cas9_read = &BUILTIN_VECTOR_CASSETTES[cas9_idx].2[0..100];

        let mut acc = MicrobialAccum::default();
        screen.screen_unmapped_pair(&myco_read, b"", &mut acc);
        screen.screen_unmapped_pair(&ebv_read, b"", &mut acc);
        screen.screen_unmapped_pair(&mouse_read, b"", &mut acc);
        screen.screen_unmapped_pair(&fly_read, b"", &mut acc);
        screen.screen_unmapped_pair(cas9_read, b"", &mut acc);

        assert_eq!(acc.taxon_reads[myco_tid as usize], 1);
        assert_eq!(acc.taxon_reads[ebv_tid as usize], 1);
        assert_eq!(acc.taxon_reads[mouse_tid as usize], 1);
        assert_eq!(acc.taxon_reads[fly_tid as usize], 1);
        assert_eq!(acc.vector_reads[cas9_idx], 1);
        assert!(screen.contains_bloom(myco_kms[0]));
        assert!(screen.contains_bloom(mouse_kms[0]));
        assert_eq!(screen.lookup_kmer(ebv_kms[0]).map(|(_, t)| t), Some(ebv_tid));
        assert_eq!(
            screen.lookup_kmer(fly_kms[0]).map(|(_, t)| t),
            Some(fly_tid)
        );

        // Verify Drosophila reports as CrossSpecies when SpikeInSpecies::None and SpikeIn when Auto
        let mut acc_fly = MicrobialAccum::new(screen.num_taxa());
        acc_fly.taxon_reads[fly_tid as usize] = 30_000;
        for k in 0..2_000u32 {
            acc_fly.taxon_unique_kmers[fly_tid as usize].insert(k);
            acc_fly.spikein_dedup_hashes[fly_tid as usize].insert(k as u64);
        }
        let rep_xsp = summarize_microbial(screen, &acc_fly, 5_000_000, SpikeInSpecies::None, u64::MAX);
        assert!(rep_xsp
            .cross_species_hits_summary
            .contains("Drosophila_melanogaster:Contaminated"));
        let rep_spk = summarize_microbial(screen, &acc_fly, 5_000_000, SpikeInSpecies::Auto, 500);
        assert_eq!(rep_spk.spikein_species, "Drosophila_melanogaster");
        assert_eq!(rep_spk.cross_species_hits_summary, "None");
    }

    #[test]
    fn test_cross_species_genome_breadth_and_unique_kmer_floor() {
        let panel = MicrobialPanelView {
            k: 25,
            stride_shift: 3,
            taxa: vec![MicrobialTaxonInfo {
                name: "Mus_musculus".to_owned(),
                accession: "GRCm39".to_owned(),
                category: MicrobialCategory::CrossSpecies,
                indexed_kmers: 437_440,
            }],
            kmers: &[],
        };
        let screen = MicrobialScreenIndex::new(Some(panel), |_, _| None);

        // (a) 420 RPM / 0.67% breadth (2,930 / 437,440 unique k-mers) RNA bleed-through -> Trace!
        let mut acc_bleed = MicrobialAccum::new(1);
        acc_bleed.taxon_reads[0] = 4_200;
        for k in 0..2_930u32 {
            acc_bleed.taxon_unique_kmers[0].insert(k);
        }
        let rep_bleed =
            summarize_microbial(&screen, &acc_bleed, 10_000_000, SpikeInSpecies::None, 500);
        assert_eq!(rep_bleed.cross_species_hits_summary, "None");
        assert_eq!(rep_bleed.all_detected[0].status, "Trace");

        // (b) 1,611 RPM / 22.7% breadth (99,300 / 437,440 unique k-mers) NovaSeq index-hop -> Low_Trace!
        let mut acc_hop = MicrobialAccum::new(1);
        acc_hop.taxon_reads[0] = 16_110;
        for k in 0..99_300u32 {
            acc_hop.taxon_unique_kmers[0].insert(k);
        }
        let rep_hop =
            summarize_microbial(&screen, &acc_hop, 10_000_000, SpikeInSpecies::None, 500);
        assert_eq!(rep_hop.all_detected[0].status, "Low_Trace");
        assert!(rep_hop
            .cross_species_hits_summary
            .contains("Mus_musculus:Low_Trace"));

        // (c) 5,500 RPM / 5.4% breadth (23,600 / 437,440 unique k-mers) real mouse ChIP-Rx / PDX -> Contaminated!
        let mut acc_real = MicrobialAccum::new(1);
        acc_real.taxon_reads[0] = 55_000;
        for k in 0..23_600u32 {
            acc_real.taxon_unique_kmers[0].insert(k);
        }
        let rep_real =
            summarize_microbial(&screen, &acc_real, 10_000_000, SpikeInSpecies::None, 500);
        assert_eq!(rep_real.all_detected[0].status, "Contaminated");
        assert!(rep_real
            .cross_species_hits_summary
            .contains("Mus_musculus:Contaminated"));

        // Borderline high RPM (6,000 RPM) but narrow breadth (1.5% < 2.0%) -> Low_Trace (not Contaminated)
        let mut acc_narrow_hi = MicrobialAccum::new(1);
        acc_narrow_hi.taxon_reads[0] = 60_000;
        for k in 0..6_560u32 {
            acc_narrow_hi.taxon_unique_kmers[0].insert(k);
        }
        let rep_narrow_hi =
            summarize_microbial(&screen, &acc_narrow_hi, 10_000_000, SpikeInSpecies::None, 500);
        assert_eq!(rep_narrow_hi.all_detected[0].status, "Low_Trace");

        // Built-in stride_shift=5 (~100k k-mer) proportional CrossSpecies calibration:
        // Mouse ATAC MEF (126,618 RPM, 4,441 uk, 4.43% breadth) -> Contaminated;
        // Clean human ATAC (20.4 RPM, 109 uk, 0.11% breadth) -> Trace.
        let panel_s5 = MicrobialPanelView {
            k: 25,
            stride_shift: 5,
            taxa: vec![MicrobialTaxonInfo {
                name: "Mus_musculus".to_owned(),
                accession: "GRCm39".to_owned(),
                category: MicrobialCategory::CrossSpecies,
                indexed_kmers: 100_307,
            }],
            kmers: &[],
        };
        let screen_s5 = MicrobialScreenIndex::new(Some(panel_s5), |_, _| None);
        let mut acc_mef = MicrobialAccum::new(1);
        acc_mef.taxon_reads[0] = 633_090;
        for k in 0..4_441u32 {
            acc_mef.taxon_unique_kmers[0].insert(k);
        }
        let rep_mef =
            summarize_microbial(&screen_s5, &acc_mef, 5_000_000, SpikeInSpecies::None, u64::MAX);
        assert_eq!(rep_mef.all_detected[0].status, "Contaminated");

        let mut acc_clean_atac = MicrobialAccum::new(1);
        acc_clean_atac.taxon_reads[0] = 102;
        for k in 0..109u32 {
            acc_clean_atac.taxon_unique_kmers[0].insert(k);
        }
        let rep_clean_atac = summarize_microbial(
            &screen_s5,
            &acc_clean_atac,
            5_000_000,
            SpikeInSpecies::None,
            u64::MAX,
        );
        assert_eq!(rep_clean_atac.all_detected[0].status, "Trace");
        assert_eq!(rep_clean_atac.cross_species_hits_summary, "None");
    }

    #[test]
    fn test_sv40_separated_from_pathogenic_viral_hits() {
        assert!(is_immortalization_vector_taxon("SV40"));
        assert!(is_immortalization_vector_taxon("sv40_T_antigen"));
        assert!(is_immortalization_vector_taxon("Ad5"));
        assert!(is_immortalization_vector_taxon("ad5_e1a"));
        assert!(is_immortalization_vector_taxon("Human_Adenovirus_5"));
        assert!(!is_immortalization_vector_taxon("EBV"));
        assert!(!is_immortalization_vector_taxon("HPV18"));

        let panel = MicrobialPanelView {
            k: 25,
            stride_shift: 5,
            taxa: vec![
                MicrobialTaxonInfo {
                    name: "SV40".to_owned(),
                    accession: "NC_001669.1".to_owned(),
                    category: MicrobialCategory::Virus,
                    indexed_kmers: 160,
                },
                MicrobialTaxonInfo {
                    name: "EBV".to_owned(),
                    accession: "NC_007605.1".to_owned(),
                    category: MicrobialCategory::Virus,
                    indexed_kmers: 5_000,
                },
                MicrobialTaxonInfo {
                    name: "HPV18".to_owned(),
                    accession: "NC_001357.1".to_owned(),
                    category: MicrobialCategory::Virus,
                    indexed_kmers: 240,
                },
                MicrobialTaxonInfo {
                    name: "Ad5".to_owned(),
                    accession: "AC_000008.1".to_owned(),
                    category: MicrobialCategory::Virus,
                    indexed_kmers: 1_062,
                },
            ],
            kmers: &[],
        };
        let screen = MicrobialScreenIndex::new(Some(panel), |_, _| None);

        // 1. SV40 + Ad5 alone: must NOT appear in #Viral_Hits, MUST appear in #Immortalization_Vector_Hits
        let mut acc_sv40 = MicrobialAccum::new(4);
        acc_sv40.taxon_reads[0] = 250;
        acc_sv40.taxon_reads[3] = 180;
        for k in 0..40u32 {
            acc_sv40.taxon_unique_kmers[0].insert(k);
            acc_sv40.taxon_unique_kmers[3].insert(k);
        }
        let rep_sv40 =
            summarize_microbial(&screen, &acc_sv40, 1_000_000, SpikeInSpecies::None, 500);
        assert_eq!(rep_sv40.viral_hits_summary, "None");
        assert!(rep_sv40
            .immortalization_vector_hits_summary
            .contains("SV40(250,250.0RPM)"));
        assert!(rep_sv40
            .immortalization_vector_hits_summary
            .contains("Ad5(180,180.0RPM)"));
        assert_eq!(rep_sv40.all_detected[0].role, "Immortalization_Vector");
        assert_eq!(rep_sv40.all_detected[1].role, "Immortalization_Vector");
        assert_eq!(rep_sv40.all_detected[0].category, "Virus");
        assert_eq!(rep_sv40.all_detected[0].status, "Detected");

        let tsv_path = std::env::temp_dir().join(format!(
            "genomics_qc_sv40_test_{}.microbial.tsv",
            std::process::id()
        ));
        write_microbial_tsv(&tsv_path, &rep_sv40).unwrap();
        let tsv = std::fs::read_to_string(&tsv_path).unwrap();
        let _ = std::fs::remove_file(&tsv_path);
        assert!(tsv.contains("#Viral_Hits\tNone\n"));
        assert!(tsv.contains("#Immortalization_Vector_Hits\tSV40(250,250.0RPM);Ad5(180,180.0RPM)\n"));

        // 2. SV40 + Ad5 + EBV + HPV18: EBV & HPV18 appear in #Viral_Hits, SV40 & Ad5 stay in #Immortalization_Vector_Hits
        let mut acc_both = acc_sv40;
        acc_both.taxon_reads[1] = 80;
        acc_both.taxon_reads[2] = 60;
        for k in 0..30u32 {
            acc_both.taxon_unique_kmers[1].insert(k);
            acc_both.taxon_unique_kmers[2].insert(k);
        }
        let rep_both =
            summarize_microbial(&screen, &acc_both, 1_000_000, SpikeInSpecies::None, 500);
        assert!(rep_both.viral_hits_summary.contains("EBV(80,80.0RPM)"));
        assert!(rep_both.viral_hits_summary.contains("HPV18(60,60.0RPM)"));
        assert!(!rep_both.viral_hits_summary.contains("SV40"));
        assert!(!rep_both.viral_hits_summary.contains("Ad5"));
        assert!(rep_both
            .immortalization_vector_hits_summary
            .contains("SV40(250,250.0RPM)"));
        assert!(rep_both
            .immortalization_vector_hits_summary
            .contains("Ad5(180,180.0RPM)"));
    }

    #[test]
    fn test_p0_viral_min_reads_floor_and_shared_mycoplasma_conserved() {
        // 1. Viral `reads >= 5` floor on the high-RPM branch: 4 reads at high RPM stays Trace,
        //    while 5 reads with >= 10 unique k-mers at >= 5 RPM is Detected.
        let v_panel = MicrobialPanelView {
            k: 25,
            stride_shift: 5,
            taxa: vec![MicrobialTaxonInfo {
                name: "EBV".to_owned(),
                accession: "NC_007605.1".to_owned(),
                category: MicrobialCategory::Virus,
                indexed_kmers: 5_000,
            }],
            kmers: &[],
        };
        let v_screen = MicrobialScreenIndex::new(Some(v_panel), |_, _| None);

        let mut acc4 = MicrobialAccum::new(1);
        acc4.taxon_reads[0] = 4;
        for k in 0..15u32 {
            acc4.taxon_unique_kmers[0].insert(k);
        }
        // 4 reads / 100k pairs = 40 RPM (>= 5.0), uk=15 (>= 10), but reads=4 < 5 -> Trace!
        let rep4 = summarize_microbial(&v_screen, &acc4, 100_000, SpikeInSpecies::None, 500);
        assert_eq!(rep4.viral_hits_summary, "None");
        assert_eq!(rep4.all_detected[0].status, "Trace");

        let mut acc5 = acc4;
        acc5.taxon_reads[0] = 5;
        let rep5 = summarize_microbial(&v_screen, &acc5, 100_000, SpikeInSpecies::None, 500);
        assert!(rep5.viral_hits_summary.contains("EBV(5,50.0RPM)"));
        assert_eq!(rep5.all_detected[0].status, "Detected");

        // 2. Shared LCA Mycoplasma conserved k-mers (>= 150 unique k-mers & >= 100 RPM)
        //    must trigger Contaminated + emit Mycoplasma_spp_conserved even with 0 taxon-specific hits.
        let m_panel = MicrobialPanelView {
            k: 25,
            stride_shift: 5,
            taxa: vec![MicrobialTaxonInfo {
                name: "Mycoplasma_hyorhinis".to_owned(),
                accession: "NC_014448".to_owned(),
                category: MicrobialCategory::Mycoplasma,
                indexed_kmers: 10_000,
            }],
            kmers: &[],
        };
        let m_screen = MicrobialScreenIndex::new(Some(m_panel), |_, _| None);
        let mut acc_lca = MicrobialAccum::new(1);
        let bucket = MicrobialCategory::Mycoplasma.lca_bucket();
        acc_lca.shared_reads[bucket] = 250; // 250 / 1M = 250 RPM >= 100
        for k in 0..160u32 {
            acc_lca.shared_unique_kmers[bucket].insert(k);
        }
        let rep_lca = summarize_microbial(&m_screen, &acc_lca, 1_000_000, SpikeInSpecies::None, 500);
        assert_eq!(rep_lca.mycoplasma_status, "Contaminated");
        assert_eq!(rep_lca.top_mycoplasma_species, "Mycoplasma_spp_conserved");
        assert!(rep_lca
            .all_detected
            .iter()
            .any(|r| r.name == "Mycoplasma_spp_conserved" && r.status == "Contaminated"));
    }

    #[test]
    fn test_fused_screen_unmapped_pair_parity_lengths_and_edges() {
        let screen = builtin_microbial_screen();
        let mut rng = 0x9e37_79b9_7f4a_7c15u64;
        let bases = *b"ACGT";
        let mut rand_seq = |len: usize| -> Vec<u8> {
            (0..len)
                .map(|_| {
                    rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
                    bases[((rng >> 32) & 3) as usize]
                })
                .collect()
        };

        // Build diverse test pairs: vector cassettes (5'-edge, mid, 3'-edge), microbial k-mers,
        // N-containing reads, and lengths spanning <50, 50..75, >=75, and multiples of 8.
        let mut pairs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
        for &len in &[21usize, 24, 25, 35, 49, 50, 64, 74, 75, 100, 150, 152] {
            let mut r1 = rand_seq(len);
            let mut r2 = rand_seq(len);
            // Embed a 36 bp (or min(len, 36)) vector slice at 5'-edge, middle, and 3'-edge
            let cas = BUILTIN_VECTOR_CASSETTES[0].2;
            let vlen = len.min(36);
            r1[..vlen].copy_from_slice(&cas[100..100 + vlen]);
            pairs.push((r1.clone(), r2.clone()));

            let mut r1_end = rand_seq(len);
            r1_end[len - vlen..].copy_from_slice(&cas[200..200 + vlen]);
            pairs.push((r1_end, rand_seq(len)));

            if len >= 40 {
                let mut r_n = rand_seq(len);
                r_n[len / 2] = b'N';
                r_n[..24].copy_from_slice(&cas[300..324]);
                r2[len - 24..].copy_from_slice(&cas[350..374]);
                pairs.push((r_n, r2));
            }
        }

        // Embed real indexed microbial k-mers across multiple read lengths (including len=152)
        for &len in &[30usize, 64, 150, 152] {
            for idx in [0usize, 100, 10_000, 50_000] {
                if let Some(&packed) = screen.kmers.get(idx) {
                    let kmer = unpack_microbial_kmer(packed);
                    let mut kseq = [0u8; 25];
                    for b in 0..25 {
                        kseq[24 - b] = bases[((kmer >> (2 * b)) & 3) as usize];
                    }
                    let mut r1 = rand_seq(len);
                    let pos = (len - 25) / 2;
                    r1[pos..pos + 25].copy_from_slice(&kseq);
                    let mut r2 = rand_seq(len);
                    r2[len - 25..].copy_from_slice(&kseq);
                    pairs.push((r1, r2));
                }
            }
        }

        let mut acc_fused = MicrobialAccum::new(screen.taxa.len());
        let mut acc_ref = MicrobialAccum::new(screen.taxa.len());

        for (r1, r2) in &pairs {
            screen.screen_unmapped_pair(r1, r2, &mut acc_fused);

            // Reference two-pass path
            let mut vec_hits: SmallVec<[(u16, u64); 16]> = SmallVec::new();
            let mut hits: SmallVec<[(u32, u16); 16]> = SmallVec::new();
            screen.probe_vector_21mers(r1, &mut vec_hits);
            screen.probe_vector_21mers(r2, &mut vec_hits);
            for_each_sampled_canonical_kmer(r1, screen.k, screen.stride_mask, |canon| {
                if let Some(hit) = screen.lookup_kmer(canon) {
                    hits.push(hit);
                }
            });
            for_each_sampled_canonical_kmer(r2, screen.k, screen.stride_mask, |canon| {
                if let Some(hit) = screen.lookup_kmer(canon) {
                    hits.push(hit);
                }
            });
            screen.record_fused_pair_hits(r1, r2, &mut vec_hits, &mut hits, &mut acc_ref);
        }

        assert_eq!(acc_fused.unmapped_screened, acc_ref.unmapped_screened);
        assert_eq!(acc_fused.taxon_reads, acc_ref.taxon_reads);
        assert_eq!(acc_fused.shared_reads, acc_ref.shared_reads);
        assert_eq!(acc_fused.vector_reads, acc_ref.vector_reads);
        for (a, b) in acc_fused
            .vector_unique_kmers
            .iter()
            .zip(acc_ref.vector_unique_kmers.iter())
        {
            assert_eq!(a, b);
        }
        for (a, b) in acc_fused
            .taxon_unique_kmers
            .iter()
            .zip(acc_ref.taxon_unique_kmers.iter())
        {
            assert_eq!(a, b);
        }
    }

    #[test]
    fn test_audit_short_read_36bp_vector_and_gqmcr_malformed_bounds() {
        // GR-P0-5: 36 bp short reads (both clean warmup and leading-N scalar paths) must hit 50/50!
        let screen = builtin_microbial_screen();
        let cas9_idx = BUILTIN_VECTOR_CASSETTES
            .iter()
            .position(|&(n, _, _)| n == "SpCas9_core")
            .unwrap();
        let egfp_idx = BUILTIN_VECTOR_CASSETTES
            .iter()
            .position(|&(n, _, _)| n == "EGFP")
            .unwrap();
        let cas9 = BUILTIN_VECTOR_CASSETTES[cas9_idx].2;
        let egfp = BUILTIN_VECTOR_CASSETTES[egfp_idx].2;
        let adapter = b"AGATCGGAAGA";

        let mut acc_cas = MicrobialAccum::new(screen.num_taxa());
        let mut acc_egfp = MicrobialAccum::new(screen.num_taxa());
        for i in 0..50 {
            let off_c = (i * 20) % (cas9.len() - 30);
            let mut rc = Vec::with_capacity(36);
            rc.extend_from_slice(&cas9[off_c..off_c + 25]);
            rc.extend_from_slice(adapter);
            screen.screen_unmapped_pair(&rc, &[], &mut acc_cas);

            let off_e = (i * 10) % (egfp.len() - 40);
            let mut re = Vec::with_capacity(36);
            re.push(b'N');
            re.extend_from_slice(&egfp[off_e..off_e + 25]);
            re.extend_from_slice(&adapter[..10]);
            screen.screen_unmapped_pair(&re, &[], &mut acc_egfp);
        }
        assert_eq!(acc_cas.vector_reads[cas9_idx], 50);
        assert_eq!(acc_egfp.vector_reads[egfp_idx], 50);

        // GR-P1-5: Malformed GQMCR Golomb-Rice overflow, bad k/stride_shift, and OOB taxon code
        let make_gqmcr = |k: u8, stride: u8, qb: &[u8], tc: u8| -> Vec<u8> {
            let mut raw = Vec::new();
            raw.extend_from_slice(b"GQMCR001");
            raw.extend_from_slice(&2u32.to_le_bytes());
            raw.push(k);
            raw.push(stride);
            raw.extend_from_slice(&1u16.to_le_bytes());
            raw.extend_from_slice(&2u32.to_le_bytes());
            raw.extend_from_slice(&4u16.to_le_bytes());
            raw.extend_from_slice(b"Test");
            raw.extend_from_slice(&3u16.to_le_bytes());
            raw.extend_from_slice(b"ACC");
            raw.push(0);
            raw.extend_from_slice(&100u32.to_le_bytes());
            raw.extend_from_slice(&100u32.to_le_bytes());
            raw.extend_from_slice(&0u32.to_le_bytes());
            raw.extend_from_slice(&(qb.len() as u32).to_le_bytes());
            raw.extend_from_slice(qb);
            raw.extend_from_slice(&[0u8, tc]);
            raw
        };
        // Huge quotient (52-bit wraparound attack)
        let mut huge_qb = Vec::with_capacity(131_075);
        huge_qb.push(0xFD);
        huge_qb.extend(std::iter::repeat_n(0xFFu8, 131_071));
        huge_qb.push(0x01);
        assert!(OwnedMicrobialPanel::from_bytes(&make_gqmcr(25, 5, &huge_qb, 0)).is_err());
        // Invalid k (< 15 or > 25) and stride_shift (> 12)
        assert!(OwnedMicrobialPanel::from_bytes(&make_gqmcr(10, 5, &[0x00], 0)).is_err());
        assert!(OwnedMicrobialPanel::from_bytes(&make_gqmcr(30, 5, &[0x00], 0)).is_err());
        assert!(OwnedMicrobialPanel::from_bytes(&make_gqmcr(25, 13, &[0x00], 0)).is_err());
        // Out-of-range taxon code (tc=5 with num_taxa=1)
        assert!(OwnedMicrobialPanel::from_bytes(&make_gqmcr(25, 5, &[0x00], 5)).is_err());
    }
}
