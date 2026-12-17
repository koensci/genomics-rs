//! UMI extraction modes and generic 256-way sharded 64-bit hash sets/maps for streaming
//! PCR & optical deduplication without simultaneous global hash-table doubling spikes.
//!
//! Assay-specific policies (Tn5 shift / ENCODE complexity in Drongo, BQ / UMI consensus
//! in Spurfowl) remain in downstream crates.

use crate::seq::mix64;
use rustc_hash::{FxHashMap, FxHashSet};
use std::collections::hash_map::Entry;

const NUM_SHARDS: usize = 256;

/// Optional UMI extraction mode from FASTQ read headers.
#[derive(Copy, Clone, Debug, Eq, PartialEq, Default)]
pub enum UmiMode {
    /// No UMI tags; deduplicate purely on alignment coordinates.
    #[default]
    None,
    /// Trailing `:UMI` token in read ID (e.g. `@INST:RUN:FC:1:1101:1000:2000:ACGTACGT`).
    ColonSuffix,
    /// Trailing `_UMI` token in read ID (e.g. `@READ1_ACGTACGT`).
    UnderscoreSuffix,
    /// `RX:Z:UMI` or `UMI:Z:UMI` tag in FASTQ header comment.
    HeaderTag,
    /// Auto-detect `RX:Z:` / `UMI:Z:` tag first, then `_UMI` or `:UMI` suffix (4..=24 ACGTN bases).
    Auto,
}

impl UmiMode {
    pub fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "none" | "off" => Some(Self::None),
            "colon" | "colon-suffix" => Some(Self::ColonSuffix),
            "underscore" | "underscore-suffix" => Some(Self::UnderscoreSuffix),
            "tag" | "header-tag" | "rx" => Some(Self::HeaderTag),
            "auto" => Some(Self::Auto),
            _ => None,
        }
    }
}

/// Extract a deterministic 64-bit UMI hash from a FASTQ header line (with or without leading `@`),
/// returning `0` when absent or when `mode == UmiMode::None`.
#[inline]
pub fn extract_umi_hash(header: &[u8], mode: UmiMode) -> u64 {
    if mode == UmiMode::None || header.is_empty() {
        return 0;
    }
    let clean = header.strip_prefix(b"@").unwrap_or(header);
    let umi_slice = match mode {
        UmiMode::None => None,
        UmiMode::HeaderTag => find_header_tag_umi(clean),
        UmiMode::ColonSuffix => find_suffix_umi(clean, b':'),
        UmiMode::UnderscoreSuffix => find_suffix_umi(clean, b'_'),
        UmiMode::Auto => find_header_tag_umi(clean)
            .or_else(|| find_suffix_umi(clean, b'_'))
            .or_else(|| find_suffix_umi(clean, b':')),
    };
    match umi_slice {
        Some(u) => hash_umi_bytes(u),
        None => 0,
    }
}

fn find_header_tag_umi(header: &[u8]) -> Option<&[u8]> {
    for tok in header.split(|&b| b == b' ' || b == b'\t') {
        if let Some(rest) = tok
            .strip_prefix(b"RX:Z:")
            .or_else(|| tok.strip_prefix(b"UMI:Z:"))
        {
            if is_valid_umi(rest) {
                return Some(rest);
            }
        }
    }
    None
}

fn find_suffix_umi(header: &[u8], sep: u8) -> Option<&[u8]> {
    let mut first_tok = header.split(|&b| b == b' ' || b == b'\t').next()?;
    if first_tok.ends_with(b"/1") || first_tok.ends_with(b"/2") {
        first_tok = &first_tok[..first_tok.len() - 2];
    }
    let idx = first_tok.iter().rposition(|&b| b == sep)?;
    let cand = &first_tok[idx + 1..];
    if is_valid_umi(cand) {
        Some(cand)
    } else {
        None
    }
}

#[inline]
fn is_valid_umi(s: &[u8]) -> bool {
    if s.len() < 4 || s.len() > 24 {
        return false;
    }
    let mut bases = 0usize;
    for &b in s {
        match b {
            b'A' | b'C' | b'G' | b'T' | b'N' | b'a' | b'c' | b'g' | b't' | b'n' => bases += 1,
            b'+' | b'-' => {}
            _ => return false,
        }
    }
    bases >= 4
}

#[inline]
fn hash_umi_bytes(umi: &[u8]) -> u64 {
    let mut h = 0x9E37_79B9_7F4A_7C15u64;
    for &b in umi {
        let up = b.to_ascii_uppercase();
        h = mix64(h ^ (up as u64));
    }
    if h == 0 { 1 } else { h }
}

/// Compute canonical 64-bit fragment deduplication key for a paired-end alignment.
#[inline]
pub fn paired_fragment_key(
    chrom_id: u32,
    r1_unclipped_5p: u32,
    r2_unclipped_5p: u32,
    is_f1r2: bool,
    umi_hash: u64,
) -> u64 {
    let a = ((chrom_id as u64) << 33) | ((r1_unclipped_5p as u64) << 1) | (is_f1r2 as u64);
    let b = ((r2_unclipped_5p as u64) << 1) | 0x8000_0000_0000_0000;
    let base = mix64(a ^ mix64(b));
    if umi_hash != 0 {
        mix64(base ^ umi_hash)
    } else {
        base
    }
}

/// Compute canonical 64-bit fragment deduplication key for a single-end alignment.
#[inline]
pub fn single_fragment_key(chrom_id: u32, unclipped_5p: u32, is_rc: bool, umi_hash: u64) -> u64 {
    let a = ((chrom_id as u64) << 33) | ((unclipped_5p as u64) << 1) | (is_rc as u64);
    let base = mix64(a);
    if umi_hash != 0 {
        mix64(base ^ umi_hash)
    } else {
        base
    }
}

/// Compute summed Phred+33 base quality for ranking duplicate representatives.
#[inline]
pub fn sum_base_qual(qual: &[u8]) -> u32 {
    let mut s = 0u32;
    for &q in qual {
        s += q.saturating_sub(33) as u32;
    }
    s
}

/// Generic 256-way sharded 64-bit key set partitioned by `(key >> 56)`.
///
/// Amortizes hash-table resize spikes to `1/256`th of a monolithic `FxHashSet<u64>` while
/// maintaining exact 64-bit lookup and full determinism.
#[derive(Clone, Debug)]
pub struct ShardedKeySet {
    shards: Vec<FxHashSet<u64>>,
}

impl ShardedKeySet {
    pub fn new() -> Self {
        Self {
            shards: (0..NUM_SHARDS).map(|_| FxHashSet::default()).collect(),
        }
    }

    pub fn with_capacity(total_expected: usize) -> Self {
        let per = total_expected.div_ceil(NUM_SHARDS);
        Self {
            shards: (0..NUM_SHARDS)
                .map(|_| FxHashSet::with_capacity_and_hasher(per, Default::default()))
                .collect(),
        }
    }

    /// Insert `key`. Returns `true` if `key` was newly inserted, `false` if already present.
    #[inline]
    pub fn insert(&mut self, key: u64) -> bool {
        self.shards[(key >> 56) as usize].insert(key)
    }

    #[inline]
    pub fn contains(&self, key: u64) -> bool {
        self.shards[(key >> 56) as usize].contains(&key)
    }

    pub fn len(&self) -> usize {
        self.shards.iter().map(FxHashSet::len).sum()
    }

    pub fn is_empty(&self) -> bool {
        self.shards.iter().all(FxHashSet::is_empty)
    }

    pub fn clear(&mut self) {
        for s in &mut self.shards {
            s.clear();
        }
    }
}

impl Default for ShardedKeySet {
    fn default() -> Self {
        Self::new()
    }
}

/// Generic 256-way sharded 64-bit key map partitioned by `(key >> 56)`.
#[derive(Clone, Debug)]
pub struct ShardedKeyMap<V> {
    shards: Vec<FxHashMap<u64, V>>,
}

impl<V> ShardedKeyMap<V> {
    pub fn new() -> Self {
        Self {
            shards: (0..NUM_SHARDS).map(|_| FxHashMap::default()).collect(),
        }
    }

    #[inline]
    pub fn entry(&mut self, key: u64) -> Entry<'_, u64, V> {
        self.shards[(key >> 56) as usize].entry(key)
    }

    #[inline]
    pub fn get(&self, key: u64) -> Option<&V> {
        self.shards[(key >> 56) as usize].get(&key)
    }

    #[inline]
    pub fn insert(&mut self, key: u64, val: V) -> Option<V> {
        self.shards[(key >> 56) as usize].insert(key, val)
    }

    pub fn len(&self) -> usize {
        self.shards.iter().map(FxHashMap::len).sum()
    }

    pub fn is_empty(&self) -> bool {
        self.shards.iter().all(FxHashMap::is_empty)
    }

    pub fn clear(&mut self) {
        for s in &mut self.shards {
            s.clear();
        }
    }
}

impl<V> Default for ShardedKeyMap<V> {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_umi_modes_and_sharded_key_set() {
        assert_ne!(
            extract_umi_hash(
                b"@INST:1:FC:1:1101:100:200:ACGTACGT 1:N:0:1",
                UmiMode::ColonSuffix
            ),
            0
        );
        assert_eq!(
            extract_umi_hash(b"@READ1_TGCATGCA", UmiMode::UnderscoreSuffix),
            extract_umi_hash(b"@READ2 RX:Z:tgcatgca", UmiMode::HeaderTag)
        );
        assert_eq!(
            extract_umi_hash(b"@READ1_TGCATGCA", UmiMode::Auto),
            extract_umi_hash(b"@READ2 UMI:Z:TGCATGCA", UmiMode::Auto)
        );
        assert_eq!(extract_umi_hash(b"@READ1_TGCATGCA", UmiMode::None), 0);

        let mut set = ShardedKeySet::new();
        let k1 = paired_fragment_key(0, 1000, 1250, true, 0);
        let k2 = paired_fragment_key(0, 1000, 1250, false, 0);
        assert!(set.insert(k1));
        assert!(!set.insert(k1));
        assert!(set.insert(k2));
        assert!(set.contains(k1));
        assert_eq!(set.len(), 2);
    }
}
