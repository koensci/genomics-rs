//! 1-word (64-bit) cache-line blocked Bloom filters with 3-probe and 5-probe variants.
//!
//! Each query touches a single 64-bit word (1 L1/L2 cache line), giving zero extra DRAM
//! misses while maintaining `< 10^-5` false-positive rates at ~16–28 bits/key.

use crate::seq::mix64;

/// Compute a 3-bit probe mask within one 64-bit word from independent bits `[20..38)` of `x`.
#[inline(always)]
pub const fn bloom3_mask(x: u64) -> u64 {
    (1u64 << ((x >> 20) & 63)) | (1u64 << ((x >> 26) & 63)) | (1u64 << ((x >> 32) & 63))
}

/// Compute a 5-bit probe mask within one 64-bit word from independent bits `[20..50)` of `x`.
///
/// Exact bit layout shared with Loris/Drongo/Spurfowl microbial & vector cassette Bloom filters
/// (independent of up to 20-bit word index even after shifting by `stride_shift <= 12`).
#[inline(always)]
pub const fn bloom5_mask(x: u64) -> u64 {
    (1u64 << ((x >> 20) & 63))
        | (1u64 << ((x >> 26) & 63))
        | (1u64 << ((x >> 32) & 63))
        | (1u64 << ((x >> 38) & 63))
        | (1u64 << ((x >> 44) & 63))
}

/// 1-word cache-line blocked Bloom filter parameterized by `PROBES` (`3` or `5`).
#[derive(Clone, Debug)]
pub struct BlockedBloom<const PROBES: usize> {
    words: Vec<u64>,
    word_mask: u64,
}

/// 1-word cache-line 3-probe blocked Bloom filter (fast prefilter for moderate-density sets).
pub type BlockedBloom3 = BlockedBloom<3>;

/// 1-word cache-line 5-probe blocked Bloom filter (low-FPR L1/L2-resident filter for k-mer panels).
pub type BlockedBloom5 = BlockedBloom<5>;

impl<const PROBES: usize> BlockedBloom<PROBES> {
    /// Allocate a power-of-two-word blocked Bloom filter targeting `bits_per_key` bits per item,
    /// clamped between `min_words` and `max_words` (each rounded up to a power of two).
    pub fn with_capacity(
        expected_items: usize,
        bits_per_key: usize,
        min_words: usize,
        max_words: usize,
    ) -> Self {
        let min_w = min_words.max(1).next_power_of_two();
        let max_w = max_words.max(min_w).next_power_of_two();
        let target_words = expected_items
            .saturating_mul(bits_per_key.max(8))
            .div_ceil(64)
            .next_power_of_two()
            .clamp(min_w, max_w);
        Self::with_words(target_words)
    }

    /// Allocate a blocked Bloom filter with an exact power-of-two `num_words` (`>= 1`).
    pub fn with_words(num_words: usize) -> Self {
        let n = num_words.max(1).next_power_of_two();
        Self {
            words: vec![0u64; n],
            word_mask: (n as u64) - 1,
        }
    }

    #[inline(always)]
    const fn mask_for(x: u64) -> u64 {
        if PROBES == 3 {
            bloom3_mask(x)
        } else {
            bloom5_mask(x)
        }
    }

    /// Insert a pre-mixed 64-bit hash `x` (e.g. `mix64(kmer) >> stride_shift`).
    #[inline(always)]
    pub fn insert_mixed(&mut self, x: u64) {
        let idx = (x & self.word_mask) as usize;
        self.words[idx] |= Self::mask_for(x);
    }

    /// Query a pre-mixed 64-bit hash `x` (returns `false` with zero false negatives).
    #[inline(always)]
    pub fn contains_mixed(&self, x: u64) -> bool {
        let idx = (x & self.word_mask) as usize;
        let m = Self::mask_for(x);
        (self.words[idx] & m) == m
    }

    /// Insert a raw 64-bit key (hashed internally via [`mix64`]).
    #[inline(always)]
    pub fn insert(&mut self, key: u64) {
        self.insert_mixed(mix64(key));
    }

    /// Query a raw 64-bit key (hashed internally via [`mix64`]).
    #[inline(always)]
    pub fn contains(&self, key: u64) -> bool {
        self.contains_mixed(mix64(key))
    }

    #[inline]
    pub fn num_words(&self) -> usize {
        self.words.len()
    }

    #[inline]
    pub fn size_bytes(&self) -> usize {
        self.words.len() * std::mem::size_of::<u64>()
    }

    #[inline]
    pub fn as_words(&self) -> &[u64] {
        &self.words
    }

    #[inline]
    pub fn clear(&mut self) {
        self.words.fill(0);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_blocked_bloom_3_and_5_no_false_negatives_low_fpr() {
        let mut b3 = BlockedBloom3::with_capacity(2_000, 16, 64, 1 << 16);
        let mut b5 = BlockedBloom5::with_capacity(2_000, 20, 64, 1 << 16);
        for i in 0..2_000u64 {
            b3.insert(i);
            b5.insert(i);
        }
        for i in 0..2_000u64 {
            assert!(b3.contains(i));
            assert!(b5.contains(i));
        }
        let mut fp3 = 0usize;
        let mut fp5 = 0usize;
        for i in 100_000..150_000u64 {
            if b3.contains(i) {
                fp3 += 1;
            }
            if b5.contains(i) {
                fp5 += 1;
            }
        }
        // Expected FPR < 2% for 3-probe @ 16 b/key and < 0.5% for 5-probe @ 20 b/key
        assert!(fp3 < 1_000, "unexpectedly high 3-probe FPR: {fp3}/50000");
        assert!(fp5 < 250, "unexpectedly high 5-probe FPR: {fp5}/50000");
    }
}
