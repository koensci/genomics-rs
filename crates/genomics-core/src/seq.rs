//! DNA sequence primitives: ASCII normalization, 2-bit word (`u64`) and byte (`u8`) packing,
//! fast 64-bit XOR mismatch counting with bounds, SplitMix64 & bijective k-mer mixers,
//! unified chromosome normalization (`canonical_chrom` & `canonical_chrom_bare`),
//! const-specialized **8-wide SWAR rolling minimizers** (plus stack-ring SWAR deque & 2-bit
//! streaming minimizers), and informative k-mer / homopolymer scanners.

use std::collections::VecDeque;

/// Lookup table mapping ASCII byte -> 2-bit DNA value (`A=0, C=1, G=2, T/U=3`, else `0xFF`).
pub const ASCII_TO_2BIT: [u8; 256] = {
    let mut lut = [0xFFu8; 256];
    lut[b'A' as usize] = 0;
    lut[b'a' as usize] = 0;
    lut[b'C' as usize] = 1;
    lut[b'c' as usize] = 1;
    lut[b'G' as usize] = 2;
    lut[b'g' as usize] = 2;
    lut[b'T' as usize] = 3;
    lut[b't' as usize] = 3;
    lut[b'U' as usize] = 3;
    lut[b'u' as usize] = 3;
    lut
};

/// Lookup table mapping 2-bit value (`0..=3`) -> uppercase ASCII base.
pub const TWOBIT_TO_ASCII: [u8; 4] = *b"ACGT";

/// 1 KiB L1-resident LUT unpacking 4 LSB-first 2-bit bases (1 byte) -> 4 uppercase ASCII bases.
pub const BYTE_TO_4ASCII: [[u8; 4]; 256] = {
    let mut lut = [[b'A'; 4]; 256];
    let mut i = 0usize;
    while i < 256 {
        lut[i] = [
            TWOBIT_TO_ASCII[i & 3],
            TWOBIT_TO_ASCII[(i >> 2) & 3],
            TWOBIT_TO_ASCII[(i >> 4) & 3],
            TWOBIT_TO_ASCII[(i >> 6) & 3],
        ];
        i += 1;
    }
    lut
};

/// Lookup table mapping ASCII byte -> uppercase normalized ASCII (`A/C/G/T`, else `N`).
pub const ASCII_NORM: [u8; 256] = {
    let mut lut = [b'N'; 256];
    lut[b'A' as usize] = b'A';
    lut[b'a' as usize] = b'A';
    lut[b'C' as usize] = b'C';
    lut[b'c' as usize] = b'C';
    lut[b'G' as usize] = b'G';
    lut[b'g' as usize] = b'G';
    lut[b'T' as usize] = b'T';
    lut[b't' as usize] = b'T';
    lut[b'U' as usize] = b'T';
    lut[b'u' as usize] = b'T';
    lut
};

/// Lookup table mapping ASCII byte -> uppercase complement (`A<->T`, `C<->G`, else `N`).
pub const ASCII_RC_NORM: [u8; 256] = {
    let mut lut = [b'N'; 256];
    lut[b'A' as usize] = b'T';
    lut[b'a' as usize] = b'T';
    lut[b'C' as usize] = b'G';
    lut[b'c' as usize] = b'G';
    lut[b'G' as usize] = b'C';
    lut[b'g' as usize] = b'C';
    lut[b'T' as usize] = b'A';
    lut[b't' as usize] = b'A';
    lut[b'U' as usize] = b'A';
    lut[b'u' as usize] = b'A';
    lut
};

/// Lookup table mapping ASCII byte -> uppercase IUPAC complement (`N` fallback).
pub const ASCII_COMPLEMENT: [u8; 256] = {
    let mut lut = [b'N'; 256];
    lut[b'A' as usize] = b'T';
    lut[b'a' as usize] = b'T';
    lut[b'C' as usize] = b'G';
    lut[b'c' as usize] = b'G';
    lut[b'G' as usize] = b'C';
    lut[b'g' as usize] = b'C';
    lut[b'T' as usize] = b'A';
    lut[b't' as usize] = b'A';
    lut[b'U' as usize] = b'A';
    lut[b'u' as usize] = b'A';
    lut[b'R' as usize] = b'Y';
    lut[b'r' as usize] = b'Y';
    lut[b'Y' as usize] = b'R';
    lut[b'y' as usize] = b'R';
    lut[b'S' as usize] = b'S';
    lut[b's' as usize] = b'S';
    lut[b'W' as usize] = b'W';
    lut[b'w' as usize] = b'W';
    lut[b'K' as usize] = b'M';
    lut[b'k' as usize] = b'M';
    lut[b'M' as usize] = b'K';
    lut[b'm' as usize] = b'K';
    lut[b'B' as usize] = b'V';
    lut[b'b' as usize] = b'V';
    lut[b'V' as usize] = b'B';
    lut[b'v' as usize] = b'B';
    lut[b'D' as usize] = b'H';
    lut[b'd' as usize] = b'H';
    lut[b'H' as usize] = b'D';
    lut[b'h' as usize] = b'D';
    lut
};

/// Lookup table: `0` for clean uppercase `A/C/G/T`, `1` for any other byte.
const NOT_CLEAN_UPPER_ACGT: [u8; 256] = {
    let mut lut = [1u8; 256];
    lut[b'A' as usize] = 0;
    lut[b'C' as usize] = 0;
    lut[b'G' as usize] = 0;
    lut[b'T' as usize] = 0;
    lut
};

#[inline]
pub fn base_to_2bit(b: u8) -> u8 {
    ASCII_TO_2BIT[b as usize]
}

#[inline]
pub const fn decode_base_2bit(v: u8) -> u8 {
    TWOBIT_TO_ASCII[(v & 0x03) as usize]
}

#[inline]
pub fn is_ambiguous(b: u8) -> bool {
    ASCII_TO_2BIT[b as usize] == 0xFF
}

#[inline]
pub fn complement_base(b: u8) -> u8 {
    ASCII_RC_NORM[b as usize]
}

/// Auto-vectorizable 16-byte SIMD check: returns `true` iff every byte is clean uppercase `A/C/G/T`.
#[inline]
pub fn is_clean_upper_acgt(seq: &[u8]) -> bool {
    let mut chunks = seq.chunks_exact(16);
    for ch in &mut chunks {
        let mut ok = true;
        for &b in ch {
            ok &= (b == b'A') | (b == b'C') | (b == b'G') | (b == b'T');
        }
        if !ok {
            return false;
        }
    }
    let mut bad = 0u8;
    for &b in chunks.remainder() {
        bad |= NOT_CLEAN_UPPER_ACGT[b as usize];
    }
    bad == 0
}

/// Fast 16-byte SIMD-friendly reverse-complement of a clean uppercase `A/C/G/T` slice into `out`
/// (`out.len() == seq.len()`). Uses branchless arithmetic (`A(65)<->T(84)` xor `0x15`, `C(67)<->G(71)` xor `0x04`).
#[inline]
pub fn revcomp_clean_upper_acgt_into(seq: &[u8], out: &mut [u8]) {
    debug_assert_eq!(seq.len(), out.len());
    let n = seq.len();
    let mut i = 0usize;
    while i + 16 <= n {
        let src = &seq[n - i - 16..n - i];
        let dst = &mut out[i..i + 16];
        for j in 0..16 {
            let b = src[15 - j];
            // A(0x41) <-> T(0x54): xor 0x15; C(0x43) <-> G(0x47): xor 0x04
            // Note (b & 0x02) != 0 iff b is C(0x43) or G(0x47)!
            let mask = if (b & 0x02) != 0 { 0x04 } else { 0x15 };
            dst[j] = b ^ mask;
        }
        i += 16;
    }
    while i < n {
        out[i] = ASCII_RC_NORM[seq[n - 1 - i] as usize];
        i += 1;
    }
}

/// Append uppercase-normalized sequence (`A/C/G/T/N`) to `dst`. Returns `true` if any `N` was seen.
pub fn append_normalized(seq: &[u8], dst: &mut Vec<u8>) -> bool {
    if is_clean_upper_acgt(seq) {
        dst.extend_from_slice(seq);
        return false;
    }
    let start = dst.len();
    dst.resize(start + seq.len(), 0);
    let out = &mut dst[start..];
    let mut ambig = 0u8;
    for (slot, &b) in out.iter_mut().zip(seq.iter()) {
        let nb = ASCII_NORM[b as usize];
        *slot = nb;
        ambig |= u8::from(nb == b'N');
    }
    ambig != 0
}

/// Append uppercase reverse-complemented (`A/C/G/T/N`) sequence to `dst`. Returns `true` if any `N` was seen.
pub fn append_revcomp_normalized(seq: &[u8], dst: &mut Vec<u8>) -> bool {
    let start = dst.len();
    dst.resize(start + seq.len(), 0);
    let out = &mut dst[start..];
    if is_clean_upper_acgt(seq) {
        revcomp_clean_upper_acgt_into(seq, out);
        return false;
    }
    let mut ambig = 0u8;
    for (slot, &b) in out.iter_mut().zip(seq.iter().rev()) {
        let cb = ASCII_RC_NORM[b as usize];
        *slot = cb;
        ambig |= u8::from(cb == b'N');
    }
    ambig != 0
}

/// Return uppercase reverse complement of `seq`.
pub fn revcomp(seq: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(seq.len());
    append_revcomp_normalized(seq, &mut out);
    out
}

/// Unified UCSC-style chromosome normalization (`1..22, X, Y, M/MT` -> `chr1..chr22, chrX, chrY, chrM`).
pub fn canonical_chrom(raw: &str) -> String {
    let s = raw.trim();
    if s.eq_ignore_ascii_case("MT")
        || s.eq_ignore_ascii_case("chrMT")
        || s.eq_ignore_ascii_case("M")
    {
        return "chrM".to_owned();
    }
    if s.len() >= 3 && s.as_bytes()[..3].eq_ignore_ascii_case(b"chr") {
        let rest = &s[3..];
        if rest.eq_ignore_ascii_case("MT") || rest.eq_ignore_ascii_case("M") {
            return "chrM".to_owned();
        }
        if rest.eq_ignore_ascii_case("X") {
            return "chrX".to_owned();
        }
        if rest.eq_ignore_ascii_case("Y") {
            return "chrY".to_owned();
        }
        return format!("chr{rest}");
    }
    let is_plain_std = matches!(s, "X" | "Y" | "x" | "y")
        || (!s.is_empty() && s.len() <= 2 && s.bytes().all(|b| b.is_ascii_digit()));
    if is_plain_std {
        format!("chr{}", s.to_ascii_uppercase())
    } else {
        s.to_owned()
    }
}

/// Bare Ensembl/Loris canonical chromosome normalization (`chr1` -> `1`, `chrX` -> `X`, `chrM`/`MT` -> `MT`).
/// Ensures strict cross-tool interoperability with `.lann v1` and `.fp_sites.tsv.gz`.
pub fn canonical_chrom_bare(name: &str) -> String {
    let trimmed = name.trim();
    let stripped = if trimmed.len() >= 3 && trimmed.as_bytes()[..3].eq_ignore_ascii_case(b"chr") {
        &trimmed[3..]
    } else {
        trimmed
    };
    if stripped.eq_ignore_ascii_case("M") || stripped.eq_ignore_ascii_case("MT") {
        "MT".to_owned()
    } else if stripped.eq_ignore_ascii_case("X") {
        "X".to_owned()
    } else if stripped.eq_ignore_ascii_case("Y") {
        "Y".to_owned()
    } else {
        stripped.to_owned()
    }
}

/// Pack ASCII DNA into `u64` words (32 bases/word, LSB-first: base `i` in bits `2*i..2*i+2`).
/// Ambiguous bases (`N`) are packed as `0` (`A`); returns `true` if any ambiguous base was seen.
pub fn pack_2bit_words(seq: &[u8], out: &mut Vec<u64>) -> bool {
    out.clear();
    let n_words = seq.len().div_ceil(32);
    out.reserve(n_words);
    let mut has_n = false;
    let mut i = 0usize;
    let n = seq.len();
    while i < n {
        let end = (i + 32).min(n);
        let mut word = 0u64;
        for (j, &b) in seq[i..end].iter().enumerate() {
            let v = ASCII_TO_2BIT[b as usize];
            if v >= 4 {
                has_n = true;
            } else {
                word |= (v as u64) << (2 * j);
            }
        }
        out.push(word);
        i = end;
    }
    has_n
}

/// Read a single 2-bit base (`0..=3`) at 0-based `base_pos` inside a `u64` 2-bit packed slice.
#[inline(always)]
pub fn get_2bit_word_val(words: &[u64], base_pos: usize) -> u8 {
    let w = words[base_pos >> 5];
    ((w >> ((base_pos & 31) * 2)) & 0x03) as u8
}

/// Read an uppercase ASCII base (`A/C/G/T`) at 0-based `base_pos` inside a `u64` 2-bit packed slice.
#[inline(always)]
pub fn get_2bit_word_ascii(words: &[u64], base_pos: usize) -> u8 {
    TWOBIT_TO_ASCII[get_2bit_word_val(words, base_pos) as usize]
}

/// Unpack `len` bases starting at `base_pos` from `u64`-word 2-bit genome into `dst`.
pub fn unpack_2bit_words_into(words: &[u64], base_pos: usize, len: usize, dst: &mut Vec<u8>) {
    dst.clear();
    dst.reserve(len);
    if len == 0 {
        return;
    }
    let mut pos = base_pos;
    let mut rem = len;
    while rem > 0 {
        let wi = pos >> 5;
        let bo = pos & 31;
        let take = rem.min(32 - bo);
        let mut w = words[wi] >> (bo * 2);
        let mut left = take;
        while left >= 4 {
            dst.extend_from_slice(&BYTE_TO_4ASCII[(w & 0xFF) as usize]);
            w >>= 8;
            left -= 4;
        }
        while left > 0 {
            dst.push(TWOBIT_TO_ASCII[(w & 0x03) as usize]);
            w >>= 2;
            left -= 1;
        }
        pos += take;
        rem -= take;
    }
}

/// Read up to 32 bases (`<= 32`) starting at `base_pos` from `words` as an LSB-first `u64`.
#[inline(always)]
pub fn load_2bit_chunk32(words: &[u64], base_pos: usize) -> u64 {
    let wi = base_pos >> 5;
    let bo = base_pos & 31;
    if bo == 0 {
        words[wi]
    } else {
        let shift = bo * 2;
        let lo = words[wi] >> shift;
        let hi = words.get(wi + 1).copied().unwrap_or(0) << (64 - shift);
        lo | hi
    }
}

/// Count exact 2-bit mismatches between packed query `q_words` (`q_len` bases) and `ref_words`
/// starting at `ref_base_pos` using 64-bit XOR + `popcnt` (32 bases/step), returning
/// `(mismatches, first_mm_pos, last_mm_pos)` in `0..q_len` and early-exiting once `> max_mm`.
#[inline]
pub fn count_mismatches_2bit_xor_bounds(
    q_words: &[u64],
    q_len: usize,
    ref_words: &[u64],
    ref_base_pos: usize,
    max_mm: u32,
) -> (u32, usize, usize) {
    const EVEN_MASK: u64 = 0x5555_5555_5555_5555;
    let mut mm = 0u32;
    let mut first_mm = usize::MAX;
    let mut last_mm = 0usize;
    let mut rem = q_len;
    let mut rpos = ref_base_pos;
    let mut q_base = 0usize;
    for &qw in q_words {
        if rem == 0 {
            break;
        }
        let rw = load_2bit_chunk32(ref_words, rpos);
        let mut diff = qw ^ rw;
        if rem < 32 {
            let mask = (1u64 << (rem * 2)) - 1;
            diff &= mask;
            rem = 0;
        } else {
            rem -= 32;
            rpos += 32;
        }
        let mm_bits = (diff | (diff >> 1)) & EVEN_MASK;
        if mm_bits != 0 {
            let c = mm_bits.count_ones();
            if mm == 0 {
                first_mm = q_base + ((mm_bits.trailing_zeros() as usize) >> 1);
            }
            last_mm = q_base + (31 - ((mm_bits.leading_zeros() as usize) >> 1));
            mm += c;
            if mm > max_mm {
                return (mm, first_mm, last_mm);
            }
        }
        q_base += 32;
    }
    (mm, first_mm, last_mm)
}

/// Count exact 2-bit mismatches between packed query `q_words` and `ref_words`, early-exiting past `max_mm`.
#[inline]
pub fn count_mismatches_2bit_xor(
    q_words: &[u64],
    q_len: usize,
    ref_words: &[u64],
    ref_base_pos: usize,
    max_mm: u32,
) -> u32 {
    count_mismatches_2bit_xor_bounds(q_words, q_len, ref_words, ref_base_pos, max_mm).0
}

#[inline]
fn safe_2bit(b: u8) -> u8 {
    let v = ASCII_TO_2BIT[b as usize];
    if v == 0xFF { 0 } else { v }
}

/// Pack ASCII DNA into 2-bit bytes (4 bases/byte, LSB-first), appending to `dst`.
/// Returns the starting 0-based base offset in `dst`.
pub fn pack_2bit_bytes_append(seq: &[u8], dst: &mut Vec<u8>) -> u64 {
    let start_base = (dst.len() as u64) * 4;
    dst.reserve(seq.len().div_ceil(4));
    let mut i = 0usize;
    let n = seq.len();
    while i + 4 <= n {
        let b0 = safe_2bit(seq[i]);
        let b1 = safe_2bit(seq[i + 1]);
        let b2 = safe_2bit(seq[i + 2]);
        let b3 = safe_2bit(seq[i + 3]);
        dst.push(b0 | (b1 << 2) | (b2 << 4) | (b3 << 6));
        i += 4;
    }
    if i < n {
        let mut byte = 0u8;
        let mut shift = 0u32;
        while i < n {
            byte |= safe_2bit(seq[i]) << shift;
            shift += 2;
            i += 1;
        }
        dst.push(byte);
    }
    start_base
}

/// Read a single 2-bit base (`0..=3`) at `base_offset` inside a byte-packed 2-bit slice.
#[inline]
pub fn get_2bit_byte_val(packed: &[u8], base_offset: u64) -> u8 {
    let byte = packed[(base_offset >> 2) as usize];
    (byte >> ((base_offset & 3) * 2)) & 0x03
}

/// Read a single uppercase ASCII base (`A/C/G/T`) at `base_offset` inside a byte-packed 2-bit slice.
#[inline]
pub fn get_2bit_byte_ascii(packed: &[u8], base_offset: u64) -> u8 {
    TWOBIT_TO_ASCII[get_2bit_byte_val(packed, base_offset) as usize]
}

/// Unpack `dst.len()` bases starting at `base_offset` from a byte-packed 2-bit slice directly
/// into `dst` (32-base unrolled fast path).
pub fn unpack_2bit_into(packed: &[u8], base_offset: u64, dst: &mut [u8]) {
    let len = dst.len();
    if len == 0 {
        return;
    }
    let mut pos = base_offset;
    let mut wi = 0usize;
    while wi < len && (pos & 3) != 0 {
        dst[wi] = get_2bit_byte_ascii(packed, pos);
        pos += 1;
        wi += 1;
    }
    let mut byte_idx = (pos >> 2) as usize;
    while wi + 32 <= len {
        let p = &packed[byte_idx..byte_idx + 8];
        let o = &mut dst[wi..wi + 32];
        o[0..4].copy_from_slice(&BYTE_TO_4ASCII[p[0] as usize]);
        o[4..8].copy_from_slice(&BYTE_TO_4ASCII[p[1] as usize]);
        o[8..12].copy_from_slice(&BYTE_TO_4ASCII[p[2] as usize]);
        o[12..16].copy_from_slice(&BYTE_TO_4ASCII[p[3] as usize]);
        o[16..20].copy_from_slice(&BYTE_TO_4ASCII[p[4] as usize]);
        o[20..24].copy_from_slice(&BYTE_TO_4ASCII[p[5] as usize]);
        o[24..28].copy_from_slice(&BYTE_TO_4ASCII[p[6] as usize]);
        o[28..32].copy_from_slice(&BYTE_TO_4ASCII[p[7] as usize]);
        byte_idx += 8;
        wi += 32;
    }
    while wi + 4 <= len {
        let quad = BYTE_TO_4ASCII[packed[byte_idx] as usize];
        dst[wi..wi + 4].copy_from_slice(&quad);
        byte_idx += 1;
        wi += 4;
    }
    if wi < len {
        let quad = BYTE_TO_4ASCII[packed[byte_idx] as usize];
        let rem = len - wi;
        dst[wi..len].copy_from_slice(&quad[..rem]);
    }
}

/// Unpack `len` bases starting at `base_offset` from a byte-packed 2-bit slice into `dst`.
pub fn unpack_2bit_bytes_into(packed: &[u8], base_offset: u64, len: usize, dst: &mut Vec<u8>) {
    dst.clear();
    if len == 0 {
        return;
    }
    dst.resize(len, 0);
    unpack_2bit_into(packed, base_offset, dst.as_mut_slice());
}

/// Deterministic SplitMix64 finalizer for uniform bit diffusion.
#[inline(always)]
pub const fn mix64(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^ (x >> 31)
}

/// Returns `true` if `hash_bits >= 2 * k`, making the k-mer mixer strictly bijective (zero collisions).
#[inline(always)]
pub const fn is_bijective_hash(k: usize, hash_bits: u32) -> bool {
    (2 * k) as u32 <= hash_bits && hash_bits <= 64
}

/// Invertible 34-bit mixer (`k = 17` bijective, zero collisions).
#[inline(always)]
pub const fn mix_bits_34(mut x: u64) -> u64 {
    const MASK: u64 = (1u64 << 34) - 1;
    x &= MASK;
    x ^= x >> 17;
    x = x.wrapping_mul(0x3C79_AC49_2BA7_B653) & MASK;
    x ^= x >> 13;
    x = x.wrapping_mul(0x1C69_B3F7_4AC4_AE35) & MASK;
    x ^= x >> 17;
    x
}

/// Invertible 38-bit mixer (`k = 19` bijective, zero collisions).
#[inline(always)]
pub const fn mix_bits_38(mut x: u64) -> u64 {
    const MASK: u64 = (1u64 << 38) - 1;
    x &= MASK;
    x ^= x >> 19;
    x = x.wrapping_mul(0x3C79_AC49_2BA7_B653) & MASK;
    x ^= x >> 15;
    x = x.wrapping_mul(0x1C69_B3F7_4AC4_AE35) & MASK;
    x ^= x >> 19;
    x
}

/// Invertible 42-bit mixer (`k = 21` bijective, zero collisions).
#[inline(always)]
pub const fn mix_bits_42(mut x: u64) -> u64 {
    const MASK: u64 = (1u64 << 42) - 1;
    x &= MASK;
    x ^= x >> 21;
    x = x.wrapping_mul(0x3C79_AC49_2BA7_B653) & MASK;
    x ^= x >> 17;
    x = x.wrapping_mul(0x1C69_B3F7_4AC4_AE35) & MASK;
    x ^= x >> 21;
    x
}

/// Invertible 54-bit mixer (`k <= 27` bijective, zero collisions; Langur default).
#[inline(always)]
pub const fn mix_bits_54(mut x: u64) -> u64 {
    const MASK: u64 = (1u64 << 54) - 1;
    x &= MASK;
    x ^= x >> 27;
    x = x.wrapping_mul(0x3C79_AC49_2BA7_B653) & MASK;
    x ^= x >> 23;
    x = x.wrapping_mul(0x1C69_B3F7_4AC4_AE35) & MASK;
    x ^= x >> 27;
    x
}

#[inline(always)]
const fn mix_bits_hoisted(mut x: u64, mask: u64, s1: u32, s2: u32) -> u64 {
    x ^= x >> s1;
    x = x.wrapping_mul(0x3C79_AC49_2BA7_B653) & mask;
    x ^= x >> s2;
    x = x.wrapping_mul(0x1C69_B3F7_4AC4_AE35) & mask;
    x ^= x >> s1;
    x
}

/// Fast invertible bit-mixer mapping a canonical k-mer into `hash_bits` (`16..=64`) bits.
#[inline(always)]
pub const fn hash_kmer(canon: u64, hash_bits: u32) -> u64 {
    if hash_bits == 34 {
        mix_bits_34(canon)
    } else if hash_bits == 38 {
        mix_bits_38(canon)
    } else if hash_bits == 42 {
        mix_bits_42(canon)
    } else if hash_bits == 54 {
        mix_bits_54(canon)
    } else {
        let mask = if hash_bits >= 64 {
            u64::MAX
        } else {
            (1u64 << hash_bits) - 1
        };
        let s1 = hash_bits / 2;
        let s2 = if s1 > 4 { s1 - 4 } else { 1 };
        mix_bits_hoisted(canon & mask, mask, s1, s2)
    }
}

/// Hash a canonical k-mer using the bijective mixer when `2 * k <= hash_bits`, falling back
/// to full 64-bit [`mix64`] truncation when `2 * k > hash_bits`.
#[inline(always)]
pub const fn hash_kmer_checked(canon: u64, k: usize, hash_bits: u32) -> u64 {
    if is_bijective_hash(k, hash_bits) {
        hash_kmer(canon, hash_bits)
    } else {
        let mask = if hash_bits >= 64 {
            u64::MAX
        } else {
            (1u64 << hash_bits) - 1
        };
        mix64(canon) & mask
    }
}

/// One extracted canonical minimizer with its hash, 0-based position in the source sequence, and strand.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub struct Minimizer {
    pub hash: u64,
    pub pos: u32,
    pub is_rc: bool,
}

/// Pack `(hash <= 48 bits, local_idx < 32768, is_rc)` so `u64::min` implements exact
/// `(hash ASC, pos DESC)` rightmost tie-breaking.
#[inline(always)]
fn pack_min_key(hash: u64, pos: u32, is_rc: bool) -> u64 {
    debug_assert!(pos < 32768);
    (hash << 16) | (((32767 - pos) as u64) << 1) | (is_rc as u64)
}

#[inline(always)]
fn compress_2bit_per_byte(x: u64) -> u64 {
    let x1 = (x | (x >> 6)) & 0x000F_000F_000F_000F;
    let x2 = (x1 | (x1 >> 12)) & 0x0000_00FF_0000_00FF;
    (x2 | (x2 >> 24)) & 0xFFFF
}

/// Decode 8 clean ASCII DNA bytes (`A/C/G/T`, upper or lowercase) in parallel via SWAR into:
/// - `p8`: MSB-first packed 16-bit forward bases `(c0<<14) | ... | c7`
/// - `r8`: LSB-first packed 16-bit complement bases `(3^c0) | ... | ((3^c7)<<14)`
#[inline(always)]
fn decode_8_swar(chunk: &[u8; 8]) -> (u64, u64) {
    let raw_le = u64::from_le_bytes(*chunk);
    let raw_be = u64::from_be_bytes(*chunk);
    let v_be = (raw_be >> 1) & 0x0303_0303_0303_0303;
    let code_be = v_be ^ ((v_be >> 1) & 0x0101_0101_0101_0101);
    let p8 = compress_2bit_per_byte(code_be);

    let v_le = (raw_le >> 1) & 0x0303_0303_0303_0303;
    let code_le = v_le ^ ((v_le >> 1) & 0x0101_0101_0101_0101);
    let comp_le = code_le ^ 0x0303_0303_0303_0303;
    let r8 = compress_2bit_per_byte(comp_le);
    (p8, r8)
}

/// Macro-inlined 8-wide rolling minimizer block step (zero `[u64; 8]` ABI boundary).
macro_rules! step_8_wide_w8 {
    (
        $fwd:expr,
        $rc:expr,
        $ch:expr,
        $idx:expr,
        $base_offset:expr,
        $kmer_mask:expr,
        $rc_shift2:expr,
        $hash_bits_const:expr,
        $hash_mask:expr,
        $s1:expr,
        $s2:expr,
        $ring:expr,
        $cur_min:expr,
        $last_emitted_pos:expr,
        $emit:expr
    ) => {{
        let (p8, r8) = decode_8_swar($ch);
        let fw = ($fwd << 16) | p8;
        let rw = $rc | (r8 << $rc_shift2);
        $fwd = fw & $kmer_mask;
        $rc = (rw >> 16) & $kmer_mask;

        macro_rules! lane {
            ($f_shift:expr, $r_shift:expr, $j:expr) => {{
                let fi = (fw >> $f_shift) & $kmer_mask;
                let ri = (rw >> $r_shift) & $kmer_mask;
                let is_rc = ri < fi;
                let canon = if is_rc { ri } else { fi };
                let h = if $hash_bits_const == 34 {
                    mix_bits_34(canon)
                } else if $hash_bits_const == 38 {
                    mix_bits_38(canon)
                } else if $hash_bits_const == 42 {
                    mix_bits_42(canon)
                } else {
                    mix_bits_hoisted(canon & $hash_mask, $hash_mask, $s1, $s2)
                };
                let pos_j = $idx + $j;
                let slot = pos_j & 7;
                let evicted = $ring[slot];
                let new_k = pack_min_key(h, pos_j as u32, is_rc);
                $ring[slot] = new_k;
                if evicted == $cur_min {
                    $cur_min = ($ring[0].min($ring[1]))
                        .min($ring[2].min($ring[3]))
                        .min(($ring[4].min($ring[5])).min($ring[6].min($ring[7])));
                } else if new_k < $cur_min {
                    $cur_min = new_k;
                }
                if pos_j >= 7 {
                    let min_k = $cur_min;
                    let best_local = 32767 - ((min_k >> 1) & 32767) as u32;
                    let abs_pos = $base_offset + best_local;
                    if abs_pos != $last_emitted_pos {
                        $last_emitted_pos = abs_pos;
                        $emit(Minimizer {
                            hash: min_k >> 16,
                            pos: abs_pos,
                            is_rc: (min_k & 1) != 0,
                        });
                    }
                }
            }};
        }

        lane!(14, 2, 0);
        lane!(12, 4, 1);
        lane!(10, 6, 2);
        lane!(8, 8, 3);
        lane!(6, 10, 4);
        lane!(4, 12, 5);
        lane!(2, 14, 6);
        lane!(0, 16, 7);
    }};
}

/// Stream all unique canonical minimizers `(hash, pos, is_rc)` from `seq` into `f`, breaking at `N`.
///
/// - `w == 8, k <= 24, hash_bits <= 48`: const-specialized macro-inlined **8-wide SWAR fast path**
///   (with overlapping 30,000-bp chunking for chromosome-scale runs).
/// - `w <= 60, k <= 24`: zero-allocation 8-wide SWAR k-mer decoder + 64-slot stack monotonic deque.
/// - All other `(k, w)`: exact O(n) monotonic-deque fallback.
pub fn for_each_minimizer(
    seq: &[u8],
    k: usize,
    w: usize,
    hash_bits: u32,
    mut f: impl FnMut(Minimizer),
) {
    debug_assert!((5..=27).contains(&k) && k % 2 == 1, "k must be odd in 5..=27");
    debug_assert!(w >= 1);
    if seq.len() < k {
        return;
    }

    let mut start = 0usize;
    let n = seq.len();
    while start < n {
        while start < n && is_ambiguous(seq[start]) {
            start += 1;
        }
        let mut end = start;
        while end < n && !is_ambiguous(seq[end]) {
            end += 1;
        }
        if end - start >= k {
            let sub = &seq[start..end];
            if w == 8 && k <= 24 && hash_bits <= 48 && sub.len() >= k + 7 {
                if sub.len() <= 30_000 {
                    dispatch_clean_w8_swar(sub, start as u32, k, hash_bits, &mut f);
                } else {
                    const CHUNK_LEN: usize = 30_000;
                    let overlap = k + 7 - 1;
                    let step = CHUNK_LEN - overlap;
                    let mut off = 0usize;
                    let mut last_abs = u32::MAX;
                    while off < sub.len() {
                        let c_end = (off + CHUNK_LEN).min(sub.len());
                        let chunk = &sub[off..c_end];
                        if chunk.len() >= k + 7 {
                            dispatch_clean_w8_swar(
                                chunk,
                                (start + off) as u32,
                                k,
                                hash_bits,
                                &mut |m| {
                                    if m.pos != last_abs {
                                        last_abs = m.pos;
                                        f(m);
                                    }
                                },
                            );
                        }
                        if c_end == sub.len() {
                            break;
                        }
                        off += step;
                    }
                }
            } else if w <= 60 && k <= 24 {
                extract_swar_ring_deque(sub, start as u32, k, w, hash_bits, &mut f);
            } else {
                extract_clean_deque(sub, start as u32, k, w, hash_bits, &mut f);
            }
        }
        start = end;
    }
}

/// Collect canonical minimizers from `seq` into `dst` (clearing `dst` first).
pub fn extract_minimizers_into(
    seq: &[u8],
    k: usize,
    w: usize,
    hash_bits: u32,
    dst: &mut Vec<Minimizer>,
) {
    dst.clear();
    for_each_minimizer(seq, k, w, hash_bits, |m| dst.push(m));
}

#[inline]
fn dispatch_clean_w8_swar(
    seq: &[u8],
    base_offset: u32,
    k: usize,
    hash_bits: u32,
    f: &mut impl FnMut(Minimizer),
) {
    match (hash_bits, k) {
        (38, 19) => extract_clean_w8_swar_const::<38, 19>(seq, base_offset, k, hash_bits, f),
        (34, 17) => extract_clean_w8_swar_const::<34, 17>(seq, base_offset, k, hash_bits, f),
        (38, 17) => extract_clean_w8_swar_const::<38, 17>(seq, base_offset, k, hash_bits, f),
        (42, 21) => extract_clean_w8_swar_const::<42, 21>(seq, base_offset, k, hash_bits, f),
        (42, 19) => extract_clean_w8_swar_const::<42, 19>(seq, base_offset, k, hash_bits, f),
        _ => extract_clean_w8_swar_const::<0, 0>(seq, base_offset, k, hash_bits, f),
    }
}

fn extract_clean_w8_swar_const<const HASH_BITS: u32, const K: usize>(
    seq: &[u8],
    base_offset: u32,
    k_rt: usize,
    hash_bits_rt: u32,
    f: &mut impl FnMut(Minimizer),
) {
    let k = if K != 0 { K } else { k_rt };
    let hash_bits = if HASH_BITS != 0 {
        HASH_BITS
    } else {
        hash_bits_rt
    };
    let n_kmers = seq.len() - k + 1;
    let kmer_mask = (1u64 << (2 * k)) - 1;
    let rc_shift = (2 * (k - 1)) as u32;
    let rc_shift2 = (2 * k) as u32;
    let hash_mask = (1u64 << hash_bits) - 1;
    let s1 = hash_bits / 2;
    let s2 = (hash_bits / 2).saturating_sub(4).max(1);

    let mut fwd = 0u64;
    let mut rc = 0u64;
    for &b in &seq[..k - 1] {
        let c = ASCII_TO_2BIT[b as usize] as u64;
        fwd = (fwd << 2) | c;
        rc = (rc >> 2) | ((3 ^ c) << rc_shift);
    }

    let mut ring = [u64::MAX; 8];
    let mut cur_min = u64::MAX;
    let mut last_emitted_pos = u32::MAX;
    let mut idx = 0usize;

    while idx + 8 <= n_kmers {
        let ch: &[u8; 8] = seq[idx + k - 1..idx + k + 7]
            .try_into()
            .expect("8-byte slice");
        step_8_wide_w8!(
            fwd,
            rc,
            ch,
            idx,
            base_offset,
            kmer_mask,
            rc_shift2,
            HASH_BITS,
            hash_mask,
            s1,
            s2,
            ring,
            cur_min,
            last_emitted_pos,
            f
        );
        idx += 8;
    }

    while idx < n_kmers {
        let c = ASCII_TO_2BIT[seq[idx + k - 1] as usize] as u64;
        fwd = ((fwd << 2) | c) & kmer_mask;
        rc = (rc >> 2) | ((3 ^ c) << rc_shift);
        let is_rc = rc < fwd;
        let canon = if is_rc { rc } else { fwd };
        let h = if HASH_BITS == 34 {
            mix_bits_34(canon)
        } else if HASH_BITS == 38 {
            mix_bits_38(canon)
        } else if HASH_BITS == 42 {
            mix_bits_42(canon)
        } else {
            mix_bits_hoisted(canon & hash_mask, hash_mask, s1, s2)
        };
        let slot = idx & 7;
        let evicted = ring[slot];
        let new_k = pack_min_key(h, idx as u32, is_rc);
        ring[slot] = new_k;
        if evicted == cur_min {
            cur_min = (ring[0].min(ring[1]))
                .min(ring[2].min(ring[3]))
                .min((ring[4].min(ring[5])).min(ring[6].min(ring[7])));
        } else if new_k < cur_min {
            cur_min = new_k;
        }
        if idx >= 7 {
            let min_k = cur_min;
            let best_local = 32767 - ((min_k >> 1) & 32767) as u32;
            let abs_pos = base_offset + best_local;
            if abs_pos != last_emitted_pos {
                last_emitted_pos = abs_pos;
                f(Minimizer {
                    hash: min_k >> 16,
                    pos: abs_pos,
                    is_rc: (min_k & 1) != 0,
                });
            }
        }
        idx += 1;
    }
}

/// Zero-allocation 8-base SWAR k-mer decoder feeding a 64-slot stack monotonic ring deque for `w <= 60`.
fn extract_swar_ring_deque(
    sub: &[u8],
    base_offset: u32,
    k: usize,
    w: usize,
    hash_bits: u32,
    f: &mut impl FnMut(Minimizer),
) {
    const RING_MASK: usize = 63;
    let mut ring = [(0u64, 0u32, false); 64];
    let mut head = 0usize;
    let mut tail = 0usize;

    let kmer_mask = (1u64 << (2 * k)) - 1;
    let rc_shift = 2 * (k - 1);
    let rc_shift2 = 2 * k;
    let mut fwd = 0u64;
    let mut rc = 0u64;

    for &b in &sub[..k - 1] {
        let c = ASCII_TO_2BIT[b as usize] as u64;
        fwd = (fwd << 2) | c;
        rc = (rc >> 2) | ((3 ^ c) << rc_shift);
    }

    let num_kmers = sub.len() - k + 1;
    let w_u32 = w as u32;
    let mut last_emitted_pos = u32::MAX;
    let mut push_kmer = |h: u64, kpos: u32, is_rc: bool| {
        while head != tail {
            let back_idx = tail.wrapping_sub(1) & RING_MASK;
            if ring[back_idx].0 >= h {
                tail = back_idx;
            } else {
                break;
            }
        }
        ring[tail] = (h, kpos, is_rc);
        tail = (tail + 1) & RING_MASK;

        let min_valid_pos = kpos.saturating_sub(w_u32 - 1);
        while head != tail && ring[head].1 < min_valid_pos {
            head = (head + 1) & RING_MASK;
        }
        if (kpos as usize) + 1 >= w || (kpos as usize) + 1 == num_kmers {
            let (mh, mp, mrc) = ring[head];
            let abs_pos = base_offset + mp;
            if abs_pos != last_emitted_pos {
                last_emitted_pos = abs_pos;
                f(Minimizer {
                    hash: mh,
                    pos: abs_pos,
                    is_rc: mrc,
                });
            }
        }
    };

    let mut global_k = 0usize;
    while global_k + 8 <= num_kmers {
        let ch: &[u8; 8] = sub[global_k + k - 1..global_k + k + 7]
            .try_into()
            .expect("8-byte slice");
        let (p8, r8) = decode_8_swar(ch);
        let fw = (fwd << 16) | p8;
        let rw = rc | (r8 << rc_shift2);
        fwd = fw & kmer_mask;
        rc = (rw >> 16) & kmer_mask;

        const SHIFTS: [(u32, u32, usize); 8] = [
            (14, 2, 0),
            (12, 4, 1),
            (10, 6, 2),
            (8, 8, 3),
            (6, 10, 4),
            (4, 12, 5),
            (2, 14, 6),
            (0, 16, 7),
        ];
        for (fs, rs, j) in SHIFTS {
            let fi = (fw >> fs) & kmer_mask;
            let ri = (rw >> rs) & kmer_mask;
            let is_rc = ri < fi;
            let canon = if is_rc { ri } else { fi };
            let h = hash_kmer(canon, hash_bits);
            push_kmer(h, (global_k + j) as u32, is_rc);
        }
        global_k += 8;
    }
    while global_k < num_kmers {
        let c = ASCII_TO_2BIT[sub[global_k + k - 1] as usize] as u64;
        fwd = ((fwd << 2) | c) & kmer_mask;
        rc = (rc >> 2) | ((3 ^ c) << rc_shift);
        let is_rc = rc < fwd;
        let canon = if is_rc { rc } else { fwd };
        let h = hash_kmer(canon, hash_bits);
        push_kmer(h, global_k as u32, is_rc);
        global_k += 1;
    }
}

/// Exact O(n) monotonic-deque minimizer extraction on an unambiguous ACGT segment.
fn extract_clean_deque(
    seq: &[u8],
    base_offset: u32,
    k: usize,
    w: usize,
    hash_bits: u32,
    f: &mut impl FnMut(Minimizer),
) {
    let n_kmers = seq.len() - k + 1;
    let kmer_mask = (1u64 << (2 * k)) - 1;
    let rc_shift = (2 * (k - 1)) as u32;

    let mut fwd = 0u64;
    let mut rc = 0u64;
    for &b in &seq[..k - 1] {
        let c = ASCII_TO_2BIT[b as usize] as u64;
        fwd = (fwd << 2) | c;
        rc = (rc >> 2) | ((3 ^ c) << rc_shift);
    }

    let mut dq: VecDeque<Minimizer> = VecDeque::with_capacity(w + 1);
    let mut last_emitted_pos = u32::MAX;

    for i in 0..n_kmers {
        let c = ASCII_TO_2BIT[seq[i + k - 1] as usize] as u64;
        fwd = ((fwd << 2) | c) & kmer_mask;
        rc = (rc >> 2) | ((3 ^ c) << rc_shift);
        let is_rc = rc < fwd;
        let canon = if is_rc { rc } else { fwd };
        let h = hash_kmer(canon, hash_bits);
        let cur = Minimizer {
            hash: h,
            pos: base_offset + i as u32,
            is_rc,
        };
        while let Some(back) = dq.back() {
            if back.hash >= cur.hash {
                dq.pop_back();
            } else {
                break;
            }
        }
        dq.push_back(cur);

        let win_min_pos = base_offset + (i + 1).saturating_sub(w) as u32;
        while let Some(front) = dq.front() {
            if front.pos < win_min_pos {
                dq.pop_front();
            } else {
                break;
            }
        }

        if i + 1 >= w || (n_kmers < w && i + 1 == n_kmers) {
            if let Some(&best) = dq.front() {
                if best.pos != last_emitted_pos {
                    last_emitted_pos = best.pos;
                    f(best);
                }
            }
        }
    }
}

/// Reference monotonic-deque minimizer extraction across arbitrary ASCII sequences (for parity tests).
pub fn for_each_minimizer_deque(
    seq: &[u8],
    k: usize,
    w: usize,
    hash_bits: u32,
    mut f: impl FnMut(Minimizer),
) {
    if seq.len() < k {
        return;
    }
    let mut start = 0usize;
    let n = seq.len();
    while start < n {
        while start < n && is_ambiguous(seq[start]) {
            start += 1;
        }
        let mut end = start;
        while end < n && !is_ambiguous(seq[end]) {
            end += 1;
        }
        if end - start >= k {
            extract_clean_deque(&seq[start..end], start as u32, k, w, hash_bits, &mut f);
        }
        start = end;
    }
}

/// Stream hash-subsampled canonical `k`-mers (`(mix64(canon) & stride_mask) == 0`) from `seq`.
/// Resets cleanly on any non-ACGT base (`N`).
#[inline]
pub fn for_each_sampled_canonical_kmer(
    seq: &[u8],
    k: usize,
    stride_mask: u64,
    mut f: impl FnMut(u64),
) {
    if seq.len() < k || k == 0 || k > 25 {
        return;
    }
    let k_mask: u64 = (1u64 << (2 * k)) - 1;
    let rc_shift = 2 * (k - 1);
    let mut fwd = 0u64;
    let mut rc = 0u64;
    let mut valid = 0usize;
    for &b in seq {
        let code = ASCII_TO_2BIT[b as usize];
        if code >= 4 {
            fwd = 0;
            rc = 0;
            valid = 0;
            continue;
        }
        let c = code as u64;
        fwd = ((fwd << 2) | c) & k_mask;
        rc = (rc >> 2) | ((c ^ 3) << rc_shift);
        valid += 1;
        if valid >= k {
            let canon = fwd.min(rc);
            if (mix64(canon) & stride_mask) == 0 {
                f(canon);
            }
        }
    }
}

/// Complexity filter for canonical 2-bit k-mers (`15..=25`) rejecting poly-A/T/G/C tails,
/// homopolymers (`>= 7 bp`), low-diversity (`<= 2` bases), and pure/near-pure dinucleotide
/// repeats while retaining AT-rich microbial CDS.
#[inline]
pub fn is_informative_kmer(kmer: u64, k: usize) -> bool {
    if !(15..=25).contains(&k) {
        return false;
    }
    let mut base_cnt = [0u32; 4];
    let mut max_run = 0u32;
    let mut cur_run = 0u32;
    let mut prev_b = 4u8;
    let mut prev2_b = 4u8;
    let mut period2_matches = 0u32;
    let mut trimer_mask = 0u64;
    for i in 0..k {
        let b = ((kmer >> (2 * i)) & 0x03) as u8;
        base_cnt[b as usize] += 1;
        if b == prev_b {
            cur_run += 1;
        } else {
            cur_run = 1;
        }
        if i >= 2 && b == prev2_b {
            period2_matches += 1;
        }
        prev2_b = prev_b;
        prev_b = b;
        if cur_run > max_run {
            max_run = cur_run;
        }
        if i + 3 <= k {
            trimer_mask |= 1u64 << (((kmer >> (2 * i)) & 0x3F) as u32);
        }
    }
    if max_run >= 7 || period2_matches >= ((k * 3) / 4) as u32 {
        return false;
    }
    let max_single = ((k * 3) / 5) as u32;
    let mut distinct = 0u32;
    for &c in &base_cnt {
        if c > max_single {
            return false;
        }
        if c > 0 {
            distinct += 1;
        }
    }
    distinct >= 3 && trimer_mask.count_ones() >= if k >= 21 { 9 } else { 7 }
}

/// Measure longest homopolymer run length intersecting or immediately adjacent to `pos` in `seq`.
pub fn homopolymer_run_at(seq: &[u8], pos: usize) -> u32 {
    if pos >= seq.len() {
        return 0;
    }
    let check_run = |idx: usize| -> u32 {
        let b = ASCII_NORM[seq[idx] as usize];
        if b == b'N' {
            return 0;
        }
        let mut l = idx;
        while l > 0 && ASCII_NORM[seq[l - 1] as usize] == b {
            l -= 1;
        }
        let mut r = idx + 1;
        while r < seq.len() && ASCII_NORM[seq[r] as usize] == b {
            r += 1;
        }
        (r - l) as u32
    };
    let mut best = check_run(pos);
    if pos + 1 < seq.len() {
        best = best.max(check_run(pos + 1));
    }
    if pos > 0 {
        best = best.max(check_run(pos - 1));
    }
    best
}

/// Stream canonical minimizers directly from a 2-bit packed `u64` contig slice (skipping `n_runs`
/// `[start, end)` intervals in 0-based contig coordinates) without unpacking to ASCII.
#[allow(clippy::too_many_arguments)]
pub fn for_each_minimizer_2bit(
    words: &[u64],
    chrom_global_off: u32,
    chrom_len: u32,
    n_runs: &[(u32, u32)],
    k: usize,
    w: usize,
    hash_bits: u32,
    mut f: impl FnMut(Minimizer),
) {
    if (chrom_len as usize) < k || k == 0 || k > 31 || w == 0 {
        return;
    }
    let mut deque: VecDeque<(u64, u32, bool)> = VecDeque::with_capacity(w + 2);
    let kmer_mask = (1u64 << (2 * k)) - 1;
    let rc_shift = 2 * (k - 1);

    let mut seg_start = 0u32;
    let mut run_idx = 0usize;
    while seg_start < chrom_len {
        let seg_end = if run_idx < n_runs.len() {
            let (ns, ne) = n_runs[run_idx];
            if ns <= seg_start {
                seg_start = ne.max(seg_start);
                run_idx += 1;
                continue;
            }
            ns.min(chrom_len)
        } else {
            chrom_len
        };

        if seg_end >= seg_start + (k as u32) {
            deque.clear();
            let mut fwd = 0u64;
            let mut rc = 0u64;
            let mut last_emitted_pos = u32::MAX;
            let seg_len = (seg_end - seg_start) as usize;
            let abs_base = (chrom_global_off + seg_start) as usize;

            for i in 0..seg_len {
                let c = get_2bit_word_val(words, abs_base + i) as u64;
                fwd = ((fwd << 2) | c) & kmer_mask;
                rc = (rc >> 2) | ((3 ^ c) << rc_shift);
                if i + 1 < k {
                    continue;
                }
                let kpos = (i + 1 - k) as u32;
                let is_rc = rc < fwd;
                let canon = if is_rc { rc } else { fwd };
                let h = hash_kmer(canon, hash_bits);

                while let Some(&(bh, _, _)) = deque.back() {
                    if bh >= h {
                        deque.pop_back();
                    } else {
                        break;
                    }
                }
                deque.push_back((h, kpos, is_rc));

                let min_valid_pos = kpos.saturating_sub((w - 1) as u32);
                while let Some(&(_, fp, _)) = deque.front() {
                    if fp < min_valid_pos {
                        deque.pop_front();
                    } else {
                        break;
                    }
                }

                if (kpos as usize) + 1 >= w || (i + 1 == seg_len) {
                    if let Some(&(mh, mp, mrc)) = deque.front() {
                        let local_pos = seg_start + mp;
                        if local_pos != last_emitted_pos {
                            last_emitted_pos = local_pos;
                            f(Minimizer {
                                hash: mh,
                                pos: local_pos,
                                is_rc: mrc,
                            });
                        }
                    }
                }
            }
        }
        seg_start = if run_idx < n_runs.len() {
            let ne = n_runs[run_idx].1;
            run_idx += 1;
            ne
        } else {
            chrom_len
        };
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn synth_dna(len: usize, seed: u64) -> Vec<u8> {
        let bases = *b"ACGT";
        let mut st = seed;
        (0..len)
            .map(|_| {
                st = mix64(st);
                bases[(st & 3) as usize]
            })
            .collect()
    }

    #[test]
    fn test_canonical_chrom_ucsc_and_bare() {
        assert_eq!(canonical_chrom("1"), "chr1");
        assert_eq!(canonical_chrom("CHR1"), "chr1");
        assert_eq!(canonical_chrom("x"), "chrX");
        assert_eq!(canonical_chrom("MT"), "chrM");
        assert_eq!(canonical_chrom("chrMT"), "chrM");
        assert_eq!(canonical_chrom("chrUn_gl000220"), "chrUn_gl000220");

        assert_eq!(canonical_chrom_bare("chr1"), "1");
        assert_eq!(canonical_chrom_bare("chrX"), "X");
        assert_eq!(canonical_chrom_bare("chrM"), "MT");
        assert_eq!(canonical_chrom_bare("MT"), "MT");
    }

    #[test]
    fn test_2bit_words_pack_unpack_and_xor_mismatch_bounds() {
        let seq = synth_dna(200, 0x1234_5678_9ABC_DEF0);
        let mut ref_words = Vec::new();
        assert!(!pack_2bit_words(&seq, &mut ref_words));

        let mut unpacked = Vec::new();
        unpack_2bit_words_into(&ref_words, 17, 130, &mut unpacked);
        assert_eq!(&unpacked[..], &seq[17..147]);

        let mut q = seq[23..123].to_vec();
        q[5] = if q[5] == b'A' { b'C' } else { b'A' };
        q[94] = if q[94] == b'G' { b'T' } else { b'G' };
        let mut q_words = Vec::new();
        pack_2bit_words(&q, &mut q_words);
        let (mm, first, last) = count_mismatches_2bit_xor_bounds(&q_words, q.len(), &ref_words, 23, 4);
        assert_eq!((mm, first, last), (2, 5, 94));
    }

    #[test]
    fn test_swar_vs_deque_minimizer_parity_all_modes_and_long_chunking() {
        // Test short, medium, N-containing, lowercase, and >30,000 bp sequences!
        let mut seq = synth_dna(65_000, 0xCAFE_BABE_DEAD_BEEF);
        // Inject lowercase & N gaps
        for b in &mut seq[100..250] {
            *b = b.to_ascii_lowercase();
        }
        seq[500] = b'N';
        seq[501] = b'N';
        seq[31_000] = b'N';

        for &(k, w, hbits) in &[
            (17, 8, 34),
            (19, 8, 38),
            (21, 8, 42),
            (19, 10, 38),
            (17, 12, 34),
            (15, 8, 32),
        ] {
            let mut swar = Vec::new();
            let mut deq = Vec::new();
            extract_minimizers_into(&seq, k, w, hbits, &mut swar);
            for_each_minimizer_deque(&seq, k, w, hbits, |m| deq.push(m));
            assert_eq!(
                swar, deq,
                "SWAR vs deque mismatch for k={k}, w={w}, hash_bits={hbits}"
            );
            assert!(!swar.is_empty());
        }

        // Verify `for_each_minimizer_2bit` exact parity with ASCII SWAR (with N runs!)
        let mut seq_n = synth_dna(600, 0x1122_3344_5566_7788);
        seq_n[120..125].fill(b'N');
        seq_n[410..420].fill(b'N');
        let mut words = Vec::new();
        assert!(pack_2bit_words(&seq_n, &mut words));
        let n_runs = [(120u32, 125u32), (410u32, 420u32)];
        for &(k, w, hbits) in &[(17, 8, 34), (17, 10, 34), (19, 8, 38)] {
            let mut m_ascii = Vec::new();
            for_each_minimizer(&seq_n, k, w, hbits, |m| m_ascii.push(m));
            let mut m_2bit = Vec::new();
            for_each_minimizer_2bit(&words, 0, seq_n.len() as u32, &n_runs, k, w, hbits, |m| {
                m_2bit.push(m)
            });
            assert_eq!(m_ascii, m_2bit);
        }

        // Verify SIMD `is_clean_upper_acgt`, `revcomp_clean_upper_acgt_into`, and 32-base `unpack_2bit_into`
        let clean = synth_dna(113, 0x9988_7766_5544_3322);
        assert!(is_clean_upper_acgt(&clean));
        let mut rc_fast = vec![0u8; clean.len()];
        revcomp_clean_upper_acgt_into(&clean, &mut rc_fast);
        let rc_ref: Vec<u8> = clean.iter().rev().map(|&b| complement_base(b)).collect();
        assert_eq!(rc_fast, rc_ref);

        let mut packed_bytes = Vec::new();
        pack_2bit_bytes_append(&clean, &mut packed_bytes);
        let mut out_slice = vec![0u8; 95];
        unpack_2bit_into(&packed_bytes, 7, &mut out_slice);
        assert_eq!(&out_slice[..], &clean[7..102]);
    }

    #[test]
    fn test_is_informative_kmer_homopolymer_and_dinuc_guards() {
        let enc = |s: &[u8]| -> u64 {
            let mut v = 0u64;
            for &b in s {
                v = (v << 2) | (ASCII_TO_2BIT[b as usize] as u64);
            }
            v
        };
        // 7-bp homopolymer runs (A/T/G/C) MUST be rejected
        assert!(!is_informative_kmer(enc(b"CGTACGTAAAAAAACGTTAGCTAAC"), 25));
        assert!(!is_informative_kmer(enc(b"CGTACGTGGGGGGGCGTTAGCTAAC"), 25));
        // 6-bp run inside complex sequence is allowed (needed for poly(A) junction test too)
        assert!(is_informative_kmer(enc(b"CGTACGTCAAAAAACGTTAGCTAAC"), 25));
        // 2-base and pure/near-pure dinucleotide repeats MUST be rejected
        assert!(!is_informative_kmer(enc(b"ACACACACACACACACACACACACA"), 25));
        assert!(!is_informative_kmer(enc(b"ACACACACACACACACACACGCTAG"), 25));
        // Genuine complex / AT-rich CDS 25-mer MUST be retained
        assert!(is_informative_kmer(enc(b"ATGAATCGTTAGGCTACCTGAAATC"), 25));
    }
}
