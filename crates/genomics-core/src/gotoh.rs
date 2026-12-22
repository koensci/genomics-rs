//! Pure `&[u8] × &[u8]` anti-diagonal SIMD `i16` stack-banded Gotoh affine-gap DP
//! (`BAND = 8` register-resident 8-lane wavefront + `BAND = 24` 24-lane wide rescue,
//! specialized over `const HAS_N: bool` and `const SCORE_ONLY: bool`, with zero-boundary
//! masked ramp-up/ramp-down, exact sliding row-max early abort, and fast diagonal-run traceback),
//! exact `i32` wide fallback, 8-byte XOR ungapped extension, [`CigarOp`], [`LinearHit`], and
//! [`compute_mapq`].
//!
//! Assay-specific Tier-1 index fast-paths remain in each downstream tool (`Spurfowl`, `Drongo`).

use smallvec::SmallVec;

const NEG_INF_I16: i16 = -24_000;
const NEG_INF_I32: i32 = -1_000_000_000;

/// Fast stack-banded Gotoh half-band (`±8 bp`, 17 diagonals).
pub const KS_FAST_BAND: usize = 8;
const KS_FAST_WIDTH: usize = 2 * KS_FAST_BAND + 1; // 17

/// Wide stack-banded Gotoh half-band (`±24 bp`, 49 diagonals).
pub const KS_BAND: usize = 24;
const KS_WIDTH: usize = 2 * KS_BAND + 1; // 49

/// Scoring & banding parameters for pure linear DNA alignment.
#[derive(Copy, Clone, Debug)]
pub struct GotohConfig {
    pub match_score: i32,
    pub mismatch_penalty: i32,
    pub ambig_score: i32,
    pub gap_open: i32,
    pub gap_extend: i32,
    pub clip_penalty: i32,
    pub min_score_frac: f32,
    pub band_width: usize,
}

impl Default for GotohConfig {
    fn default() -> Self {
        Self {
            match_score: 2,
            mismatch_penalty: -4,
            ambig_score: -1,
            gap_open: -6,
            gap_extend: -1,
            clip_penalty: -5,
            min_score_frac: 0.55,
            band_width: KS_BAND,
        }
    }
}

/// Reusable per-thread DP scratch buffers (zero per-read heap allocations).
#[derive(Clone, Debug, Default)]
pub struct GotohScratch {
    pub dp_h: Vec<i32>,
    pub dp_prev_h: Vec<i32>,
    pub dp_f: Vec<i32>,
    pub dp_prev_f: Vec<i32>,
    pub dp_tb: Vec<u8>,
}

impl GotohScratch {
    pub fn new() -> Self {
        Self {
            dp_h: Vec::with_capacity(128),
            dp_prev_h: Vec::with_capacity(128),
            dp_f: Vec::with_capacity(128),
            dp_prev_f: Vec::with_capacity(128),
            dp_tb: Vec::with_capacity(256 * 64),
        }
    }
}

/// Compact linear DNA CIGAR operation.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum CigarOp {
    Match(u16),
    Ins(u16),
    Del(u16),
    SoftClip(u16),
}

impl CigarOp {
    #[inline]
    pub const fn len(self) -> u16 {
        match self {
            Self::Match(n) | Self::Ins(n) | Self::Del(n) | Self::SoftClip(n) => n,
        }
    }

    #[inline]
    pub const fn is_empty(self) -> bool {
        self.len() == 0
    }
}

/// Result of aligning a query read slice against a local reference slice.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct LinearHit {
    pub score: i32,
    /// 0-based start offset inside the reference slice `r`.
    pub ref_start: usize,
    pub ref_len: usize,
    pub mismatches: u16,
    pub indels: u16,
    pub left_clip: u16,
    pub right_clip: u16,
    pub cigar: SmallVec<[CigarOp; 8]>,
}

#[inline]
pub fn min_valid_score(read_len: usize, cfg: &GotohConfig) -> i32 {
    let max_sc = (read_len as i32) * cfg.match_score;
    ((max_sc as f32) * cfg.min_score_frac).floor() as i32
}

/// Calibrated Phred-scaled MAPQ (`0..=60`) from primary score `as1`, runner-up `as2`, and near-ties,
/// with optional short-read `as1 * 0.65` length cap (`apply_len_cap`).
#[inline]
pub fn compute_mapq_with_len_cap(
    as1: i32,
    as2: i32,
    max_possible: i32,
    near_ties: u32,
    apply_len_cap: bool,
) -> u8 {
    if as1 <= 0 || as2 >= as1 {
        return 0;
    }
    let frac = (as1 as f64 / max_possible.max(1) as f64).clamp(0.0, 1.0);
    let cap = if apply_len_cap {
        ((as1 as f64) * 0.65).clamp(6.0, 60.0)
    } else {
        60.0
    };
    let mut q = if as2 <= 0 {
        (cap * ((frac - 0.35) / 0.65).clamp(0.1, 1.0)).clamp(6.0, cap)
    } else {
        let margin = (as1 - as2) as f64;
        let raw = (margin * 3.35).min(cap);
        raw * (0.4 + 0.6 * frac)
    };
    if near_ties > 1 {
        q -= 4.343 * (near_ties as f64).ln();
    }
    q.round().clamp(0.0, 60.0) as u8
}

/// Calibrated Phred-scaled MAPQ (`0..=60`) with the short-read `as1 * 0.65` length cap.
#[inline]
pub fn compute_mapq(as1: i32, as2: i32, max_possible: i32, near_ties: u32) -> u8 {
    compute_mapq_with_len_cap(as1, as2, max_possible, near_ties, true)
}

/// Calibrated Phred-scaled MAPQ (`0..=60`) **without** the short-read `as1 * 0.65` cap
/// (for adapter-/dovetail-trimmed WES reads whose unique target match should retain MAPQ 60).
#[inline]
pub fn compute_mapq_uncapped(as1: i32, as2: i32, max_possible: i32, near_ties: u32) -> u8 {
    compute_mapq_with_len_cap(as1, as2, max_possible, near_ties, false)
}

/// Local ungapped Kadane scan along diagonal `q_in_r` with exact `clip_penalty` semantics.
/// Uses an 8-byte `u64` XOR scan fast-path for `<= 4` mismatches (bit-identical to scalar Kadane).
pub fn extend_ungapped_ascii(q: &[u8], r: &[u8], q_in_r: i32, cfg: &GotohConfig) -> Option<LinearHit> {
    let qlen = q.len() as i32;
    let rlen = r.len() as i32;
    let q_start = (-q_in_r).max(0) as usize;
    let r_start = q_in_r.max(0) as usize;
    let max_ov = (qlen - q_start as i32).min(rlen - r_start as i32);
    if max_ov <= 0 {
        return None;
    }
    let ov = max_ov as usize;
    let qs = &q[q_start..q_start + ov];
    let rs = &r[r_start..r_start + ov];

    if memchr::memchr(b'N', qs).is_none() && memchr::memchr(b'N', rs).is_none() {
        let mut mm_pos = [0usize; 4];
        let mut mm_cnt = 0usize;
        let mut i = 0usize;
        while i + 8 <= ov {
            let qw = u64::from_le_bytes(qs[i..i + 8].try_into().expect("8 bytes"));
            let rw = u64::from_le_bytes(rs[i..i + 8].try_into().expect("8 bytes"));
            let mut diff = qw ^ rw;
            while diff != 0 {
                if mm_cnt == 4 {
                    mm_cnt = 5;
                    break;
                }
                let lane = (diff.trailing_zeros() as usize) >> 3;
                mm_pos[mm_cnt] = i + lane;
                mm_cnt += 1;
                diff &= !(0xFFu64 << (lane * 8));
            }
            if mm_cnt > 4 {
                break;
            }
            i += 8;
        }
        if mm_cnt <= 4 {
            while i < ov {
                if qs[i] != rs[i] {
                    if mm_cnt == 4 {
                        mm_cnt = 5;
                        break;
                    }
                    mm_pos[mm_cnt] = i;
                    mm_cnt += 1;
                }
                i += 1;
            }
        }
        if mm_cnt <= 4 {
            let mut starts = [0usize; 5];
            let mut n_starts = 1usize;
            for &p in mm_pos.iter().take(mm_cnt) {
                if p + 1 < ov {
                    starts[n_starts] = p + 1;
                    n_starts += 1;
                }
            }
            let mut ends = [0usize; 5];
            let mut n_ends = 0usize;
            for &p in mm_pos.iter().take(mm_cnt) {
                if p > 0 {
                    ends[n_ends] = p;
                    n_ends += 1;
                }
            }
            ends[n_ends] = ov;
            n_ends += 1;

            let mut best_score = i32::MIN;
            let mut best_s = 0usize;
            let mut best_e = 0usize;
            let mut best_mm = 0u16;
            for &e in ends.iter().take(n_ends) {
                let end_pen = if q_start + e < q.len() {
                    cfg.clip_penalty
                } else {
                    0
                };
                for &s in starts.iter().take(n_starts) {
                    if s >= e {
                        break;
                    }
                    let start_pen = if q_start + s > 0 { cfg.clip_penalty } else { 0 };
                    let mut seg_mm = 0usize;
                    for &p in mm_pos.iter().take(mm_cnt) {
                        if p >= s && p < e {
                            seg_mm += 1;
                        }
                    }
                    let aln_len = e - s;
                    let total = start_pen
                        + end_pen
                        + ((aln_len - seg_mm) as i32) * cfg.match_score
                        + (seg_mm as i32) * cfg.mismatch_penalty;
                    if total > best_score {
                        best_score = total;
                        best_s = s;
                        best_e = e;
                        best_mm = seg_mm.min(u16::MAX as usize) as u16;
                    }
                }
            }
            if best_e <= best_s || best_score <= 0 {
                return None;
            }
            let aln_len = best_e - best_s;
            let left_clip_usize = q_start + best_s;
            let right_clip_usize = q.len() - (q_start + best_e);
            let mut cigar = SmallVec::new();
            push_cigar_run(&mut cigar, left_clip_usize, CigarOp::SoftClip);
            push_cigar_run(&mut cigar, aln_len, CigarOp::Match);
            push_cigar_run(&mut cigar, right_clip_usize, CigarOp::SoftClip);
            return Some(LinearHit {
                score: best_score,
                ref_start: r_start + best_s,
                ref_len: aln_len,
                mismatches: best_mm,
                indels: 0,
                left_clip: left_clip_usize.min(u16::MAX as usize) as u16,
                right_clip: right_clip_usize.min(u16::MAX as usize) as u16,
                cigar,
            });
        }
    }

    extend_ungapped_ascii_scalar(q, r, q_start, r_start, ov, cfg)
}

fn extend_ungapped_ascii_scalar(
    q: &[u8],
    r: &[u8],
    q_start: usize,
    r_start: usize,
    ov: usize,
    cfg: &GotohConfig,
) -> Option<LinearHit> {
    let mut best_score = i32::MIN;
    let mut best_s = 0usize;
    let mut best_e = 0usize;
    let mut cur_score = 0i32;
    let mut cur_s = 0usize;

    for i in 0..ov {
        let qb = q[q_start + i];
        let rb = r[r_start + i];
        let sub = if qb == b'N' || rb == b'N' {
            cfg.ambig_score
        } else if qb == rb {
            cfg.match_score
        } else {
            cfg.mismatch_penalty
        };
        let restart_pen = if q_start + i > 0 { cfg.clip_penalty } else { 0 };
        let start_here = restart_pen + sub;
        if i == 0 || start_here > cur_score + sub {
            cur_score = start_here;
            cur_s = i;
        } else {
            cur_score += sub;
        }
        let end_pen = if q_start + i + 1 < q.len() {
            cfg.clip_penalty
        } else {
            0
        };
        let total = cur_score + end_pen;
        if total > best_score {
            best_score = total;
            best_s = cur_s;
            best_e = i + 1;
        }
    }
    if best_e <= best_s || best_score <= 0 {
        return None;
    }

    let aln_len = best_e - best_s;
    let mut mismatches = 0u16;
    for i in best_s..best_e {
        let qb = q[q_start + i];
        let rb = r[r_start + i];
        if qb != b'N' && rb != b'N' && qb != rb {
            mismatches = mismatches.saturating_add(1);
        }
    }
    let left_clip_usize = q_start + best_s;
    let right_clip_usize = q.len() - (q_start + best_e);
    let mut cigar = SmallVec::new();
    push_cigar_run(&mut cigar, left_clip_usize, CigarOp::SoftClip);
    push_cigar_run(&mut cigar, aln_len, CigarOp::Match);
    push_cigar_run(&mut cigar, right_clip_usize, CigarOp::SoftClip);
    Some(LinearHit {
        score: best_score,
        ref_start: r_start + best_s,
        ref_len: aln_len,
        mismatches,
        indels: 0,
        left_clip: left_clip_usize.min(u16::MAX as usize) as u16,
        right_clip: right_clip_usize.min(u16::MAX as usize) as u16,
        cigar,
    })
}

/// Dispatch banded Gotoh DP: uses `i16` stack-banded anti-diagonal SIMD DP (`±8` fast or `±24`
/// wide, specialized over `const HAS_N` and `const SCORE_ONLY`) with an exact `i32` wide fallback.
#[allow(clippy::too_many_arguments)]
pub fn extend_banded_gotoh(
    q: &[u8],
    r: &[u8],
    diag_offset: i32,
    need_wide_band: bool,
    score_only: bool,
    min_score: i32,
    cfg: &GotohConfig,
    scratch: &mut GotohScratch,
) -> Option<LinearHit> {
    if q.is_empty() || r.is_empty() {
        return None;
    }
    let fits_ks_i16 = cfg.band_width == KS_BAND
        && q.len() <= 512
        && r.len() <= 1024
        && cfg.match_score >= 0
        && cfg.match_score <= 1000
        && cfg.mismatch_penalty <= 0
        && cfg.mismatch_penalty >= -1000
        && cfg.gap_open <= 0
        && cfg.gap_open >= -1000
        && cfg.gap_extend <= 0
        && cfg.gap_extend >= -1000
        && cfg.gap_extend >= cfg.gap_open
        && cfg.clip_penalty >= -1000
        && cfg.ambig_score.abs() <= 1000
        && cfg.ambig_score <= cfg.match_score
        && ((q.len() + r.len()) as i32) * cfg.match_score.max(-cfg.mismatch_penalty) <= 10_000;

    if fits_ks_i16 {
        let active_band = if need_wide_band {
            KS_BAND
        } else {
            KS_FAST_BAND
        } as i32;
        let r_lo = (diag_offset - active_band).clamp(0, r.len() as i32) as usize;
        let r_hi =
            (q.len() as i32 + diag_offset + active_band).clamp(r_lo as i32, r.len() as i32)
                as usize;
        let has_n =
            memchr::memchr(b'N', q).is_some() || memchr::memchr(b'N', &r[r_lo..r_hi]).is_some();
        match (need_wide_band, score_only, has_n) {
            (false, false, false) => extend_banded_gotoh_i16_antidiag::<
                false,
                false,
                KS_FAST_BAND,
                KS_FAST_WIDTH,
                { KS_FAST_BAND + 1 },
            >(q, r, diag_offset, min_score, cfg, &mut scratch.dp_tb),
            (false, false, true) => extend_banded_gotoh_i16_antidiag::<
                true,
                false,
                KS_FAST_BAND,
                KS_FAST_WIDTH,
                { KS_FAST_BAND + 1 },
            >(q, r, diag_offset, min_score, cfg, &mut scratch.dp_tb),
            (false, true, false) => extend_banded_gotoh_i16_antidiag::<
                false,
                true,
                KS_FAST_BAND,
                KS_FAST_WIDTH,
                { KS_FAST_BAND + 1 },
            >(q, r, diag_offset, min_score, cfg, &mut scratch.dp_tb),
            (false, true, true) => extend_banded_gotoh_i16_antidiag::<
                true,
                true,
                KS_FAST_BAND,
                KS_FAST_WIDTH,
                { KS_FAST_BAND + 1 },
            >(q, r, diag_offset, min_score, cfg, &mut scratch.dp_tb),
            (true, false, false) => extend_banded_gotoh_i16_antidiag::<
                false,
                false,
                KS_BAND,
                KS_WIDTH,
                { KS_BAND + 1 },
            >(q, r, diag_offset, min_score, cfg, &mut scratch.dp_tb),
            (true, false, true) => extend_banded_gotoh_i16_antidiag::<
                true,
                false,
                KS_BAND,
                KS_WIDTH,
                { KS_BAND + 1 },
            >(q, r, diag_offset, min_score, cfg, &mut scratch.dp_tb),
            (true, true, false) => extend_banded_gotoh_i16_antidiag::<
                false,
                true,
                KS_BAND,
                KS_WIDTH,
                { KS_BAND + 1 },
            >(q, r, diag_offset, min_score, cfg, &mut scratch.dp_tb),
            (true, true, true) => extend_banded_gotoh_i16_antidiag::<
                true,
                true,
                KS_BAND,
                KS_WIDTH,
                { KS_BAND + 1 },
            >(q, r, diag_offset, min_score, cfg, &mut scratch.dp_tb),
        }
    } else {
        extend_banded_gotoh_i32(q, r, diag_offset, min_score, cfg, scratch)
    }
}

const NEG_VEC_I16X8: [i16; 8] = [NEG_INF_I16; 8];
const ZERO_VEC_I16X8: [i16; 8] = [0i16; 8];
const NEG_INIT_25: [i16; 25] = [NEG_INF_I16; 25];

const EVEN_B_0: [i16; 8] = [0, 2, 4, 6, 8, 10, 12, 14];
const ODD_B_0: [i16; 8] = [1, 3, 5, 7, 9, 11, 13, 15];

#[inline(always)]
fn shift_left_1_i16x8(a: [i16; 8], b: [i16; 8]) -> [i16; 8] {
    let mut out = [0i16; 8];
    out[..7].copy_from_slice(&a[1..8]);
    out[7] = b[0];
    out
}

#[inline(always)]
fn shift_right_1_i16x8(a: [i16; 8], b: [i16; 8]) -> [i16; 8] {
    let mut out = [0i16; 8];
    out[0] = a[7];
    out[1..8].copy_from_slice(&b[..7]);
    out
}

/// Scalar boundary step for anti-diagonal pair `(2t, 2t + 1)` when any cell touches `i <= 1`,
/// `i >= qlen`, `j < 1`, or `j > rlen`. Maintains the sliding `(rm, ro)` row-max vectors so row
/// `i_done = t - BAND/2` retires in exact sequential order with exact leftmost-`b` tie-breaking.
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
#[inline(never)]
fn step_antidiag_boundary<
    const HAS_N: bool,
    const SCORE_ONLY: bool,
    const BAND: usize,
    const BP1: usize,
>(
    t: i32,
    q: &[u8],
    r: &[u8],
    diag_offset: i32,
    match_sc: i16,
    mm_pen: i16,
    ambig_sc: i16,
    gap_oe: i16,
    gap_e: i16,
    clip_pen: i16,
    he: &mut [i16; BP1],
    ee: &mut [i16; BP1],
    fe: &mut [i16; BP1],
    ho_pad: &mut [i16; BP1],
    eo_pad: &mut [i16; BP1],
    fo: &mut [i16; BAND],
    rm: &mut [i16; BAND],
    ro: &mut [i16; BAND],
    mut tb_step: Option<&mut [u8]>,
) -> (i16, i16) {
    let qlen = q.len() as i32;
    let rlen = r.len() as i32;
    let half = (BAND / 2) as i32;

    // Retiring row `i_done = t - BAND/2` currently sits in `(rm[BAND-1], ro[BAND-1])` before
    // even anti-diagonal `2t` evaluates its final column `b = 2 * BAND` (`m = BAND`).
    let mut done_rm = rm[BAND - 1];
    let mut done_ro = ro[BAND - 1];

    // Shift `(rm, ro)` right by 1 as every row advances from `m - 1` to `m` (new row enters at `m = 0`).
    for m in (1..BAND).rev() {
        rm[m] = rm[m - 1];
        ro[m] = ro[m - 1];
    }
    rm[0] = NEG_INF_I16;
    ro[0] = 0;

    // 1. Even anti-diagonal `s = 2t`, `m = 0..=BAND`.
    for m in 0..BP1 {
        let ci = t - m as i32 + half;
        let cj = diag_offset + t + m as i32 - half;
        if ci < 1 || ci > qlen || cj < 1 || cj > rlen {
            he[m] = NEG_INF_I16;
            ee[m] = NEG_INF_I16;
            fe[m] = NEG_INF_I16;
            if let Some(ref mut tb) = tb_step {
                tb[m] = 0;
            }
            continue;
        }
        let qb = q[(ci - 1) as usize];
        let rb = r[(cj - 1) as usize];
        let sub = if HAS_N && (qb == b'N' || rb == b'N') {
            ambig_sc
        } else if qb == rb {
            match_sc
        } else {
            mm_pen
        };

        let h_diag = if ci == 1 {
            sub
        } else {
            (he[m] + sub).max(NEG_INF_I16)
        };

        let (f_val, f_ext_bit) = if ci > 1 && m < BAND {
            let open_f = (ho_pad[1 + m] + gap_oe).max(NEG_INF_I16);
            let ext_f = (fo[m] + gap_e).max(NEG_INF_I16);
            let fv = open_f.max(ext_f);
            let bit = if !SCORE_ONLY && ext_f >= open_f && ext_f > NEG_INF_I16 {
                1u8 << 3
            } else {
                0u8
            };
            (fv, bit)
        } else {
            (NEG_INF_I16, 0u8)
        };

        let (e_val, e_ext_bit) = if m > 0 {
            let open_e = (ho_pad[m] + gap_oe).max(NEG_INF_I16);
            let ext_e = (eo_pad[m] + gap_e).max(NEG_INF_I16);
            let ev = open_e.max(ext_e);
            let bit = if !SCORE_ONLY && ext_e > open_e && ext_e > NEG_INF_I16 {
                1u8 << 2
            } else {
                0u8
            };
            (ev, bit)
        } else {
            (NEG_INF_I16, 0u8)
        };

        let local_start = if ci > 1 { clip_pen + sub } else { sub };
        let h_val = if SCORE_ONLY {
            h_diag.max(f_val).max(e_val).max(local_start)
        } else {
            let mut val = h_diag;
            let mut src = 1u8;
            if f_val > val {
                val = f_val;
                src = 2u8;
            }
            if e_val > val {
                val = e_val;
                src = 3u8;
            }
            if local_start > val {
                val = local_start;
                src = 0u8;
            }
            if let Some(ref mut tb) = tb_step {
                tb[m] = src | e_ext_bit | f_ext_bit;
            }
            val
        };

        he[m] = h_val;
        ee[m] = e_val;
        fe[m] = f_val;

        let b_col = (2 * m) as i16;
        if m < BAND {
            if h_val > rm[m] {
                rm[m] = h_val;
                ro[m] = b_col;
            }
        } else if h_val > done_rm {
            done_rm = h_val;
            done_ro = b_col;
        }
    }

    // 2. Odd anti-diagonal `s = 2t + 1`, `m = 0..BAND`.
    for m in 0..BAND {
        let ci = t - m as i32 + half;
        let cj = diag_offset + t + m as i32 + 1 - half;
        if ci < 1 || ci > qlen || cj < 1 || cj > rlen {
            ho_pad[1 + m] = NEG_INF_I16;
            eo_pad[1 + m] = NEG_INF_I16;
            fo[m] = NEG_INF_I16;
            if let Some(ref mut tb) = tb_step {
                tb[BP1 + m] = 0;
            }
            continue;
        }
        let qb = q[(ci - 1) as usize];
        let rb = r[(cj - 1) as usize];
        let sub = if HAS_N && (qb == b'N' || rb == b'N') {
            ambig_sc
        } else if qb == rb {
            match_sc
        } else {
            mm_pen
        };

        let h_diag = if ci == 1 {
            sub
        } else {
            (ho_pad[1 + m] + sub).max(NEG_INF_I16)
        };

        let (f_val, f_ext_bit) = if ci > 1 {
            let open_f = (he[m + 1] + gap_oe).max(NEG_INF_I16);
            let ext_f = (fe[m + 1] + gap_e).max(NEG_INF_I16);
            let fv = open_f.max(ext_f);
            let bit = if !SCORE_ONLY && ext_f >= open_f && ext_f > NEG_INF_I16 {
                1u8 << 3
            } else {
                0u8
            };
            (fv, bit)
        } else {
            (NEG_INF_I16, 0u8)
        };

        let (e_val, e_ext_bit) = {
            let open_e = (he[m] + gap_oe).max(NEG_INF_I16);
            let ext_e = (ee[m] + gap_e).max(NEG_INF_I16);
            let ev = open_e.max(ext_e);
            let bit = if !SCORE_ONLY && ext_e > open_e && ext_e > NEG_INF_I16 {
                1u8 << 2
            } else {
                0u8
            };
            (ev, bit)
        };

        let local_start = if ci > 1 { clip_pen + sub } else { sub };
        let h_val = if SCORE_ONLY {
            h_diag.max(f_val).max(e_val).max(local_start)
        } else {
            let mut val = h_diag;
            let mut src = 1u8;
            if f_val > val {
                val = f_val;
                src = 2u8;
            }
            if e_val > val {
                val = e_val;
                src = 3u8;
            }
            if local_start > val {
                val = local_start;
                src = 0u8;
            }
            if let Some(ref mut tb) = tb_step {
                tb[BP1 + m] = src | e_ext_bit | f_ext_bit;
            }
            val
        };

        ho_pad[1 + m] = h_val;
        eo_pad[1 + m] = e_val;
        fo[m] = f_val;

        if h_val > rm[m] {
            rm[m] = h_val;
            ro[m] = (2 * m + 1) as i16;
        }
    }

    (done_rm, done_ro)
}

type Ad8StepOut = ([i16; 8], [i16; 8], [i16; 8], [i16; 8], [i16; 8], [u8; 8]);

/// One 8-lane NEON/AVX2 anti-diagonal step updating `(h, e, f, rm, ro)` in registers using
/// `saturating_add` (zero horizontal dependency, zero `NEG_INF` clamps, zero `smaxv` reductions).
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn ad8_step<const HAS_N: bool, const SCORE_ONLY: bool>(
    q8: &[u8; 8],
    r8: &[u8; 8],
    h_diag_in: [i16; 8],
    h_f_in: [i16; 8],
    f_in: [i16; 8],
    h_e_in: [i16; 8],
    e_in: [i16; 8],
    rm_in: [i16; 8],
    ro_in: [i16; 8],
    col_b: [i16; 8],
    match_sc: i16,
    mm_pen: i16,
    ambig_sc: i16,
    gap_oe: i16,
    gap_e: i16,
    clip_pen: i16,
) -> Ad8StepOut {
    let mut h_out = [0i16; 8];
    let mut e_out = [0i16; 8];
    let mut f_out = [0i16; 8];
    let mut rm_out = [0i16; 8];
    let mut ro_out = [0i16; 8];
    let mut tb_out = [0u8; 8];
    for k in 0..8 {
        let qb = q8[k];
        let rb = r8[k];
        let mut sub = if qb == rb { match_sc } else { mm_pen };
        if HAS_N && (qb == b'N' || rb == b'N') {
            sub = ambig_sc;
        }
        let h_diag = h_diag_in[k].saturating_add(sub);
        let open_f = h_f_in[k].saturating_add(gap_oe);
        let ext_f = f_in[k].saturating_add(gap_e);
        let f_val = open_f.max(ext_f);
        let open_e = h_e_in[k].saturating_add(gap_oe);
        let ext_e = e_in[k].saturating_add(gap_e);
        let e_val = open_e.max(ext_e);
        let local_start = clip_pen + sub;
        let h_val = if SCORE_ONLY {
            h_diag.max(f_val).max(e_val).max(local_start)
        } else {
            let mut val = h_diag;
            let mut src = 1u8;
            if f_val > val {
                val = f_val;
                src = 2u8;
            }
            if e_val > val {
                val = e_val;
                src = 3u8;
            }
            if local_start > val {
                val = local_start;
                src = 0u8;
            }
            let e_bit = if ext_e > open_e { 1u8 << 2 } else { 0u8 };
            let f_bit = if ext_f >= open_f { 1u8 << 3 } else { 0u8 };
            tb_out[k] = src | e_bit | f_bit;
            val
        };
        h_out[k] = h_val;
        e_out[k] = e_val;
        f_out[k] = f_val;
        let cur_rm = rm_in[k];
        let gt = -((h_val > cur_rm) as i16);
        rm_out[k] = cur_rm.max(h_val);
        ro_out[k] = (ro_in[k] & !gt) | (col_b[k] & gt);
    }
    (h_out, e_out, f_out, rm_out, ro_out, tb_out)
}

/// Masked 8-lane NEON/AVX2 anti-diagonal step for Phase 1 (`i <= 1`) and Phase 3 (`i > qlen`)
/// ramp-up/ramp-down with ZERO scalar boundary calls! `alive[k]` is `-1i16` for in-bounds cells
/// and `0i16` for out-of-bounds cells; `row1[k]` is `-1i16` exclusively on row `i == 1`.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn ad8_step_masked<const HAS_N: bool, const SCORE_ONLY: bool>(
    q8: &[u8; 8],
    r8: &[u8; 8],
    h_diag_in: [i16; 8],
    h_f_in: [i16; 8],
    f_in: [i16; 8],
    h_e_in: [i16; 8],
    e_in: [i16; 8],
    rm_in: [i16; 8],
    ro_in: [i16; 8],
    col_b: [i16; 8],
    alive: [i16; 8],
    row1: [i16; 8],
    match_sc: i16,
    mm_pen: i16,
    ambig_sc: i16,
    gap_oe: i16,
    gap_e: i16,
    clip_pen: i16,
) -> Ad8StepOut {
    let mut h_out = [0i16; 8];
    let mut e_out = [0i16; 8];
    let mut f_out = [0i16; 8];
    let mut rm_out = [0i16; 8];
    let mut ro_out = [0i16; 8];
    let mut tb_out = [0u8; 8];
    for k in 0..8 {
        let qb = q8[k];
        let rb = r8[k];
        let mut sub = if qb == rb { match_sc } else { mm_pen };
        if HAS_N && (qb == b'N' || rb == b'N') {
            sub = ambig_sc;
        }
        let not_r1 = !row1[k];
        let h_diag = (h_diag_in[k] & not_r1).saturating_add(sub);
        let open_f = h_f_in[k].saturating_add(gap_oe);
        let ext_f = f_in[k].saturating_add(gap_e);
        let f_raw = open_f.max(ext_f);
        let open_e = h_e_in[k].saturating_add(gap_oe);
        let ext_e = e_in[k].saturating_add(gap_e);
        let e_raw = open_e.max(ext_e);
        let local_start = (clip_pen & not_r1) + sub;
        let a = alive[k];
        let na = !a;
        let h_raw = if SCORE_ONLY {
            h_diag.max(f_raw).max(e_raw).max(local_start)
        } else {
            let mut val = h_diag;
            let mut src = 1u8;
            if f_raw > val {
                val = f_raw;
                src = 2u8;
            }
            if e_raw > val {
                val = e_raw;
                src = 3u8;
            }
            if local_start > val {
                val = local_start;
                src = 0u8;
            }
            let e_bit = if ext_e > open_e { 1u8 << 2 } else { 0u8 };
            let f_bit = if ext_f >= open_f { 1u8 << 3 } else { 0u8 };
            tb_out[k] = (src | e_bit | f_bit) & (a as u8);
            val
        };
        let h_val = (h_raw & a) | (NEG_INF_I16 & na);
        h_out[k] = h_val;
        e_out[k] = (e_raw & a) | (NEG_INF_I16 & na);
        f_out[k] = (f_raw & a) | (NEG_INF_I16 & na);
        let cur_rm = rm_in[k];
        let gt = -((h_val > cur_rm) as i16);
        rm_out[k] = cur_rm.max(h_val);
        ro_out[k] = (ro_in[k] & !gt) | (col_b[k] & gt);
    }
    (h_out, e_out, f_out, rm_out, ro_out, tb_out)
}

/// Scalar right-edge lane (`m = BAND`) on even anti-diagonal `2t` using fast `i32` arithmetic.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn ad_edge_even<const HAS_N: bool, const SCORE_ONLY: bool>(
    qb: u8,
    rb: u8,
    h_diag_in: i16,
    h_e_in: i16,
    e_in: i16,
    match_sc: i32,
    mm_pen: i32,
    ambig_sc: i32,
    gap_oe: i32,
    gap_e: i32,
    clip_pen: i32,
) -> (i16, i16, u8) {
    let mut sub = if qb == rb { match_sc } else { mm_pen };
    if HAS_N && (qb == b'N' || rb == b'N') {
        sub = ambig_sc;
    }
    let h_diag = (h_diag_in as i32) + sub;
    let open_e = (h_e_in as i32) + gap_oe;
    let ext_e = (e_in as i32) + gap_e;
    let e_val = open_e.max(ext_e).max(NEG_INF_I16 as i32);
    let local_start = clip_pen + sub;
    if SCORE_ONLY {
        (h_diag.max(e_val).max(local_start) as i16, e_val as i16, 0u8)
    } else {
        let mut val = h_diag;
        let mut src = 1u8;
        if e_val > val {
            val = e_val;
            src = 3u8;
        }
        if local_start > val {
            val = local_start;
            src = 0u8;
        }
        let e_bit = if ext_e > open_e && ext_e > NEG_INF_I16 as i32 {
            1u8 << 2
        } else {
            0u8
        };
        (val as i16, e_val as i16, src | e_bit)
    }
}

/// Full-alignment register-resident NEON/AVX2 anti-diagonal wavefront for `BAND = 8` when
/// `r` covers the entire `±8` band (`diag_offset >= 8 && qlen + diag_offset + 8 <= rlen`) and
/// `qlen >= 10`: runs Phase 1 (ramp-up), Phase 2 (interior), and Phase 3 (ramp-down) continuously
/// in the same NEON registers with ZERO `step_antidiag_boundary` calls and GPR ILP on lane `m = 8`.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn run_fast_b8<const HAS_N: bool, const SCORE_ONLY: bool>(
    qlen: usize,
    diag_offset: i32,
    q_rev_padded: &[u8],
    r: &[u8],
    match_sc: i16,
    mm_pen: i16,
    ambig_sc: i16,
    gap_oe: i16,
    gap_e: i16,
    clip_pen: i16,
    cfg: &GotohConfig,
    min_score: i32,
    dp_tb: &mut [u8],
) -> (i32, usize, usize) {
    let mut he_v: [i16; 8] = NEG_VEC_I16X8;
    let mut he_edge: i16;
    let mut ee_v: [i16; 8];
    let mut ee_edge: i16;
    let mut fe_v: [i16; 8];
    let mut ho_v: [i16; 8] = NEG_VEC_I16X8;
    let mut eo_v: [i16; 8] = NEG_VEC_I16X8;
    let mut fo_v: [i16; 8] = NEG_VEC_I16X8;
    let mut rm_v: [i16; 8] = NEG_VEC_I16X8;
    let mut ro_v: [i16; 8] = ZERO_VEC_I16X8;

    let match_i32 = cfg.match_score;
    let mm_i32 = cfg.mismatch_penalty;
    let ambig_i32 = cfg.ambig_score;
    let gap_oe_i32 = cfg.gap_open + cfg.gap_extend;
    let gap_e_i32 = cfg.gap_extend;
    let clip_i32 = cfg.clip_penalty;

    let mut best_score = 0i32;
    let mut target_score = best_score.max(min_score - 1);
    let mut best_i = 0usize;
    let mut best_j = 0usize;

    let num_t = qlen + 8;
    let r_lo = (diag_offset - 8) as usize;
    let mut q_wins = q_rev_padded[..qlen + 16].windows(9).rev();
    let mut r_wins = r[r_lo..r_lo + qlen + 16].windows(9);
    let mut tb_chunks = if !SCORE_ONLY {
        dp_tb[..num_t * 17].chunks_exact_mut(17)
    } else {
        [].chunks_exact_mut(17)
    };

    // Phase 1: Ramp-up steps `s = 0..8` (`t = -3..=4`), 100% vectorized in NEON registers.
    let mut alive_v = ZERO_VEC_I16X8;
    let mut row1_v = ZERO_VEC_I16X8;
    for s in 0..8usize {
        alive_v = shift_right_1_i16x8([-1i16; 8], alive_v);
        row1_v = shift_right_1_i16x8(if s == 0 { [-1i16; 8] } else { ZERO_VEC_I16X8 }, row1_v);

        let q9: &[u8; 9] = q_wins.next().unwrap().try_into().unwrap();
        let r9: &[u8; 9] = r_wins.next().unwrap().try_into().unwrap();
        let q8: &[u8; 8] = q9[..8].try_into().unwrap();
        let r8_e: &[u8; 8] = r9[..8].try_into().unwrap();
        let r8_o: &[u8; 8] = r9[1..9].try_into().unwrap();

        let ho_e = shift_right_1_i16x8(NEG_VEC_I16X8, ho_v);
        let eo_e = shift_right_1_i16x8(NEG_VEC_I16X8, eo_v);
        let rm_s = shift_right_1_i16x8(NEG_VEC_I16X8, rm_v);
        let ro_s = shift_right_1_i16x8(ZERO_VEC_I16X8, ro_v);
        let (he_new, ee_new, fe_new, rm_e, ro_e, tb_e) = ad8_step_masked::<HAS_N, SCORE_ONLY>(
            q8, r8_e, he_v, ho_v, fo_v, ho_e, eo_e, rm_s, ro_s, EVEN_B_0, alive_v, row1_v,
            match_sc, mm_pen, ambig_sc, gap_oe, gap_e, clip_pen,
        );
        he_v = he_new;
        ee_v = ee_new;
        fe_v = fe_new;

        let he_f = shift_left_1_i16x8(he_v, NEG_VEC_I16X8);
        let fe_f = shift_left_1_i16x8(fe_v, NEG_VEC_I16X8);
        let (ho_new, eo_new, fo_new, rm_o, ro_o, tb_o) = ad8_step_masked::<HAS_N, SCORE_ONLY>(
            q8, r8_o, ho_v, he_f, fe_f, he_v, ee_v, rm_e, ro_e, ODD_B_0, alive_v, row1_v,
            match_sc, mm_pen, ambig_sc, gap_oe, gap_e, clip_pen,
        );
        ho_v = ho_new;
        eo_v = eo_new;
        fo_v = fo_new;
        rm_v = rm_o;
        ro_v = ro_o;

        if !SCORE_ONLY {
            let dst = tb_chunks.next().unwrap();
            dst[..8].copy_from_slice(&tb_e);
            dst[8] = 0;
            dst[9..17].copy_from_slice(&tb_o);
        }
    }

    // Transition step `s = 8` (`t = 5`): lanes `0..8` are fully interior (`ci = 9..=2`), while
    // edge lane `m = 8` is row `ci = 1` (`h_diag_in = 0, clip_pen = 0`), retiring row `i_done = 1`.
    let mut aborted = false;
    {
        let q9: &[u8; 9] = q_wins.next().unwrap().try_into().unwrap();
        let r9: &[u8; 9] = r_wins.next().unwrap().try_into().unwrap();
        let q8: &[u8; 8] = q9[..8].try_into().unwrap();
        let r8_e: &[u8; 8] = r9[..8].try_into().unwrap();
        let r8_o: &[u8; 8] = r9[1..9].try_into().unwrap();

        let prev_done_rm = rm_v[7];
        let prev_done_ro = ro_v[7];
        let ho7 = ho_v[7];
        let eo7 = eo_v[7];

        let ho_e = shift_right_1_i16x8(NEG_VEC_I16X8, ho_v);
        let eo_e = shift_right_1_i16x8(NEG_VEC_I16X8, eo_v);
        let rm_s = shift_right_1_i16x8(NEG_VEC_I16X8, rm_v);
        let ro_s = shift_right_1_i16x8(ZERO_VEC_I16X8, ro_v);
        let (he_new, ee_new, fe_new, rm_e, ro_e, tb_e) = ad8_step::<HAS_N, SCORE_ONLY>(
            q8, r8_e, he_v, ho_v, fo_v, ho_e, eo_e, rm_s, ro_s, EVEN_B_0, match_sc, mm_pen,
            ambig_sc, gap_oe, gap_e, clip_pen,
        );
        let (he8_new, ee8_new, tb_e8) = ad_edge_even::<HAS_N, SCORE_ONLY>(
            q9[8], r9[8], 0i16, ho7, eo7, match_i32, mm_i32, ambig_i32, gap_oe_i32, gap_e_i32,
            0i32,
        );
        he_v = he_new;
        he_edge = he8_new;
        ee_v = ee_new;
        ee_edge = ee8_new;
        fe_v = fe_new;

        let he_f = shift_left_1_i16x8(he_v, [he_edge; 8]);
        let fe_f = shift_left_1_i16x8(fe_v, NEG_VEC_I16X8);
        let (ho_new, eo_new, fo_new, rm_o, ro_o, tb_o) = ad8_step::<HAS_N, SCORE_ONLY>(
            q8, r8_o, ho_v, he_f, fe_f, he_v, ee_v, rm_e, ro_e, ODD_B_0, match_sc, mm_pen,
            ambig_sc, gap_oe, gap_e, clip_pen,
        );
        ho_v = ho_new;
        eo_v = eo_new;
        fo_v = fo_new;
        rm_v = rm_o;
        ro_v = ro_o;

        if !SCORE_ONLY {
            let dst = tb_chunks.next().unwrap();
            dst[..8].copy_from_slice(&tb_e);
            dst[8] = tb_e8;
            dst[9..17].copy_from_slice(&tb_o);
        }

        let (row_max, row_b) = if he8_new > prev_done_rm {
            (he8_new, 16i16)
        } else {
            (prev_done_rm, prev_done_ro)
        };
        let end_sc = (row_max as i32) + clip_i32;
        if end_sc > best_score {
            best_score = end_sc;
            target_score = end_sc.max(min_score - 1);
            best_i = 1;
            best_j = (1 + diag_offset - 8 + row_b as i32) as usize;
        }
        let max_future = (row_max as i32).max(clip_i32) + ((qlen - 1) as i32) * match_i32;
        if max_future <= target_score {
            aborted = true;
        }
    }

    // Phase 2: Pure register-resident interior wavefront (`t = 6..=qlen - 4`, `qlen - 9` steps).
    let mut i_done = 2usize;
    let mut rem_score = ((qlen - 2) as i32) * match_i32;
    if !aborted {
        let n_interior = qlen - 9;
        for _ in 0..n_interior {
            let q9: &[u8; 9] = q_wins.next().unwrap().try_into().unwrap();
            let r9: &[u8; 9] = r_wins.next().unwrap().try_into().unwrap();
            let q8: &[u8; 8] = q9[..8].try_into().unwrap();
            let r8_e: &[u8; 8] = r9[..8].try_into().unwrap();
            let r8_o: &[u8; 8] = r9[1..9].try_into().unwrap();

            let prev_done_rm = rm_v[7];
            let prev_done_ro = ro_v[7];
            let ho7 = ho_v[7];
            let eo7 = eo_v[7];

            let ho_e = shift_right_1_i16x8(NEG_VEC_I16X8, ho_v);
            let eo_e = shift_right_1_i16x8(NEG_VEC_I16X8, eo_v);
            let rm_s = shift_right_1_i16x8(NEG_VEC_I16X8, rm_v);
            let ro_s = shift_right_1_i16x8(ZERO_VEC_I16X8, ro_v);
            let (he_new, ee_new, fe_new, rm_e, ro_e, tb_e) = ad8_step::<HAS_N, SCORE_ONLY>(
                q8, r8_e, he_v, ho_v, fo_v, ho_e, eo_e, rm_s, ro_s, EVEN_B_0, match_sc, mm_pen,
                ambig_sc, gap_oe, gap_e, clip_pen,
            );
            let (he8_new, ee8_new, tb_e8) = ad_edge_even::<HAS_N, SCORE_ONLY>(
                q9[8], r9[8], he_edge, ho7, eo7, match_i32, mm_i32, ambig_i32, gap_oe_i32,
                gap_e_i32, clip_i32,
            );
            he_v = he_new;
            he_edge = he8_new;
            ee_v = ee_new;
            ee_edge = ee8_new;
            fe_v = fe_new;

            let he_f = shift_left_1_i16x8(he_v, [he_edge; 8]);
            let fe_f = shift_left_1_i16x8(fe_v, NEG_VEC_I16X8);
            let (ho_new, eo_new, fo_new, rm_o, ro_o, tb_o) = ad8_step::<HAS_N, SCORE_ONLY>(
                q8, r8_o, ho_v, he_f, fe_f, he_v, ee_v, rm_e, ro_e, ODD_B_0, match_sc, mm_pen,
                ambig_sc, gap_oe, gap_e, clip_pen,
            );
            ho_v = ho_new;
            eo_v = eo_new;
            fo_v = fo_new;
            rm_v = rm_o;
            ro_v = ro_o;

            if !SCORE_ONLY {
                let dst = tb_chunks.next().unwrap();
                dst[..8].copy_from_slice(&tb_e);
                dst[8] = tb_e8;
                dst[9..17].copy_from_slice(&tb_o);
            }

            let (row_max, row_b) = if he8_new > prev_done_rm {
                (he8_new, 16i16)
            } else {
                (prev_done_rm, prev_done_ro)
            };
            let end_sc = (row_max as i32) + clip_i32;
            if end_sc > best_score {
                best_score = end_sc;
                target_score = end_sc.max(min_score - 1);
                best_i = i_done;
                best_j = (i_done as i32 + diag_offset - 8 + row_b as i32) as usize;
            }
            let max_future = (row_max as i32).max(clip_i32) + rem_score;
            if max_future <= target_score {
                aborted = true;
                break;
            }
            i_done += 1;
            rem_score -= match_i32;
        }
    }

    // Phase 3: Ramp-down steps `s = 0..7` (`t = qlen - 3..=qlen + 3`), 100% vectorized in NEON!
    if !aborted {
        let mut alive_down = [-1i16; 8];
        for _ in 0..7usize {
            alive_down = shift_right_1_i16x8(ZERO_VEC_I16X8, alive_down);

            let q9: &[u8; 9] = q_wins.next().unwrap().try_into().unwrap();
            let r9: &[u8; 9] = r_wins.next().unwrap().try_into().unwrap();
            let q8: &[u8; 8] = q9[..8].try_into().unwrap();
            let r8_e: &[u8; 8] = r9[..8].try_into().unwrap();
            let r8_o: &[u8; 8] = r9[1..9].try_into().unwrap();

            let prev_done_rm = rm_v[7];
            let prev_done_ro = ro_v[7];
            let ho7 = ho_v[7];
            let eo7 = eo_v[7];

            let ho_e = shift_right_1_i16x8(NEG_VEC_I16X8, ho_v);
            let eo_e = shift_right_1_i16x8(NEG_VEC_I16X8, eo_v);
            let rm_s = shift_right_1_i16x8(NEG_VEC_I16X8, rm_v);
            let ro_s = shift_right_1_i16x8(ZERO_VEC_I16X8, ro_v);
            let (he_new, ee_new, fe_new, rm_e, ro_e, tb_e) = ad8_step_masked::<HAS_N, SCORE_ONLY>(
                q8, r8_e, he_v, ho_v, fo_v, ho_e, eo_e, rm_s, ro_s, EVEN_B_0, alive_down,
                ZERO_VEC_I16X8, match_sc, mm_pen, ambig_sc, gap_oe, gap_e, clip_pen,
            );
            let (he8_new, ee8_new, tb_e8) = ad_edge_even::<HAS_N, SCORE_ONLY>(
                q9[8], r9[8], he_edge, ho7, eo7, match_i32, mm_i32, ambig_i32, gap_oe_i32,
                gap_e_i32, clip_i32,
            );
            he_v = he_new;
            he_edge = he8_new;
            ee_v = ee_new;
            ee_edge = ee8_new;
            fe_v = fe_new;

            let he_f = shift_left_1_i16x8(he_v, [he_edge; 8]);
            let fe_f = shift_left_1_i16x8(fe_v, NEG_VEC_I16X8);
            let (ho_new, eo_new, fo_new, rm_o, ro_o, tb_o) = ad8_step_masked::<HAS_N, SCORE_ONLY>(
                q8, r8_o, ho_v, he_f, fe_f, he_v, ee_v, rm_e, ro_e, ODD_B_0, alive_down,
                ZERO_VEC_I16X8, match_sc, mm_pen, ambig_sc, gap_oe, gap_e, clip_pen,
            );
            ho_v = ho_new;
            eo_v = eo_new;
            fo_v = fo_new;
            rm_v = rm_o;
            ro_v = ro_o;

            if !SCORE_ONLY {
                let dst = tb_chunks.next().unwrap();
                dst[..8].copy_from_slice(&tb_e);
                dst[8] = tb_e8;
                dst[9..17].copy_from_slice(&tb_o);
            }

            let (row_max, row_b) = if he8_new > prev_done_rm {
                (he8_new, 16i16)
            } else {
                (prev_done_rm, prev_done_ro)
            };
            let end_sc = (row_max as i32) + clip_i32;
            if end_sc > best_score {
                best_score = end_sc;
                target_score = end_sc.max(min_score - 1);
                best_i = i_done;
                best_j = (i_done as i32 + diag_offset - 8 + row_b as i32) as usize;
            }
            let max_future = (row_max as i32).max(clip_i32) + rem_score;
            if max_future <= target_score {
                aborted = true;
                break;
            }
            i_done += 1;
            rem_score -= match_i32;
        }
    }

    // Final step (`t = qlen + 4`): only edge lane `m = 8` (`ci = qlen`) is alive (`end_pen = 0`).
    if !aborted {
        let q9: &[u8; 9] = q_wins.next().unwrap().try_into().unwrap();
        let r9: &[u8; 9] = r_wins.next().unwrap().try_into().unwrap();
        let (he8_new, _, tb_e8) = ad_edge_even::<HAS_N, SCORE_ONLY>(
            q9[8], r9[8], he_edge, ho_v[7], eo_v[7], match_i32, mm_i32, ambig_i32, gap_oe_i32,
            gap_e_i32, clip_i32,
        );
        if !SCORE_ONLY {
            let dst = tb_chunks.next().unwrap();
            dst[8] = tb_e8;
        }
        let (row_max, row_b) = if he8_new > rm_v[7] {
            (he8_new, 16i16)
        } else {
            (rm_v[7], ro_v[7])
        };
        let end_sc = row_max as i32;
        if end_sc > best_score {
            best_score = end_sc;
            best_i = qlen;
            best_j = (qlen as i32 + diag_offset - 8 + row_b as i32) as usize;
        }
    }

    let _ = ee_edge;
    (best_score, best_i, best_j)
}

/// Cold fallback for `qlen > 174` on `run_fast_b8` so the hot `qlen <= 174` stack frame stays 192 B.
#[allow(clippy::too_many_arguments)]
#[inline(never)]
fn run_fast_b8_long<const HAS_N: bool, const SCORE_ONLY: bool>(
    q: &[u8],
    r: &[u8],
    diag_offset: i32,
    match_sc: i16,
    mm_pen: i16,
    ambig_sc: i16,
    gap_oe: i16,
    gap_e: i16,
    clip_pen: i16,
    cfg: &GotohConfig,
    min_score: i32,
    dp_tb: &mut [u8],
) -> (i32, usize, usize) {
    let qlen = q.len();
    let mut q_buf = [0u8; 528];
    for (dst, &src) in q_buf[8..8 + qlen].iter_mut().zip(q.iter().rev()) {
        *dst = src;
    }
    run_fast_b8::<HAS_N, SCORE_ONLY>(
        qlen,
        diag_offset,
        &q_buf[..qlen + 16],
        r,
        match_sc,
        mm_pen,
        ambig_sc,
        gap_oe,
        gap_e,
        clip_pen,
        cfg,
        min_score,
        dp_tb,
    )
}

/// Fixed-width 24-lane anti-diagonal Gotoh step for `BAND = 24` (`24 = 3 × 8` NEON vectors,
/// zero scalar tail, `noalias` slice arguments, zero 34-register spilling).
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
#[inline(always)]
fn ad24_step<const HAS_N: bool, const SCORE_ONLY: bool>(
    q24: &[u8; 24],
    r24: &[u8; 24],
    h_diag: &mut [i16; 24],
    h_f: &[i16; 24],
    f_in: &[i16; 24],
    h_e: &[i16; 24],
    e_in: &[i16; 24],
    f_out: &mut [i16; 24],
    e_out: &mut [i16; 24],
    rm_in: &[i16; 24],
    ro_in: &[i16; 24],
    rm_out: &mut [i16; 24],
    ro_out: &mut [i16; 24],
    col_b: &[i16; 24],
    match_sc: i16,
    mm_pen: i16,
    ambig_sc: i16,
    gap_oe: i16,
    gap_e: i16,
    clip_pen: i16,
    tb_out: Option<&mut [u8; 24]>,
) {
    if SCORE_ONLY {
        for k in 0..24 {
            let qb = q24[k];
            let rb = r24[k];
            let mut sub = if qb == rb { match_sc } else { mm_pen };
            if HAS_N && (qb == b'N' || rb == b'N') {
                sub = ambig_sc;
            }
            let hd = h_diag[k].saturating_add(sub);
            let f_val = h_f[k]
                .saturating_add(gap_oe)
                .max(f_in[k].saturating_add(gap_e));
            let e_val = h_e[k]
                .saturating_add(gap_oe)
                .max(e_in[k].saturating_add(gap_e));
            let h_val = hd.max(f_val).max(e_val).max(clip_pen + sub);
            h_diag[k] = h_val;
            f_out[k] = f_val;
            e_out[k] = e_val;
            let cur_rm = rm_in[k];
            let gt = -((h_val > cur_rm) as i16);
            rm_out[k] = cur_rm.max(h_val);
            ro_out[k] = (ro_in[k] & !gt) | (col_b[k] & gt);
        }
    } else if let Some(tb) = tb_out {
        for k in 0..24 {
            let qb = q24[k];
            let rb = r24[k];
            let mut sub = if qb == rb { match_sc } else { mm_pen };
            if HAS_N && (qb == b'N' || rb == b'N') {
                sub = ambig_sc;
            }
            let hd = h_diag[k].saturating_add(sub);
            let open_f = h_f[k].saturating_add(gap_oe);
            let ext_f = f_in[k].saturating_add(gap_e);
            let f_val = open_f.max(ext_f);
            let open_e = h_e[k].saturating_add(gap_oe);
            let ext_e = e_in[k].saturating_add(gap_e);
            let e_val = open_e.max(ext_e);
            let local_start = clip_pen + sub;
            let mut val = hd;
            let mut src = 1u8;
            if f_val > val {
                val = f_val;
                src = 2u8;
            }
            if e_val > val {
                val = e_val;
                src = 3u8;
            }
            if local_start > val {
                val = local_start;
                src = 0u8;
            }
            let e_bit = if ext_e > open_e { 1u8 << 2 } else { 0u8 };
            let f_bit = if ext_f >= open_f { 1u8 << 3 } else { 0u8 };
            h_diag[k] = val;
            f_out[k] = f_val;
            e_out[k] = e_val;
            tb[k] = src | e_bit | f_bit;
            let cur_rm = rm_in[k];
            let gt = -((val > cur_rm) as i16);
            rm_out[k] = cur_rm.max(val);
            ro_out[k] = (ro_in[k] & !gt) | (col_b[k] & gt);
        }
    }
}

/// Masked 24-lane anti-diagonal Gotoh step for `BAND = 24` Phase 1/3 ramp-up/ramp-down.
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
#[inline(always)]
fn ad24_step_masked<const HAS_N: bool, const SCORE_ONLY: bool>(
    q24: &[u8; 24],
    r24: &[u8; 24],
    h_diag: &mut [i16; 24],
    h_f: &[i16; 24],
    f_in: &[i16; 24],
    h_e: &[i16; 24],
    e_in: &[i16; 24],
    f_out: &mut [i16; 24],
    e_out: &mut [i16; 24],
    rm_in: &[i16; 24],
    ro_in: &[i16; 24],
    rm_out: &mut [i16; 24],
    ro_out: &mut [i16; 24],
    col_b: &[i16; 24],
    alive: &[i16; 24],
    row1: &[i16; 24],
    match_sc: i16,
    mm_pen: i16,
    ambig_sc: i16,
    gap_oe: i16,
    gap_e: i16,
    clip_pen: i16,
    tb_out: Option<&mut [u8; 24]>,
) {
    if SCORE_ONLY {
        for k in 0..24 {
            let qb = q24[k];
            let rb = r24[k];
            let mut sub = if qb == rb { match_sc } else { mm_pen };
            if HAS_N && (qb == b'N' || rb == b'N') {
                sub = ambig_sc;
            }
            let not_r1 = !row1[k];
            let hd = (h_diag[k] & not_r1).saturating_add(sub);
            let f_raw = h_f[k]
                .saturating_add(gap_oe)
                .max(f_in[k].saturating_add(gap_e));
            let e_raw = h_e[k]
                .saturating_add(gap_oe)
                .max(e_in[k].saturating_add(gap_e));
            let h_raw = hd.max(f_raw).max(e_raw).max((clip_pen & not_r1) + sub);
            let a = alive[k];
            let na = !a;
            let h_val = (h_raw & a) | (NEG_INF_I16 & na);
            h_diag[k] = h_val;
            f_out[k] = (f_raw & a) | (NEG_INF_I16 & na);
            e_out[k] = (e_raw & a) | (NEG_INF_I16 & na);
            let cur_rm = rm_in[k];
            let gt = -((h_val > cur_rm) as i16);
            rm_out[k] = cur_rm.max(h_val);
            ro_out[k] = (ro_in[k] & !gt) | (col_b[k] & gt);
        }
    } else if let Some(tb) = tb_out {
        for k in 0..24 {
            let qb = q24[k];
            let rb = r24[k];
            let mut sub = if qb == rb { match_sc } else { mm_pen };
            if HAS_N && (qb == b'N' || rb == b'N') {
                sub = ambig_sc;
            }
            let not_r1 = !row1[k];
            let hd = (h_diag[k] & not_r1).saturating_add(sub);
            let open_f = h_f[k].saturating_add(gap_oe);
            let ext_f = f_in[k].saturating_add(gap_e);
            let f_raw = open_f.max(ext_f);
            let open_e = h_e[k].saturating_add(gap_oe);
            let ext_e = e_in[k].saturating_add(gap_e);
            let e_raw = open_e.max(ext_e);
            let local_start = (clip_pen & not_r1) + sub;
            let mut val = hd;
            let mut src = 1u8;
            if f_raw > val {
                val = f_raw;
                src = 2u8;
            }
            if e_raw > val {
                val = e_raw;
                src = 3u8;
            }
            if local_start > val {
                val = local_start;
                src = 0u8;
            }
            let e_bit = if ext_e > open_e { 1u8 << 2 } else { 0u8 };
            let f_bit = if ext_f >= open_f { 1u8 << 3 } else { 0u8 };
            let a = alive[k];
            let na = !a;
            let h_val = (val & a) | (NEG_INF_I16 & na);
            h_diag[k] = h_val;
            f_out[k] = (f_raw & a) | (NEG_INF_I16 & na);
            e_out[k] = (e_raw & a) | (NEG_INF_I16 & na);
            tb[k] = (src | e_bit | f_bit) & (a as u8);
            let cur_rm = rm_in[k];
            let gt = -((h_val > cur_rm) as i16);
            rm_out[k] = cur_rm.max(h_val);
            ro_out[k] = (ro_in[k] & !gt) | (col_b[k] & gt);
        }
    }
}

const EVEN_B_24: [i16; 24] = [
    0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 32, 34, 36, 38, 40, 42, 44, 46,
];
const ODD_B_24: [i16; 24] = [
    1, 3, 5, 7, 9, 11, 13, 15, 17, 19, 21, 23, 25, 27, 29, 31, 33, 35, 37, 39, 41, 43, 45, 47,
];
const ZERO_24: [i16; 24] = [0i16; 24];

/// Full-alignment zero-scalar-boundary anti-diagonal wavefront for `BAND = 24` when `r` covers
/// the entire `±24` band (`diag_offset >= 24 && qlen + diag_offset + 24 <= rlen`) and `qlen >= 26`.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn run_fast_b24<const HAS_N: bool, const SCORE_ONLY: bool>(
    qlen: usize,
    diag_offset: i32,
    q_rev_padded: &[u8],
    r: &[u8],
    match_sc: i16,
    mm_pen: i16,
    ambig_sc: i16,
    gap_oe: i16,
    gap_e: i16,
    clip_pen: i16,
    cfg: &GotohConfig,
    min_score: i32,
    dp_tb: &mut [u8],
) -> (i32, usize, usize) {
    let mut he = NEG_INIT_25;
    let mut ee = NEG_INIT_25;
    let mut fe = NEG_INIT_25;
    let mut ho_pad = NEG_INIT_25;
    let mut eo_pad = NEG_INIT_25;
    let mut fo = [NEG_INF_I16; 24];
    let mut rm_pad = NEG_INIT_25;
    let mut ro_pad = [0i16; 25];
    let mut rm_e = [NEG_INF_I16; 24];
    let mut ro_e = [0i16; 24];

    let match_i32 = cfg.match_score;
    let mm_i32 = cfg.mismatch_penalty;
    let ambig_i32 = cfg.ambig_score;
    let gap_oe_i32 = cfg.gap_open + cfg.gap_extend;
    let gap_e_i32 = cfg.gap_extend;
    let clip_i32 = cfg.clip_penalty;

    let mut best_score = 0i32;
    let mut target_score = best_score.max(min_score - 1);
    let mut best_i = 0usize;
    let mut best_j = 0usize;

    let num_t = qlen + 24;
    let r_lo = (diag_offset - 24) as usize;
    let mut q_wins = q_rev_padded[..qlen + 48].windows(25).rev();
    let mut r_wins = r[r_lo..r_lo + qlen + 48].windows(25);
    let mut tb_chunks = if !SCORE_ONLY {
        dp_tb[..num_t * 49].chunks_exact_mut(49)
    } else {
        [].chunks_exact_mut(49)
    };

    // Phase 1: Ramp-up steps `s = 0..24` (`t = -11..=12`), 100% vectorized!
    let mut alive = [0i16; 24];
    let mut row1 = [0i16; 24];
    for s in 0..24usize {
        alive[s] = -1;
        row1[s] = -1;

        let q25: &[u8; 25] = q_wins.next().unwrap().try_into().unwrap();
        let r25: &[u8; 25] = r_wins.next().unwrap().try_into().unwrap();
        let q24: &[u8; 24] = q25[0..24].try_into().unwrap();
        let re24: &[u8; 24] = r25[0..24].try_into().unwrap();
        let ro24: &[u8; 24] = r25[1..25].try_into().unwrap();

        let (tb_e_opt, tb_e24_slot, tb_o_opt) = if !SCORE_ONLY {
            let slot = tb_chunks.next().unwrap();
            let (e_part, rest) = slot.split_at_mut(24);
            let (e24, o_part) = rest.split_at_mut(1);
            (
                Some(e_part.try_into().unwrap()),
                Some(&mut e24[0]),
                Some(o_part.try_into().unwrap()),
            )
        } else {
            (None, None, None)
        };

        ad24_step_masked::<HAS_N, SCORE_ONLY>(
            q24,
            re24,
            (&mut he[0..24]).try_into().unwrap(),
            ho_pad[1..25].try_into().unwrap(),
            &fo,
            ho_pad[0..24].try_into().unwrap(),
            eo_pad[0..24].try_into().unwrap(),
            (&mut fe[0..24]).try_into().unwrap(),
            (&mut ee[0..24]).try_into().unwrap(),
            rm_pad[0..24].try_into().unwrap(),
            ro_pad[0..24].try_into().unwrap(),
            &mut rm_e,
            &mut ro_e,
            &EVEN_B_24,
            &alive,
            &row1,
            match_sc,
            mm_pen,
            ambig_sc,
            gap_oe,
            gap_e,
            clip_pen,
            tb_e_opt,
        );
        if let Some(s24) = tb_e24_slot {
            *s24 = 0;
        }
        ad24_step_masked::<HAS_N, SCORE_ONLY>(
            q24,
            ro24,
            (&mut ho_pad[1..25]).try_into().unwrap(),
            he[1..25].try_into().unwrap(),
            fe[1..25].try_into().unwrap(),
            he[0..24].try_into().unwrap(),
            ee[0..24].try_into().unwrap(),
            &mut fo,
            (&mut eo_pad[1..25]).try_into().unwrap(),
            &rm_e,
            &ro_e,
            (&mut rm_pad[1..25]).try_into().unwrap(),
            (&mut ro_pad[1..25]).try_into().unwrap(),
            &ODD_B_24,
            &alive,
            &row1,
            match_sc,
            mm_pen,
            ambig_sc,
            gap_oe,
            gap_e,
            clip_pen,
            tb_o_opt,
        );
        row1[s] = 0;
    }

    // Transition step `s = 24` (`t = 13`): lanes `0..24` interior, edge lane `24` is `ci = 1`.
    let mut aborted = false;
    {
        let q25: &[u8; 25] = q_wins.next().unwrap().try_into().unwrap();
        let r25: &[u8; 25] = r_wins.next().unwrap().try_into().unwrap();
        let q24: &[u8; 24] = q25[0..24].try_into().unwrap();
        let re24: &[u8; 24] = r25[0..24].try_into().unwrap();
        let ro24: &[u8; 24] = r25[1..25].try_into().unwrap();

        let prev_done_rm = rm_pad[24];
        let prev_done_ro = ro_pad[24];

        let (tb_e_opt, tb_e24_slot, tb_o_opt) = if !SCORE_ONLY {
            let slot = tb_chunks.next().unwrap();
            let (e_part, rest) = slot.split_at_mut(24);
            let (e24, o_part) = rest.split_at_mut(1);
            (
                Some(e_part.try_into().unwrap()),
                Some(&mut e24[0]),
                Some(o_part.try_into().unwrap()),
            )
        } else {
            (None, None, None)
        };

        ad24_step::<HAS_N, SCORE_ONLY>(
            q24,
            re24,
            (&mut he[0..24]).try_into().unwrap(),
            ho_pad[1..25].try_into().unwrap(),
            &fo,
            ho_pad[0..24].try_into().unwrap(),
            eo_pad[0..24].try_into().unwrap(),
            (&mut fe[0..24]).try_into().unwrap(),
            (&mut ee[0..24]).try_into().unwrap(),
            rm_pad[0..24].try_into().unwrap(),
            ro_pad[0..24].try_into().unwrap(),
            &mut rm_e,
            &mut ro_e,
            &EVEN_B_24,
            match_sc,
            mm_pen,
            ambig_sc,
            gap_oe,
            gap_e,
            clip_pen,
            tb_e_opt,
        );
        let (he24_new, ee24_new, tb_e24) = ad_edge_even::<HAS_N, SCORE_ONLY>(
            q25[24], r25[24], 0i16, ho_pad[24], eo_pad[24], match_i32, mm_i32, ambig_i32,
            gap_oe_i32, gap_e_i32, 0i32,
        );
        he[24] = he24_new;
        ee[24] = ee24_new;
        fe[24] = NEG_INF_I16;
        if let Some(s24) = tb_e24_slot {
            *s24 = tb_e24;
        }
        ad24_step::<HAS_N, SCORE_ONLY>(
            q24,
            ro24,
            (&mut ho_pad[1..25]).try_into().unwrap(),
            he[1..25].try_into().unwrap(),
            fe[1..25].try_into().unwrap(),
            he[0..24].try_into().unwrap(),
            ee[0..24].try_into().unwrap(),
            &mut fo,
            (&mut eo_pad[1..25]).try_into().unwrap(),
            &rm_e,
            &ro_e,
            (&mut rm_pad[1..25]).try_into().unwrap(),
            (&mut ro_pad[1..25]).try_into().unwrap(),
            &ODD_B_24,
            match_sc,
            mm_pen,
            ambig_sc,
            gap_oe,
            gap_e,
            clip_pen,
            tb_o_opt,
        );

        let (row_max, row_b) = if he24_new > prev_done_rm {
            (he24_new, 48i16)
        } else {
            (prev_done_rm, prev_done_ro)
        };
        let end_sc = (row_max as i32) + clip_i32;
        if end_sc > best_score {
            best_score = end_sc;
            target_score = end_sc.max(min_score - 1);
            best_i = 1;
            best_j = (1 + diag_offset - 24 + row_b as i32) as usize;
        }
        let max_future = (row_max as i32).max(clip_i32) + ((qlen - 1) as i32) * match_i32;
        if max_future <= target_score {
            aborted = true;
        }
    }

    // Phase 2: Pure unmasked interior wavefront (`t = 14..=qlen - 12`, `qlen - 25` steps).
    let mut i_done = 2usize;
    let mut rem_score = ((qlen - 2) as i32) * match_i32;
    if !aborted {
        let n_interior = qlen - 25;
        for _ in 0..n_interior {
            let q25: &[u8; 25] = q_wins.next().unwrap().try_into().unwrap();
            let r25: &[u8; 25] = r_wins.next().unwrap().try_into().unwrap();
            let q24: &[u8; 24] = q25[0..24].try_into().unwrap();
            let re24: &[u8; 24] = r25[0..24].try_into().unwrap();
            let ro24: &[u8; 24] = r25[1..25].try_into().unwrap();

            let prev_done_rm = rm_pad[24];
            let prev_done_ro = ro_pad[24];

            let (tb_e_opt, tb_e24_slot, tb_o_opt) = if !SCORE_ONLY {
                let slot = tb_chunks.next().unwrap();
                let (e_part, rest) = slot.split_at_mut(24);
                let (e24, o_part) = rest.split_at_mut(1);
                (
                    Some(e_part.try_into().unwrap()),
                    Some(&mut e24[0]),
                    Some(o_part.try_into().unwrap()),
                )
            } else {
                (None, None, None)
            };

            ad24_step::<HAS_N, SCORE_ONLY>(
                q24,
                re24,
                (&mut he[0..24]).try_into().unwrap(),
                ho_pad[1..25].try_into().unwrap(),
                &fo,
                ho_pad[0..24].try_into().unwrap(),
                eo_pad[0..24].try_into().unwrap(),
                (&mut fe[0..24]).try_into().unwrap(),
                (&mut ee[0..24]).try_into().unwrap(),
                rm_pad[0..24].try_into().unwrap(),
                ro_pad[0..24].try_into().unwrap(),
                &mut rm_e,
                &mut ro_e,
                &EVEN_B_24,
                match_sc,
                mm_pen,
                ambig_sc,
                gap_oe,
                gap_e,
                clip_pen,
                tb_e_opt,
            );
            let (he24_new, ee24_new, tb_e24) = ad_edge_even::<HAS_N, SCORE_ONLY>(
                q25[24], r25[24], he[24], ho_pad[24], eo_pad[24], match_i32, mm_i32, ambig_i32,
                gap_oe_i32, gap_e_i32, clip_i32,
            );
            he[24] = he24_new;
            ee[24] = ee24_new;
            fe[24] = NEG_INF_I16;
            if let Some(s24) = tb_e24_slot {
                *s24 = tb_e24;
            }
            ad24_step::<HAS_N, SCORE_ONLY>(
                q24,
                ro24,
                (&mut ho_pad[1..25]).try_into().unwrap(),
                he[1..25].try_into().unwrap(),
                fe[1..25].try_into().unwrap(),
                he[0..24].try_into().unwrap(),
                ee[0..24].try_into().unwrap(),
                &mut fo,
                (&mut eo_pad[1..25]).try_into().unwrap(),
                &rm_e,
                &ro_e,
                (&mut rm_pad[1..25]).try_into().unwrap(),
                (&mut ro_pad[1..25]).try_into().unwrap(),
                &ODD_B_24,
                match_sc,
                mm_pen,
                ambig_sc,
                gap_oe,
                gap_e,
                clip_pen,
                tb_o_opt,
            );

            let (row_max, row_b) = if he24_new > prev_done_rm {
                (he24_new, 48i16)
            } else {
                (prev_done_rm, prev_done_ro)
            };
            let end_sc = (row_max as i32) + clip_i32;
            if end_sc > best_score {
                best_score = end_sc;
                target_score = end_sc.max(min_score - 1);
                best_i = i_done;
                best_j = (i_done as i32 + diag_offset - 24 + row_b as i32) as usize;
            }
            let max_future = (row_max as i32).max(clip_i32) + rem_score;
            if max_future <= target_score {
                aborted = true;
                break;
            }
            i_done += 1;
            rem_score -= match_i32;
        }
    }

    // Phase 3: Ramp-down steps `s = 0..23` (`t = qlen - 11..=qlen + 11`), 100% vectorized!
    if !aborted {
        let mut alive_down = [-1i16; 24];
        for s in 0..23usize {
            alive_down[s] = 0;

            let q25: &[u8; 25] = q_wins.next().unwrap().try_into().unwrap();
            let r25: &[u8; 25] = r_wins.next().unwrap().try_into().unwrap();
            let q24: &[u8; 24] = q25[0..24].try_into().unwrap();
            let re24: &[u8; 24] = r25[0..24].try_into().unwrap();
            let ro24: &[u8; 24] = r25[1..25].try_into().unwrap();

            let prev_done_rm = rm_pad[24];
            let prev_done_ro = ro_pad[24];

            let (tb_e_opt, tb_e24_slot, tb_o_opt) = if !SCORE_ONLY {
                let slot = tb_chunks.next().unwrap();
                let (e_part, rest) = slot.split_at_mut(24);
                let (e24, o_part) = rest.split_at_mut(1);
                (
                    Some(e_part.try_into().unwrap()),
                    Some(&mut e24[0]),
                    Some(o_part.try_into().unwrap()),
                )
            } else {
                (None, None, None)
            };

            ad24_step_masked::<HAS_N, SCORE_ONLY>(
                q24,
                re24,
                (&mut he[0..24]).try_into().unwrap(),
                ho_pad[1..25].try_into().unwrap(),
                &fo,
                ho_pad[0..24].try_into().unwrap(),
                eo_pad[0..24].try_into().unwrap(),
                (&mut fe[0..24]).try_into().unwrap(),
                (&mut ee[0..24]).try_into().unwrap(),
                rm_pad[0..24].try_into().unwrap(),
                ro_pad[0..24].try_into().unwrap(),
                &mut rm_e,
                &mut ro_e,
                &EVEN_B_24,
                &alive_down,
                &ZERO_24,
                match_sc,
                mm_pen,
                ambig_sc,
                gap_oe,
                gap_e,
                clip_pen,
                tb_e_opt,
            );
            let (he24_new, ee24_new, tb_e24) = ad_edge_even::<HAS_N, SCORE_ONLY>(
                q25[24], r25[24], he[24], ho_pad[24], eo_pad[24], match_i32, mm_i32, ambig_i32,
                gap_oe_i32, gap_e_i32, clip_i32,
            );
            he[24] = he24_new;
            ee[24] = ee24_new;
            fe[24] = NEG_INF_I16;
            if let Some(s24) = tb_e24_slot {
                *s24 = tb_e24;
            }
            ad24_step_masked::<HAS_N, SCORE_ONLY>(
                q24,
                ro24,
                (&mut ho_pad[1..25]).try_into().unwrap(),
                he[1..25].try_into().unwrap(),
                fe[1..25].try_into().unwrap(),
                he[0..24].try_into().unwrap(),
                ee[0..24].try_into().unwrap(),
                &mut fo,
                (&mut eo_pad[1..25]).try_into().unwrap(),
                &rm_e,
                &ro_e,
                (&mut rm_pad[1..25]).try_into().unwrap(),
                (&mut ro_pad[1..25]).try_into().unwrap(),
                &ODD_B_24,
                &alive_down,
                &ZERO_24,
                match_sc,
                mm_pen,
                ambig_sc,
                gap_oe,
                gap_e,
                clip_pen,
                tb_o_opt,
            );

            let (row_max, row_b) = if he24_new > prev_done_rm {
                (he24_new, 48i16)
            } else {
                (prev_done_rm, prev_done_ro)
            };
            let end_sc = (row_max as i32) + clip_i32;
            if end_sc > best_score {
                best_score = end_sc;
                target_score = end_sc.max(min_score - 1);
                best_i = i_done;
                best_j = (i_done as i32 + diag_offset - 24 + row_b as i32) as usize;
            }
            let max_future = (row_max as i32).max(clip_i32) + rem_score;
            if max_future <= target_score {
                aborted = true;
                break;
            }
            i_done += 1;
            rem_score -= match_i32;
        }
    }

    // Final step (`t = qlen + 12`): only edge lane `m = 24` (`ci = qlen`) is alive (`end_pen = 0`).
    if !aborted {
        let q25: &[u8; 25] = q_wins.next().unwrap().try_into().unwrap();
        let r25: &[u8; 25] = r_wins.next().unwrap().try_into().unwrap();
        let (he24_new, _, tb_e24) = ad_edge_even::<HAS_N, SCORE_ONLY>(
            q25[24], r25[24], he[24], ho_pad[24], eo_pad[24], match_i32, mm_i32, ambig_i32,
            gap_oe_i32, gap_e_i32, clip_i32,
        );
        if !SCORE_ONLY {
            let slot = tb_chunks.next().unwrap();
            slot[24] = tb_e24;
        }
        let (row_max, row_b) = if he24_new > rm_pad[24] {
            (he24_new, 48i16)
        } else {
            (rm_pad[24], ro_pad[24])
        };
        let end_sc = row_max as i32;
        if end_sc > best_score {
            best_score = end_sc;
            best_i = qlen;
            best_j = (qlen as i32 + diag_offset - 24 + row_b as i32) as usize;
        }
    }

    (best_score, best_i, best_j)
}

#[allow(clippy::too_many_arguments)]
#[inline(never)]
fn run_fast_b24_long<const HAS_N: bool, const SCORE_ONLY: bool>(
    q: &[u8],
    r: &[u8],
    diag_offset: i32,
    match_sc: i16,
    mm_pen: i16,
    ambig_sc: i16,
    gap_oe: i16,
    gap_e: i16,
    clip_pen: i16,
    cfg: &GotohConfig,
    min_score: i32,
    dp_tb: &mut [u8],
) -> (i32, usize, usize) {
    let qlen = q.len();
    let mut q_buf = [0u8; 560];
    for (dst, &src) in q_buf[24..24 + qlen].iter_mut().zip(q.iter().rev()) {
        *dst = src;
    }
    run_fast_b24::<HAS_N, SCORE_ONLY>(
        qlen,
        diag_offset,
        &q_buf[..qlen + 48],
        r,
        match_sc,
        mm_pen,
        ambig_sc,
        gap_oe,
        gap_e,
        clip_pen,
        cfg,
        min_score,
        dp_tb,
    )
}

#[allow(clippy::needless_range_loop)]
fn extend_banded_gotoh_i16_antidiag<
    const HAS_N: bool,
    const SCORE_ONLY: bool,
    const BAND: usize,
    const WIDTH: usize,
    const BP1: usize,
>(
    q: &[u8],
    r: &[u8],
    diag_offset: i32,
    min_score: i32,
    cfg: &GotohConfig,
    dp_tb: &mut Vec<u8>,
) -> Option<LinearHit> {
    debug_assert_eq!(WIDTH, 2 * BAND + 1);
    debug_assert_eq!(BP1, BAND + 1);

    let qlen = q.len();
    let rlen = r.len();
    let band_i32 = BAND as i32;
    let half = (BAND / 2) as i32;

    if 1 + diag_offset - band_i32 > rlen as i32 || (qlen as i32) + diag_offset + band_i32 < 1 {
        return None;
    }

    let match_sc = cfg.match_score as i16;
    let mm_pen = cfg.mismatch_penalty as i16;
    let ambig_sc = cfg.ambig_score as i16;
    let gap_oe = (cfg.gap_open + cfg.gap_extend) as i16;
    let gap_e = cfg.gap_extend as i16;
    let clip_pen = cfg.clip_penalty as i16;

    let t_min = 1 - half;
    let t_max = (qlen as i32) + half;
    let num_t = (t_max - t_min + 1) as usize;

    if !SCORE_ONLY {
        let need_tb = num_t * WIDTH;
        if dp_tb.len() < need_tb {
            dp_tb.resize(need_tb, 0u8);
        }
    }

    let (best_score, best_i, best_j) = if BAND == 8
        && qlen >= 10
        && diag_offset >= 8
        && (qlen as i32) + diag_offset + 8 <= rlen as i32
    {
        if qlen <= 174 {
            let mut q_buf = [0u8; 192];
            for (dst, &src) in q_buf[8..8 + qlen].iter_mut().zip(q.iter().rev()) {
                *dst = src;
            }
            run_fast_b8::<HAS_N, SCORE_ONLY>(
                qlen,
                diag_offset,
                &q_buf[..qlen + 16],
                r,
                match_sc,
                mm_pen,
                ambig_sc,
                gap_oe,
                gap_e,
                clip_pen,
                cfg,
                min_score,
                dp_tb,
            )
        } else {
            run_fast_b8_long::<HAS_N, SCORE_ONLY>(
                q,
                r,
                diag_offset,
                match_sc,
                mm_pen,
                ambig_sc,
                gap_oe,
                gap_e,
                clip_pen,
                cfg,
                min_score,
                dp_tb,
            )
        }
    } else if BAND == 24
        && qlen >= 26
        && diag_offset >= 24
        && (qlen as i32) + diag_offset + 24 <= rlen as i32
    {
        if qlen <= 174 {
            let mut q_buf = [0u8; 224];
            for (dst, &src) in q_buf[24..24 + qlen].iter_mut().zip(q.iter().rev()) {
                *dst = src;
            }
            run_fast_b24::<HAS_N, SCORE_ONLY>(
                qlen,
                diag_offset,
                &q_buf[..qlen + 48],
                r,
                match_sc,
                mm_pen,
                ambig_sc,
                gap_oe,
                gap_e,
                clip_pen,
                cfg,
                min_score,
                dp_tb,
            )
        } else {
            run_fast_b24_long::<HAS_N, SCORE_ONLY>(
                q,
                r,
                diag_offset,
                match_sc,
                mm_pen,
                ambig_sc,
                gap_oe,
                gap_e,
                clip_pen,
                cfg,
                min_score,
                dp_tb,
            )
        }
    } else {
        extend_banded_gotoh_i16_antidiag_general::<HAS_N, SCORE_ONLY, BAND, WIDTH, BP1>(
            q,
            r,
            diag_offset,
            min_score,
            match_sc,
            mm_pen,
            ambig_sc,
            gap_oe,
            gap_e,
            clip_pen,
            cfg,
            dp_tb,
        )
    };

    if best_score < min_score || best_score <= 0 || best_i == 0 {
        return None;
    }
    if SCORE_ONLY {
        let ref_len = best_i.min(best_j).max(1);
        let ref_start = best_j.saturating_sub(ref_len);
        return Some(LinearHit {
            score: best_score,
            ref_start,
            ref_len,
            mismatches: 0,
            indels: 0,
            left_clip: 0,
            right_clip: 0,
            cigar: SmallVec::new(),
        });
    }
    traceback_banded_gotoh_antidiag::<HAS_N, BAND, WIDTH>(
        q,
        r,
        diag_offset,
        t_min,
        dp_tb,
        best_score,
        best_i,
        best_j,
    )
}

/// Cold boundary-capable anti-diagonal fallback for edge-clipped `r` or very short `qlen`.
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
#[inline(never)]
fn extend_banded_gotoh_i16_antidiag_general<
    const HAS_N: bool,
    const SCORE_ONLY: bool,
    const BAND: usize,
    const WIDTH: usize,
    const BP1: usize,
>(
    q: &[u8],
    r: &[u8],
    diag_offset: i32,
    min_score: i32,
    match_sc: i16,
    mm_pen: i16,
    ambig_sc: i16,
    gap_oe: i16,
    gap_e: i16,
    clip_pen: i16,
    cfg: &GotohConfig,
    dp_tb: &mut [u8],
) -> (i32, usize, usize) {
    let qlen = q.len();
    let band_i32 = BAND as i32;
    let half = (BAND / 2) as i32;
    let t_min = 1 - half;
    let t_max = (qlen as i32) + half;

    let mut he = [0i16; BP1];
    let mut ee = [0i16; BP1];
    let mut fe = [0i16; BP1];
    let mut ho_pad = [0i16; BP1];
    let mut eo_pad = [0i16; BP1];
    let mut fo = [0i16; BAND];
    let mut rm = [0i16; BAND];
    let mut ro = [0i16; BAND];
    he.copy_from_slice(&NEG_INIT_25[..BP1]);
    ee.copy_from_slice(&NEG_INIT_25[..BP1]);
    fe.copy_from_slice(&NEG_INIT_25[..BP1]);
    ho_pad.copy_from_slice(&NEG_INIT_25[..BP1]);
    eo_pad.copy_from_slice(&NEG_INIT_25[..BP1]);
    fo.copy_from_slice(&NEG_INIT_25[..BAND]);
    rm.copy_from_slice(&NEG_INIT_25[..BAND]);

    let mut best_score = 0i32;
    let mut target_score = best_score.max(min_score - 1);
    let mut best_i = 0usize;
    let mut best_j = 0usize;

    for t in t_min..=t_max {
        let tb_step = if SCORE_ONLY {
            None
        } else {
            let off = ((t - t_min) as usize) * WIDTH;
            Some(&mut dp_tb[off..off + WIDTH])
        };
        let (done_rm, done_ro) = step_antidiag_boundary::<HAS_N, SCORE_ONLY, BAND, BP1>(
            t,
            q,
            r,
            diag_offset,
            match_sc,
            mm_pen,
            ambig_sc,
            gap_oe,
            gap_e,
            clip_pen,
            &mut he,
            &mut ee,
            &mut fe,
            &mut ho_pad,
            &mut eo_pad,
            &mut fo,
            &mut rm,
            &mut ro,
            tb_step,
        );
        let i_done = t - half;
        if i_done >= 1 && i_done <= qlen as i32 {
            let end_pen = if i_done == qlen as i32 {
                0
            } else {
                cfg.clip_penalty
            };
            let end_sc = (done_rm as i32) + end_pen;
            if end_sc > best_score {
                best_score = end_sc;
                target_score = best_score.max(min_score - 1);
                best_i = i_done as usize;
                best_j = (i_done + diag_offset - band_i32 + done_ro as i32) as usize;
            }
            let rem = (qlen as i32) - i_done;
            if rem > 0 {
                let max_future = (done_rm as i32).max(cfg.clip_penalty) + rem * cfg.match_score;
                if max_future <= target_score {
                    break;
                }
            }
        }
    }

    (best_score, best_i, best_j)
}

#[allow(clippy::too_many_arguments)]
fn traceback_banded_gotoh_antidiag<const HAS_N: bool, const BAND: usize, const WIDTH: usize>(
    q: &[u8],
    r: &[u8],
    diag_offset: i32,
    t_min: i32,
    dp_tb: &[u8],
    best_score: i32,
    best_i: usize,
    best_j: usize,
) -> Option<LinearHit> {
    let qlen = q.len();
    let bp1 = BAND + 1;
    let mut ops_rev: SmallVec<[CigarOp; 8]> = SmallVec::new();
    let right_clip_usize = qlen - best_i;
    let right_clip = right_clip_usize.min(u16::MAX as usize) as u16;
    push_cigar_run(&mut ops_rev, right_clip_usize, CigarOp::SoftClip);

    let mut ci = best_i;
    let mut cj = best_j;
    let mut state = 0u8;
    let mut mismatches = 0u16;
    let mut indels = 0u16;

    // Register run-length accumulator (0=none, 1=Match, 2=Ins, 3=Del) to avoid 150× `SmallVec` ops.
    let mut cur_op = 0u8;
    let mut cur_len = 0usize;
    #[inline(always)]
    fn flush_run(ops: &mut SmallVec<[CigarOp; 8]>, op: u8, len: usize) {
        if len > 0 {
            match op {
                1 => push_cigar_run(ops, len, CigarOp::Match),
                2 => push_cigar_run(ops, len, CigarOp::Ins),
                _ => push_cigar_run(ops, len, CigarOp::Del),
            }
        }
    }

    while ci > 0 && cj > 0 {
        let j_rel = (cj as i32) - diag_offset;
        let k_signed = j_rel - (ci as i32) + (BAND as i32);
        if k_signed < 0 || k_signed >= WIDTH as i32 {
            break;
        }
        let s = (ci as i32) + j_rel;
        let t = s >> 1;
        let is_odd = (s & 1) as usize;
        let m = (k_signed >> 1) as usize;
        let mut tb_idx = ((t - t_min) as usize) * WIDTH + is_odd * bp1 + m;

        // Fast inner diagonal match/mismatch run: `tb_idx -= WIDTH` per base with zero recomputation!
        if state == 0 {
            let tb = dp_tb[tb_idx];
            let src = tb & 0x03;
            if src == 1 {
                if cur_op != 1 {
                    flush_run(&mut ops_rev, cur_op, cur_len);
                    cur_op = 1;
                    cur_len = 0;
                }
                loop {
                    let qb = q[ci - 1];
                    let rb = r[cj - 1];
                    if qb != rb && (!HAS_N || (qb != b'N' && rb != b'N')) {
                        mismatches = mismatches.saturating_add(1);
                    }
                    cur_len += 1;
                    ci -= 1;
                    cj -= 1;
                    if ci == 0 || cj == 0 || tb_idx < WIDTH {
                        break;
                    }
                    tb_idx -= WIDTH;
                    if (dp_tb[tb_idx] & 0x03) != 1 {
                        break;
                    }
                }
                continue;
            } else if src == 0 {
                let qb = q[ci - 1];
                let rb = r[cj - 1];
                if qb != rb && (!HAS_N || (qb != b'N' && rb != b'N')) {
                    mismatches = mismatches.saturating_add(1);
                }
                if cur_op == 1 {
                    cur_len += 1;
                } else {
                    flush_run(&mut ops_rev, cur_op, cur_len);
                    cur_op = 1;
                    cur_len = 1;
                }
                ci -= 1;
                cj -= 1;
                break;
            } else if src == 2 {
                if cur_op == 2 {
                    cur_len += 1;
                } else {
                    flush_run(&mut ops_rev, cur_op, cur_len);
                    cur_op = 2;
                    cur_len = 1;
                }
                indels = indels.saturating_add(1);
                let ext = (tb & (1 << 3)) != 0;
                ci -= 1;
                state = if ext { 2 } else { 0 };
            } else {
                if cur_op == 3 {
                    cur_len += 1;
                } else {
                    flush_run(&mut ops_rev, cur_op, cur_len);
                    cur_op = 3;
                    cur_len = 1;
                }
                indels = indels.saturating_add(1);
                let ext = (tb & (1 << 2)) != 0;
                cj -= 1;
                state = if ext { 1 } else { 0 };
            }
        } else if state == 1 {
            let tb = dp_tb[tb_idx];
            let ext = (tb & (1 << 2)) != 0;
            if cur_op == 3 {
                cur_len += 1;
            } else {
                flush_run(&mut ops_rev, cur_op, cur_len);
                cur_op = 3;
                cur_len = 1;
            }
            indels = indels.saturating_add(1);
            cj -= 1;
            state = if ext { 1 } else { 0 };
        } else {
            let tb = dp_tb[tb_idx];
            let ext = (tb & (1 << 3)) != 0;
            if cur_op == 2 {
                cur_len += 1;
            } else {
                flush_run(&mut ops_rev, cur_op, cur_len);
                cur_op = 2;
                cur_len = 1;
            }
            indels = indels.saturating_add(1);
            ci -= 1;
            state = if ext { 2 } else { 0 };
        }
    }
    flush_run(&mut ops_rev, cur_op, cur_len);

    let mut left_clip = ci.min(u16::MAX as usize) as u16;
    push_cigar_run(&mut ops_rev, ci, CigarOp::SoftClip);
    ops_rev.reverse();

    let mut ref_start = cj;
    let first_non_clip = ops_rev
        .iter()
        .find(|op| !matches!(op, CigarOp::SoftClip(_)));
    let cigar = if matches!(first_non_clip, Some(CigarOp::Match(_))) {
        ops_rev
    } else {
        let mut clean: SmallVec<[CigarOp; 8]> = SmallVec::new();
        let mut seen_match = false;
        for op in ops_rev {
            if !seen_match {
                match op {
                    CigarOp::SoftClip(n) => push_cigar(&mut clean, CigarOp::SoftClip(n)),
                    CigarOp::Ins(n) => {
                        left_clip = left_clip.saturating_add(n);
                        indels = indels.saturating_sub(n);
                        push_cigar(&mut clean, CigarOp::SoftClip(n));
                    }
                    CigarOp::Del(n) => {
                        ref_start += n as usize;
                        indels = indels.saturating_sub(n);
                    }
                    CigarOp::Match(n) => {
                        seen_match = true;
                        push_cigar(&mut clean, CigarOp::Match(n));
                    }
                }
            } else {
                push_cigar(&mut clean, op);
            }
        }
        clean
    };
    let ref_len = best_j.saturating_sub(ref_start);
    if ref_len == 0 {
        return None;
    }

    Some(LinearHit {
        score: best_score,
        ref_start,
        ref_len,
        mismatches,
        indels,
        left_clip,
        right_clip,
        cigar,
    })
}

/// Exact `i32` wide-band Gotoh affine-gap DP fallback (for arbitrary `band_width` or long reads).
pub fn extend_banded_gotoh_i32(
    q: &[u8],
    r: &[u8],
    diag_offset: i32,
    min_score: i32,
    cfg: &GotohConfig,
    scratch: &mut GotohScratch,
) -> Option<LinearHit> {
    let qlen = q.len();
    let rlen = r.len();
    let band = cfg.band_width.max(8);
    let width = 2 * band + 1;
    let gap_oe = cfg.gap_open + cfg.gap_extend;
    let gap_e = cfg.gap_extend;

    scratch.dp_h.clear();
    scratch.dp_h.resize(width, NEG_INF_I32);
    scratch.dp_prev_h.clear();
    scratch.dp_prev_h.resize(width, NEG_INF_I32);
    scratch.dp_f.clear();
    scratch.dp_f.resize(width, NEG_INF_I32);
    scratch.dp_prev_f.clear();
    scratch.dp_prev_f.resize(width, NEG_INF_I32);
    scratch.dp_tb.clear();
    scratch.dp_tb.resize((qlen + 1) * width, 0u8);

    for (b_idx, slot) in scratch.dp_h.iter_mut().enumerate().take(width) {
        let j = diag_offset + (b_idx as i32 - band as i32);
        if j >= 0 && j <= rlen as i32 {
            *slot = 0;
        }
    }

    let mut best_score = 0i32;
    let mut best_i = 0usize;
    let mut best_j = 0usize;

    for i in 1..=qlen {
        std::mem::swap(&mut scratch.dp_prev_h, &mut scratch.dp_h);
        std::mem::swap(&mut scratch.dp_prev_f, &mut scratch.dp_f);
        let qb = q[i - 1];
        let row_off = i * width;
        let mut e_cur = NEG_INF_I32;

        for b_idx in 0..width {
            let j = (i as i32) + diag_offset + (b_idx as i32 - band as i32);
            if j <= 0 || j > rlen as i32 {
                scratch.dp_h[b_idx] = NEG_INF_I32;
                scratch.dp_f[b_idx] = NEG_INF_I32;
                e_cur = NEG_INF_I32;
                scratch.dp_tb[row_off + b_idx] = 0;
                continue;
            }
            let ju = j as usize;
            let rb = r[ju - 1];
            let sub = if qb == b'N' || rb == b'N' {
                cfg.ambig_score
            } else if qb == rb {
                cfg.match_score
            } else {
                cfg.mismatch_penalty
            };

            let h_diag = if scratch.dp_prev_h[b_idx] > NEG_INF_I32 / 2 {
                scratch.dp_prev_h[b_idx] + sub
            } else {
                NEG_INF_I32
            };

            let (f_val, f_ext_bit) = if i > 1 && b_idx + 1 < width {
                let open = if scratch.dp_prev_h[b_idx + 1] > NEG_INF_I32 / 2 {
                    scratch.dp_prev_h[b_idx + 1] + gap_oe
                } else {
                    NEG_INF_I32
                };
                let ext = if scratch.dp_prev_f[b_idx + 1] > NEG_INF_I32 / 2 {
                    scratch.dp_prev_f[b_idx + 1] + gap_e
                } else {
                    NEG_INF_I32
                };
                if ext >= open && ext > NEG_INF_I32 / 2 {
                    (ext, 1u8 << 3)
                } else {
                    (open, 0u8)
                }
            } else {
                (NEG_INF_I32, 0u8)
            };
            scratch.dp_f[b_idx] = f_val;

            let (e_val, e_ext_bit) = if b_idx > 0 {
                let open = if scratch.dp_h[b_idx - 1] > NEG_INF_I32 / 2 {
                    scratch.dp_h[b_idx - 1] + gap_oe
                } else {
                    NEG_INF_I32
                };
                let ext = if e_cur > NEG_INF_I32 / 2 {
                    e_cur + gap_e
                } else {
                    NEG_INF_I32
                };
                if ext > open {
                    (ext, 1u8 << 2)
                } else {
                    (open, 0u8)
                }
            } else {
                (NEG_INF_I32, 0u8)
            };
            e_cur = e_val;

            let local_start = if i > 1 { cfg.clip_penalty + sub } else { sub };
            let mut best = h_diag;
            let mut src = 1u8;
            if f_val > best {
                best = f_val;
                src = 2u8;
            }
            if e_val > best {
                best = e_val;
                src = 3u8;
            }
            if local_start > best {
                best = local_start;
                src = 0u8;
            }
            scratch.dp_h[b_idx] = best;
            scratch.dp_tb[row_off + b_idx] = src | e_ext_bit | f_ext_bit;

            let end_sc = best + if i == qlen { 0 } else { cfg.clip_penalty };
            if end_sc > best_score {
                best_score = end_sc;
                best_i = i;
                best_j = ju;
            }
        }
    }

    if best_score < min_score || best_score <= 0 || best_i == 0 {
        return None;
    }
    traceback_banded_gotoh(
        q,
        r,
        diag_offset,
        band,
        &scratch.dp_tb,
        best_score,
        best_i,
        best_j,
    )
}

#[inline]
fn push_cigar_run(ops: &mut SmallVec<[CigarOp; 8]>, mut len: usize, make: fn(u16) -> CigarOp) {
    while len > 0 {
        let take = len.min(u16::MAX as usize) as u16;
        ops.push(make(take));
        len -= take as usize;
    }
}

#[inline]
fn push_cigar(ops: &mut SmallVec<[CigarOp; 8]>, op: CigarOp) {
    if let Some(last) = ops.last_mut() {
        match (last, op) {
            (CigarOp::Match(a), CigarOp::Match(b))
            | (CigarOp::Ins(a), CigarOp::Ins(b))
            | (CigarOp::Del(a), CigarOp::Del(b))
            | (CigarOp::SoftClip(a), CigarOp::SoftClip(b)) => {
                if let Some(sum) = a.checked_add(b) {
                    *a = sum;
                    return;
                }
                let rem = b - (u16::MAX - *a);
                *a = u16::MAX;
                if rem > 0 {
                    let tail = match op {
                        CigarOp::Match(_) => CigarOp::Match(rem),
                        CigarOp::Ins(_) => CigarOp::Ins(rem),
                        CigarOp::Del(_) => CigarOp::Del(rem),
                        CigarOp::SoftClip(_) => CigarOp::SoftClip(rem),
                    };
                    ops.push(tail);
                }
                return;
            }
            _ => {}
        }
    }
    ops.push(op);
}

#[allow(clippy::too_many_arguments)]
fn traceback_banded_gotoh(
    q: &[u8],
    r: &[u8],
    diag_offset: i32,
    band: usize,
    dp_tb: &[u8],
    best_score: i32,
    best_i: usize,
    best_j: usize,
) -> Option<LinearHit> {
    let qlen = q.len();
    let width = 2 * band + 1;
    let mut ops_rev: SmallVec<[CigarOp; 8]> = SmallVec::new();
    let right_clip_usize = qlen - best_i;
    let right_clip = right_clip_usize.min(u16::MAX as usize) as u16;
    push_cigar_run(&mut ops_rev, right_clip_usize, CigarOp::SoftClip);

    let mut ci = best_i;
    let mut cj = best_j;
    let mut state = 0u8;
    let mut mismatches = 0u16;
    let mut indels = 0u16;

    while ci > 0 && cj > 0 {
        let b_signed = (cj as i32) - (ci as i32) - diag_offset + (band as i32);
        if b_signed < 0 || b_signed >= width as i32 {
            break;
        }
        let b_idx = b_signed as usize;
        let tb = dp_tb[ci * width + b_idx];
        match state {
            0 => match tb & 0x03 {
                0 => {
                    if q[ci - 1] != r[cj - 1] && q[ci - 1] != b'N' && r[cj - 1] != b'N' {
                        mismatches = mismatches.saturating_add(1);
                    }
                    push_cigar(&mut ops_rev, CigarOp::Match(1));
                    ci -= 1;
                    cj -= 1;
                    break;
                }
                1 => {
                    if q[ci - 1] != r[cj - 1] && q[ci - 1] != b'N' && r[cj - 1] != b'N' {
                        mismatches = mismatches.saturating_add(1);
                    }
                    push_cigar(&mut ops_rev, CigarOp::Match(1));
                    ci -= 1;
                    cj -= 1;
                }
                2 => {
                    push_cigar(&mut ops_rev, CigarOp::Ins(1));
                    indels = indels.saturating_add(1);
                    let ext = (tb & (1 << 3)) != 0;
                    ci -= 1;
                    state = if ext { 2 } else { 0 };
                }
                _ => {
                    push_cigar(&mut ops_rev, CigarOp::Del(1));
                    indels = indels.saturating_add(1);
                    let ext = (tb & (1 << 2)) != 0;
                    cj -= 1;
                    state = if ext { 1 } else { 0 };
                }
            },
            1 => {
                let ext = (tb & (1 << 2)) != 0;
                push_cigar(&mut ops_rev, CigarOp::Del(1));
                indels = indels.saturating_add(1);
                cj -= 1;
                state = if ext { 1 } else { 0 };
            }
            _ => {
                let ext = (tb & (1 << 3)) != 0;
                push_cigar(&mut ops_rev, CigarOp::Ins(1));
                indels = indels.saturating_add(1);
                ci -= 1;
                state = if ext { 2 } else { 0 };
            }
        }
    }

    let mut left_clip = ci.min(u16::MAX as usize) as u16;
    push_cigar_run(&mut ops_rev, ci, CigarOp::SoftClip);
    ops_rev.reverse();

    let mut ref_start = cj;
    let mut clean: SmallVec<[CigarOp; 8]> = SmallVec::new();
    let mut seen_match = false;
    for op in ops_rev {
        if !seen_match {
            match op {
                CigarOp::SoftClip(n) => push_cigar(&mut clean, CigarOp::SoftClip(n)),
                CigarOp::Ins(n) => {
                    left_clip = left_clip.saturating_add(n);
                    indels = indels.saturating_sub(n);
                    push_cigar(&mut clean, CigarOp::SoftClip(n));
                }
                CigarOp::Del(n) => {
                    ref_start += n as usize;
                    indels = indels.saturating_sub(n);
                }
                CigarOp::Match(n) => {
                    seen_match = true;
                    push_cigar(&mut clean, CigarOp::Match(n));
                }
            }
        } else {
            push_cigar(&mut clean, op);
        }
    }
    let ref_len = best_j.saturating_sub(ref_start);
    if ref_len == 0 {
        return None;
    }

    Some(LinearHit {
        score: best_score,
        ref_start,
        ref_len,
        mismatches,
        indels,
        left_clip,
        right_clip,
        cigar: clean,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::mix64;

    #[test]
    fn test_gotoh_band8_band24_score_only_has_n_and_i32_parity() {
        let cfg = GotohConfig::default();
        let bases = *b"ACGT";
        let mut st = 0xCAFE_BABE_1234_5678u64;
        let mut r = vec![b'A'; 240];
        for b in &mut r {
            st = mix64(st);
            *b = bases[(st & 3) as usize];
        }

        // 1. 4-bp deletion + 2 SNPs (fits inside BAND=8, BAND=24, and i32)
        let mut q_del = Vec::new();
        q_del.extend_from_slice(&r[30..75]);
        q_del.extend_from_slice(&r[79..135]);
        q_del[10] = if q_del[10] == b'A' { b'G' } else { b'A' };
        q_del[60] = if q_del[60] == b'C' { b'T' } else { b'C' };

        let mut scratch = GotohScratch::new();
        let ks8 = extend_banded_gotoh(&q_del, &r, 30, false, false, 60, &cfg, &mut scratch).unwrap();
        let ks8_so = extend_banded_gotoh(&q_del, &r, 30, false, true, 60, &cfg, &mut scratch).unwrap();
        let ks24 = extend_banded_gotoh(&q_del, &r, 30, true, false, 60, &cfg, &mut scratch).unwrap();
        let ks24_so = extend_banded_gotoh(&q_del, &r, 30, true, true, 60, &cfg, &mut scratch).unwrap();
        let i32_ref = extend_banded_gotoh_i32(&q_del, &r, 30, 60, &cfg, &mut scratch).unwrap();

        assert_eq!(ks8, i32_ref);
        assert_eq!(ks24, i32_ref);
        assert_eq!(ks8_so.score, i32_ref.score);
        assert_eq!(ks24_so.score, i32_ref.score);
        assert!(ks8_so.cigar.is_empty());

        // 2. Large 16-bp insertion (exceeds BAND=8, captured by BAND=24 == i32) + 'N' base
        let mut q_ins = Vec::new();
        q_ins.extend_from_slice(&r[40..90]);
        q_ins.extend_from_slice(b"ACGTTGCANACGTTGC"); // 16-bp insertion with 'N'
        q_ins.extend_from_slice(&r[90..150]);
        let ks24_ins = extend_banded_gotoh(&q_ins, &r, 40, true, false, 60, &cfg, &mut scratch).unwrap();
        let ks24_ins_so = extend_banded_gotoh(&q_ins, &r, 40, true, true, 60, &cfg, &mut scratch).unwrap();
        let i32_ins = extend_banded_gotoh_i32(&q_ins, &r, 40, 60, &cfg, &mut scratch).unwrap();
        assert_eq!(ks24_ins, i32_ins);
        assert_eq!(ks24_ins_so.score, i32_ins.score);

        // 3. Ungapped XOR fast-path vs scalar Kadane parity
        for &mm_n in &[0usize, 1, 2, 3, 4] {
            for &q_in_r in &[-5i32, 0, 15, 110] {
                let mut q = r[15..115].to_vec();
                let flips = [0usize, 1, 50, 99];
                for &p in flips.iter().take(mm_n) {
                    q[p] = if q[p] == b'A' { b'C' } else { b'A' };
                }
                let q_start = (-q_in_r).max(0) as usize;
                let r_start = q_in_r.max(0) as usize;
                let ov = (q.len() as i32 - q_start as i32)
                    .min(r.len() as i32 - r_start as i32)
                    .max(0) as usize;
                let fast = extend_ungapped_ascii(&q, &r, q_in_r, &cfg);
                let slow = if ov > 0 {
                    extend_ungapped_ascii_scalar(&q, &r, q_start, r_start, ov, &cfg)
                } else {
                    None
                };
                assert_eq!(fast, slow, "mm={mm_n} q_in_r={q_in_r}");
            }
        }

        // 4. MAPQ monotonicity + uncapped short trimmed read behavior
        assert_eq!(compute_mapq(100, 100, 200, 1), 0);
        assert_eq!(compute_mapq_uncapped(100, 100, 200, 1), 0);
        assert!(compute_mapq(200, 0, 200, 1) >= 55);
        assert!(compute_mapq(200, 150, 200, 1) > compute_mapq(200, 195, 200, 1));
        assert_eq!(compute_mapq(60, 0, 60, 1), 39);
        assert_eq!(compute_mapq_uncapped(60, 0, 60, 1), 60);
    }

    #[test]
    fn test_gotoh_antidiag_exhaustive_parity_vs_i32() {
        let configs = [
            GotohConfig::default(),
            // Triggers `e_val == sub` tie at row `i == 1` (`match=2, mm=-5, gap_oe=-7`)
            GotohConfig {
                match_score: 2,
                mismatch_penalty: -5,
                gap_open: -6,
                gap_extend: -1,
                clip_penalty: -5,
                ambig_score: -1,
                band_width: KS_BAND,
                ..GotohConfig::default()
            },
            // Zero clip penalty & zero ambig score
            GotohConfig {
                match_score: 2,
                mismatch_penalty: -4,
                gap_open: -4,
                gap_extend: -1,
                clip_penalty: 0,
                ambig_score: 0,
                band_width: KS_BAND,
                ..GotohConfig::default()
            },
            // Equal gap_open == gap_extend & high clip penalty
            GotohConfig {
                match_score: 3,
                mismatch_penalty: -5,
                gap_open: -2,
                gap_extend: -2,
                clip_penalty: -15,
                ambig_score: -2,
                band_width: KS_BAND,
                ..GotohConfig::default()
            },
            // Positive ambig score
            GotohConfig {
                match_score: 4,
                mismatch_penalty: -6,
                gap_open: -8,
                gap_extend: -2,
                clip_penalty: -10,
                ambig_score: 1,
                band_width: KS_BAND,
                ..GotohConfig::default()
            },
        ];

        let special_qlens = [
            1, 2, 3, 7, 8, 9, 10, 11, 24, 25, 26, 27, 64, 150, 173, 174, 175, 176, 220,
        ];
        let bases = *b"ACGT";
        let mut seed = 0x5EED_F00D_1357_2468u64;
        let mut s_fast = GotohScratch::new();
        let mut s_ref = GotohScratch::new();

        for case_idx in 0..800usize {
            seed = mix64(seed);
            let cfg = &configs[(seed as usize) % configs.len()];
            seed = mix64(seed);
            let qlen = if case_idx % 2 == 0 {
                special_qlens[(seed as usize) % special_qlens.len()]
            } else {
                1 + ((seed as usize) % 210)
            };
            seed = mix64(seed);
            let rlen = match case_idx % 7 {
                0 => qlen,
                1 => (qlen / 2).max(1),
                2 => qlen + 16,
                3 => qlen + 48,
                4 => qlen + 80,
                5 => qlen + 200,
                _ => 1 + ((seed as usize) % 350),
            };
            let n_pct = match case_idx % 5 {
                1 => 4,
                2 => 10,
                _ => 0,
            };
            let mut r: Vec<u8> = if case_idx % 11 == 0 {
                let pat: &[u8] = match (seed >> 4) & 3 {
                    0 => b"AAAA",
                    1 => b"ATAT",
                    2 => b"CGCG",
                    _ => b"AAAG",
                };
                (0..rlen).map(|i| pat[i % pat.len()]).collect()
            } else {
                (0..rlen)
                    .map(|_| {
                        seed = mix64(seed);
                        if n_pct > 0 && (seed % 100) < n_pct {
                            b'N'
                        } else {
                            bases[((seed >> 8) & 3) as usize]
                        }
                    })
                    .collect()
            };
            if case_idx % 5 == 3 && rlen > 5 {
                // 'N' outside typical interior band to verify narrowed active-band memchr
                r[0] = b'N';
                r[rlen - 1] = b'N';
            }

            seed = mix64(seed);
            let diag_offset: i32 = match case_idx % 9 {
                0 => 8,
                1 => 7,
                2 => 24,
                3 => 23,
                4 => 0,
                5 => -((seed % 20) as i32),
                6 => (rlen as i32) - (qlen as i32) - 8,
                7 => (rlen as i32) - (qlen as i32) - 24,
                _ => {
                    let lo = -(qlen as i32).min(40);
                    let hi = (rlen as i32) + 20;
                    lo + ((seed as i32).abs() % (hi - lo + 1).max(1))
                }
            };

            let mut q = Vec::with_capacity(qlen);
            if case_idx % 6 == 0 {
                for _ in 0..qlen {
                    seed = mix64(seed);
                    if n_pct > 0 && (seed % 100) < n_pct {
                        q.push(b'N');
                    } else {
                        q.push(bases[((seed >> 8) & 3) as usize]);
                    }
                }
            } else {
                let mut rpos = diag_offset.clamp(0, rlen as i32) as usize;
                for i in 0..qlen {
                    seed = mix64(seed);
                    let act = seed % 22;
                    if act == 0 && i > 2 && i + 2 < qlen {
                        q.push(bases[((seed >> 8) & 3) as usize]);
                    } else if act == 1 && rpos + 3 < rlen {
                        rpos += 1 + (((seed >> 8) as usize) % 5);
                        if rpos < rlen {
                            q.push(r[rpos]);
                            rpos += 1;
                        } else {
                            q.push(b'A');
                        }
                    } else if act == 2 {
                        q.push(if n_pct > 0 && (seed & 8) != 0 {
                            b'N'
                        } else {
                            b"TGCA"[((seed >> 8) & 3) as usize]
                        });
                        if rpos < rlen {
                            rpos += 1;
                        }
                    } else if rpos < rlen {
                        q.push(r[rpos]);
                        rpos += 1;
                    } else {
                        q.push(bases[((seed >> 8) & 3) as usize]);
                    }
                }
                if case_idx % 6 == 4 && qlen > 20 {
                    for b in &mut q[..7] {
                        *b = b'T';
                    }
                    for b in &mut q[qlen - 9..] {
                        *b = b'G';
                    }
                }
            }
            if case_idx % 13 == 0 && !q.is_empty() {
                q[0] = b'N';
            }

            for &need_wide in &[false, true] {
                let mut ref_cfg = *cfg;
                ref_cfg.band_width = if need_wide { KS_BAND } else { KS_FAST_BAND };
                let ref_hit_1 =
                    extend_banded_gotoh_i32(&q, &r, diag_offset, 1, &ref_cfg, &mut s_ref);

                let thresholds: [i32; 4] = match &ref_hit_1 {
                    Some(h) => [1, h.score - 1, h.score, h.score + 1],
                    None => [1, 10, 25, 100],
                };
                for ms in thresholds {
                    let expected = ref_hit_1
                        .as_ref()
                        .filter(|h| h.score >= ms && h.score > 0)
                        .cloned();
                    let got_full = extend_banded_gotoh(
                        &q,
                        &r,
                        diag_offset,
                        need_wide,
                        false,
                        ms,
                        cfg,
                        &mut s_fast,
                    );
                    let got_so = extend_banded_gotoh(
                        &q,
                        &r,
                        diag_offset,
                        need_wide,
                        true,
                        ms,
                        cfg,
                        &mut s_fast,
                    );
                    assert_eq!(
                        got_full, expected,
                        "full mismatch case={case_idx} wide={need_wide} ms={ms} qlen={qlen} rlen={rlen} diag={diag_offset}"
                    );
                    match (&expected, &got_so) {
                        (None, None) => {}
                        (Some(eh), Some(sh)) => {
                            assert_eq!(sh.score, eh.score, "score_only mismatch case={case_idx}");
                            assert!(sh.cigar.is_empty());
                        }
                        _ => panic!(
                            "score_only presence mismatch case={case_idx} wide={need_wide} ms={ms}"
                        ),
                    }
                }
            }
        }
    }

    #[test]
    fn test_round3_long_cigar_run_splitting_above_u16_max() {
        let q = vec![b'A'; 70_000];
        let r = vec![b'A'; 70_000];
        let cfg = GotohConfig::default();
        let hit = extend_ungapped_ascii(&q, &r, 0, &cfg).expect("70kb ungapped match must succeed");
        assert_eq!(hit.ref_len, 70_000);
        assert_eq!(hit.score, 140_000);
        let cigar_sum: usize = hit
            .cigar
            .iter()
            .map(|op| match *op {
                CigarOp::Match(n) | CigarOp::Ins(n) | CigarOp::Del(n) | CigarOp::SoftClip(n) => {
                    n as usize
                }
            })
            .sum();
        assert_eq!(cigar_sum, 70_000);
        assert_eq!(
            hit.cigar.as_slice(),
            &[CigarOp::Match(u16::MAX), CigarOp::Match(4_465)]
        );

        // Also verify sibling `push_cigar` splits without u16 saturation loss.
        let mut ops: SmallVec<[CigarOp; 8]> = SmallVec::new();
        push_cigar(&mut ops, CigarOp::Match(50_000));
        push_cigar(&mut ops, CigarOp::Match(20_000));
        assert_eq!(
            ops.as_slice(),
            &[CigarOp::Match(u16::MAX), CigarOp::Match(4_465)]
        );

        // GR4-P1-2: 66,000 mismatches & 66,000 indels saturate to u16::MAX without overflow panic
        let mm_cfg = GotohConfig {
            match_score: 10,
            mismatch_penalty: 1,
            gap_open: -100,
            gap_extend: -100,
            min_score_frac: 0.01,
            ..Default::default()
        };
        let q_mm = vec![b'C'; 66_000];
        let r_mm = vec![b'A'; 66_000];
        let mut scratch = GotohScratch::new();
        let h_mm = extend_banded_gotoh_i32(&q_mm, &r_mm, 0, 2, &mm_cfg, &mut scratch).unwrap();
        assert_eq!(h_mm.mismatches, u16::MAX);

        let mut q_ind = Vec::with_capacity(132_000);
        let mut r_ind = Vec::with_capacity(132_000);
        for _ in 0..33_000 {
            q_ind.extend_from_slice(b"TAGC");
            r_ind.extend_from_slice(b"AGCG");
        }
        let ind_cfg = GotohConfig {
            match_score: 10,
            mismatch_penalty: -50,
            gap_open: -1,
            gap_extend: -1,
            min_score_frac: 0.01,
            ..Default::default()
        };
        let h_ind = extend_banded_gotoh_i32(&q_ind, &r_ind, 0, 4, &ind_cfg, &mut scratch).unwrap();
        assert_eq!(h_ind.indels, u16::MAX);
    }
}
