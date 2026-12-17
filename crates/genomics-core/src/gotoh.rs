//! Pure `&[u8] × &[u8]` Kogge-Stone NEON-vectorizable `i16` stack-banded Gotoh affine-gap DP
//! (`BAND = 8` with explicit constant-width `b_lo == 0 && b_hi == WIDTH` interior fast-path,
//! `BAND = 24` wide rescue, `const HAS_N: bool`, `const SCORE_ONLY: bool`), exact `i32` wide
//! fallback, 8-byte XOR ungapped extension, [`CigarOp`], [`LinearHit`], and [`compute_mapq`].
//!
//! Assay-specific Tier-1 index fast-paths remain in each downstream tool (`Spurfowl`, `Drongo`).

use smallvec::SmallVec;

const NEG_INF_I16: i16 = -24_000;
const NEG_INF_I32: i32 = -1_000_000_000;

/// Fast stack-banded Gotoh half-band (`±8 bp`, 17 cells).
pub const KS_FAST_BAND: usize = 8;
const KS_FAST_WIDTH: usize = 2 * KS_FAST_BAND + 1; // 17
const KS_FAST_PAD: usize = 16;

/// Wide stack-banded Gotoh half-band (`±24 bp`, 49 cells).
pub const KS_BAND: usize = 24;
const KS_WIDTH: usize = 2 * KS_BAND + 1; // 49
const KS_PAD: usize = 32;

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
                        best_mm = seg_mm as u16;
                    }
                }
            }
            if best_e <= best_s || best_score <= 0 {
                return None;
            }
            let aln_len = best_e - best_s;
            let left_clip = (q_start + best_s) as u16;
            let right_clip = (q.len() - (q_start + best_e)) as u16;
            let mut cigar = SmallVec::new();
            if left_clip > 0 {
                cigar.push(CigarOp::SoftClip(left_clip));
            }
            cigar.push(CigarOp::Match(aln_len as u16));
            if right_clip > 0 {
                cigar.push(CigarOp::SoftClip(right_clip));
            }
            return Some(LinearHit {
                score: best_score,
                ref_start: r_start + best_s,
                ref_len: aln_len,
                mismatches: best_mm,
                indels: 0,
                left_clip,
                right_clip,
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
    let left_clip = (q_start + best_s) as u16;
    let right_clip = (q.len() - (q_start + best_e)) as u16;
    let mut cigar = SmallVec::new();
    if left_clip > 0 {
        cigar.push(CigarOp::SoftClip(left_clip));
    }
    cigar.push(CigarOp::Match(aln_len as u16));
    if right_clip > 0 {
        cigar.push(CigarOp::SoftClip(right_clip));
    }
    Some(LinearHit {
        score: best_score,
        ref_start: r_start + best_s,
        ref_len: aln_len,
        mismatches,
        indels: 0,
        left_clip,
        right_clip,
        cigar,
    })
}

/// Dispatch banded Gotoh DP: uses `i16` stack-banded Kogge-Stone DP (`±8` fast or `±24` wide,
/// specialized over `const HAS_N` and `const SCORE_ONLY`) with an exact `i32` wide fallback.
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
        let has_n = memchr::memchr(b'N', q).is_some() || memchr::memchr(b'N', r).is_some();
        match (need_wide_band, score_only, has_n) {
            (false, false, false) => extend_banded_gotoh_i16_ks::<
                false,
                false,
                KS_FAST_BAND,
                KS_FAST_WIDTH,
                KS_FAST_PAD,
                { KS_FAST_PAD + KS_FAST_WIDTH },
            >(q, r, diag_offset, min_score, cfg, &mut scratch.dp_tb),
            (false, false, true) => extend_banded_gotoh_i16_ks::<
                true,
                false,
                KS_FAST_BAND,
                KS_FAST_WIDTH,
                KS_FAST_PAD,
                { KS_FAST_PAD + KS_FAST_WIDTH },
            >(q, r, diag_offset, min_score, cfg, &mut scratch.dp_tb),
            (false, true, false) => extend_banded_gotoh_i16_ks::<
                false,
                true,
                KS_FAST_BAND,
                KS_FAST_WIDTH,
                KS_FAST_PAD,
                { KS_FAST_PAD + KS_FAST_WIDTH },
            >(q, r, diag_offset, min_score, cfg, &mut scratch.dp_tb),
            (false, true, true) => extend_banded_gotoh_i16_ks::<
                true,
                true,
                KS_FAST_BAND,
                KS_FAST_WIDTH,
                KS_FAST_PAD,
                { KS_FAST_PAD + KS_FAST_WIDTH },
            >(q, r, diag_offset, min_score, cfg, &mut scratch.dp_tb),
            (true, false, false) => extend_banded_gotoh_i16_ks::<
                false,
                false,
                KS_BAND,
                KS_WIDTH,
                KS_PAD,
                { KS_PAD + KS_WIDTH },
            >(q, r, diag_offset, min_score, cfg, &mut scratch.dp_tb),
            (true, false, true) => extend_banded_gotoh_i16_ks::<
                true,
                false,
                KS_BAND,
                KS_WIDTH,
                KS_PAD,
                { KS_PAD + KS_WIDTH },
            >(q, r, diag_offset, min_score, cfg, &mut scratch.dp_tb),
            (true, true, false) => extend_banded_gotoh_i16_ks::<
                false,
                true,
                KS_BAND,
                KS_WIDTH,
                KS_PAD,
                { KS_PAD + KS_WIDTH },
            >(q, r, diag_offset, min_score, cfg, &mut scratch.dp_tb),
            (true, true, true) => extend_banded_gotoh_i16_ks::<
                true,
                true,
                KS_BAND,
                KS_WIDTH,
                KS_PAD,
                { KS_PAD + KS_WIDTH },
            >(q, r, diag_offset, min_score, cfg, &mut scratch.dp_tb),
        }
    } else {
        extend_banded_gotoh_i32(q, r, diag_offset, min_score, cfg, scratch)
    }
}

#[allow(clippy::needless_range_loop)]
fn extend_banded_gotoh_i16_ks<
    const HAS_N: bool,
    const SCORE_ONLY: bool,
    const BAND: usize,
    const WIDTH: usize,
    const PAD: usize,
    const BUF: usize,
>(
    q: &[u8],
    r: &[u8],
    diag_offset: i32,
    min_score: i32,
    cfg: &GotohConfig,
    dp_tb: &mut Vec<u8>,
) -> Option<LinearHit> {
    let qlen = q.len();
    let rlen = r.len();
    let match_sc = cfg.match_score as i16;
    let mm_pen = cfg.mismatch_penalty as i16;
    let ambig_sc = cfg.ambig_score as i16;
    let gap_oe = (cfg.gap_open + cfg.gap_extend) as i16;
    let gap_e = cfg.gap_extend as i16;
    let clip_pen = cfg.clip_penalty as i16;

    let g1 = gap_e;
    let g2 = gap_e.saturating_mul(2);
    let g4 = gap_e.saturating_mul(4);
    let g8 = gap_e.saturating_mul(8);
    let g16 = gap_e.saturating_mul(16);
    let g32 = gap_e.saturating_mul(32);

    if !SCORE_ONLY {
        let need_tb = (qlen + 1) * WIDTH;
        if dp_tb.len() < need_tb {
            dp_tb.resize(need_tb, 0u8);
        }
    }

    let mut h_prev = [NEG_INF_I16; BUF];
    let mut f_prev = [NEG_INF_I16; BUF];
    let mut h_cur = [NEG_INF_I16; BUF];
    let mut f_cur = [NEG_INF_I16; BUF];

    for (b, slot) in h_prev[..WIDTH].iter_mut().enumerate() {
        let j = diag_offset + (b as i32 - BAND as i32);
        if j >= 0 && j <= rlen as i32 {
            *slot = 0;
        }
    }

    let mut best_score = 0i32;
    let mut best_i = 0usize;
    let mut best_j = 0usize;

    let mut ks_e = [NEG_INF_I16; BUF];
    let mut ks_tmp = [NEG_INF_I16; BUF];
    let mut e_open = [NEG_INF_I16; WIDTH];
    let mut h_no_e = [NEG_INF_I16; WIDTH];
    let mut tb_pre = [0u8; WIDTH];

    ks_e[..PAD + 1].fill(NEG_INF_I16);
    if !SCORE_ONLY {
        e_open[0] = NEG_INF_I16;
    }

    for i in 1..=qlen {
        let qb = q[i - 1];
        let row_off = i * WIDTH;
        let base_j = (i as i32) + diag_offset - (BAND as i32);
        let restart_pen = if i > 1 { clip_pen } else { 0 };

        let b_lo = (1 - base_j).clamp(0, WIDTH as i32) as usize;
        let b_hi = (rlen as i32 - base_j + 1).clamp(0, WIDTH as i32) as usize;
        if b_lo >= b_hi {
            h_prev[..WIDTH].fill(NEG_INF_I16);
            f_prev[..WIDTH].fill(NEG_INF_I16);
            if !SCORE_ONLY {
                dp_tb[row_off..row_off + WIDTH].fill(0);
            }
            let rem = (qlen - i) as i32;
            if rem > 0 {
                let max_future = cfg.clip_penalty + rem * cfg.match_score;
                if max_future <= best_score || (best_score < min_score && max_future < min_score) {
                    break;
                }
            }
            continue;
        }

        let end_clip_pen = if i == qlen { 0i32 } else { cfg.clip_penalty };
        let mut row_max = NEG_INF_I16;

        // Explicit constant-width interior fast-path (`b_lo == 0 && b_hi == WIDTH`):
        // lets LLVM emit full 128-bit `.8h` NEON vectors with zero boundary-fill branches!
        if i > 1 && b_lo == 0 && b_hi == WIDTH {
            let r_start = (base_j - 1) as usize;
            let r_slice = &r[r_start..r_start + WIDTH];
            let hp0 = &h_prev[..WIDTH];
            let hp1 = &h_prev[1..WIDTH + 1];
            let fp1 = &f_prev[1..WIDTH + 1];

            for k in 0..WIDTH {
                let rb = r_slice[k];
                let sub = if HAS_N && (qb == b'N' || rb == b'N') {
                    ambig_sc
                } else if qb == rb {
                    match_sc
                } else {
                    mm_pen
                };
                let h_diag = (hp0[k] + sub).max(NEG_INF_I16);
                let open = (hp1[k] + gap_oe).max(NEG_INF_I16);
                let ext = (fp1[k] + gap_e).max(NEG_INF_I16);
                let f_val = open.max(ext);
                f_cur[k] = f_val;
                let local_start = restart_pen + sub;
                if SCORE_ONLY {
                    h_no_e[k] = h_diag.max(f_val).max(local_start);
                } else {
                    let f_ext_bit = if ext >= open && ext > NEG_INF_I16 {
                        1u8 << 3
                    } else {
                        0u8
                    };
                    let mut val = h_diag;
                    let mut src = 1u8;
                    if f_val > val {
                        val = f_val;
                        src = 2u8;
                    }
                    if local_start > val {
                        val = local_start;
                        src = 0u8;
                    }
                    h_no_e[k] = val;
                    tb_pre[k] = src | f_ext_bit;
                }
            }

            for b in 1..WIDTH {
                let v = (h_no_e[b - 1] + gap_oe).max(NEG_INF_I16);
                if !SCORE_ONLY {
                    e_open[b] = v;
                }
                ks_e[PAD + b] = v;
            }
            for k in PAD..BUF {
                ks_tmp[k] = ks_e[k].max(ks_e[k - 1].saturating_add(g1));
            }
            for k in PAD..BUF {
                ks_e[k] = ks_tmp[k].max(ks_tmp[k - 2].saturating_add(g2));
            }
            for k in PAD..BUF {
                ks_tmp[k] = ks_e[k].max(ks_e[k - 4].saturating_add(g4));
            }
            for k in PAD..BUF {
                ks_e[k] = ks_tmp[k].max(ks_tmp[k - 8].saturating_add(g8));
            }
            if BAND > 8 {
                for k in PAD..BUF {
                    ks_tmp[k] = ks_e[k].max(ks_e[k - 16].saturating_add(g16));
                }
                for k in PAD..BUF {
                    ks_e[k] = ks_tmp[k].max(ks_tmp[k - 32].saturating_add(g32));
                }
            }

            let ke = &ks_e[PAD..PAD + WIDTH];
            if SCORE_ONLY {
                for k in 0..WIDTH {
                    let best = ke[k].max(h_no_e[k]);
                    h_cur[k] = best;
                    row_max = row_max.max(best);
                }
            } else {
                let tbr = &mut dp_tb[row_off..row_off + WIDTH];
                for k in 0..WIDTH {
                    let e_val = ke[k];
                    let e_ext_bit = if e_val > e_open[k] { 1u8 << 2 } else { 0u8 };
                    let use_e = e_val > h_no_e[k];
                    let best = if use_e { e_val } else { h_no_e[k] };
                    let tb_byte = if use_e {
                        3u8 | e_ext_bit | (tb_pre[k] & (1u8 << 3))
                    } else {
                        tb_pre[k] | e_ext_bit
                    };
                    h_cur[k] = best;
                    tbr[k] = tb_byte;
                    row_max = row_max.max(best);
                }
            }
        } else {
            if b_lo > 0 {
                h_no_e[..b_lo].fill(NEG_INF_I16);
                f_cur[..b_lo].fill(NEG_INF_I16);
                if !SCORE_ONLY {
                    tb_pre[..b_lo].fill(0);
                }
            }
            if b_hi < WIDTH {
                h_no_e[b_hi..WIDTH].fill(NEG_INF_I16);
                f_cur[b_hi..WIDTH].fill(NEG_INF_I16);
                if !SCORE_ONLY {
                    tb_pre[b_hi..WIDTH].fill(0);
                }
            }

            let len = b_hi - b_lo;
            let r_start = (base_j + b_lo as i32 - 1) as usize;
            let r_slice = &r[r_start..r_start + len];
            let hp0 = &h_prev[b_lo..b_hi];
            let fc = &mut f_cur[b_lo..b_hi];
            let hne = &mut h_no_e[b_lo..b_hi];
            let tbp = &mut tb_pre[b_lo..b_hi];

            if i > 1 {
                let hp1 = &h_prev[b_lo + 1..b_hi + 1];
                let fp1 = &f_prev[b_lo + 1..b_hi + 1];
                for k in 0..len {
                    let rb = r_slice[k];
                    let sub = if HAS_N && (qb == b'N' || rb == b'N') {
                        ambig_sc
                    } else if qb == rb {
                        match_sc
                    } else {
                        mm_pen
                    };
                    let h_diag = (hp0[k] + sub).max(NEG_INF_I16);
                    let open = (hp1[k] + gap_oe).max(NEG_INF_I16);
                    let ext = (fp1[k] + gap_e).max(NEG_INF_I16);
                    let f_val = open.max(ext);
                    fc[k] = f_val;
                    let local_start = restart_pen + sub;
                    if SCORE_ONLY {
                        hne[k] = h_diag.max(f_val).max(local_start);
                    } else {
                        let f_ext_bit = if ext >= open && ext > NEG_INF_I16 {
                            1u8 << 3
                        } else {
                            0u8
                        };
                        let mut val = h_diag;
                        let mut src = 1u8;
                        if f_val > val {
                            val = f_val;
                            src = 2u8;
                        }
                        if local_start > val {
                            val = local_start;
                            src = 0u8;
                        }
                        hne[k] = val;
                        tbp[k] = src | f_ext_bit;
                    }
                }
            } else {
                for k in 0..len {
                    let rb = r_slice[k];
                    let sub = if HAS_N && (qb == b'N' || rb == b'N') {
                        ambig_sc
                    } else if qb == rb {
                        match_sc
                    } else {
                        mm_pen
                    };
                    let h_diag = (hp0[k] + sub).max(NEG_INF_I16);
                    fc[k] = NEG_INF_I16;
                    if SCORE_ONLY {
                        hne[k] = h_diag.max(sub);
                    } else {
                        let (val, src) = if sub > h_diag { (sub, 0u8) } else { (h_diag, 1u8) };
                        hne[k] = val;
                        tbp[k] = src;
                    }
                }
            }

            let e_lo = b_lo.max(1);
            if !SCORE_ONLY {
                if e_lo > 1 {
                    e_open[1..e_lo].fill(NEG_INF_I16);
                }
                if b_hi < WIDTH {
                    e_open[b_hi..WIDTH].fill(NEG_INF_I16);
                }
            }
            if e_lo > 1 {
                ks_e[PAD + 1..PAD + e_lo].fill(NEG_INF_I16);
            }
            for b in e_lo..b_hi {
                let v = (h_no_e[b - 1] + gap_oe).max(NEG_INF_I16);
                if !SCORE_ONLY {
                    e_open[b] = v;
                }
                ks_e[PAD + b] = v;
            }
            if b_hi < WIDTH {
                ks_e[PAD + b_hi..BUF].fill(NEG_INF_I16);
            }
            for k in PAD..BUF {
                ks_tmp[k] = ks_e[k].max(ks_e[k - 1].saturating_add(g1));
            }
            for k in PAD..BUF {
                ks_e[k] = ks_tmp[k].max(ks_tmp[k - 2].saturating_add(g2));
            }
            for k in PAD..BUF {
                ks_tmp[k] = ks_e[k].max(ks_e[k - 4].saturating_add(g4));
            }
            for k in PAD..BUF {
                ks_e[k] = ks_tmp[k].max(ks_tmp[k - 8].saturating_add(g8));
            }
            if BAND > 8 {
                for k in PAD..BUF {
                    ks_tmp[k] = ks_e[k].max(ks_e[k - 16].saturating_add(g16));
                }
                for k in PAD..BUF {
                    ks_e[k] = ks_tmp[k].max(ks_tmp[k - 32].saturating_add(g32));
                }
            }

            if b_lo > 0 {
                h_cur[..b_lo].fill(NEG_INF_I16);
            }
            if b_hi < WIDTH {
                h_cur[b_hi..WIDTH].fill(NEG_INF_I16);
            }
            if SCORE_ONLY {
                let hc = &mut h_cur[b_lo..b_hi];
                let ke = &ks_e[PAD + b_lo..PAD + b_hi];
                let hne = &h_no_e[b_lo..b_hi];
                for k in 0..len {
                    let best = ke[k].max(hne[k]);
                    hc[k] = best;
                    row_max = row_max.max(best);
                }
            } else {
                let tb_row = &mut dp_tb[row_off..row_off + WIDTH];
                if b_lo > 0 {
                    tb_row[..b_lo].fill(0);
                }
                if b_hi < WIDTH {
                    tb_row[b_hi..WIDTH].fill(0);
                }
                let hc = &mut h_cur[b_lo..b_hi];
                let ke = &ks_e[PAD + b_lo..PAD + b_hi];
                let eo = &e_open[b_lo..b_hi];
                let hne = &h_no_e[b_lo..b_hi];
                let tbp = &tb_pre[b_lo..b_hi];
                let tbr = &mut tb_row[b_lo..b_hi];
                for k in 0..len {
                    let e_val = ke[k];
                    let e_ext_bit = if e_val > eo[k] { 1u8 << 2 } else { 0u8 };
                    let use_e = e_val > hne[k];
                    let best = if use_e { e_val } else { hne[k] };
                    let tb_byte = if use_e {
                        3u8 | e_ext_bit | (tbp[k] & (1u8 << 3))
                    } else {
                        tbp[k] | e_ext_bit
                    };
                    hc[k] = best;
                    tbr[k] = tb_byte;
                    row_max = row_max.max(best);
                }
            }
        }

        let row_end_sc = (row_max as i32) + end_clip_pen;
        if row_end_sc > best_score {
            for (k, &v) in h_cur[b_lo..b_hi].iter().enumerate() {
                if v == row_max {
                    best_score = row_end_sc;
                    best_i = i;
                    best_j = (base_j + (b_lo + k) as i32) as usize;
                    break;
                }
            }
        }

        let rem = (qlen - i) as i32;
        if rem > 0 {
            let max_future = (row_max as i32).max(cfg.clip_penalty) + rem * cfg.match_score;
            if max_future <= best_score || (best_score < min_score && max_future < min_score) {
                break;
            }
        }
        std::mem::swap(&mut h_prev, &mut h_cur);
        std::mem::swap(&mut f_prev, &mut f_cur);
    }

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
    traceback_banded_gotoh(q, r, diag_offset, BAND, dp_tb, best_score, best_i, best_j)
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
fn push_cigar(ops: &mut SmallVec<[CigarOp; 8]>, op: CigarOp) {
    if let Some(last) = ops.last_mut() {
        match (last, op) {
            (CigarOp::Match(a), CigarOp::Match(b))
            | (CigarOp::Ins(a), CigarOp::Ins(b))
            | (CigarOp::Del(a), CigarOp::Del(b))
            | (CigarOp::SoftClip(a), CigarOp::SoftClip(b)) => {
                *a = a.saturating_add(b);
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
    let right_clip = (qlen - best_i) as u16;
    if right_clip > 0 {
        ops_rev.push(CigarOp::SoftClip(right_clip));
    }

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
                        mismatches += 1;
                    }
                    push_cigar(&mut ops_rev, CigarOp::Match(1));
                    ci -= 1;
                    cj -= 1;
                    break;
                }
                1 => {
                    if q[ci - 1] != r[cj - 1] && q[ci - 1] != b'N' && r[cj - 1] != b'N' {
                        mismatches += 1;
                    }
                    push_cigar(&mut ops_rev, CigarOp::Match(1));
                    ci -= 1;
                    cj -= 1;
                }
                2 => {
                    push_cigar(&mut ops_rev, CigarOp::Ins(1));
                    indels += 1;
                    let ext = (tb & (1 << 3)) != 0;
                    ci -= 1;
                    state = if ext { 2 } else { 0 };
                }
                _ => {
                    push_cigar(&mut ops_rev, CigarOp::Del(1));
                    indels += 1;
                    let ext = (tb & (1 << 2)) != 0;
                    cj -= 1;
                    state = if ext { 1 } else { 0 };
                }
            },
            1 => {
                let ext = (tb & (1 << 2)) != 0;
                push_cigar(&mut ops_rev, CigarOp::Del(1));
                indels += 1;
                cj -= 1;
                state = if ext { 1 } else { 0 };
            }
            _ => {
                let ext = (tb & (1 << 3)) != 0;
                push_cigar(&mut ops_rev, CigarOp::Ins(1));
                indels += 1;
                ci -= 1;
                state = if ext { 2 } else { 0 };
            }
        }
    }

    let mut left_clip = ci as u16;
    if left_clip > 0 {
        ops_rev.push(CigarOp::SoftClip(left_clip));
    }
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
}
