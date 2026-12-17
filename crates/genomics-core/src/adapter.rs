//! Automatic Wave-0 3'-adapter / 2-color NovaSeq poly-G / paired-end dovetail detection
//! and configurable zero-allocation streaming trimming.
//!
//! Separated cleanly into:
//! 1. **Stateless Wave-0 primitives** ([`KNOWN_3P_ADAPTERS`], [`find_pe_dovetail_len`],
//!    [`DovetailConsensusLearner`], [`trim_polyg_3p_len`]) callable directly by deferred-rescue
//!    aligners like Langur without imposing eager pre-alignment trimming.
//! 2. **Configurable eager pre-alignment trimmer** ([`AdapterConfig`], [`AdapterProfile`],
//!    [`probe_adapter_profile_paired`], [`compute_paired_trim`], [`compute_single_trim`]) with
//!    tunable `min_trimmed_len` (e.g. `25` bp for Spurfowl WES, `20` bp for Drongo CUT&RUN/ATAC).

use crate::io::fastq::{PairedQualChunk, QualFastqChunk};
use crate::seq::{base_to_2bit, complement_base, ASCII_NORM};
use rustc_hash::FxHashMap;
use smallvec::SmallVec;

/// Default maximum fragments deterministically inspected during Wave-0 probing.
pub const MAX_WAVE0_PROBE: usize = 24_576;
/// Default minimum surviving biological read length after trimming (bp).
pub const DEFAULT_MIN_TRIMMED_LEN: usize = 25;
/// Default minimum exact paired-end dovetail overlap length (bp) required to prove read-through.
pub const DEFAULT_MIN_PE_DOVETAIL_OV: usize = 25;
/// Default minimum 3' poly-G tail length (bp) for 2-color chemistry trimming.
pub const DEFAULT_MIN_POLYG_LEN: usize = 8;
/// Default minimum occurrences of a Wave-0 PE dovetail 12-mer to lock a custom library adapter.
pub const DEFAULT_MIN_CUSTOM_ADAPTER_COUNT: u64 = 10;

/// Built-in universal 3' sequencing adapter prefixes (5'->3' sequencer read orientation).
pub const KNOWN_3P_ADAPTERS: &[&[u8]] = &[
    b"AGATCGGAAGAGC",  // Illumina TruSeq / Universal
    b"CTGTCTCTTATAC",  // Illumina Nextera / Tn5 transposase
    b"TGGAATTCTCGGG",  // Illumina Small RNA
    b"AAGTCGGAGGCCA",  // BGI / MGI DNBSEQ R1
    b"AAGTCGGATCGTAG", // BGI / MGI DNBSEQ R2
];

/// Configurable parameters for Wave-0 adapter/poly-G/dovetail detection and trimming.
#[derive(Copy, Clone, Debug)]
pub struct AdapterConfig {
    pub max_wave0_probe: usize,
    pub min_trimmed_len: usize,
    pub min_pe_dovetail_ov: usize,
    pub dovetail_probe_len: usize,
    pub dovetail_probe_offsets: [usize; 2],
    pub min_polyg_len: usize,
    pub min_custom_adapter_count: u64,
}

impl Default for AdapterConfig {
    fn default() -> Self {
        Self::dna_wes()
    }
}

impl AdapterConfig {
    /// Preset for WES / targeted DNA panels (`min_trimmed_len = 25`, 16-bp dovetail probes).
    pub const fn dna_wes() -> Self {
        Self {
            max_wave0_probe: MAX_WAVE0_PROBE,
            min_trimmed_len: DEFAULT_MIN_TRIMMED_LEN,
            min_pe_dovetail_ov: DEFAULT_MIN_PE_DOVETAIL_OV,
            dovetail_probe_len: 16,
            dovetail_probe_offsets: [4, 18],
            min_polyg_len: DEFAULT_MIN_POLYG_LEN,
            min_custom_adapter_count: DEFAULT_MIN_CUSTOM_ADAPTER_COUNT,
        }
    }

    /// Preset for short-fragment chromatin assays (`min_trimmed_len = 20`, 14-bp dovetail probes).
    pub const fn chromatin() -> Self {
        Self {
            max_wave0_probe: MAX_WAVE0_PROBE,
            min_trimmed_len: 20,
            min_pe_dovetail_ov: 20,
            dovetail_probe_len: 14,
            dovetail_probe_offsets: [3, 14],
            min_polyg_len: DEFAULT_MIN_POLYG_LEN,
            min_custom_adapter_count: DEFAULT_MIN_CUSTOM_ADAPTER_COUNT,
        }
    }
}

/// Encode the first 12 clean ASCII DNA bases of `s` into a 24-bit integer, or `None` if `< 12` or `N`.
#[inline]
pub fn encode_12mer(s: &[u8]) -> Option<u32> {
    if s.len() < 12 {
        return None;
    }
    let mut v = 0u32;
    for &b in &s[..12] {
        let c = base_to_2bit(b);
        if c >= 4 {
            return None;
        }
        v = (v << 2) | (c as u32);
    }
    Some(v)
}

/// Decode a 24-bit encoded 12-mer back into uppercase ASCII DNA.
pub fn decode_12mer(v: u32) -> Vec<u8> {
    const LUT: [u8; 4] = *b"ACGT";
    let mut out = Vec::with_capacity(12);
    for shift in (0..12).rev() {
        out.push(LUT[((v >> (2 * shift)) & 3) as usize]);
    }
    out
}

/// Returns `true` if a 12-mer is a homopolymer or single-base-dominated (`>= 10/12` of one base).
#[inline]
pub fn is_homopolymer_or_low_complex_12mer(v: u32) -> bool {
    let mut cnt = [0u8; 4];
    for i in 0..12 {
        cnt[((v >> (2 * i)) & 3) as usize] += 1;
    }
    cnt.iter().any(|&c| c >= 10)
}

/// Stateless/reusable Wave-0 12-mer custom adapter consensus learner from paired-end dovetail overhangs.
#[derive(Clone, Debug, Default)]
pub struct DovetailConsensusLearner {
    counts: FxHashMap<u32, u64>,
}

impl DovetailConsensusLearner {
    pub fn new() -> Self {
        Self::default()
    }

    /// Observe the overhang suffix starting at `overhang` (ignores `< 12 bp`, `N`, and low-complexity).
    #[inline]
    pub fn observe_overhang(&mut self, overhang: &[u8]) {
        if let Some(k) = encode_12mer(overhang) {
            if !is_homopolymer_or_low_complex_12mer(k) {
                *self.counts.entry(k).or_insert(0) += 1;
            }
        }
    }

    /// Return the deterministically tie-broken consensus 12-mer reaching at least `min_count` hits.
    pub fn consensus(&self, min_count: u64) -> Option<Vec<u8>> {
        let mut best: Option<(u32, u64)> = None;
        for (&k, &cnt) in &self.counts {
            if cnt < min_count {
                continue;
            }
            if best.is_none_or(|(bk, bc)| cnt > bc || (cnt == bc && k < bk)) {
                best = Some((k, cnt));
            }
        }
        best.map(|(k, _)| decode_12mer(k))
    }
}

/// Exact paired-end read-through dovetail detector with default WES parameters.
#[inline]
pub fn find_pe_dovetail_len(r1: &[u8], r2: &[u8]) -> Option<usize> {
    find_pe_dovetail_len_with_config(r1, r2, &AdapterConfig::dna_wes())
}

/// Exact paired-end read-through dovetail detector: returns verified fragment length `ov`
/// (`min_pe_dovetail_ov <= ov < max(r1.len(), r2.len())`) when `r1[..ov]` and `revcomp(r2[..ov])`
/// match with `>= 92%` identity and a clean 8-bp boundary.
#[inline]
pub fn find_pe_dovetail_len_with_config(
    r1: &[u8],
    r2: &[u8],
    cfg: &AdapterConfig,
) -> Option<usize> {
    let l1 = r1.len();
    let l2 = r2.len();
    let max_len = l1.max(l2);
    let min_ov = cfg.min_pe_dovetail_ov;
    if l1 < min_ov + 1 || l2 < min_ov + 1 {
        return None;
    }

    let r2_upper_buf: Option<Vec<u8>> = if r2.iter().any(|&b| b >= b'a') {
        Some(r2.iter().map(|&b| ASCII_NORM[b as usize]).collect())
    } else {
        None
    };
    let r2_scan: &[u8] = r2_upper_buf.as_deref().unwrap_or(r2);
    let probe_len = cfg.dovetail_probe_len.clamp(12, 16).min(l1.min(l2));
    if probe_len < 12 {
        return None;
    }
    let max_pos = l2.saturating_sub(probe_len);
    let mut rc_probe = [0u8; 16];

    for &p_off in &cfg.dovetail_probe_offsets {
        if p_off + probe_len > l1 {
            continue;
        }
        let mut has_n = false;
        for j in 0..probe_len {
            let nb = complement_base(r1[p_off + probe_len - 1 - j]);
            if nb == b'N' {
                has_n = true;
                break;
            }
            rc_probe[j] = nb;
        }
        if has_n {
            continue;
        }

        let b0 = rc_probe[0];
        let bmid = rc_probe[probe_len / 2];
        let blast = rc_probe[probe_len - 1];
        let mut cursor = 0usize;
        let mut hits_checked = 0usize;
        while cursor <= max_pos && hits_checked < 3 {
            let Some(rel) = memchr::memchr(b0, &r2_scan[cursor..=max_pos]) else {
                break;
            };
            let pos = cursor + rel;
            cursor = pos + 1;
            if r2_scan[pos + probe_len - 1] != blast
                || r2_scan[pos + probe_len / 2] != bmid
                || r2_scan[pos..pos + probe_len] != rc_probe[..probe_len]
            {
                continue;
            }
            hits_checked += 1;
            let ov = pos + p_off + probe_len;
            if ov < min_ov || ov >= max_len || ov > l1.min(l2) {
                continue;
            }
            let max_mm = (ov / 12).max(1);
            let mut mm = 0usize;
            let mut valid = 0usize;
            for i in 0..ov {
                let b1 = ASCII_NORM[r1[i] as usize];
                let b2 = complement_base(r2[ov - 1 - i]);
                if b1 == b'N' || b2 == b'N' {
                    continue;
                }
                valid += 1;
                if b1 != b2 {
                    mm += 1;
                    if mm > max_mm {
                        break;
                    }
                }
            }
            if mm <= max_mm && valid >= (ov * 85) / 100 {
                let edge_n = 8usize.min(ov);
                let mut edge_match = 0usize;
                for k in 0..edge_n {
                    let i = ov - 1 - k;
                    let b1 = ASCII_NORM[r1[i] as usize];
                    let b2 = complement_base(r2[ov - 1 - i]);
                    if b1 != b'N' && b1 == b2 {
                        edge_match += 1;
                    }
                }
                if edge_match >= 6 {
                    return Some(ov);
                }
            }
        }
    }
    None
}

/// Detect and return trimmed length if `seq` ends with a 2-color NovaSeq/NextSeq poly-G tail
/// (`>= min_polyg_len` bp, `>= 85%` `'G'`, `>= 3` of final 4 bases `'G'`).
#[inline]
pub fn trim_polyg_3p_len_with_config(seq: &[u8], cfg: &AdapterConfig) -> Option<usize> {
    let n = seq.len();
    if n < cfg.min_trimmed_len + cfg.min_polyg_len {
        return None;
    }
    let mut last4_g = 0u8;
    for &b in &seq[n - 4..] {
        if b == b'G' || b == b'g' {
            last4_g += 1;
        }
    }
    if last4_g < 3 {
        return None;
    }

    let mut g_cnt = 0usize;
    let mut best_trim: Option<usize> = None;
    let mut non_g_run = 0usize;
    for i in (0..n).rev() {
        let is_g = seq[i] == b'G' || seq[i] == b'g';
        if is_g {
            g_cnt += 1;
            non_g_run = 0;
            let tail_len = n - i;
            if tail_len >= cfg.min_polyg_len && g_cnt * 100 >= tail_len * 85 {
                best_trim = Some(i);
            }
        } else {
            non_g_run += 1;
            if non_g_run >= 2 {
                break;
            }
        }
    }
    best_trim
        .map(|t| t.max(cfg.min_trimmed_len))
        .filter(|&t| t < n)
}

/// Detect and return trimmed length for a 2-color poly-G tail using default parameters.
#[inline]
pub fn trim_polyg_3p_len(seq: &[u8]) -> Option<usize> {
    trim_polyg_3p_len_with_config(seq, &AdapterConfig::dna_wes())
}

#[derive(Clone, Debug)]
struct CompiledAdapter {
    finder: memchr::memmem::Finder<'static>,
    full: Vec<u8>,
    check_short_stubs: bool,
}

/// Deterministic Wave-0 sample adapter & poly-G profile locked before parallel alignment starts.
#[derive(Clone, Debug)]
pub struct AdapterProfile {
    pub config: AdapterConfig,
    pub probed_fragments: u64,
    pub adapter_hit_fragments: u64,
    pub dovetail_fragments: u64,
    pub polyg_fragments: u64,
    pub adapter_pct: f64,
    pub polyg_pct: f64,
    pub active_known_adapters: Vec<usize>,
    pub detected_r1_adapter: Option<Vec<u8>>,
    pub detected_r2_adapter: Option<Vec<u8>>,
    r1_finders: Vec<CompiledAdapter>,
    r2_finders: Vec<CompiledAdapter>,
}

impl Default for AdapterProfile {
    fn default() -> Self {
        Self::with_config(AdapterConfig::default())
    }
}

impl AdapterProfile {
    pub fn with_config(config: AdapterConfig) -> Self {
        Self {
            config,
            probed_fragments: 0,
            adapter_hit_fragments: 0,
            dovetail_fragments: 0,
            polyg_fragments: 0,
            adapter_pct: 0.0,
            polyg_pct: 0.0,
            active_known_adapters: Vec::new(),
            detected_r1_adapter: None,
            detected_r2_adapter: None,
            r1_finders: Vec::new(),
            r2_finders: Vec::new(),
        }
    }

    #[inline]
    pub fn has_confirmed_adapter(&self) -> bool {
        !self.active_known_adapters.is_empty()
            || self.detected_r1_adapter.is_some()
            || self.detected_r2_adapter.is_some()
    }
}

/// Outcome of trimming one paired-end read pair (zero heap allocations).
#[derive(Copy, Clone, Debug, Default, Eq, PartialEq)]
pub struct PairTrimResult {
    pub r1_len: usize,
    pub r2_len: usize,
    pub trimmed_dovetail: bool,
    pub trimmed_adapter: bool,
    pub trimmed_polyg: bool,
}

impl PairTrimResult {
    #[inline]
    pub const fn any_trimmed(self) -> bool {
        self.trimmed_dovetail || self.trimmed_adapter || self.trimmed_polyg
    }
}

/// Outcome of trimming one single-end read (zero heap allocations).
#[derive(Copy, Clone, Debug, Default, Eq, PartialEq)]
pub struct SingleTrimResult {
    pub len: usize,
    pub trimmed_adapter: bool,
    pub trimmed_polyg: bool,
}

/// Find the earliest 3'-adapter start position in `seq` using precompiled Wave-0 searchers.
#[inline]
pub fn find_3p_adapter_pos(
    seq: &[u8],
    is_r2: bool,
    profile: &AdapterProfile,
    allow_short_stubs: bool,
) -> Option<usize> {
    let min_trim = profile.config.min_trimmed_len;
    let n = seq.len();
    if n < min_trim + 5 {
        return None;
    }
    let finders = if is_r2 {
        &profile.r2_finders
    } else {
        &profile.r1_finders
    };
    if finders.is_empty() && profile.probed_fragments > 0 {
        return None;
    }
    let raw_search = &seq[min_trim..];
    let upper_buf: Option<Vec<u8>> = if raw_search.iter().any(|&b| b >= b'a') {
        Some(raw_search.iter().map(|&b| ASCII_NORM[b as usize]).collect())
    } else {
        None
    };
    let search_slice: &[u8] = upper_buf.as_deref().unwrap_or(raw_search);
    let mut best: Option<usize> = None;

    if !finders.is_empty() {
        for ca in finders {
            let adp = &ca.full;
            let mut found_seed_match = false;
            for rel in ca.finder.find_iter(search_slice) {
                let pos = min_trim + rel;
                let chk = adp.len().min(n - pos);
                let mut matches = 0usize;
                for k in 0..chk {
                    if ASCII_NORM[seq[pos + k] as usize] == adp[k] {
                        matches += 1;
                    }
                }
                if matches * 100 >= chk * 85 {
                    best = Some(best.map_or(pos, |b| b.min(pos)));
                    found_seed_match = true;
                    break;
                }
            }
            if !found_seed_match && allow_short_stubs && ca.check_short_stubs {
                for stub_len in (5..=8).rev() {
                    if n >= min_trim + stub_len
                        && seq[n - stub_len..].eq_ignore_ascii_case(&adp[..stub_len])
                    {
                        let pos = n - stub_len;
                        best = Some(best.map_or(pos, |b| b.min(pos)));
                        break;
                    }
                }
            }
        }
        return best;
    }

    if profile.probed_fragments == 0 {
        for &adp in KNOWN_3P_ADAPTERS {
            let seed = &adp[..9.min(adp.len())];
            if let Some(rel) = memchr::memmem::find(search_slice, seed) {
                let pos = min_trim + rel;
                let chk = adp.len().min(n - pos);
                let mut matches = 0usize;
                for k in 0..chk {
                    if ASCII_NORM[seq[pos + k] as usize] == adp[k] {
                        matches += 1;
                    }
                }
                if matches * 100 >= chk * 85 {
                    best = Some(best.map_or(pos, |b| b.min(pos)));
                }
            }
        }
    }

    best
}

/// Deterministically probe Wave-0 paired-end chunks to build an [`AdapterProfile`].
pub fn probe_adapter_profile_paired(
    chunks: &[PairedQualChunk],
    cfg: AdapterConfig,
) -> AdapterProfile {
    let mut prof = AdapterProfile::with_config(cfg);
    let mut known_hits = [0u64; KNOWN_3P_ADAPTERS.len()];
    let mut learner_r1 = DovetailConsensusLearner::new();
    let mut learner_r2 = DovetailConsensusLearner::new();

    'outer: for ch in chunks {
        for i in 0..ch.len() {
            if prof.probed_fragments >= cfg.max_wave0_probe as u64 {
                break 'outer;
            }
            prof.probed_fragments += 1;
            let s1 = ch.r1.seq(i);
            let s2 = ch.r2.seq(i);

            let mut saw_adp = false;
            if let Some(ov) = find_pe_dovetail_len_with_config(s1, s2, &cfg) {
                prof.dovetail_fragments += 1;
                saw_adp = true;
                if ov + 12 <= s1.len() {
                    learner_r1.observe_overhang(&s1[ov..ov + 12]);
                }
                if ov + 12 <= s2.len() {
                    learner_r2.observe_overhang(&s2[ov..ov + 12]);
                }
            }

            let u1: SmallVec<[u8; 256]> = s1.iter().map(|b| b.to_ascii_uppercase()).collect();
            let u2: SmallVec<[u8; 256]> = s2.iter().map(|b| b.to_ascii_uppercase()).collect();
            for (ai, &adp) in KNOWN_3P_ADAPTERS.iter().enumerate() {
                let seed = &adp[..9];
                let hit1 = u1.len() >= cfg.min_trimmed_len + 9
                    && memchr::memmem::find(&u1[cfg.min_trimmed_len..], seed).is_some();
                let hit2 = u2.len() >= cfg.min_trimmed_len + 9
                    && memchr::memmem::find(&u2[cfg.min_trimmed_len..], seed).is_some();
                if hit1 || hit2 {
                    known_hits[ai] += 1;
                    saw_adp = true;
                }
            }
            if saw_adp {
                prof.adapter_hit_fragments += 1;
            }
            if trim_polyg_3p_len_with_config(&u1, &cfg).is_some()
                || trim_polyg_3p_len_with_config(&u2, &cfg).is_some()
            {
                prof.polyg_fragments += 1;
            }
        }
    }

    finalize_adapter_profile(&mut prof, &known_hits, &learner_r1, &learner_r2);
    prof
}

/// Deterministically probe Wave-0 single-end chunks to build an [`AdapterProfile`].
pub fn probe_adapter_profile_single(
    chunks: &[QualFastqChunk],
    cfg: AdapterConfig,
) -> AdapterProfile {
    let mut prof = AdapterProfile::with_config(cfg);
    let mut known_hits = [0u64; KNOWN_3P_ADAPTERS.len()];
    let empty = DovetailConsensusLearner::new();

    'outer: for ch in chunks {
        for i in 0..ch.len() {
            if prof.probed_fragments >= cfg.max_wave0_probe as u64 {
                break 'outer;
            }
            prof.probed_fragments += 1;
            let s = ch.seq(i);
            let u: SmallVec<[u8; 256]> = s.iter().map(|b| b.to_ascii_uppercase()).collect();
            let mut saw_adp = false;
            if u.len() >= cfg.min_trimmed_len + 9 {
                for (ai, &adp) in KNOWN_3P_ADAPTERS.iter().enumerate() {
                    if memchr::memmem::find(&u[cfg.min_trimmed_len..], &adp[..9]).is_some() {
                        known_hits[ai] += 1;
                        saw_adp = true;
                    }
                }
            }
            if saw_adp {
                prof.adapter_hit_fragments += 1;
            }
            if trim_polyg_3p_len_with_config(&u, &cfg).is_some() {
                prof.polyg_fragments += 1;
            }
        }
    }

    finalize_adapter_profile(&mut prof, &known_hits, &empty, &empty);
    prof
}

fn finalize_adapter_profile(
    prof: &mut AdapterProfile,
    known_hits: &[u64; KNOWN_3P_ADAPTERS.len()],
    learner_r1: &DovetailConsensusLearner,
    learner_r2: &DovetailConsensusLearner,
) {
    let denom = prof.probed_fragments.max(1) as f64;
    prof.adapter_pct = 100.0 * (prof.adapter_hit_fragments as f64) / denom;
    prof.polyg_pct = 100.0 * (prof.polyg_fragments as f64) / denom;

    let min_known = (prof.probed_fragments / 400).max(5);
    for (ai, &cnt) in known_hits.iter().enumerate() {
        if cnt >= min_known {
            prof.active_known_adapters.push(ai);
        }
    }

    prof.detected_r1_adapter = learner_r1.consensus(prof.config.min_custom_adapter_count);
    prof.detected_r2_adapter = learner_r2.consensus(prof.config.min_custom_adapter_count);

    fn push_unique(out: &mut Vec<CompiledAdapter>, adp: &[u8], check_stubs: bool) {
        if adp.len() < 9 {
            return;
        }
        let seed = &adp[..9];
        if out.iter().any(|x| x.full.starts_with(seed)) {
            return;
        }
        out.push(CompiledAdapter {
            finder: memchr::memmem::Finder::new(seed).into_owned(),
            full: adp.to_vec(),
            check_short_stubs: check_stubs,
        });
    }
    let build_list = |custom: Option<&[u8]>| -> Vec<CompiledAdapter> {
        let mut out = Vec::new();
        for &ai in &prof.active_known_adapters {
            push_unique(&mut out, KNOWN_3P_ADAPTERS[ai], true);
        }
        if let Some(c) = custom {
            push_unique(&mut out, c, true);
        }
        if out.is_empty() {
            push_unique(&mut out, KNOWN_3P_ADAPTERS[0], false);
            push_unique(&mut out, KNOWN_3P_ADAPTERS[1], false);
        }
        out
    };
    prof.r1_finders = build_list(prof.detected_r1_adapter.as_deref());
    prof.r2_finders = build_list(prof.detected_r2_adapter.as_deref());
}

/// Compute zero-allocation trimmed lengths `(r1_len, r2_len)` for a paired-end read pair.
#[inline]
pub fn compute_paired_trim(r1: &[u8], r2: &[u8], profile: &AdapterProfile) -> PairTrimResult {
    let mut res = PairTrimResult {
        r1_len: r1.len(),
        r2_len: r2.len(),
        trimmed_dovetail: false,
        trimmed_adapter: false,
        trimmed_polyg: false,
    };

    if let Some(ov) = find_pe_dovetail_len_with_config(r1, r2, &profile.config) {
        res.r1_len = res.r1_len.min(ov);
        res.r2_len = res.r2_len.min(ov);
        res.trimmed_dovetail = true;
    }

    if let Some(t1) = trim_polyg_3p_len_with_config(&r1[..res.r1_len], &profile.config) {
        res.r1_len = t1;
        res.trimmed_polyg = true;
    }
    if let Some(t2) = trim_polyg_3p_len_with_config(&r2[..res.r2_len], &profile.config) {
        res.r2_len = t2;
        res.trimmed_polyg = true;
    }

    let allow_stubs = !res.trimmed_dovetail;
    if let Some(p1) = find_3p_adapter_pos(&r1[..res.r1_len], false, profile, allow_stubs) {
        if p1 < res.r1_len {
            res.r1_len = p1;
            res.trimmed_adapter = true;
        }
    }
    if let Some(p2) = find_3p_adapter_pos(&r2[..res.r2_len], true, profile, allow_stubs) {
        if p2 < res.r2_len {
            res.r2_len = p2;
            res.trimmed_adapter = true;
        }
    }

    res
}

/// Compute zero-allocation trimmed length for a single-end read.
#[inline]
pub fn compute_single_trim(r1: &[u8], profile: &AdapterProfile) -> SingleTrimResult {
    let mut len = r1.len();
    let mut trimmed_polyg = false;
    let mut trimmed_adapter = false;
    if let Some(t) = trim_polyg_3p_len_with_config(&r1[..len], &profile.config) {
        len = t;
        trimmed_polyg = true;
    }
    if let Some(p) = find_3p_adapter_pos(&r1[..len], false, profile, true) {
        if p < len {
            len = p;
            trimmed_adapter = true;
        }
    }
    SingleTrimResult {
        len,
        trimmed_adapter,
        trimmed_polyg,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::revcomp;

    #[test]
    fn test_dovetail_polyg_custom_12mer_and_configurable_min_len() {
        let bio = b"CGTACGTGCTAGCTAGCTGATCGATCGATGCTAGCTGACTAGCTGATCGATCGTAGCTAGCTAGCTGATCGATGCTAGCTGACTAGCTAGCT";
        let custom_adp1 = b"TTGGAACCGGTTACGT";
        let custom_adp2 = b"CCAAGGTTCCAATGCA";

        let mut ch = PairedQualChunk::with_capacity(32, false);
        for _ in 0..20 {
            let mut r1 = bio.to_vec();
            r1.extend_from_slice(custom_adp1);
            let mut r2 = revcomp(bio);
            r2.extend_from_slice(custom_adp2);
            let q = vec![b'I'; r1.len()];
            ch.r1.seqs.extend_from_slice(&r1);
            ch.r1.quals.extend_from_slice(&q);
            ch.r1.offsets.push(ch.r1.seqs.len() as u32);
            ch.r2.seqs.extend_from_slice(&r2);
            ch.r2.quals.extend_from_slice(&q);
            ch.r2.offsets.push(ch.r2.seqs.len() as u32);
        }

        let prof = probe_adapter_profile_paired(&[ch], AdapterConfig::dna_wes());
        assert_eq!(prof.dovetail_fragments, 20);
        assert_eq!(prof.detected_r1_adapter.as_deref(), Some(&custom_adp1[..12]));
        assert_eq!(prof.detected_r2_adapter.as_deref(), Some(&custom_adp2[..12]));

        let mut pg = bio.to_vec();
        pg.extend_from_slice(b"GGGGGGGGGGGGGG");
        let st = compute_single_trim(&pg, &prof);
        assert!(st.trimmed_polyg);
        assert_eq!(st.len, bio.len());

        // Short 22-bp TF CUT&RUN footprint: preserved under chromatin (min=20), ignored under WES (min=25)
        let short_bio = b"ACGTACGTGCTAGCTAGCTGAT"; // 22 bp
        let mut r1_s = short_bio.to_vec();
        r1_s.extend_from_slice(b"CTGTCTCTTATAC");
        let mut r2_s = revcomp(short_bio);
        r2_s.extend_from_slice(b"CTGTCTCTTATAC");
        assert_eq!(
            find_pe_dovetail_len_with_config(&r1_s, &r2_s, &AdapterConfig::chromatin()),
            Some(22)
        );
        assert_eq!(
            find_pe_dovetail_len_with_config(&r1_s, &r2_s, &AdapterConfig::dna_wes()),
            None
        );
    }
}
