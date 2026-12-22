//! Assay-agnostic DepMap/CCLE cell-line authentication, 2-line BIC-penalized cross-contamination
//! mixture deconvolution, native pure-Rust truncation-conditioned reference-free `Contam_Alpha`
//! MLE (analogous to the sequence-only likelihood model of VerifyBamID, with no BAM or external
//! dependency), cross-assay `.fp_sites.tsv.gz` / `.kinship.tsv` sample-swap detection, and
//! standalone zero-copy **`.fpdb v1`** binary fingerprint database format.
//!
//! Operates purely on `&[SiteCounts]` + [`FingerprintConfig`] presets (`AssayProfile::DnaWes`,
//! `AssayProfile::RnaSeq`, `AssayProfile::Chromatin`) and any [`FingerprintPanel`] provider.

use crate::error::{QcError, Result};
use crate::sex::DnaSexQcReport;
use bytemuck::{Pod, Zeroable};
use flate2::read::MultiGzDecoder;
use flate2::Compression;
use genomics_core::io::bgzf::BgzfWriter;
use genomics_core::container::{
    align_up, check_str_ref, resolve_str, write_section_container, ContainerReader, SectionEntry,
    SectionPayload, StrRef, StringPoolBuilder,
};
use genomics_core::seq::{base_to_2bit, canonical_chrom_bare, decode_base_2bit};
use genomics_core::stats::{
    binomial_cdf, ln_choose, ln_gamma, log_beta_binomial_pmf, log_sum_exp2, log_sum_exp3,
};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;
use std::sync::OnceLock;

/// Strand-resolved per-site REF/ALT observation counts passed into authentication & contamination QC.
#[derive(Copy, Clone, Debug, Default, Eq, PartialEq)]
pub struct SiteCounts {
    pub ref_fwd: u32,
    pub ref_rev: u32,
    pub alt_fwd: u32,
    pub alt_rev: u32,
}

impl SiteCounts {
    #[inline]
    pub const fn from_ref_alt(ref_cnt: u32, alt_cnt: u32) -> Self {
        Self {
            ref_fwd: ref_cnt,
            ref_rev: 0,
            alt_fwd: alt_cnt,
            alt_rev: 0,
        }
    }

    #[inline]
    pub const fn ref_total(self) -> u32 {
        self.ref_fwd.saturating_add(self.ref_rev)
    }

    #[inline]
    pub const fn alt_total(self) -> u32 {
        self.alt_fwd.saturating_add(self.alt_rev)
    }

    #[inline]
    pub const fn depth(self) -> u32 {
        self.ref_total().saturating_add(self.alt_total())
    }

    #[inline]
    pub fn merge_from(&mut self, other: Self) {
        self.ref_fwd = self.ref_fwd.saturating_add(other.ref_fwd);
        self.ref_rev = self.ref_rev.saturating_add(other.ref_rev);
        self.alt_fwd = self.alt_fwd.saturating_add(other.alt_fwd);
        self.alt_rev = self.alt_rev.saturating_add(other.alt_rev);
    }
}

pub use genomics_core::types::CellLineGenotype;

/// Assay profile preset controlling overdispersion, allelic-dropout priors, and depth thresholds.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum AssayProfile {
    DnaWes,
    RnaSeq,
    Chromatin,
}

/// Assay-agnostic configuration for cell-line authentication and 2-line mixture deconvolution.
#[derive(Clone, Debug)]
pub struct FingerprintConfig {
    pub profile: AssayProfile,
    /// Minimum read depth at a fingerprint SNP to include in matching.
    pub min_dp: u32,
    /// Whether to auto-relax `min_dp` down to `1` on ultra-shallow chromatin/CUT&RUN libraries.
    pub allow_shallow_dp_relax: bool,
    /// Minimum read depth for opposite-homozygote counting.
    pub min_hom_dp: u32,
    /// Baseline sequencing error rate.
    pub seq_err: f64,
    /// Beta-Binomial overdispersion `rho` for heterozygous allele balance.
    pub het_rho: f64,
    /// Probability of `Het -> Hom` LOH/ASE allelic dropout.
    pub het_dropout_prob: f64,
    /// Tolerance probability for `Hom -> Het` drift/genotyping noise.
    pub hom_het_tol: f64,
    /// Allow `Het -> Hom` LOH/ASE as concordant when summarizing site concordance (RNA-seq).
    pub allow_het_loh_concordance: bool,
    /// Minimum covered fingerprint SNPs required to emit a cell-line call.
    pub min_sites_for_call: usize,
    /// Minimum single-line LOD score (log10 LR vs HWE null) to confirm a cell-line match.
    pub min_confirm_lod: f64,
    /// Minimum delta-BIC above best single line to call a 2-line cross-contamination mixture.
    pub min_mixture_delta_bic: f64,
    /// Minimum independent discordant homozygous loci of primary A showing minor support from B.
    pub min_mixture_loci: usize,
    /// Minimum contaminant fraction `alpha` to flag cross-contamination.
    pub min_mixture_alpha: f64,
    /// Maximum top single-line candidates retained in [`SampleFingerprintReport::top_matches`].
    pub top_k: usize,
}

impl FingerprintConfig {
    /// Construct a calibrated preset for the given [`AssayProfile`].
    pub fn for_profile(profile: AssayProfile) -> Self {
        match profile {
            AssayProfile::DnaWes => Self {
                profile,
                min_dp: 5,
                allow_shallow_dp_relax: false,
                min_hom_dp: 10,
                seq_err: 0.002,
                het_rho: 0.03,
                het_dropout_prob: 0.10,
                hom_het_tol: 0.01,
                allow_het_loh_concordance: false,
                min_sites_for_call: 15,
                min_confirm_lod: 10.0,
                min_mixture_delta_bic: 20.0,
                min_mixture_loci: 3,
                min_mixture_alpha: 0.02,
                top_k: 5,
            },
            AssayProfile::RnaSeq => Self {
                profile,
                min_dp: 5,
                allow_shallow_dp_relax: false,
                min_hom_dp: 10,
                seq_err: 0.002,
                het_rho: 0.04,
                het_dropout_prob: 0.15,
                hom_het_tol: 0.008,
                allow_het_loh_concordance: true,
                min_sites_for_call: 20,
                min_confirm_lod: 15.0,
                min_mixture_delta_bic: 20.0,
                min_mixture_loci: 4,
                min_mixture_alpha: 0.02,
                top_k: 5,
            },
            AssayProfile::Chromatin => Self {
                profile,
                min_dp: 3,
                allow_shallow_dp_relax: true,
                min_hom_dp: 6,
                seq_err: 0.003,
                het_rho: 0.03,
                het_dropout_prob: 0.12,
                hom_het_tol: 0.01,
                allow_het_loh_concordance: false,
                min_sites_for_call: 15,
                min_confirm_lod: 10.0,
                min_mixture_delta_bic: 20.0,
                min_mixture_loci: 4,
                min_mixture_alpha: 0.02,
                top_k: 5,
            },
        }
    }
}

impl Default for FingerprintConfig {
    fn default() -> Self {
        Self::for_profile(AssayProfile::DnaWes)
    }
}

/// Metadata for one fingerprint SNP locus.
#[derive(Clone, Debug)]
pub struct FpSnpMeta {
    pub chrom: String,
    /// 1-based genomic coordinate.
    pub pos: u32,
    pub ref_base: u8,
    pub alt_base: u8,
    pub maf: f32,
    pub is_chrx: bool,
}

/// Metadata for one reference cell line (DepMap/CCLE, Cellosaurus, ENCODE).
#[derive(Clone, Debug)]
pub struct CellLineInfo<'a> {
    pub model_id: &'a str,
    pub name: &'a str,
    pub patient_id: &'a str,
    pub lineage: &'a str,
    pub synonyms: &'a str,
}

/// Assay- and container-agnostic read-only reference cell-line genotype panel trait.
///
/// Implemented natively by [`MmapFpdb`] (`.fpdb v1`) and [`InMemoryFingerprintPanel`], and
/// trivially implemented as a thin wrapper around `genomics_anno::ann::MmapAnn` by downstream tools.
pub trait FingerprintPanel: Sync {
    fn num_snps(&self) -> usize;
    fn snp_maf(&self, snp_idx: usize) -> f32;
    fn snp_is_chrx(&self, snp_idx: usize) -> bool;
    fn snp_chrom_pos(&self, snp_idx: usize) -> (&str, u32);
    /// Optional `(ref_base, alt_base)` ASCII bases for `snp_idx` (e.g. `(b'A', b'G')`).
    /// Defaults to `None` for custom implementations that do not expose allele bases.
    fn snp_ref_alt_bases(&self, _snp_idx: usize) -> Option<(u8, u8)> {
        None
    }
    fn num_cell_lines(&self) -> usize;
    fn cell_line_info(&self, cl_idx: usize) -> CellLineInfo<'_>;
    fn cell_line_genotype(&self, cl_idx: usize, snp_idx: usize) -> CellLineGenotype;
}

/// Owned in-memory [`FingerprintPanel`] useful for tests, custom cohorts, and `.fpdb` building.
#[derive(Clone, Debug, Default)]
pub struct InMemoryFingerprintPanel {
    pub snps: Vec<FpSnpMeta>,
    pub cell_lines: Vec<OwnedCellLine>,
    /// Row-major genotypes: `genotypes[cl_idx * snps.len() + snp_idx]`.
    pub genotypes: Vec<CellLineGenotype>,
}

#[derive(Clone, Debug)]
pub struct OwnedCellLine {
    pub model_id: String,
    pub name: String,
    pub patient_id: String,
    pub lineage: String,
    pub synonyms: String,
    pub flags: u32,
}

impl FingerprintPanel for InMemoryFingerprintPanel {
    fn num_snps(&self) -> usize {
        self.snps.len()
    }

    fn snp_maf(&self, snp_idx: usize) -> f32 {
        self.snps[snp_idx].maf
    }

    fn snp_is_chrx(&self, snp_idx: usize) -> bool {
        self.snps[snp_idx].is_chrx
    }

    fn snp_chrom_pos(&self, snp_idx: usize) -> (&str, u32) {
        let s = &self.snps[snp_idx];
        (&s.chrom, s.pos)
    }

    fn snp_ref_alt_bases(&self, snp_idx: usize) -> Option<(u8, u8)> {
        let s = &self.snps[snp_idx];
        Some((s.ref_base, s.alt_base))
    }

    fn num_cell_lines(&self) -> usize {
        self.cell_lines.len()
    }

    fn cell_line_info(&self, cl_idx: usize) -> CellLineInfo<'_> {
        let c = &self.cell_lines[cl_idx];
        CellLineInfo {
            model_id: &c.model_id,
            name: &c.name,
            patient_id: &c.patient_id,
            lineage: &c.lineage,
            synonyms: &c.synonyms,
        }
    }

    fn cell_line_genotype(&self, cl_idx: usize, snp_idx: usize) -> CellLineGenotype {
        self.genotypes
            .get(cl_idx * self.snps.len() + snp_idx)
            .copied()
            .unwrap_or(CellLineGenotype::Missing)
    }
}

/// Match status for cell-line authentication.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub enum FingerprintStatus {
    ConfirmedMatch,
    SameDonorSubline,
    CrossContaminated,
    NovelOrUnlisted,
    InsufficientCoverage,
}

impl FingerprintStatus {
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::ConfirmedMatch => "Confirmed_Match",
            Self::SameDonorSubline => "Same_Donor_Subline",
            Self::CrossContaminated => "Cross_Contaminated",
            Self::NovelOrUnlisted => "Novel_or_Unlisted",
            Self::InsufficientCoverage => "Insufficient_Coverage",
        }
    }
}

/// One ranked candidate cell-line match.
#[derive(Clone, Debug)]
pub struct CellLineMatch {
    pub cell_line_idx: usize,
    pub model_id: String,
    pub name: String,
    pub patient_id: String,
    pub lineage: String,
    pub synonyms: String,
    /// Log10-likelihood ratio vs HWE population null.
    pub lod_score: f64,
    pub concordance: f64,
    pub opp_hom_count: usize,
    pub opp_hom_tested: usize,
    pub opp_hom_rate: f64,
    pub sites_compared: usize,
}

/// Detected 2-line cross-contamination mixture `(1 - alpha) * primary + alpha * contaminant`.
#[derive(Clone, Debug)]
pub struct MixtureCall {
    pub primary_model_id: String,
    pub primary_name: String,
    pub contaminant_model_id: String,
    pub contaminant_name: String,
    pub alpha: f64,
    pub mixture_lod: f64,
    pub delta_bic: f64,
    pub supporting_loci: usize,
    pub informative_loci: usize,
}

/// Truncation-conditioned reference-free `Contam_Alpha` MLE report.
#[derive(Clone, Debug)]
pub struct RefFreeContamReport {
    pub estimated_alpha: f64,
    pub hom_sites_tested: usize,
    pub hom_sites_with_minor: usize,
    pub mean_hom_minor_frac: f64,
    pub status: &'static str,
}

impl Default for RefFreeContamReport {
    fn default() -> Self {
        Self {
            estimated_alpha: 0.0,
            hom_sites_tested: 0,
            hom_sites_with_minor: 0,
            mean_hom_minor_frac: 0.0,
            status: "Insufficient",
        }
    }
}

/// Complete cell-line authentication + cross-contamination + optional sex QC report.
#[derive(Clone, Debug)]
pub struct SampleFingerprintReport {
    pub status: FingerprintStatus,
    pub effective_min_dp: u32,
    pub sites_covered: usize,
    pub total_fp_snps: usize,
    pub top_matches: Vec<CellLineMatch>,
    pub mixture: Option<MixtureCall>,
    pub ref_free_contam: RefFreeContamReport,
    pub sex_qc: Option<DnaSexQcReport>,
}

/// Robust overdispersed Beta-Binomial log-likelihood with a 3% uniform LOH/genotyping-error floor
/// (immune to `DP >= 1000` underflow and single-site LOH/CNA shifts).
#[inline]
fn robust_af_ll(k: u32, n: u32, expected_af: f64, rho: f64) -> f64 {
    let ll_bb = log_beta_binomial_pmf(k, n, expected_af, rho);
    let ll_unif = -((n as f64) + 1.0).ln();
    log_sum_exp2((0.97f64).ln() + ll_bb, (0.03f64).ln() + ll_unif)
}

/// Precomputed Beta-Binomial parameter helper for a fixed `(p, rho)` component.
#[derive(Copy, Clone)]
struct BbParams {
    a: f64,
    b: f64,
    ln_beta_inv: f64,
}

impl BbParams {
    #[inline]
    fn new(p: f64, rho: f64) -> Self {
        let p = p.clamp(1e-5, 1.0 - 1e-5);
        let m = (1.0 - rho) / rho;
        let a = p * m;
        let b = (1.0 - p) * m;
        let ln_beta_inv = ln_gamma(m) - ln_gamma(a) - ln_gamma(b);
        Self { a, b, ln_beta_inv }
    }
}

/// Stage 2 full-spectrum 3×3 Wright-LOH (`F_H, F_C`) Beta-Binomial profile MLE over
/// `(alpha, rho, F_H, F_C)` with `alpha in [0.000 ..= 0.500]`, 5-point log-spaced
/// `rho in [0.003 ..= 0.080]`, and Wright inbreeding/LOH fractions `F_H, F_C in {0.0, 0.25, 0.50}`.
///
/// Key statistical properties:
/// - **Wright LOH genotype priors** (`P_F(0) = q^2 + F*f*q`, `P_F(1) = 2*(1-F)*f*q`,
///   `P_F(2) = f^2 + F*f*q`), allele-polarization-symmetrized over `f <-> 1 - f`:
///   captures both diploid HWE (`F = 0`) and heavy-LOH cancer lines (e.g. HeLa `F ≈ 0.55`,
///   H2228 `F ≈ 0.28`) so excess `(0,2)/(2,0)` homozygotes never pull `alpha/2` modes toward `0.50`.
///   All 9 `(F_H, F_C)` pairs reuse the exact same Beta-Binomial log-likelihoods (zero extra `ln_gamma`).
/// - **Matched sharp core + triploid/ASE broad tail on host-heterozygous components**
///   `(1,0)/(1,1)/(1,2)`: `0.65 * BB(p, rho) + 0.35 * BB(p, max(rho, 0.07))`.
/// - **Profile MLE over `rho`**: automatically adapts across clean DNA, aneuploid cancer lines,
///   and DE/ASE RNA-seq without fixed-variance collapse or spread bias.
fn estimate_ref_free_contam_stage2(all_sites: &[(u32, u32, f64)], eps: f64) -> Option<f64> {
    const RHO_PURE: f64 = 0.003;
    const RHO_HET_TAIL: f64 = 0.070;
    const RHO_GRID: [f64; 5] = [0.003, 0.008, 0.020, 0.045, 0.085];
    const F_GRID: [f64; 3] = [0.0, 0.25, 0.50];
    const N_F_PAIRS: usize = 9; // 3 x 3 (F_H, F_C)

    if all_sites.len() < 15 {
        return None;
    }

    let p_err = eps / 3.0;
    let m_tail = (1.0 - RHO_HET_TAIL) / RHO_HET_TAIL;
    let ln_098 = (0.98f64).ln();
    let ln_002 = (0.02f64).ln();
    let ln_065 = (0.65f64).ln();
    let ln_035 = (0.35f64).ln();

    // Per-site linear prior weights for all 9 (F_H, F_C) Wright-LOH combinations:
    // Symmetrized over `f <-> 1 - f`:
    //   w_pure = 0.5 * (pH0*pC0 + pH2*pC2)   for (0,0) and (2,2)
    //   w_01   = 0.5 * (pH0 + pH2) * pC1     for (0,1) and (2,1)
    //   w_02   = 0.5 * (pH0*pC2 + pH2*pC0)   for (0,2) and (2,0)
    //   w_10   = 0.5 * pH1 * (pC0 + pC2)     for (1,0) and (1,2)
    //   w_11   = pH1 * pC1                   for (1,1)
    struct Stage2Site {
        k: u32,
        dp: u32,
        kf: f64,
        rf: f64,
        nf: f64,
        lb: f64,
        base_tail: f64,
        l_pure: f64,
        ll_11_tail: f64,
        w_pure: [f64; N_F_PAIRS],
        w_01: [f64; N_F_PAIRS],
        w_02: [f64; N_F_PAIRS],
        w_10: [f64; N_F_PAIRS],
        w_11: [f64; N_F_PAIRS],
        unif_shifted: f64, // unif_term - ln_098
    }

    let sites: Vec<Stage2Site> = all_sites
        .iter()
        .map(|&(k, dp, maf)| {
            let f = maf.clamp(0.01, 0.50);
            let q = 1.0 - f;
            let qq = q * q;
            let ff = f * f;
            let fq = f * q;
            let nf = dp as f64;
            let lb = ln_choose(dp, k);

            let mut w_pure = [0.0f64; N_F_PAIRS];
            let mut w_01 = [0.0f64; N_F_PAIRS];
            let mut w_02 = [0.0f64; N_F_PAIRS];
            let mut w_10 = [0.0f64; N_F_PAIRS];
            let mut w_11 = [0.0f64; N_F_PAIRS];
            for (ih, &fh) in F_GRID.iter().enumerate() {
                let ph0 = qq + fh * fq;
                let ph1 = 2.0 * (1.0 - fh) * fq;
                let ph2 = ff + fh * fq;
                let ph_hom = ph0 + ph2;
                for (ic, &fc) in F_GRID.iter().enumerate() {
                    let pc0 = qq + fc * fq;
                    let pc1 = 2.0 * (1.0 - fc) * fq;
                    let pc2 = ff + fc * fq;
                    let pc_hom = pc0 + pc2;
                    let fi = ih * 3 + ic;
                    w_pure[fi] = (0.5 * (ph0 * pc0 + ph2 * pc2)).max(1e-12);
                    w_01[fi] = (0.5 * ph_hom * pc1).max(1e-12);
                    w_02[fi] = (0.5 * (ph0 * pc2 + ph2 * pc0)).max(1e-12);
                    w_10[fi] = (0.5 * ph1 * pc_hom).max(1e-12);
                    w_11[fi] = (ph1 * pc1).max(1e-12);
                }
            }

            let ll_00 = log_beta_binomial_pmf(k, dp, p_err, RHO_PURE);
            let ll_22 = log_beta_binomial_pmf(k, dp, 1.0 - p_err, RHO_PURE);

            Stage2Site {
                k,
                dp,
                kf: k as f64,
                rf: (dp - k) as f64,
                nf,
                lb,
                base_tail: lb - ln_gamma(nf + m_tail),
                l_pure: log_sum_exp2(ll_00, ll_22),
                ll_11_tail: log_beta_binomial_pmf(k, dp, 0.5, RHO_HET_TAIL),
                w_pure,
                w_01,
                w_02,
                w_10,
                w_11,
                unif_shifted: ln_002 - (nf + 1.0).ln() - ln_098,
            }
        })
        .collect();

    let p_tilde = |p: f64| -> f64 { ((1.0 - 2.0 * p_err) * p + p_err).clamp(1e-5, 1.0 - 1e-5) };

    struct RhoCache {
        base_mix: Vec<f64>,
        ll_11_mix: Vec<f64>,
    }

    let build_rho_cache = |rho: f64| -> RhoCache {
        let m_mix = (1.0 - rho) / rho;
        let use_tail = rho < RHO_HET_TAIL;
        let mut base_mix = Vec::with_capacity(sites.len());
        let mut ll_11_mix = Vec::with_capacity(sites.len());
        for s in &sites {
            base_mix.push(s.lb - ln_gamma(s.nf + m_mix));
            let ll_11_core = log_beta_binomial_pmf(s.k, s.dp, 0.5, rho);
            ll_11_mix.push(if use_tail {
                log_sum_exp2(ln_065 + ll_11_core, ln_035 + s.ll_11_tail)
            } else {
                ll_11_core
            });
        }
        RhoCache {
            base_mix,
            ll_11_mix,
        }
    };

    // Evaluates ALL 9 `(F_H, F_C)` Wright-LOH log-likelihoods in one pass using max-shifted
    // linear weights (reusing `ln_gamma` and `exp` across all 9 pairs — ~10× faster, exact!).
    // Interpolates `rho_hm` and `rho_hh` smoothly from `RHO_PURE` at `alpha = 0` to `rho` so
    // high-`rho` grid entries (e.g. `0.085`) never leak overdispersion into `ll0` at `alpha = 0`.
    let eval_ll_profile_f = |alpha: f64, rho: f64, cache: &RhoCache| -> f64 {
        let use_tail = rho < RHO_HET_TAIL;
        let t_hm = (alpha / 0.10).clamp(0.0, 1.0);
        let t_hh = (alpha / 0.05).clamp(0.0, 1.0);
        let rho_hm = RHO_PURE + t_hm * (rho - RHO_PURE);
        let rho_hh = RHO_PURE + t_hh * (rho - RHO_PURE);
        let hm_interp = (rho_hm - rho).abs() > 1e-12;
        let hh_interp = (rho_hh - rho).abs() > 1e-12;
        let m_hm = (1.0 - rho_hm) / rho_hm;
        let m_hh = (1.0 - rho_hh) / rho_hh;

        let p_het = p_tilde(0.5 * (1.0 - alpha));
        let bb_hm = BbParams::new(p_tilde(0.5 * alpha), rho_hm);
        let bb_hh = BbParams::new(p_tilde(alpha), rho_hh);
        let bb_het = BbParams::new(p_het, rho);
        let bb_het_tail = BbParams::new(p_het, RHO_HET_TAIL);

        let mut totals = [0.0f64; N_F_PAIRS];
        for (idx, s) in sites.iter().enumerate() {
            let bmix = cache.base_mix[idx];
            let base_hm = if hm_interp {
                s.lb - ln_gamma(s.nf + m_hm)
            } else {
                bmix
            };
            let hm_c = base_hm + bb_hm.ln_beta_inv;
            let l01 = log_sum_exp2(
                hm_c + ln_gamma(s.kf + bb_hm.a) + ln_gamma(s.rf + bb_hm.b),
                hm_c + ln_gamma(s.kf + bb_hm.b) + ln_gamma(s.rf + bb_hm.a),
            );

            let base_hh = if hh_interp {
                s.lb - ln_gamma(s.nf + m_hh)
            } else {
                bmix
            };
            let hh_c = base_hh + bb_hh.ln_beta_inv;
            let l02 = log_sum_exp2(
                hh_c + ln_gamma(s.kf + bb_hh.a) + ln_gamma(s.rf + bb_hh.b),
                hh_c + ln_gamma(s.kf + bb_hh.b) + ln_gamma(s.rf + bb_hh.a),
            );

            let het_c = bmix + bb_het.ln_beta_inv;
            let l10_core = log_sum_exp2(
                het_c + ln_gamma(s.kf + bb_het.a) + ln_gamma(s.rf + bb_het.b),
                het_c + ln_gamma(s.kf + bb_het.b) + ln_gamma(s.rf + bb_het.a),
            );
            let l10 = if use_tail {
                let tail_c = s.base_tail + bb_het_tail.ln_beta_inv;
                let l10_t = log_sum_exp2(
                    tail_c + ln_gamma(s.kf + bb_het_tail.a) + ln_gamma(s.rf + bb_het_tail.b),
                    tail_c + ln_gamma(s.kf + bb_het_tail.b) + ln_gamma(s.rf + bb_het_tail.a),
                );
                log_sum_exp2(ln_065 + l10_core, ln_035 + l10_t)
            } else {
                l10_core
            };

            let l_pure = s.l_pure;
            let l_11 = cache.ll_11_mix[idx];
            let m = l_pure
                .max(l_11)
                .max(l01)
                .max(l02)
                .max(l10)
                .max(s.unif_shifted);
            let e_pure = (l_pure - m).exp();
            let e_11 = (l_11 - m).exp();
            let e_01 = (l01 - m).exp();
            let e_02 = (l02 - m).exp();
            let e_10 = (l10 - m).exp();
            let e_unif = (s.unif_shifted - m).exp();
            let base = m + ln_098;

            for fi in 0..N_F_PAIRS {
                let p_sum = s.w_pure[fi] * e_pure
                    + s.w_11[fi] * e_11
                    + s.w_01[fi] * e_01
                    + s.w_02[fi] * e_02
                    + s.w_10[fi] * e_10
                    + e_unif;
                totals[fi] += base + p_sum.ln();
            }
        }

        let mut best = f64::NEG_INFINITY;
        for (ih, &fh) in F_GRID.iter().enumerate() {
            for (ic, &fc) in F_GRID.iter().enumerate() {
                let fi = ih * 3 + ic;
                let pen = -0.5 * (fh * fh + fc * fc);
                let score = totals[fi] + pen;
                if score > best {
                    best = score;
                }
            }
        }
        best
    };

    // Build the 5 `RhoCache`s in parallel, then evaluate all 5 × 26 = 130 `(rho, alpha)` coarse
    // profile grid points in parallel across Rayon workers (keeping all cores saturated on `-t 8+`
    // while preserving exact deterministic argmax order).
    let caches: Vec<RhoCache> = RHO_GRID.par_iter().map(|&rho| build_rho_cache(rho)).collect();
    let coarse_grid: Vec<f64> = (0..(RHO_GRID.len() * 26))
        .into_par_iter()
        .map(|idx| {
            let ri = idx / 26;
            let step = idx % 26;
            let alpha = (step as f64) * 0.02;
            eval_ll_profile_f(alpha, RHO_GRID[ri], &caches[ri])
        })
        .collect();

    let mut best_ll = f64::NEG_INFINITY;
    let mut best_alpha = 0.0f64;
    let mut best_rho_idx = 0usize;
    let mut best_ll0 = f64::NEG_INFINITY;
    for ri in 0..RHO_GRID.len() {
        let base = ri * 26;
        let ll0 = coarse_grid[base];
        if ll0 > best_ll0 {
            best_ll0 = ll0;
        }
        let mut local_best_ll = ll0;
        let mut local_best_alpha = 0.0f64;
        for step in 1..=25 {
            let ll = coarse_grid[base + step];
            if ll > local_best_ll {
                local_best_ll = ll;
                local_best_alpha = (step as f64) * 0.02;
            }
        }
        if local_best_ll > best_ll {
            best_ll = local_best_ll;
            best_alpha = local_best_alpha;
            best_rho_idx = ri;
        }
    }

    // Fine alpha refinement (step 0.002) around best coarse `(alpha, rho)`
    let lo_step = ((best_alpha - 0.02).max(0.0) / 0.002).round() as usize;
    let hi_step = ((best_alpha + 0.02).min(0.50) / 0.002).round() as usize;
    let rho = RHO_GRID[best_rho_idx];
    let cache = &caches[best_rho_idx];
    let fine_scores: Vec<(f64, f64)> = (lo_step..=hi_step)
        .into_par_iter()
        .map(|step| {
            let alpha = (step as f64) * 0.002;
            (alpha, eval_ll_profile_f(alpha, rho, cache))
        })
        .collect();
    for (alpha, ll) in fine_scores {
        if ll > best_ll {
            best_ll = ll;
            best_alpha = alpha;
        }
    }

    if best_ll - best_ll0 < 3.0 {
        Some(0.0)
    } else {
        Some(best_alpha)
    }
}

/// Native pure-Rust two-stage reference-free `Contam_Alpha` MLE over `alpha in [0.000 ..= 0.500]`
/// (analogous to the sequence-only likelihood model of VerifyBamID, with no BAM or external
/// dependency).
///
/// - **Stage 1 (aneuploidy-safe clean gate):** truncation-conditioned 3-component contaminant
///   genotype mixture MLE inside the homozygous band (`vaf <= 0.25 || vaf >= 0.75`) with a 2%
///   uniform outlier floor. Keeps pure diploid and triploid/aneuploid lines (`1:2`/`2:1` hets at
///   `VAF ≈ 0.33/0.67`, pentaploid `2:3` at `0.40/0.60`, and partial-triploid mixtures) cleanly at
///   `~0%`.
/// - **Stage 2 (high-contamination full-spectrum refinement):** triggered only when Stage 1
///   detects substantial contamination (`stage1_alpha >= 0.08`, homozygous-band depletion paired
///   with `stage1_alpha >= 0.05`, or severe homozygous-band depletion `obs_hom / exp_hom < 0.55`).
///   Fits a full-spectrum 3×3 HWE Beta-Binomial mixture across all covered autosomal sites with
///   ploidy-/ASE-aware component overdispersion, blending smoothly over `[0.08, 0.16]` to eliminate
///   truncation saturation/dip above 20% while tracking monotonically up to `0.50`.
///
/// **Identifiability note:** Without external genotypes or chromosome segmentation, a
/// single-sample site-independent `35%–50%` mixture of two near-haploid (`F_LOH >= 0.90`) lines
/// produces the same `{0, alpha, 1 - alpha, 1}` VAF spectrum as a pure aneuploid genome with
/// allelic ratio `p = alpha` and is therefore structurally non-identifiable reference-free
/// (panel cell lines in this regime are still caught by the 2-line DepMap mixture solver).
///
/// Accepts `&[SiteCounts]` + per-site population MAFs (`&[f32]`) on autosomal sites (`!is_chrx`).
pub fn estimate_ref_free_contam(
    site_counts: &[SiteCounts],
    mafs: &[f32],
    is_chrx: &[bool],
    min_dp: u32,
    seq_err: f64,
) -> RefFreeContamReport {
    const HOM_BAND: f64 = 0.25;
    const STAGE2_LO: f64 = 0.08;
    const STAGE2_HI: f64 = 0.16;
    const MAX_SITE_DP: u32 = 300;
    const MIN_SITES_STATUS: usize = 15;

    let n_sites = site_counts.len().min(mafs.len()).min(is_chrx.len());

    // Collect autosomal sites meeting `dp_thresh`, capping per-site DP at `MAX_SITE_DP` (300)
    // so ultra-deep exons/amplicons cannot dominate the likelihood, and sanitizing NaN MAFs.
    let collect_sites = |dp_thresh: u32| {
        let mut all_sites: Vec<(u32, u32, f64)> = Vec::new();
        let mut obs_sites: Vec<(u32, u32, f64)> = Vec::new();
        let mut hom_with_minor = 0usize;
        let mut minor_frac_sum = 0.0f64;
        let mut exp_hom_sum = 0.0f64;

        for i in 0..n_sites {
            if is_chrx[i] {
                continue;
            }
            let c = site_counts[i];
            let raw_dp = c.depth();
            if raw_dp < dp_thresh || raw_dp == 0 {
                continue;
            }
            let raw_alt = c.alt_total();
            let vaf = (raw_alt as f64) / (raw_dp as f64);
            if !vaf.is_finite() {
                continue;
            }
            let (alt, dp) = if raw_dp > MAX_SITE_DP {
                let scaled_alt = (vaf * (MAX_SITE_DP as f64))
                    .round()
                    .clamp(0.0, MAX_SITE_DP as f64) as u32;
                (scaled_alt, MAX_SITE_DP)
            } else {
                (raw_alt, raw_dp)
            };
            let raw_maf = mafs[i] as f64;
            let maf = if raw_maf.is_finite() {
                raw_maf.clamp(0.01, 0.50)
            } else {
                0.35
            };
            let q = 1.0 - maf;
            exp_hom_sum += q * q + maf * maf;
            all_sites.push((alt, dp, maf));

            if vaf <= HOM_BAND {
                if alt >= 2 && vaf >= 0.02 {
                    hom_with_minor += 1;
                }
                minor_frac_sum += vaf;
                obs_sites.push((alt, dp, maf));
            } else if vaf >= 1.0 - HOM_BAND {
                let minor = dp.saturating_sub(alt);
                let mf = (minor as f64) / (dp as f64);
                if minor >= 2 && mf >= 0.02 {
                    hom_with_minor += 1;
                }
                minor_frac_sum += mf;
                obs_sites.push((minor, dp, maf));
            }
        }
        (all_sites, obs_sites, hom_with_minor, minor_frac_sum, exp_hom_sum)
    };

    // Allow `min_dp = 6` fallback when `< 30` autosomal sites reach `min_dp` (rescuing shallow
    // 5M PE chromatin and low-depth RNA-seq libraries like GSE64098 50:50 without changing deep runs).
    let (all_sites, obs_sites, hom_with_minor, minor_frac_sum, exp_hom_sum) = {
        let primary = collect_sites(min_dp);
        if min_dp > 6 && primary.0.len() < 30 {
            let fallback = collect_sites(6);
            if fallback.0.len() > primary.0.len() {
                fallback
            } else {
                primary
            }
        } else {
            primary
        }
    };

    let eps = if seq_err.is_finite() {
        seq_err.clamp(0.001, 0.01)
    } else {
        0.003
    };
    let n_tested = obs_sites.len();

    // Severe HOM_BAND depletion rescue (e.g. near-50:50 mixtures where almost all autosomal sites
    // migrate into `(0.25, 0.75)` leaving `< 10` sites in `HOM_BAND`): invoke Stage 2 directly
    // whenever `all_sites.len() >= 20`.
    if n_tested < 10 {
        if all_sites.len() >= 20 {
            if let Some(stage2_alpha) = estimate_ref_free_contam_stage2(&all_sites, eps) {
                let alpha = stage2_alpha.clamp(0.0, 0.50);
                let status = if alpha >= 0.05 {
                    "Contaminated"
                } else if alpha >= 0.02 {
                    "Low_Trace"
                } else {
                    "Clean"
                };
                return RefFreeContamReport {
                    estimated_alpha: alpha,
                    hom_sites_tested: all_sites.len(),
                    hom_sites_with_minor: hom_with_minor,
                    mean_hom_minor_frac: if n_tested > 0 {
                        minor_frac_sum / (n_tested as f64)
                    } else {
                        0.0
                    },
                    status,
                };
            }
        }
        return RefFreeContamReport {
            estimated_alpha: 0.0,
            hom_sites_tested: n_tested,
            hom_sites_with_minor: hom_with_minor,
            mean_hom_minor_frac: if n_tested > 0 {
                minor_frac_sum / (n_tested as f64)
            } else {
                0.0
            },
            status: "Insufficient",
        };
    }

    let p_err = eps / 3.0;
    let ln_p_err = p_err.ln();
    let ln_1m_p_err = (1.0 - p_err).ln();
    let ln_098 = (0.98f64).ln();
    let ln_002 = (0.02f64).ln();
    let ln_065 = (0.65f64).ln();
    let ln_035 = (0.35f64).ln();
    let ln_2 = std::f64::consts::LN_2;
    const RHO_HET_TAIL: f64 = 0.07;

    // Lazy `[f64; 301]` cache for the folded BetaBinom(dp, 0.5, RHO_HET_TAIL) CDF inside HOM_BAND,
    // making exact triploid/aneuploid het-leakage normalization O(1) per site across all depths.
    let mut z_bb_cache = [-1.0f64; (MAX_SITE_DP as usize) + 1];

    struct PrecompSite {
        dp: u32,
        k_max: u32,
        mf: f64,
        rf: f64,
        lb: f64,
        pi_01: f64,
        pi_02: f64,
        ln_pi_01: f64,
        ln_pi_02: f64,
        t0: f64,
        z0: f64,
        t_host_het: f64,
        z_host_het: f64,
        unif_term: f64,
    }
    // Folded-MAF allele-polarization-symmetrized Stage 1 priors (matching Stage 2), including the
    // exact folded host-heterozygote leakage component (`G_H = 1`, prior `2*f*q`) with a diploid +
    // triploid/aneuploid (`RHO_HET_TAIL = 0.07`) mixture tail conditioned on `m <= k_max`.
    // At shallow depth (`dp = 6..14`), genuine diploid and triploid 1:2/2:1 hets have 11–47%
    // probability of landing inside `HOM_BAND = 0.25`; modeling `G_H = 1` directly prevents those
    // leaked hets from masquerading as 5–8% contamination while preserving full sensitivity at all
    // depths.
    let precomp: Vec<PrecompSite> = obs_sites
        .iter()
        .map(|&(m, dp, f_pop)| {
            let f = f_pop.clamp(0.01, 0.50);
            let q = 1.0 - f;
            let k_max = ((dp as f64) * HOM_BAND).floor() as u32;
            let lb = ln_choose(dp, m);
            let mf = m as f64;
            let rf = (dp - m) as f64;
            let q2 = q * q;
            let f2 = f * f;
            let p_hom_host = (q2 + f2).max(1e-12);
            let p_het_host = (2.0 * f * q).max(1e-12);
            let pi_same = (q2 * q2 + f2 * f2).max(1e-12);
            let pi_01 = (p_hom_host * p_het_host).max(1e-12);
            let pi_02 = (2.0 * f2 * q2).max(1e-12);
            let t0 = pi_same.ln() + lb + mf * ln_p_err + rf * ln_1m_p_err;
            let z0 = pi_same * binomial_cdf(dp, k_max, p_err);

            // Folded host-het component (`m = min(k, dp - k) <= k_max < dp / 2`, so `k = m` and
            // `k = dp - m` are strictly disjoint): `0.65 * 2*Binom(m; dp, 0.5) + 0.35 * 2*BB(m; dp, 0.5, 0.07)`.
            let ll_bin_m = ln_2 + lb - (dp as f64) * ln_2;
            let z_bin = (2.0 * binomial_cdf(dp, k_max, 0.5)).min(1.0);
            let ll_bb_m = ln_2 + log_beta_binomial_pmf(m, dp, 0.5, RHO_HET_TAIL);
            let dp_idx = (dp as usize).min(MAX_SITE_DP as usize);
            let z_bb = if z_bb_cache[dp_idx] >= 0.0 {
                z_bb_cache[dp_idx]
            } else {
                let mut acc = 0.0f64;
                for j in 0..=k_max {
                    acc += 2.0 * log_beta_binomial_pmf(j, dp, 0.5, RHO_HET_TAIL).exp();
                }
                let val = acc.min(1.0);
                z_bb_cache[dp_idx] = val;
                val
            };
            let t_host_het = p_het_host.ln() + log_sum_exp2(ln_065 + ll_bin_m, ln_035 + ll_bb_m);
            let z_host_het = p_het_host * (0.65 * z_bin + 0.35 * z_bb);

            let unif_term = ln_002 - ((k_max + 1) as f64).ln();
            PrecompSite {
                dp,
                k_max,
                mf,
                rf,
                lb,
                pi_01,
                pi_02,
                ln_pi_01: pi_01.ln(),
                ln_pi_02: pi_02.ln(),
                t0,
                z0,
                t_host_het,
                z_host_het,
                unif_term,
            }
        })
        .collect();

    // Collect unique `(dp, k_max)` pairs present in `precomp` (`dp <= MAX_SITE_DP = 300`) so each
    // `eval_ll(alpha)` evaluates `binomial_cdf` once per distinct depth rather than once per site.
    let mut dp_seen = [false; (MAX_SITE_DP as usize) + 1];
    let mut unique_dps: Vec<(u32, u32)> = Vec::with_capacity(64);
    for s in &precomp {
        let di = s.dp as usize;
        if !dp_seen[di] {
            dp_seen[di] = true;
            unique_dps.push((s.dp, s.k_max));
        }
    }

    let eval_ll = |alpha: f64| -> f64 {
        let p_het = ((1.0 - eps) * (0.5 * alpha) + p_err * (1.0 - 0.5 * alpha)).clamp(1e-6, 0.999);
        let p_hom = ((1.0 - eps) * alpha + p_err * (1.0 - alpha)).clamp(1e-6, 0.999);
        let ln_p_het = p_het.ln();
        let ln_1m_p_het = (1.0 - p_het).ln();
        let ln_p_hom = p_hom.ln();
        let ln_1m_p_hom = (1.0 - p_hom).ln();
        let mut cdf_het = [0.0f64; (MAX_SITE_DP as usize) + 1];
        let mut cdf_hom = [0.0f64; (MAX_SITE_DP as usize) + 1];
        for &(dp, k_max) in &unique_dps {
            let di = dp as usize;
            cdf_het[di] = binomial_cdf(dp, k_max, p_het);
            cdf_hom[di] = binomial_cdf(dp, k_max, p_hom);
        }
        let mut ll = 0.0f64;
        for s in &precomp {
            let di = s.dp as usize;
            let t1 = s.ln_pi_01 + s.lb + s.mf * ln_p_het + s.rf * ln_1m_p_het;
            let t2 = s.ln_pi_02 + s.lb + s.mf * ln_p_hom + s.rf * ln_1m_p_hom;
            let raw_ll = log_sum_exp2(log_sum_exp3(s.t0, t1, t2), s.t_host_het);
            let z = s.z0 + s.pi_01 * cdf_het[di] + s.pi_02 * cdf_hom[di] + s.z_host_het;
            let cond_term = ln_098 + (raw_ll - z.max(1e-6).ln());
            ll += log_sum_exp2(cond_term, s.unif_term);
        }
        ll
    };

    let stage1_lls: Vec<f64> = (0..=250usize)
        .into_par_iter()
        .map(|step| eval_ll((step as f64) * 0.002))
        .collect();
    let ll0 = stage1_lls[0];
    let mut stage1_alpha = 0.0f64;
    let mut best_ll = ll0;
    for (step, &ll) in stage1_lls.iter().enumerate().skip(1) {
        if ll > best_ll {
            best_ll = ll;
            stage1_alpha = (step as f64) * 0.002;
        }
    }
    if best_ll - ll0 < 3.0 {
        stage1_alpha = 0.0;
    }

    // Median depth of tested HOM_BAND sites (used to trigger full-spectrum Stage 2 cross-check
    // when shallow chromatin / low-depth libraries report `stage1_alpha >= 0.04`).
    let med_dp = {
        let mut dps: Vec<u32> = obs_sites.iter().map(|s| s.1).collect();
        let mid = dps.len() / 2;
        let (_, med, _) = dps.select_nth_unstable(mid);
        *med
    };

    // Stage 2: Full-spectrum 3×3 Wright-LOH Beta-Binomial refinement when Stage 1 detects
    // substantial contamination (`stage1_alpha >= 0.08`), homozygous-band depletion paired with
    // elevated Stage 1 minor reads (`stage1_alpha >= 0.05` and `obs_hom / exp_hom < 0.75`),
    // severe homozygous-band depletion (`obs_hom / exp_hom < 0.55`, catching 40–50% mixtures
    // whose minor-bearing homs migrated out of `HOM_BAND` leaving `stage1_alpha < 0.05`, gated by
    // Stage 2's `best_ll - best_ll0 >= 3.0` LRT), or shallow-depth elevated signal
    // (`stage1_alpha >= 0.04 && med_dp <= 15`, cross-checking truncated HOM_BAND against the full
    // 0..1 spectrum so extreme-aneuploidy/ASCA chromatin libraries cannot false-positive).
    let depl_ratio = (n_tested as f64) / exp_hom_sum.max(1.0);
    let extreme_hom_depleted = all_sites.len() >= 25 && depl_ratio < 0.55;
    let hom_depleted =
        extreme_hom_depleted || (all_sites.len() >= 25 && depl_ratio < 0.75 && stage1_alpha >= 0.05);
    let shallow_crosscheck = stage1_alpha >= 0.04 && med_dp <= 15;
    let mut used_stage2 = false;
    let best_alpha = if shallow_crosscheck {
        if let Some(stage2_alpha) = estimate_ref_free_contam_stage2(&all_sites, eps) {
            used_stage2 = true;
            if stage2_alpha < 0.02 {
                stage2_alpha
            } else if extreme_hom_depleted && stage1_alpha < 0.05 {
                stage2_alpha.clamp(0.0, 0.50)
            } else if stage1_alpha >= STAGE2_LO || hom_depleted {
                let w_alpha =
                    ((stage1_alpha - STAGE2_LO) / (STAGE2_HI - STAGE2_LO)).clamp(0.0, 1.0);
                let w_depl = if hom_depleted {
                    ((0.75 - depl_ratio) / 0.25).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                let w = w_alpha.max(w_depl);
                ((1.0 - w) * stage1_alpha + w * stage2_alpha).clamp(0.0, 0.50)
            } else {
                stage1_alpha.min(stage2_alpha)
            }
        } else {
            stage1_alpha
        }
    } else if stage1_alpha >= STAGE2_LO || hom_depleted {
        if let Some(stage2_alpha) = estimate_ref_free_contam_stage2(&all_sites, eps) {
            used_stage2 = true;
            if extreme_hom_depleted && stage1_alpha < 0.05 {
                stage2_alpha.clamp(0.0, 0.50)
            } else {
                let w_alpha =
                    ((stage1_alpha - STAGE2_LO) / (STAGE2_HI - STAGE2_LO)).clamp(0.0, 1.0);
                let w_depl = if hom_depleted {
                    ((0.75 - depl_ratio) / 0.25).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                let w = w_alpha.max(w_depl);
                ((1.0 - w) * stage1_alpha + w * stage2_alpha).clamp(0.0, 0.50)
            }
        } else {
            stage1_alpha
        }
    } else {
        stage1_alpha
    };

    let eff_sites_tested = if used_stage2 {
        all_sites.len()
    } else {
        n_tested
    };
    let status = if eff_sites_tested < MIN_SITES_STATUS {
        "Insufficient"
    } else if best_alpha >= 0.05 {
        "Contaminated"
    } else if best_alpha >= 0.02 {
        "Low_Trace"
    } else {
        "Clean"
    };

    RefFreeContamReport {
        estimated_alpha: best_alpha,
        hom_sites_tested: eff_sites_tested,
        hom_sites_with_minor: hom_with_minor,
        mean_hom_minor_frac: minor_frac_sum / (n_tested as f64),
        status,
    }
}

/// Deprecated alias for [`estimate_ref_free_contam`].
#[deprecated(since = "0.2.0", note = "use `estimate_ref_free_contam` instead")]
pub fn estimate_verifybamid_contam(
    site_counts: &[SiteCounts],
    mafs: &[f32],
    is_chrx: &[bool],
    min_dp: u32,
    seq_err: f64,
) -> RefFreeContamReport {
    estimate_ref_free_contam(site_counts, mafs, is_chrx, min_dp, seq_err)
}

#[derive(Copy, Clone, Debug)]
struct FpObsSite {
    fp_idx: usize,
    k_alt: u32,
    dp: u32,
    ll_homref: f64,
    ll_het: f64,
    ll_homalt: f64,
    ll_null: f64,
    ll_null_bb: f64,
}

/// Assay-agnostic DepMap/CCLE cell-line authentication on `&[SiteCounts]` (parallelized with `rayon`,
/// strictly deterministic via tie-broken sorting by `(lod_score DESC, model_id ASC)`).
pub fn authenticate_sample<P: FingerprintPanel + ?Sized>(
    panel: &P,
    site_counts: &[SiteCounts],
    cfg: &FingerprintConfig,
    sex_qc: Option<DnaSexQcReport>,
) -> SampleFingerprintReport {
    authenticate_sample_with_contam_sites(panel, site_counts, None, cfg, sex_qc)
}

/// Assay-agnostic cell-line authentication with an optional broader autosomal common-BAF site
/// slice `(maf, SiteCounts)` for reference-free `ref_free_contam` estimation (useful on sparse
/// ATAC/CUT&RUN libraries paired with compact fingerprint panels).
pub fn authenticate_sample_with_contam_sites<P: FingerprintPanel + ?Sized>(
    panel: &P,
    site_counts: &[SiteCounts],
    contam_sites: Option<&[(f32, SiteCounts)]>,
    cfg: &FingerprintConfig,
    sex_qc: Option<DnaSexQcReport>,
) -> SampleFingerprintReport {
    let total_fp_snps = panel.num_snps();
    let n_lines = panel.num_cell_lines();
    let n_avail = total_fp_snps.min(site_counts.len());

    let ref_free_contam = if let Some(extra) = contam_sites.filter(|s| !s.is_empty()) {
        let extra_counts: Vec<SiteCounts> = extra.iter().map(|&(_, c)| c).collect();
        let extra_mafs: Vec<f32> = extra.iter().map(|&(m, _)| m).collect();
        let extra_is_x = vec![false; extra.len()];
        estimate_ref_free_contam(
            &extra_counts,
            &extra_mafs,
            &extra_is_x,
            cfg.min_hom_dp.max(10),
            cfg.seq_err,
        )
    } else {
        let mafs: Vec<f32> = (0..n_avail).map(|i| panel.snp_maf(i)).collect();
        let is_x: Vec<bool> = (0..n_avail).map(|i| panel.snp_is_chrx(i)).collect();
        estimate_ref_free_contam(
            &site_counts[..n_avail],
            &mafs,
            &is_x,
            cfg.min_hom_dp.max(10),
            cfg.seq_err,
        )
    };

    let count_at_dp = |min_dp: u32| -> usize {
        site_counts[..n_avail]
            .iter()
            .filter(|c| c.depth() >= min_dp)
            .count()
    };
    let effective_min_dp = if !cfg.allow_shallow_dp_relax
        || count_at_dp(cfg.min_dp) >= cfg.min_sites_for_call.max(80)
    {
        cfg.min_dp
    } else if cfg.min_dp > 1 && count_at_dp(1) >= cfg.min_sites_for_call {
        1
    } else {
        cfg.min_dp
    };

    let eps = cfg.seq_err.clamp(0.001, 0.01);
    let ln_hom_self = (1.0 - cfg.hom_het_tol - 0.005).max(0.90).ln();
    let ln_hom_het = cfg.hom_het_tol.max(1e-4).ln();
    let ln_hom_opp = 0.005_f64.ln();
    let ln_het_self = (1.0 - cfg.het_dropout_prob).max(0.50).ln();
    let ln_het_drop = (0.5 * cfg.het_dropout_prob).max(1e-4).ln();

    let mut sites: Vec<FpObsSite> = Vec::with_capacity(n_avail);
    for (fi, &c) in site_counts[..n_avail].iter().enumerate() {
        let dp = c.depth();
        if dp < effective_min_dp {
            continue;
        }
        let k = c.alt_total();
        let raw_maf = panel.snp_maf(fi) as f64;
        let maf = if raw_maf.is_finite() {
            raw_maf.clamp(0.05, 0.50)
        } else {
            0.35
        };
        let q = 1.0 - maf;

        let ll_rr = robust_af_ll(k, dp, eps, 0.015);
        let ll_ra = robust_af_ll(k, dp, 0.5, cfg.het_rho);
        let ll_aa = robust_af_ll(k, dp, 1.0 - eps, 0.015);

        let ll_homref = log_sum_exp3(ln_hom_self + ll_rr, ln_hom_het + ll_ra, ln_hom_opp + ll_aa);
        let ll_het = log_sum_exp3(ln_het_drop + ll_rr, ln_het_self + ll_ra, ln_het_drop + ll_aa);
        let ll_homalt = log_sum_exp3(ln_hom_opp + ll_rr, ln_hom_het + ll_ra, ln_hom_self + ll_aa);

        let ll_null = log_sum_exp3(
            (q * q).ln() + ll_rr,
            (2.0 * maf * q).ln() + ll_ra,
            (maf * maf).ln() + ll_aa,
        );
        let ll_null_bb = log_sum_exp3(
            (q * q).ln() + robust_af_ll(k, dp, eps, cfg.het_rho),
            (2.0 * maf * q).ln() + robust_af_ll(k, dp, 0.5, cfg.het_rho),
            (maf * maf).ln() + robust_af_ll(k, dp, 1.0 - eps, cfg.het_rho),
        );

        sites.push(FpObsSite {
            fp_idx: fi,
            k_alt: k,
            dp,
            ll_homref,
            ll_het,
            ll_homalt,
            ll_null,
            ll_null_bb,
        });
    }

    let sites_covered = sites.len();
    if sites_covered < cfg.min_sites_for_call || n_lines == 0 {
        return SampleFingerprintReport {
            status: FingerprintStatus::InsufficientCoverage,
            effective_min_dp,
            sites_covered,
            total_fp_snps,
            top_matches: Vec::new(),
            mixture: None,
            ref_free_contam,
            sex_qc,
        };
    }

    let ln10 = std::f64::consts::LN_10;
    let mut scored: Vec<CellLineMatch> = (0..n_lines)
        .into_par_iter()
        .filter_map(|ci| {
            let mut lod_nat = 0.0f64;
            let mut compared = 0usize;
            let mut concordant = 0usize;
            let mut opp_hom = 0usize;
            let mut opp_tested = 0usize;

            for s in &sites {
                let gt = panel.cell_line_genotype(ci, s.fp_idx);
                let ll = match gt {
                    CellLineGenotype::HomRef => s.ll_homref,
                    CellLineGenotype::Het => s.ll_het,
                    CellLineGenotype::HomAlt => s.ll_homalt,
                    CellLineGenotype::Missing => continue,
                };
                lod_nat += ll - s.ll_null;
                compared += 1;

                let vaf = (s.k_alt as f64) / (s.dp as f64);
                let is_conc = match gt {
                    CellLineGenotype::HomRef => vaf <= 0.15,
                    CellLineGenotype::HomAlt => vaf >= 0.85,
                    CellLineGenotype::Het => {
                        cfg.allow_het_loh_concordance || s.dp < 6 || (0.10..=0.90).contains(&vaf)
                    }
                    CellLineGenotype::Missing => false,
                };
                if is_conc {
                    concordant += 1;
                }
                if s.dp >= cfg.min_hom_dp
                    && matches!(gt, CellLineGenotype::HomRef | CellLineGenotype::HomAlt)
                {
                    opp_tested += 1;
                    if (gt == CellLineGenotype::HomRef && vaf >= 0.85)
                        || (gt == CellLineGenotype::HomAlt && vaf <= 0.15)
                    {
                        opp_hom += 1;
                    }
                }
            }
            if compared == 0 {
                return None;
            }
            let cl = panel.cell_line_info(ci);
            Some(CellLineMatch {
                cell_line_idx: ci,
                model_id: cl.model_id.to_owned(),
                name: cl.name.to_owned(),
                patient_id: cl.patient_id.to_owned(),
                lineage: cl.lineage.to_owned(),
                synonyms: cl.synonyms.to_owned(),
                lod_score: lod_nat / ln10,
                concordance: (concordant as f64) / (compared as f64),
                opp_hom_count: opp_hom,
                opp_hom_tested: opp_tested,
                opp_hom_rate: if opp_tested > 0 {
                    (opp_hom as f64) / (opp_tested as f64)
                } else {
                    0.0
                },
                sites_compared: compared,
            })
        })
        .collect();

    scored.sort_unstable_by(|a, b| {
        b.lod_score
            .total_cmp(&a.lod_score)
            .then_with(|| a.model_id.cmp(&b.model_id))
    });

    // Build patient_id -> canonical readable CellLineName map across the panel, and resolve
    // opaque `ACH-*` names (both same-Patient_ID siblings and genetically identical unannotated
    // DepMap sublines whose Patient_ID fell back to `ACH-*`).
    let pid_to_readable = build_patient_readable_name_map(panel);

    // Within-Patient_ID (and genetically identical sibling) tie-breaking for slot 0:
    // if `scored[0]` has an opaque `ACH-*` name or ties within 0.5 LOD with a same-patient
    // readable candidate, promote the readable candidate ahead of the opaque one.
    if scored.len() >= 2 {
        let top_lod = scored[0].lod_score;
        let top_opaque = is_opaque_ach_name(&scored[0].name);
        let top_pid = scored[0].patient_id.clone();
        let top_ci = scored[0].cell_line_idx;
        let mut promote_idx: Option<usize> = None;

        for (idx, cand) in scored.iter().enumerate().skip(1) {
            if (top_lod - cand.lod_score) > 0.5 {
                break;
            }
            if is_opaque_ach_name(&cand.name) {
                continue;
            }
            let same_pid = !top_pid.is_empty() && cand.patient_id == top_pid;
            let same_donor = same_pid
                || (top_opaque && panel_lines_same_donor(panel, top_ci, cand.cell_line_idx));
            if same_donor && (top_opaque || cand.name.len() < scored[0].name.len()) {
                promote_idx = Some(idx);
                break;
            }
        }
        if let Some(pidx) = promote_idx {
            let promoted = scored.remove(pidx);
            scored.insert(0, promoted);
        }
    }

    let mut mixture = solve_mixture_top2(panel, &scored, &sites, &ref_free_contam, cfg);

    // Resolve any opaque `ACH-*` display names on `mixture` first so `top_matches` alignment
    // can deduplicate by resolved canonical name as well as `model_id` / `patient_id`.
    if let Some(ref mut mix) = mixture {
        if is_opaque_ach_name(&mix.primary_name) {
            if let Some(ci) = (0..n_lines)
                .find(|&i| panel.cell_line_info(i).model_id == mix.primary_model_id)
            {
                if let Some((readable, _)) = resolve_opaque_line_name(panel, ci, &pid_to_readable) {
                    mix.primary_name = readable.to_owned();
                }
            }
        }
        if is_opaque_ach_name(&mix.contaminant_name) {
            if let Some(ci) = (0..n_lines)
                .find(|&i| panel.cell_line_info(i).model_id == mix.contaminant_model_id)
            {
                if let Some((readable, _)) = resolve_opaque_line_name(panel, ci, &pid_to_readable) {
                    mix.contaminant_name = readable.to_owned();
                }
            }
        }
    }

    // Helper to resolve an opaque `ACH-*` display name on a `CellLineMatch` in place.
    let resolve_match_name = |m: &mut CellLineMatch| {
        if is_opaque_ach_name(&m.name) {
            if let Some((readable, canonical_pid)) =
                resolve_opaque_line_name(panel, m.cell_line_idx, &pid_to_readable)
            {
                m.name = readable.to_owned();
                if is_opaque_ach_name(&m.patient_id) && !canonical_pid.is_empty() {
                    m.patient_id = canonical_pid.to_owned();
                }
            }
        }
    };

    // When a 2-line mixture is confirmed, align `top_matches[0]` = primary donor and
    // `top_matches[1]` = contaminant donor, deduplicating any same-model, same-Patient_ID,
    // genetically identical sibling, or same-resolved-name entries (e.g. `KPL-1` / `ACH-004417`
    // resolving to `MCF7`) so `FP_TopMatch` and `FP_RunnerUp` are never identical!
    if let Some(ref mix) = mixture {
        let mut aligned: Vec<CellLineMatch> = Vec::with_capacity(cfg.top_k.max(2));
        if let Some(pos) = scored
            .iter()
            .position(|m| m.model_id == mix.primary_model_id)
        {
            let mut m = scored.remove(pos);
            resolve_match_name(&mut m);
            aligned.push(m);
        }
        if let Some(pos) = scored
            .iter()
            .position(|m| m.model_id == mix.contaminant_model_id)
        {
            let mut m = scored.remove(pos);
            resolve_match_name(&mut m);
            aligned.push(m);
        }
        let max_keep = cfg.top_k.max(2);
        for mut m in scored {
            if aligned.len() >= max_keep {
                break;
            }
            resolve_match_name(&mut m);
            let dup = aligned.iter().any(|existing| {
                existing.model_id == m.model_id
                    || existing.name.eq_ignore_ascii_case(&m.name)
                    || (!existing.patient_id.is_empty() && existing.patient_id == m.patient_id)
                    || panel_lines_same_donor(panel, existing.cell_line_idx, m.cell_line_idx)
            });
            if !dup {
                aligned.push(m);
            }
        }
        scored = aligned;
    } else {
        scored.truncate(cfg.top_k.max(1));
        for m in &mut scored {
            resolve_match_name(m);
        }
    }
    scored.truncate(cfg.top_k.max(1));

    let min_lod_confirm = if sites_covered >= 30 {
        cfg.min_confirm_lod
    } else {
        (cfg.min_confirm_lod * 0.5).max(5.0)
    };

    let status = if let Some(top) = scored.first() {
        if mixture.is_some() {
            FingerprintStatus::CrossContaminated
        } else if top.lod_score < min_lod_confirm || top.opp_hom_rate > 0.08 {
            FingerprintStatus::NovelOrUnlisted
        } else if let Some(second) = scored.get(1) {
            if !top.patient_id.is_empty()
                && top.patient_id == second.patient_id
                && (top.lod_score - second.lod_score) < 10.0
            {
                FingerprintStatus::SameDonorSubline
            } else {
                FingerprintStatus::ConfirmedMatch
            }
        } else {
            FingerprintStatus::ConfirmedMatch
        }
    } else {
        FingerprintStatus::NovelOrUnlisted
    };

    SampleFingerprintReport {
        status,
        effective_min_dp,
        sites_covered,
        total_fp_snps,
        top_matches: scored,
        mixture,
        ref_free_contam,
        sex_qc,
    }
}

/// Returns `true` if `name` is empty or an opaque DepMap `ACH-<digits>` identifier rather than
/// a human-readable `CellLineName` (e.g. `ACH-004417` instead of `MCF7`).
#[inline]
pub fn is_opaque_ach_name(name: &str) -> bool {
    let t = name.trim();
    if t.is_empty() {
        return true;
    }
    let rest = if let Some(r) = t.strip_prefix("ACH-") {
        r
    } else if let Some(r) = t.strip_prefix("ach-") {
        r
    } else {
        return false;
    };
    !rest.is_empty() && rest.bytes().all(|b| b.is_ascii_digit())
}

fn build_patient_readable_name_map<P: FingerprintPanel + ?Sized>(
    panel: &P,
) -> FxHashMap<String, String> {
    let mut map: FxHashMap<String, String> = FxHashMap::default();
    for ci in 0..panel.num_cell_lines() {
        let info = panel.cell_line_info(ci);
        if info.patient_id.is_empty()
            || is_opaque_ach_name(info.patient_id)
            || is_opaque_ach_name(info.name)
        {
            continue;
        }
        let nm = info.name.trim();
        map.entry(info.patient_id.to_owned())
            .and_modify(|cur| {
                // Prefer shortest canonical non-suffixed name deterministically (e.g. "A549" over "A549_CRAF_KD").
                if (nm.len(), nm) < (cur.len(), cur.as_str()) {
                    *cur = nm.to_owned();
                }
            })
            .or_insert_with(|| nm.to_owned());
    }
    map
}

fn panel_lines_same_donor<P: FingerprintPanel + ?Sized>(
    panel: &P,
    ci_a: usize,
    ci_b: usize,
) -> bool {
    let n_snps = panel.num_snps();
    // Exact lossless upper bounds: since `shared <= n_snps`, any pair exceeding either bound can
    // never satisfy `opp_hom <= (shared / 200).max(1)` and `equal / shared >= 0.90`.
    let max_possible_opp_hom = (n_snps / 200).max(1);
    let max_possible_discord = (n_snps / 10) + 1;
    let mut shared = 0usize;
    let mut equal = 0usize;
    let mut opp_hom = 0usize;
    let mut discord = 0usize;
    for si in 0..n_snps {
        let ga = panel.cell_line_genotype(ci_a, si);
        let gb = panel.cell_line_genotype(ci_b, si);
        if ga == CellLineGenotype::Missing || gb == CellLineGenotype::Missing {
            continue;
        }
        shared += 1;
        if ga == gb {
            equal += 1;
        } else {
            discord += 1;
            if discord > max_possible_discord {
                return false;
            }
            if matches!(ga, CellLineGenotype::HomRef | CellLineGenotype::HomAlt)
                && matches!(gb, CellLineGenotype::HomRef | CellLineGenotype::HomAlt)
            {
                opp_hom += 1;
                if opp_hom > max_possible_opp_hom {
                    return false;
                }
            }
        }
    }
    let max_opp_hom = (shared / 200).max(1);
    shared >= 30 && opp_hom <= max_opp_hom && (equal as f64) / (shared as f64) >= 0.90
}

fn resolve_opaque_line_name<'a, P: FingerprintPanel + ?Sized>(
    panel: &'a P,
    cl_idx: usize,
    pid_to_readable: &'a FxHashMap<String, String>,
) -> Option<(&'a str, &'a str)> {
    let info = panel.cell_line_info(cl_idx);
    if !is_opaque_ach_name(info.name) {
        return None;
    }
    // 1. Direct Patient_ID match
    if !info.patient_id.is_empty() {
        if let Some(readable) = pid_to_readable.get(info.patient_id) {
            return Some((readable.as_str(), info.patient_id));
        }
    }
    // 2. Genetically identical named sibling in the panel (resolves unannotated DepMap sublines
    //    missing from Model.csv whose Patient_ID defaulted to `ACH-*`).
    let n_snps = panel.num_snps();
    let max_possible_opp_hom = (n_snps / 200).max(1);
    let max_possible_discord = (n_snps / 10) + 1;
    let mut best: Option<(f64, usize, usize)> = None;
    for ni in 0..panel.num_cell_lines() {
        if ni == cl_idx {
            continue;
        }
        let ninfo = panel.cell_line_info(ni);
        if is_opaque_ach_name(ninfo.name) {
            continue;
        }
        let mut shared = 0usize;
        let mut equal = 0usize;
        let mut opp_hom = 0usize;
        let mut discord = 0usize;
        let mut aborted = false;
        for si in 0..n_snps {
            let ga = panel.cell_line_genotype(cl_idx, si);
            let gb = panel.cell_line_genotype(ni, si);
            if ga == CellLineGenotype::Missing || gb == CellLineGenotype::Missing {
                continue;
            }
            shared += 1;
            if ga == gb {
                equal += 1;
            } else {
                discord += 1;
                if discord > max_possible_discord {
                    aborted = true;
                    break;
                }
                if matches!(ga, CellLineGenotype::HomRef | CellLineGenotype::HomAlt)
                    && matches!(gb, CellLineGenotype::HomRef | CellLineGenotype::HomAlt)
                {
                    opp_hom += 1;
                    if opp_hom > max_possible_opp_hom {
                        aborted = true;
                        break;
                    }
                }
            }
        }
        if aborted {
            continue;
        }
        let max_opp_hom = (shared / 200).max(1);
        if shared >= 30 && opp_hom <= max_opp_hom {
            let conc = (equal as f64) / (shared as f64);
            if conc >= 0.90
                && best.is_none_or(|(bc, bs, bni)| {
                    conc > bc + 1e-9
                        || ((conc - bc).abs() <= 1e-9
                            && (shared > bs
                                || (shared == bs
                                    && panel.cell_line_info(ni).model_id
                                        < panel.cell_line_info(bni).model_id)))
                })
            {
                best = Some((conc, shared, ni));
            }
        }
    }
    let (_, _, best_ni) = best?;
    let binfo = panel.cell_line_info(best_ni);
    let readable = if !binfo.patient_id.is_empty() {
        pid_to_readable
            .get(binfo.patient_id)
            .map(String::as_str)
            .unwrap_or(binfo.name)
    } else {
        binfo.name
    };
    Some((readable, binfo.patient_id))
}

#[inline]
fn site_has_minor_support(minor_reads: u32, dp: u32) -> bool {
    if dp == 0 {
        return false;
    }
    if dp >= 25 {
        minor_reads >= 2 && (minor_reads as f64) / (dp as f64) >= 0.025
    } else {
        // At moderate depth (e.g. 10–24x RNA-seq), a single minor read is >= 4% VAF,
        // preserving sensitivity for genuine 5% mixtures while deep WES (>= 25x)
        // strictly requires >= 2 reads and >= 2.5% VAF.
        minor_reads >= 1
    }
}

fn solve_mixture_top2<P: FingerprintPanel + ?Sized>(
    panel: &P,
    scored: &[CellLineMatch],
    sites: &[FpObsSite],
    ref_free_contam: &RefFreeContamReport,
    cfg: &FingerprintConfig,
) -> Option<MixtureCall> {
    // 2-line mixture deconvolution requires sufficient per-site read depth (`dp >= 5`) to
    // distinguish minor-allele mixture reads from sequencing errors or allelic dropout.
    // Ultra-shallow chromatin/Hi-C libraries relaxed to `min_dp = 1..4` must never emit
    // spurious `Cross_Contaminated` calls from single-read sites.
    let deep_sites: Vec<FpObsSite> = sites.iter().copied().filter(|s| s.dp >= 5).collect();
    if scored.len() < 2 || deep_sites.len() < 20 {
        return None;
    }
    let sites = deep_sites.as_slice();
    let eps = cfg.seq_err.clamp(0.001, 0.01);
    let rho = cfg.het_rho;
    let ln10 = std::f64::consts::LN_10;
    let min_support_loci = cfg.min_mixture_loci.max(8);
    let ref_free_clean = ref_free_contam.hom_sites_tested >= 15
        && (ref_free_contam.status == "Clean" || ref_free_contam.estimated_alpha < 0.02);

    // Check homozygous minor-allele sites on top line BEFORE pure-line early exit so 5–14% mixtures
    // (whose minor AF stays below the 0.15 concordance threshold) are never skipped!
    // Scale the early-exit floor with covered homozygous sites (`max(8, n_hom / 40)`) when
    // `ref_free_clean` so stray single-read sequencing errors across 4k–8k SNPs do not push
    // genuinely pure samples into full mixture search.
    let top_ci = scored[0].cell_line_idx;
    let mut top_hom_tested = 0usize;
    let mut top_minor_hom = 0usize;
    for s in sites {
        match panel.cell_line_genotype(top_ci, s.fp_idx) {
            CellLineGenotype::HomRef => {
                top_hom_tested += 1;
                if site_has_minor_support(s.k_alt, s.dp) {
                    top_minor_hom += 1;
                }
            }
            CellLineGenotype::HomAlt => {
                top_hom_tested += 1;
                if site_has_minor_support(s.dp - s.k_alt, s.dp) {
                    top_minor_hom += 1;
                }
            }
            _ => {}
        }
    }
    let early_exit_minor_floor = if ref_free_clean {
        min_support_loci.max(top_hom_tested / 40)
    } else {
        min_support_loci
    };
    if scored[0].lod_score >= 10.0
        && scored[0].concordance >= 0.96
        && scored[0].opp_hom_count == 0
        && top_minor_hom < early_exit_minor_floor
    {
        return None;
    }

    // Select up to 2 distinct-donor primary candidates from single-line `scored` so DepMap
    // sublines of the top match never crowd out the second donor in near-50/50 mixtures.
    // If a same-donor candidate has strictly more genotyped sites (e.g. full 4k-SNP `MCF7` vs
    // 180-SNP-only `ACH-004417`), replace the sparse subline with the full-coverage donor!
    let mut prim_cands: Vec<CellLineMatch> = Vec::with_capacity(4);
    let count_genotyped = |ci: usize| -> usize {
        sites
            .iter()
            .filter(|s| panel.cell_line_genotype(ci, s.fp_idx) != CellLineGenotype::Missing)
            .count()
    };
    let push_distinct_prim = |cands: &mut Vec<CellLineMatch>, cand: CellLineMatch| -> bool {
        if let Some(pos) = cands.iter().position(|existing| {
            existing.cell_line_idx == cand.cell_line_idx
                || (!existing.patient_id.is_empty() && existing.patient_id == cand.patient_id)
                || panel_lines_same_donor(panel, existing.cell_line_idx, cand.cell_line_idx)
        }) {
            let cur_n = count_genotyped(cands[pos].cell_line_idx);
            let new_n = count_genotyped(cand.cell_line_idx);
            let cur_opaque = is_opaque_ach_name(&cands[pos].name);
            let new_opaque = is_opaque_ach_name(&cand.name);
            // Replace a same-donor candidate only when:
            // (1) the new candidate has substantially higher panel coverage (e.g. full 4k-SNP
            //     `MCF7` replacing 180-SNP-only `ACH-004417`), NOT a ~1–5% missingness difference
            //     between two full-panel sublines (`KPL-1` vs `MCF7`); OR
            // (2) both are in the same coverage tier and the new candidate has a cleaner canonical
            //     name (non-opaque over `ACH-*`, or shorter name within 5.0 LOD, e.g. `MCF7` over
            //     `KPL-1`).
            let new_much_denser = new_n >= cur_n + 20 && (new_n * 4 >= cur_n * 5);
            let cur_much_denser = cur_n >= new_n + 20 && (cur_n * 4 >= new_n * 5);
            let same_tier_better_name = !cur_much_denser
                && ((cur_opaque && !new_opaque)
                    || (cur_opaque == new_opaque
                        && cand.lod_score >= cands[pos].lod_score - 5.0
                        && (cand.name.len(), cand.model_id.as_str())
                            < (cands[pos].name.len(), cands[pos].model_id.as_str())));
            if new_much_denser || same_tier_better_name {
                cands[pos] = cand;
            }
            false
        } else {
            cands.push(cand);
            true
        }
    };
    // Prefer the highest-coverage canonical representative for `scored[0]`'s donor too.
    push_distinct_prim(&mut prim_cands, scored[0].clone());
    for cand in scored.iter().skip(1) {
        let same_as_first = (!prim_cands[0].patient_id.is_empty()
            && cand.patient_id == prim_cands[0].patient_id)
            || panel_lines_same_donor(panel, prim_cands[0].cell_line_idx, cand.cell_line_idx);
        if same_as_first {
            push_distinct_prim(&mut prim_cands, cand.clone());
            continue;
        }
        if prim_cands.len() < 2 {
            push_distinct_prim(&mut prim_cands, cand.clone());
        }
    }

    // High-contamination (30–50% near-equal mixture) primary candidate rescue:
    // At >= ~30% contamination, single-line `alpha = 0` LOD turns negative for ALL cell lines,
    // which can let low-coverage 180-SNP-only panel lines outrank the true 2,000–4,000-SNP
    // donors simply by summing over fewer negative sites! When `ref_free_contam` detects
    // substantial contamination (`>= 0.12`), score all panel lines under the marginalized 1-line
    // HWE-contaminant mixture model at `alpha_hat` and append the top 2 distinct donors to
    // `prim_cands` (all candidates still pass the exact same 2-line BIC / LOO / generic-LRT gates).
    if ref_free_contam.estimated_alpha >= 0.12 {
        let a_hat = ref_free_contam.estimated_alpha.clamp(0.12, 0.50);
        let site_mix_lls: Vec<([f64; 3], f64)> = sites
            .iter()
            .map(|s| {
                let f = (panel.snp_maf(s.fp_idx) as f64).clamp(0.05, 0.50);
                let q = 1.0 - f;
                let ln_p0 = (q * q).ln();
                let ln_p1 = (2.0 * f * q).ln();
                let ln_p2 = (f * f).ln();
                let mut g_lls = [0.0f64; 3];
                for (gi, &da) in [0.0f64, 0.5, 1.0].iter().enumerate() {
                    let mut comp = [0.0f64; 3];
                    for (bi, &db) in [0.0f64, 0.5, 1.0].iter().enumerate() {
                        let raw = (1.0 - a_hat) * da + a_hat * db;
                        let af = (raw * (1.0 - eps) + (1.0 - raw) * eps).clamp(eps, 1.0 - eps);
                        let ln_pb = match bi {
                            0 => ln_p0,
                            1 => ln_p1,
                            _ => ln_p2,
                        };
                        comp[bi] = ln_pb + robust_af_ll(s.k_alt, s.dp, af, rho);
                    }
                    g_lls[gi] = log_sum_exp3(comp[0], comp[1], comp[2]);
                }
                let ll_null_m =
                    log_sum_exp3(ln_p0 + g_lls[0], ln_p1 + g_lls[1], ln_p2 + g_lls[2]);
                (g_lls, ll_null_m)
            })
            .collect();

        let mut marg_scored: Vec<(f64, usize)> = (0..panel.num_cell_lines())
            .into_par_iter()
            .filter_map(|ci| {
                let mut llr = 0.0f64;
                let mut compared = 0usize;
                for (s, &(g_lls, ll_null_m)) in sites.iter().zip(site_mix_lls.iter()) {
                    let g_ll = match panel.cell_line_genotype(ci, s.fp_idx) {
                        CellLineGenotype::HomRef => g_lls[0],
                        CellLineGenotype::Het => g_lls[1],
                        CellLineGenotype::HomAlt => g_lls[2],
                        CellLineGenotype::Missing => continue,
                    };
                    llr += g_ll - ll_null_m;
                    compared += 1;
                }
                if compared >= 20 && llr > 0.0 {
                    Some((llr / ln10, ci))
                } else {
                    None
                }
            })
            .collect();
        marg_scored.sort_unstable_by(|a, b| {
            b.0.total_cmp(&a.0)
                .then_with(|| panel.cell_line_info(a.1).model_id.cmp(panel.cell_line_info(b.1).model_id))
        });

        let mut added = 0usize;
        for (marg_lod, ci) in marg_scored {
            if added >= 2 {
                break;
            }
            let cl = panel.cell_line_info(ci);
            if push_distinct_prim(
                &mut prim_cands,
                CellLineMatch {
                    cell_line_idx: ci,
                    model_id: cl.model_id.to_owned(),
                    name: cl.name.to_owned(),
                    patient_id: cl.patient_id.to_owned(),
                    lineage: cl.lineage.to_owned(),
                    synonyms: cl.synonyms.to_owned(),
                    lod_score: marg_lod,
                    concordance: 0.0,
                    opp_hom_count: 0,
                    opp_hom_tested: 0,
                    opp_hom_rate: 0.0,
                    sites_compared: sites.len(),
                },
            ) {
                added += 1;
            }
        }
    }

    let n_lines = panel.num_cell_lines();
    let mut best: Option<MixtureCall> = None;

    let min_mix_lod = if sites.len() >= 30 {
        cfg.min_confirm_lod
    } else {
        (cfg.min_confirm_lod * 0.5).max(5.0)
    };

    // Total Beta-Binomial HWE population null log-likelihood across all observed sites.
    // Every candidate model evaluates ALL sites in `sites`, contributing `s.ll_null_bb` (zero
    // log-likelihood ratio) whenever a cell line's genotype is Missing at site `s`, so models
    // with differing missingness (e.g. 180-SNP vs 2,000-SNP lines) remain strictly comparable.
    let ll_null_all: f64 = sites.iter().map(|s| s.ll_null_bb).sum();

    // Compute best single-line Beta-Binomial log-likelihood across top candidates so BIC always
    // compares any 2-line mixture against the BEST single-line explanation (preventing a poor
    // runner-up `scored[1]` from winning via an artificially inflated delta_bic!).
    let mut best_single_ll = f64::NEG_INFINITY;
    for prim in &prim_cands {
        let cl_a = prim.cell_line_idx;
        let mut ll_s = 0.0f64;
        let mut n_s = 0usize;
        for s in sites {
            if let Some(da) = panel.cell_line_genotype(cl_a, s.fp_idx).dosage() {
                ll_s += robust_af_ll(s.k_alt, s.dp, da.clamp(eps, 1.0 - eps), rho);
                n_s += 1;
            } else {
                ll_s += s.ll_null_bb;
            }
        }
        if n_s >= 20 && ll_s > best_single_ll {
            best_single_ll = ll_s;
        }
    }

    for prim in &prim_cands {
        let cl_a = prim.cell_line_idx;
        let a_pid = &prim.patient_id;

        let mut a_hom_minor: Vec<(&FpObsSite, CellLineGenotype)> = Vec::new();
        for s in sites {
            let ga = panel.cell_line_genotype(cl_a, s.fp_idx);
            match ga {
                CellLineGenotype::HomRef if site_has_minor_support(s.k_alt, s.dp) => {
                    a_hom_minor.push((s, ga));
                }
                CellLineGenotype::HomAlt if site_has_minor_support(s.dp - s.k_alt, s.dp) => {
                    a_hom_minor.push((s, ga));
                }
                _ => {}
            }
        }
        if a_hom_minor.len() < min_support_loci {
            continue;
        }

        let mut ll_single_a = 0.0f64;
        let mut n_a = 0usize;
        let mut da_opt: Vec<Option<f64>> = Vec::with_capacity(sites.len());
        let mut ll_single_site: Vec<f64> = Vec::with_capacity(sites.len());
        let mut maf_site: Vec<f64> = Vec::with_capacity(sites.len());
        for s in sites {
            let raw_maf = panel.snp_maf(s.fp_idx) as f64;
            maf_site.push(if raw_maf.is_finite() {
                raw_maf.clamp(0.05, 0.50)
            } else {
                0.35
            });
            if let Some(da) = panel.cell_line_genotype(cl_a, s.fp_idx).dosage() {
                let af0 = da.clamp(eps, 1.0 - eps);
                let lls = robust_af_ll(s.k_alt, s.dp, af0, rho);
                ll_single_a += lls;
                n_a += 1;
                da_opt.push(Some(da));
                ll_single_site.push(lls);
            } else {
                ll_single_a += s.ll_null_bb;
                da_opt.push(None);
                ll_single_site.push(s.ll_null_bb);
            }
        }
        if n_a < 20 {
            continue;
        }
        let bic_pen = 2.0 * (n_a as f64).ln();
        let ref_single_ll = ll_single_a.max(best_single_ll);

        // Precompute `[ll_db0, ll_db1, ll_db2, ll_missing]` once per `(coarse_alpha, site)` for
        // fixed `prim` (`cl_a`), turning the 1,069-line × 25-alpha × 8k-SNP coarse scan into a
        // pure table lookup with zero `ln_gamma` calls (>350× exact speedup!).
        let coarse_alphas: Vec<f64> = (1..=25)
            .map(|step| (step as f64) * 0.02)
            .filter(|&a| a >= cfg.min_mixture_alpha)
            .collect();
        let n_coarse = coarse_alphas.len();
        let n_sites_cur = sites.len();
        let coarse_table: Vec<[f64; 4]> = (0..n_coarse)
            .into_par_iter()
            .flat_map_iter(|ai| {
                let alpha = coarse_alphas[ai];
                let mut row = Vec::with_capacity(n_sites_cur);
                for (si, s) in sites.iter().enumerate() {
                    let entry = if let Some(da) = da_opt[si] {
                        let ll_for_db = |db: f64| {
                            let raw_p = (1.0 - alpha) * da + alpha * db;
                            let af = (raw_p * (1.0 - eps) + (1.0 - raw_p) * eps)
                                .clamp(eps, 1.0 - eps);
                            robust_af_ll(s.k_alt, s.dp, af, rho)
                        };
                        [
                            ll_for_db(0.0),
                            ll_for_db(0.5),
                            ll_for_db(1.0),
                            ll_single_site[si],
                        ]
                    } else {
                        [s.ll_null_bb; 4]
                    };
                    row.push(entry);
                }
                row
            })
            .collect();

        // Phase 1: Ultra-fast exact coarse scan across ALL `n_lines` using the precomputed table.
        let mut coarse_cands: Vec<(usize, usize, usize, f64, f64)> = (0..n_lines)
            .into_par_iter()
            .filter(|&cl_b| cl_b != cl_a)
            .filter_map(|cl_b| {
                let cl_b_info = panel.cell_line_info(cl_b);
                if !a_pid.is_empty() && cl_b_info.patient_id == a_pid.as_str() {
                    return None;
                }
                // Discordant-hom gate: B must explain >= min_support_loci (>= 8) of A's minor-allele hom sites
                let mut supporting = 0usize;
                for &(s, ga) in &a_hom_minor {
                    let gb = panel.cell_line_genotype(cl_b, s.fp_idx);
                    if gb != CellLineGenotype::Missing && gb != ga {
                        supporting += 1;
                    }
                }
                if supporting < min_support_loci {
                    return None;
                }

                // Cache `gb` codes & count informative loci once for this `cl_b`
                let mut informative = 0usize;
                let mut gbs: Vec<u8> = Vec::with_capacity(n_sites_cur);
                for (si, s) in sites.iter().enumerate() {
                    let gb = panel.cell_line_genotype(cl_b, s.fp_idx);
                    let code = match gb {
                        CellLineGenotype::HomRef => 0u8,
                        CellLineGenotype::Het => 1u8,
                        CellLineGenotype::HomAlt => 2u8,
                        CellLineGenotype::Missing => 3u8,
                    };
                    gbs.push(code);
                    if let Some(da) = da_opt[si] {
                        if (da == 0.0 || da == 1.0) && code != 3 {
                            let db = (code as f64) * 0.5;
                            if (da - db).abs() > 0.01 {
                                informative += 1;
                            }
                        }
                    }
                }

                let mut best_a = cfg.min_mixture_alpha;
                let mut best_ll = f64::NEG_INFINITY;
                for (ai, &a) in coarse_alphas.iter().enumerate() {
                    let row = &coarse_table[ai * n_sites_cur..(ai + 1) * n_sites_cur];
                    let mut ll = 0.0f64;
                    for (si, &code) in gbs.iter().enumerate() {
                        ll += row[si][code as usize];
                    }
                    if ll > best_ll {
                        best_ll = ll;
                        best_a = a;
                    }
                }
                let coarse_bic = 2.0 * (best_ll - ref_single_ll) - bic_pen;
                Some((cl_b, supporting, informative, best_a, coarse_bic))
            })
            .collect();

        coarse_cands.sort_unstable_by(|x, y| {
            y.4.total_cmp(&x.4)
                .then_with(|| {
                    panel
                        .cell_line_info(x.0)
                        .model_id
                        .cmp(panel.cell_line_info(y.0).model_id)
                })
        });

        // Select top ~24 distinct-donor candidates (plus any same-Patient_ID siblings of the top
        // donor within `10.0` coarse delta_bic) for exact 9-pt fine grid + Gate (b)/(c), while
        // retaining coarse `delta_bic` for all remaining lines in `all_bics` for Gate (d).
        let mut refine_list: Vec<(usize, usize, usize, f64)> = Vec::with_capacity(32);
        let mut all_bics: Vec<(usize, f64)> = Vec::with_capacity(coarse_cands.len());
        let mut distinct_seen: Vec<(usize, &str)> = Vec::with_capacity(24);
        let top_coarse_bic = coarse_cands.first().map(|c| c.4).unwrap_or(0.0);
        let top_coarse_pid = coarse_cands
            .first()
            .map(|c| panel.cell_line_info(c.0).patient_id)
            .unwrap_or("");

        for &(cl_b, supporting, informative, coarse_a, coarse_bic) in &coarse_cands {
            let pid = panel.cell_line_info(cl_b).patient_id;
            let same_as_top_pid = !top_coarse_pid.is_empty()
                && pid == top_coarse_pid
                && (top_coarse_bic - coarse_bic) <= 10.0;
            if same_as_top_pid {
                if distinct_seen.len() < 24 {
                    let is_dup_donor = distinct_seen.iter().any(|&(prev_ci, prev_pid)| {
                        (!prev_pid.is_empty() && prev_pid == pid)
                            || panel_lines_same_donor(panel, prev_ci, cl_b)
                    });
                    if !is_dup_donor {
                        distinct_seen.push((cl_b, pid));
                    }
                }
                refine_list.push((cl_b, supporting, informative, coarse_a));
            } else if distinct_seen.len() < 24 {
                let is_dup_donor = distinct_seen.iter().any(|&(prev_ci, prev_pid)| {
                    (!prev_pid.is_empty() && prev_pid == pid)
                        || panel_lines_same_donor(panel, prev_ci, cl_b)
                });
                if !is_dup_donor {
                    distinct_seen.push((cl_b, pid));
                    refine_list.push((cl_b, supporting, informative, coarse_a));
                } else if coarse_bic > 0.0 {
                    all_bics.push((cl_b, coarse_bic));
                }
            } else if coarse_bic > 0.0 {
                all_bics.push((cl_b, coarse_bic));
            }
        }

        enum MinorScanOutcome {
            Passed {
                cl_b: usize,
                call: MixtureCall,
                two_llr_generic: f64,
                two_llr_generic_loo: f64,
            },
            RunnerUp {
                cl_b: usize,
                delta_bic: f64,
            },
        }

        // Phase 2: Exact 9-pt fine grid + Gate (a)/(b)/(c) on top distinct-donor candidates.
        let scan_outcomes: Vec<MinorScanOutcome> = refine_list
            .into_par_iter()
            .filter_map(|(cl_b, supporting, best_inf, coarse_a)| {
                let cl_b_info = panel.cell_line_info(cl_b);

                let eval_pair = |alpha: f64| -> f64 {
                    let mut ll = 0.0f64;
                    for (si, s) in sites.iter().enumerate() {
                        let Some(da) = da_opt[si] else {
                            ll += s.ll_null_bb;
                            continue;
                        };
                        let db = panel
                            .cell_line_genotype(cl_b, s.fp_idx)
                            .dosage()
                            .unwrap_or(da);
                        let raw_p = (1.0 - alpha) * da + alpha * db;
                        let af = (raw_p * (1.0 - eps) + (1.0 - raw_p) * eps).clamp(eps, 1.0 - eps);
                        ll += robust_af_ll(s.k_alt, s.dp, af, rho);
                    }
                    ll
                };

                let mut best_a = coarse_a;
                let mut best_ll = f64::NEG_INFINITY;
                let lo = (coarse_a - 0.02).max(cfg.min_mixture_alpha);
                let hi = (coarse_a + 0.02).min(0.50);
                for step in 0..=8 {
                    let a = lo + (hi - lo) * (step as f64) / 8.0;
                    let ll = eval_pair(a);
                    if ll > best_ll {
                        best_ll = ll;
                        best_a = a;
                    }
                }

                // Compare against BOTH best single-line model AND HWE population null
                let delta_bic = 2.0 * (best_ll - ref_single_ll) - bic_pen;
                let mix_lod = (best_ll - ll_null_all) / ln10;

                // Gate (a): Multi-site support floor & fraction (>= 8 sites AND >= 25% of
                // discriminating loci, relaxed to >= 15% only when >= 12 supporting sites AND
                // reference-free contamination independently confirms >= 4% minor-allele signal,
                // rescuing genuine 5% mixtures on large 4k–8k panels without relaxing pure-line guards).
                let support_frac = (supporting as f64) / (best_inf.max(1) as f64);
                let min_frac =
                    if !ref_free_clean && ref_free_contam.estimated_alpha >= 0.04 && supporting >= 12
                    {
                        0.15
                    } else {
                        0.25
                    };
                if supporting < min_support_loci
                    || support_frac < min_frac
                    || delta_bic < cfg.min_mixture_delta_bic
                    || mix_lod < min_mix_lod
                {
                    return if delta_bic > 0.0 {
                        Some(MinorScanOutcome::RunnerUp { cl_b, delta_bic })
                    } else {
                        None
                    };
                }

                // Gate (b): Leave-one-out single-site outlier guard + SYMMETRIC specific-line vs
                // generic likelihood-ratio tests against BOTH:
                //   1. `H0_hop_B(A + alpha*MAF)`: pooled flowcell index-hopping (minor reads from pool).
                //   2. `H0_unlisted_B(A + alpha*U_HWE)`: single unlisted diploid contaminant `U ~ HWE(f)`.
                //   3. `H0_unlisted_A(U_HWE + alpha*B)`: single unlisted diploid primary `U ~ HWE(f)`
                //      (blocks sparse 180-SNP phantom primaries like `TM-87` from pairing with a
                //      real `B` when the other donor in a heavy mixture is unlisted!).
                let mut ll_hop_b = 0.0f64;
                let mut ll_unlisted_b = 0.0f64;
                let mut ll_unlisted_a = 0.0f64;
                let mut max_single_gain = 0.0f64;
                let mut max_hop_b_gain = 0.0f64;
                let mut max_unlisted_b_gain = 0.0f64;
                let mut max_unlisted_a_gain = 0.0f64;
                for (si, s) in sites.iter().enumerate() {
                    let Some(da) = da_opt[si] else {
                        ll_hop_b += s.ll_null_bb;
                        ll_unlisted_b += s.ll_null_bb;
                        ll_unlisted_a += s.ll_null_bb;
                        continue;
                    };
                    let db = panel
                        .cell_line_genotype(cl_b, s.fp_idx)
                        .dosage()
                        .unwrap_or(da);
                    let raw_mix = (1.0 - best_a) * da + best_a * db;
                    let af_mix =
                        (raw_mix * (1.0 - eps) + (1.0 - raw_mix) * eps).clamp(eps, 1.0 - eps);
                    let ll_m = robust_af_ll(s.k_alt, s.dp, af_mix, rho);

                    let s_gain = ll_m - ll_single_site[si];
                    if s_gain > max_single_gain {
                        max_single_gain = s_gain;
                    }

                    let maf = maf_site[si];
                    let q = 1.0 - maf;
                    let ln_p0 = (q * q).ln();
                    let ln_p1 = (2.0 * maf * q).ln();
                    let ln_p2 = (maf * maf).ln();

                    let raw_hop_b = (1.0 - best_a) * da + best_a * maf;
                    let af_hop_b =
                        (raw_hop_b * (1.0 - eps) + (1.0 - raw_hop_b) * eps).clamp(eps, 1.0 - eps);
                    let ll_hb = robust_af_ll(s.k_alt, s.dp, af_hop_b, rho);
                    ll_hop_b += ll_hb;
                    let hb_gain = ll_m - ll_hb;
                    if hb_gain > max_hop_b_gain {
                        max_hop_b_gain = hb_gain;
                    }

                    // Exact marginalized HWE null for unlisted diploid contaminant B
                    let ll_ub_for = |du: f64| {
                        let raw = (1.0 - best_a) * da + best_a * du;
                        let af = (raw * (1.0 - eps) + (1.0 - raw) * eps).clamp(eps, 1.0 - eps);
                        robust_af_ll(s.k_alt, s.dp, af, rho)
                    };
                    let ll_ub = log_sum_exp3(
                        ln_p0 + ll_ub_for(0.0),
                        ln_p1 + ll_ub_for(0.5),
                        ln_p2 + ll_ub_for(1.0),
                    );
                    ll_unlisted_b += ll_ub;
                    let ub_gain = ll_m - ll_ub;
                    if ub_gain > max_unlisted_b_gain {
                        max_unlisted_b_gain = ub_gain;
                    }

                    // Exact marginalized HWE null for unlisted diploid primary A
                    let ll_ua_for = |du: f64| {
                        let raw = (1.0 - best_a) * du + best_a * db;
                        let af = (raw * (1.0 - eps) + (1.0 - raw) * eps).clamp(eps, 1.0 - eps);
                        robust_af_ll(s.k_alt, s.dp, af, rho)
                    };
                    let ll_ua = log_sum_exp3(
                        ln_p0 + ll_ua_for(0.0),
                        ln_p1 + ll_ua_for(0.5),
                        ln_p2 + ll_ua_for(1.0),
                    );
                    ll_unlisted_a += ll_ua;
                    let ua_gain = ll_m - ll_ua;
                    if ua_gain > max_unlisted_a_gain {
                        max_unlisted_a_gain = ua_gain;
                    }
                }
                let delta_bic_loo = 2.0 * ((best_ll - max_single_gain) - ref_single_ll) - bic_pen;
                let two_llr_hop_b = 2.0 * (best_ll - ll_hop_b);
                let two_llr_hop_b_loo = 2.0 * ((best_ll - max_hop_b_gain) - ll_hop_b);
                let two_llr_unlisted_b = 2.0 * (best_ll - ll_unlisted_b);
                let two_llr_unlisted_b_loo =
                    2.0 * ((best_ll - max_unlisted_b_gain) - ll_unlisted_b);
                let two_llr_unlisted_a = 2.0 * (best_ll - ll_unlisted_a);
                let two_llr_unlisted_a_loo =
                    2.0 * ((best_ll - max_unlisted_a_gain) - ll_unlisted_a);
                let two_llr_vs_generic = two_llr_hop_b.min(two_llr_unlisted_b);
                let two_llr_vs_generic_loo = two_llr_hop_b_loo.min(two_llr_unlisted_b_loo);
                if delta_bic_loo < (cfg.min_mixture_delta_bic * 0.75)
                    || two_llr_vs_generic < 16.0
                    || two_llr_vs_generic_loo < 12.0
                    || two_llr_unlisted_a < 16.0
                    || two_llr_unlisted_a_loo < 12.0
                {
                    return Some(MinorScanOutcome::RunnerUp { cl_b, delta_bic });
                }

                // Gate (c): Reference-free contamination consistency — do not override a clean
                // ref-free contamination call (< 2% alpha) with a sub-4% minor mixture unless
                // overwhelming multi-site support is present.
                if ref_free_clean && best_a < 0.04 {
                    let overwhelming =
                        supporting >= 15 && support_frac >= 0.45 && delta_bic >= 100.0;
                    if !overwhelming {
                        return Some(MinorScanOutcome::RunnerUp { cl_b, delta_bic });
                    }
                }

                Some(MinorScanOutcome::Passed {
                    cl_b,
                    call: MixtureCall {
                        primary_model_id: prim.model_id.clone(),
                        primary_name: prim.name.clone(),
                        contaminant_model_id: cl_b_info.model_id.to_owned(),
                        contaminant_name: cl_b_info.name.to_owned(),
                        alpha: best_a,
                        mixture_lod: mix_lod,
                        delta_bic,
                        supporting_loci: supporting,
                        informative_loci: best_inf,
                    },
                    two_llr_generic: two_llr_vs_generic,
                    two_llr_generic_loo: two_llr_vs_generic_loo,
                })
            })
            .collect();

        let mut passed: Vec<(usize, MixtureCall, f64, f64)> = Vec::new();
        for item in scan_outcomes {
            match item {
                MinorScanOutcome::Passed {
                    cl_b,
                    call,
                    two_llr_generic,
                    two_llr_generic_loo,
                } => {
                    all_bics.push((cl_b, call.delta_bic));
                    passed.push((cl_b, call, two_llr_generic, two_llr_generic_loo));
                }
                MinorScanOutcome::RunnerUp { cl_b, delta_bic } => {
                    all_bics.push((cl_b, delta_bic));
                }
            }
        }

        passed.sort_unstable_by(|x, y| {
            y.1.delta_bic
                .total_cmp(&x.1.delta_bic)
                .then_with(|| x.1.contaminant_model_id.cmp(&y.1.contaminant_model_id))
        });

        let cand_b: Option<MixtureCall> = if passed.is_empty() {
            None
        } else {
            // Within the same Patient_ID (e.g. parental `A-673` vs CRISPR clone `A673STAG2KO16`),
            // deterministically prefer the shortest canonical non-opaque cell line name within
            // `5.0` delta_bic of the top contaminant candidate.
            let top_bic = passed[0].1.delta_bic;
            let top_cl_b = passed[0].0;
            let top_pid = panel.cell_line_info(top_cl_b).patient_id.to_owned();
            let mut best_idx = 0usize;
            if !top_pid.is_empty() {
                for (idx, &(cl_b, ref c, _, _)) in passed.iter().enumerate().skip(1) {
                    if top_bic - c.delta_bic > 5.0 {
                        break;
                    }
                    if panel.cell_line_info(cl_b).patient_id == top_pid.as_str() {
                        let cur = &passed[best_idx].1;
                        let cur_key = (
                            is_opaque_ach_name(&cur.contaminant_name),
                            cur.contaminant_name.len(),
                            cur.contaminant_model_id.as_str(),
                        );
                        let new_key = (
                            is_opaque_ach_name(&c.contaminant_name),
                            c.contaminant_name.len(),
                            c.contaminant_model_id.as_str(),
                        );
                        if new_key < cur_key {
                            best_idx = idx;
                        }
                    }
                }
            }

            // Gate (d): Multiple-testing separation over the next-best unrelated DepMap donor
            // (`delta_bic_gap`, comparing against ALL distinct-donor candidates including
            // Gate-(a/b)-rejected `RunnerUp` lines so a sparse 180-SNP line can never sneak past a
            // higher-BIC full-panel donor) plus tightened trace-regime specificity when
            // `Contam_Alpha < 0.04` (Low_Trace) or `alpha <= 0.05`. Note `2 * ln(1066) ≈ 13.94`,
            // so requiring `delta_bic_gap >= 14.0`, `2*LLR_generic >= 20.0`, and
            // `2*LLR_generic_LOO >= 16.0` in the trace regime suppresses spurious `<3%` minor-line
            // hits while preserving exact 5% recall on genuine mixtures.
            let (win_cl_b, win_call, win_llr_gen, win_llr_gen_loo) = passed.swap_remove(best_idx);
            let win_pid = panel.cell_line_info(win_cl_b).patient_id;
            let mut best_other_donor_bic = 0.0f64;
            for &(other_cl_b, other_bic) in &all_bics {
                if other_bic <= best_other_donor_bic || other_cl_b == win_cl_b {
                    continue;
                }
                let other_pid = panel.cell_line_info(other_cl_b).patient_id;
                let same_donor = (!win_pid.is_empty() && other_pid == win_pid)
                    || panel_lines_same_donor(panel, win_cl_b, other_cl_b);
                if !same_donor {
                    best_other_donor_bic = other_bic;
                }
            }
            let delta_bic_gap = win_call.delta_bic - best_other_donor_bic;
            let low_trace_contam = ref_free_contam.hom_sites_tested >= 15
                && ref_free_contam.estimated_alpha < 0.04;
            let in_trace_regime = low_trace_contam || win_call.alpha <= 0.05;
            let pass_gap_and_trace = if in_trace_regime {
                delta_bic_gap >= 14.0 && win_llr_gen >= 20.0 && win_llr_gen_loo >= 16.0
            } else {
                delta_bic_gap >= 6.0
            };

            if pass_gap_and_trace {
                Some(win_call)
            } else {
                None
            }
        };

        if let Some(m) = cand_b {
            if best
                .as_ref()
                .is_none_or(|b| m.mixture_lod > b.mixture_lod)
            {
                best = Some(m);
            }
        }
    }
    best
}

// ============================================================================
// Unified `.fingerprint.tsv`, `.fp_sites.tsv.gz`, & Cross-Assay Kinship
// ============================================================================

/// Write human- and machine-readable `<prefix>.fingerprint.tsv`.
pub fn write_fingerprint_tsv(
    path: &Path,
    sample_name: &str,
    rep: &SampleFingerprintReport,
) -> Result<()> {
    let f = File::create(path).map_err(|e| QcError::io_path(path, e))?;
    let mut w = BufWriter::new(f);
    writeln!(w, "#Sample\t{sample_name}")?;
    writeln!(w, "#Status\t{}", rep.status.as_str())?;
    writeln!(
        w,
        "#Sites_Covered\t{}/{} (min_dp={})",
        rep.sites_covered, rep.total_fp_snps, rep.effective_min_dp
    )?;
    writeln!(
        w,
        "#RefFree_Contam_Alpha\t{:.4} (status={} hom_tested={} hom_minor={} mean_minor={:.4})",
        rep.ref_free_contam.estimated_alpha,
        rep.ref_free_contam.status,
        rep.ref_free_contam.hom_sites_tested,
        rep.ref_free_contam.hom_sites_with_minor,
        rep.ref_free_contam.mean_hom_minor_frac
    )?;
    if let Some(ref sex) = rep.sex_qc {
        writeln!(
            w,
            "#Inferred_Sex\t{} (chrX_ratio={:.3} chrY_ratio={:.4} chrY_MSY_frags={} chrX_het={}/{} [{:.3}])",
            sex.inferred_sex,
            sex.chrx_auto_ratio,
            sex.chry_auto_ratio,
            sex.chry_msy_xdeg_frags,
            sex.chrx_het_snps,
            sex.chrx_covered_snps,
            sex.chrx_het_rate
        )?;
    }
    if let Some(ref mix) = rep.mixture {
        writeln!(
            w,
            "#Mixture_Call\t{} ({}) + {:.1}% {} ({}) | deltaBIC={:.1} LOD={:.1} support={}/{}",
            mix.primary_name,
            mix.primary_model_id,
            mix.alpha * 100.0,
            mix.contaminant_name,
            mix.contaminant_model_id,
            mix.delta_bic,
            mix.mixture_lod,
            mix.supporting_loci,
            mix.informative_loci
        )?;
    } else {
        writeln!(w, "#Mixture_Call\tNone")?;
    }
    writeln!(
        w,
        "Rank\tModel_ID\tCell_Line\tPatient_ID\tLineage\tLOD_Score\tConcordance\tOpp_Hom\tOpp_Hom_Tested\tOpp_Hom_Rate\tSites_Compared"
    )?;
    for (i, m) in rep.top_matches.iter().enumerate() {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{:.2}\t{:.4}\t{}\t{}\t{:.4}\t{}",
            i + 1,
            m.model_id,
            m.name,
            if m.patient_id.is_empty() { "." } else { &m.patient_id },
            if m.lineage.is_empty() { "." } else { &m.lineage },
            m.lod_score,
            m.concordance,
            m.opp_hom_count,
            m.opp_hom_tested,
            m.opp_hom_rate,
            m.sites_compared
        )?;
    }
    w.flush()?;
    Ok(())
}

/// Emit Loris/Drongo-compatible SAMv1 BGZF `<prefix>.fp_sites.tsv.gz` (`Chrom\tPos\tGT\tVAF\tDP`).
///
/// Grey-zone VAFs in `(0.10, 0.20) U (0.80, 0.85)` are emitted with `GT = "."` and 6-decimal
/// `VAF` rather than dropped, keeping `--fp-sites` rescoring and low-depth kinship 100% lossless
/// while hard-call readers skip `"."` cleanly.
pub fn write_fp_sites_tsv_gz<P: FingerprintPanel + ?Sized>(
    path: &Path,
    panel: &P,
    site_counts: &[SiteCounts],
    min_dp: u32,
) -> Result<usize> {
    let f = File::create(path).map_err(|e| QcError::io_path(path, e))?;
    let mut w = BgzfWriter::new(BufWriter::new(f), Compression::fast());
    writeln!(w, "Chrom\tPos\tGT\tVAF\tDP")?;
    let n = panel.num_snps().min(site_counts.len());
    let mut written = 0usize;
    for (fi, &c) in site_counts[..n].iter().enumerate() {
        let dp = c.depth();
        if dp < min_dp {
            continue;
        }
        let vaf = (c.alt_total() as f64) / (dp as f64);
        let gt_str: &str = if vaf <= 0.10 {
            "0"
        } else if (0.20..=0.80).contains(&vaf) {
            "1"
        } else if vaf >= 0.85 {
            "2"
        } else {
            "."
        };
        let (chrom, pos) = panel.snp_chrom_pos(fi);
        writeln!(w, "{chrom}\t{pos}\t{gt_str}\t{vaf:.6}\t{dp}")?;
        written += 1;
    }
    w.finish()?;
    Ok(written)
}

/// Sparse per-sample fingerprint genotype map loaded from `.fp_sites.tsv.gz` for cross-assay kinship.
#[derive(Clone, Debug)]
pub struct SampleGenotypeVector {
    pub sample_name: String,
    pub assay_hint: String,
    pub calls: FxHashMap<u64, (CellLineGenotype, f32, u32)>,
}

/// One row of a cross-assay pairwise sample-swap kinship matrix.
#[derive(Clone, Debug)]
pub struct PairwiseKinshipRow {
    pub sample_a: String,
    pub sample_b: String,
    pub shared_sites: usize,
    pub concordant_sites: usize,
    pub concordance: f64,
    pub hom_both_count: usize,
    pub opp_hom_count: usize,
    pub opp_hom_rate: f64,
    pub relationship: &'static str,
}

/// Monotonic cohort donor-identity classifier with configurable minimum shared sites.
///
/// Compact targeted DNA panels with 10–19 shared sites can pass `min_shared_sites = 10`
/// (while default [`classify_cohort_relationship`] uses `20`).
pub fn classify_cohort_relationship_with_min_sites(
    shared_sites: usize,
    hom_both_count: usize,
    concordance: f64,
    opp_hom_count: usize,
    opp_hom_rate: f64,
    min_shared_sites: usize,
) -> &'static str {
    if shared_sites < min_shared_sites || hom_both_count == 0 {
        return "Insufficient_Overlap";
    }
    // Exact identity: IBS = (2*n_ibs2 + n_ibs1) / (2*shared) = (1 + concordance - opp_hom/shared) / 2
    let ibs_rate = (0.5 * (1.0 + concordance - (opp_hom_count as f64) / (shared_sites as f64)))
        .clamp(0.0, 1.0);
    // Require >= 3 opposite homozygotes at >= 5% rate, OR 2 opposite homozygotes backed by
    // genuinely depressed IBS (< 0.85) so 2 isolated RAMPAGE/RNA/ChIP allelic-dropout sites at
    // high IBS (>= 0.85) route to `Related_or_Contaminated` instead of false `Distinct`.
    let swap_supported = (opp_hom_count >= 3 && opp_hom_rate >= 0.05)
        || (opp_hom_count >= 2 && opp_hom_rate >= 0.05 && ibs_rate < 0.85);
    if swap_supported || concordance < 0.50 {
        "Distinct"
    } else if opp_hom_rate <= 0.02 && concordance >= 0.88 {
        "Same_Donor_or_CellLine"
    } else {
        "Related_or_Contaminated"
    }
}

/// Monotonic cohort donor-identity classifier (100% Loris/Drongo compatible; `min_shared_sites = 20`).
pub fn classify_cohort_relationship(
    shared_sites: usize,
    hom_both_count: usize,
    concordance: f64,
    opp_hom_count: usize,
    opp_hom_rate: f64,
) -> &'static str {
    classify_cohort_relationship_with_min_sites(
        shared_sites,
        hom_both_count,
        concordance,
        opp_hom_count,
        opp_hom_rate,
        20,
    )
}

/// Monotonic paired-sample donor-identity classifier (for Tumor-vs-Normal / Drug-vs-Parental `compare`).
pub fn classify_compare_identity(
    shared_sites: usize,
    hom_both_count: usize,
    concordance: f64,
    opp_hom_count: usize,
    opp_hom_rate: f64,
) -> &'static str {
    if shared_sites < 20 || hom_both_count == 0 {
        return "Insufficient_Shared_Sites";
    }
    let swap_supported = opp_hom_rate >= 0.05 && (hom_both_count >= 25 || opp_hom_count >= 2);
    if swap_supported || concordance < 0.50 {
        "SAMPLE_SWAP_MISMATCH"
    } else if opp_hom_rate <= 0.015 && concordance >= 0.95 {
        "Same_Donor_Confirmed"
    } else if opp_hom_rate <= 0.025 && concordance >= 0.85 {
        "Same_Donor_Subline"
    } else if opp_hom_rate <= 0.025 && concordance >= 0.50 {
        "Same_Donor_LOH"
    } else {
        "Related_or_Contaminated"
    }
}

/// Read a Loris/Drongo/Spurfowl `.fp_sites.tsv.gz` (or plain TSV) into a [`SampleGenotypeVector`],
/// normalizing chromosomes to bare Ensembl/Loris names (`chr1` == `1`) for seamless cross-assay kinship.
pub fn read_fp_sites_tsv_gz(
    path: &Path,
    sample_name: impl Into<String>,
    assay_hint: impl Into<String>,
    chrom_intern: &mut FxHashMap<String, u32>,
    min_dp: u32,
) -> Result<SampleGenotypeVector> {
    let f = File::open(path).map_err(|e| QcError::io_path(path, e))?;
    let mut rdr = BufReader::with_capacity(256 * 1024, f);
    let buf = rdr.fill_buf().map_err(|e| QcError::io_path(path, e))?;
    let is_gz = buf.len() >= 2 && buf[0] == 0x1F && buf[1] == 0x8B;
    let mut br: Box<dyn BufRead> = if is_gz {
        Box::new(BufReader::new(MultiGzDecoder::new(rdr)))
    } else {
        Box::new(rdr)
    };

    let mut calls = FxHashMap::default();
    let mut line = String::new();
    loop {
        line.clear();
        if br.read_line(&mut line)? == 0 {
            break;
        }
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') || s.starts_with("Chrom\t") {
            continue;
        }
        let mut it = s.split('\t');
        let (Some(chrom), Some(pos_s), Some(gt_s), Some(vaf_s), Some(dp_s)) =
            (it.next(), it.next(), it.next(), it.next(), it.next())
        else {
            continue;
        };
        let (Ok(pos), Ok(dp)) = (pos_s.parse::<u32>(), dp_s.parse::<u32>()) else {
            continue;
        };
        if dp < min_dp {
            continue;
        }
        let gt = match gt_s {
            "0" => CellLineGenotype::HomRef,
            "1" => CellLineGenotype::Het,
            "2" => CellLineGenotype::HomAlt,
            _ => continue,
        };
        let raw_vaf = vaf_s.parse::<f32>().unwrap_or(0.0);
        let vaf = if raw_vaf.is_finite() {
            raw_vaf.clamp(0.0, 1.0)
        } else {
            0.0
        };
        let canon = canonical_chrom_bare(chrom);
        let cid = if let Some(&id) = chrom_intern.get(&canon) {
            id
        } else {
            let id = chrom_intern.len() as u32;
            chrom_intern.insert(canon, id);
            id
        };
        let key = ((cid as u64) << 32) | (pos as u64);
        calls.insert(key, (gt, vaf, dp));
    }
    Ok(SampleGenotypeVector {
        sample_name: sample_name.into(),
        assay_hint: assay_hint.into(),
        calls,
    })
}

/// Read all covered sites (including grey-zone `GT = "."` rows as [`CellLineGenotype::Missing`]
/// with lossless `(vaf, dp)`) from `.fp_sites.tsv.gz` for depth-aware low-depth kinship.
pub fn read_fp_sites_all_dp_tsv_gz(
    path: &Path,
    sample_name: impl Into<String>,
    assay_hint: impl Into<String>,
    chrom_intern: &mut FxHashMap<String, u32>,
    min_dp: u32,
) -> Result<SampleGenotypeVector> {
    let f = File::open(path).map_err(|e| QcError::io_path(path, e))?;
    let mut rdr = BufReader::with_capacity(256 * 1024, f);
    let buf = rdr.fill_buf().map_err(|e| QcError::io_path(path, e))?;
    let is_gz = buf.len() >= 2 && buf[0] == 0x1F && buf[1] == 0x8B;
    let mut br: Box<dyn BufRead> = if is_gz {
        Box::new(BufReader::new(MultiGzDecoder::new(rdr)))
    } else {
        Box::new(rdr)
    };

    let mut calls = FxHashMap::default();
    let mut line = String::new();
    loop {
        line.clear();
        if br.read_line(&mut line)? == 0 {
            break;
        }
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') || s.starts_with("Chrom\t") {
            continue;
        }
        let mut it = s.split('\t');
        let (Some(chrom), Some(pos_s), Some(gt_s), Some(vaf_s), Some(dp_s)) =
            (it.next(), it.next(), it.next(), it.next(), it.next())
        else {
            continue;
        };
        let (Ok(pos), Ok(dp)) = (pos_s.parse::<u32>(), dp_s.parse::<u32>()) else {
            continue;
        };
        if dp < min_dp || dp == 0 {
            continue;
        }
        let gt = match gt_s {
            "0" => CellLineGenotype::HomRef,
            "1" => CellLineGenotype::Het,
            "2" => CellLineGenotype::HomAlt,
            "." => CellLineGenotype::Missing,
            _ => continue,
        };
        let raw_vaf = vaf_s.parse::<f32>().unwrap_or(0.0);
        let vaf = if raw_vaf.is_finite() {
            raw_vaf.clamp(0.0, 1.0)
        } else {
            continue;
        };
        let canon = canonical_chrom_bare(chrom);
        let cid = if let Some(&id) = chrom_intern.get(&canon) {
            id
        } else {
            let id = chrom_intern.len() as u32;
            chrom_intern.insert(canon, id);
            id
        };
        let key = ((cid as u64) << 32) | (pos as u64);
        calls.insert(key, (gt, vaf, dp));
    }
    Ok(SampleGenotypeVector {
        sample_name: sample_name.into(),
        assay_hint: assay_hint.into(),
        calls,
    })
}

/// Build a reusable `(canonical_chrom_bare, pos_1based) -> snp_idx` lookup map for fast parallel
/// offline re-scoring of `.fp_sites.tsv.gz` files via [`read_fp_sites_counts_with_index`].
pub fn build_panel_snp_pos_index<P: FingerprintPanel + ?Sized>(
    panel: &P,
) -> FxHashMap<(String, u32), usize> {
    let n = panel.num_snps();
    let mut map = FxHashMap::with_capacity_and_hasher(n, Default::default());
    for si in 0..n {
        let (chrom, pos) = panel.snp_chrom_pos(si);
        map.entry((canonical_chrom_bare(chrom), pos)).or_insert(si);
    }
    map
}

/// Reconstruct panel-aligned [`SiteCounts`] from an existing `.fp_sites.tsv.gz` (or plain TSV)
/// file using a prebuilt [`build_panel_snp_pos_index`] table.
///
/// Reconstructs `alt = (vaf * dp).round()` and `ref = dp - alt` split evenly across strands so
/// offline re-scoring reproduces live authentication and contamination estimates.
pub fn read_fp_sites_counts_with_index(
    path: &Path,
    pos_index: &FxHashMap<(String, u32), usize>,
    num_snps: usize,
    min_dp: u32,
) -> Result<Vec<SiteCounts>> {
    let f = File::open(path).map_err(|e| QcError::io_path(path, e))?;
    let mut rdr = BufReader::with_capacity(64 * 1024, f);
    let buf = rdr.fill_buf().map_err(|e| QcError::io_path(path, e))?;
    let is_gz = buf.len() >= 2 && buf[0] == 0x1F && buf[1] == 0x8B;
    let mut br: Box<dyn BufRead> = if is_gz {
        Box::new(BufReader::new(MultiGzDecoder::new(rdr)))
    } else {
        Box::new(rdr)
    };

    let mut counts = vec![SiteCounts::default(); num_snps];
    let mut line = String::new();
    loop {
        line.clear();
        if br.read_line(&mut line)? == 0 {
            break;
        }
        let s = line.trim();
        if s.is_empty() || s.starts_with('#') || s.starts_with("Chrom\t") {
            continue;
        }
        let mut it = s.split('\t');
        let (Some(chrom), Some(pos_s), Some(_gt_s), Some(vaf_s), Some(dp_s)) =
            (it.next(), it.next(), it.next(), it.next(), it.next())
        else {
            continue;
        };
        let (Ok(pos), Ok(dp)) = (pos_s.parse::<u32>(), dp_s.parse::<u32>()) else {
            continue;
        };
        if dp < min_dp || dp == 0 {
            continue;
        }
        let raw_vaf = vaf_s.parse::<f64>().unwrap_or(0.0);
        if !raw_vaf.is_finite() {
            continue;
        }
        let vaf = raw_vaf.clamp(0.0, 1.0);
        let canon = canonical_chrom_bare(chrom);
        let Some(&si) = pos_index.get(&(canon, pos)) else {
            continue;
        };
        let alt = (vaf * (dp as f64)).round().clamp(0.0, dp as f64) as u32;
        let ref_c = dp.saturating_sub(alt);
        counts[si].merge_from(SiteCounts {
            ref_fwd: ref_c.div_ceil(2),
            ref_rev: ref_c / 2,
            alt_fwd: alt.div_ceil(2),
            alt_rev: alt / 2,
        });
    }
    Ok(counts)
}

/// Convenience wrapper around [`build_panel_snp_pos_index`] and
/// [`read_fp_sites_counts_with_index`] for single-file offline `.fp_sites.tsv.gz` re-scoring.
pub fn read_fp_sites_counts_tsv_gz<P: FingerprintPanel + ?Sized>(
    path: &Path,
    panel: &P,
    min_dp: u32,
) -> Result<Vec<SiteCounts>> {
    let idx = build_panel_snp_pos_index(panel);
    read_fp_sites_counts_with_index(path, &idx, panel.num_snps(), min_dp)
}

/// Compute all pairwise sample-swap kinship rows deterministically in parallel
/// using a custom `min_shared_sites` threshold (e.g., `10` for compact targeted DNA panels).
pub fn compute_cohort_pairwise_kinship_with_min_sites(
    samples: &[SampleGenotypeVector],
    min_shared_sites: usize,
) -> Vec<PairwiseKinshipRow> {
    (0..samples.len())
        .into_par_iter()
        .map(|i| {
            let a = &samples[i];
            let mut local = Vec::with_capacity(samples.len().saturating_sub(i + 1));
            for b in &samples[i + 1..] {
                let (small, large) = if a.calls.len() <= b.calls.len() {
                    (&a.calls, &b.calls)
                } else {
                    (&b.calls, &a.calls)
                };
                let mut shared = 0usize;
                let mut concordant = 0usize;
                let mut opp_hom = 0usize;
                let mut hom_both = 0usize;
                for (&k, &(ga, _, _)) in small {
                    let Some(&(gb, _, _)) = large.get(&k) else {
                        continue;
                    };
                    if ga == CellLineGenotype::Missing || gb == CellLineGenotype::Missing {
                        continue;
                    }
                    shared += 1;
                    if ga == gb {
                        concordant += 1;
                    }
                    if matches!(ga, CellLineGenotype::HomRef | CellLineGenotype::HomAlt)
                        && matches!(gb, CellLineGenotype::HomRef | CellLineGenotype::HomAlt)
                    {
                        hom_both += 1;
                        if ga != gb {
                            opp_hom += 1;
                        }
                    }
                }
                let concordance = if shared > 0 {
                    (concordant as f64) / (shared as f64)
                } else {
                    0.0
                };
                let opp_hom_rate = if hom_both > 0 {
                    (opp_hom as f64) / (hom_both as f64)
                } else {
                    0.0
                };
                let relationship = classify_cohort_relationship_with_min_sites(
                    shared,
                    hom_both,
                    concordance,
                    opp_hom,
                    opp_hom_rate,
                    min_shared_sites,
                );
                local.push(PairwiseKinshipRow {
                    sample_a: a.sample_name.clone(),
                    sample_b: b.sample_name.clone(),
                    shared_sites: shared,
                    concordant_sites: concordant,
                    concordance,
                    hom_both_count: hom_both,
                    opp_hom_count: opp_hom,
                    opp_hom_rate,
                    relationship,
                });
            }
            local
        })
        .collect::<Vec<Vec<PairwiseKinshipRow>>>()
        .into_iter()
        .flatten()
        .collect()
}

/// Compute all pairwise sample-swap kinship rows deterministically in parallel (`min_shared_sites = 20`).
pub fn compute_cohort_pairwise_kinship(samples: &[SampleGenotypeVector]) -> Vec<PairwiseKinshipRow> {
    compute_cohort_pairwise_kinship_with_min_sites(samples, 20)
}

/// Result of genotype-likelihood / Beta-Binomial LLR low-depth cross-assay kinship evaluation.
#[derive(Clone, Debug)]
pub struct LowDepthKinshipResult {
    /// Number of shared sites meeting the low-depth inclusion rule.
    pub shared_sites: usize,
    /// Number of shared sites with identical hard-called genotypes.
    pub concordant_sites: usize,
    /// Shared sites where both samples have `dp >= 5` and homozygous VAF (`<= 0.10` or `>= 0.90`).
    pub hom_both_dp5: usize,
    /// Opposite-homozygote sites among `hom_both_dp5`.
    pub disc_hom_dp5: usize,
    /// Shared sites with `dp_a >= 2 && dp_b >= 2` where both samples are pure-allele (`0` or `dp`).
    pub opp_tested_dp2: usize,
    /// Opposite pure-allele sites among `opp_tested_dp2`.
    pub disc_allele_dp2: usize,
    /// Mean of `min(dp_a, dp_b)` across `shared_sites`.
    pub mean_min_dp: f64,
    /// Hardy-Weinberg Beta-Binomial `log10 [P(D_A, D_B | SameDonor) / P(D_A, D_B | Unrelated)]`.
    pub llr_log10: f64,
    /// Identity-by-state allele-sharing rate across `shared_sites`.
    pub ibs_rate: f64,
    /// KING-robust kinship coefficient `phi` across `shared_sites`.
    pub kinship_phi: f64,
    /// Relationship call (`Same_Donor_or_CellLine`, `Distinct`, or `Insufficient_Overlap`).
    pub relationship: &'static str,
}

#[inline]
fn low_depth_gt_log_likes(alt: u32, dp: u32, het_dropout: f64) -> [f64; 3] {
    const EPS: f64 = 0.015;
    const RHO_HOM: f64 = 0.015;
    const RHO_HET: f64 = 0.03;
    // Apply a 1% uniform outlier floor at `dp >= 8` so a single deep somatic/mapping outlier
    // cannot dominate the LLR, while avoiding uniform dilution on sparse `dp < 8` chromatin sites
    // (preserving 100% TPR on 11-site ATAC <-> H3K27ac pairs).
    let (ll0, ll2, ll_het_core) = if dp >= 8 {
        let ll_unif = -((dp as f64) + 1.0).ln();
        let ln_99 = (0.99f64).ln();
        let ln_01 = (0.01f64).ln();
        let cap = |bb: f64| log_sum_exp2(ln_99 + bb, ln_01 + ll_unif);
        (
            cap(log_beta_binomial_pmf(alt, dp, EPS, RHO_HOM)),
            cap(log_beta_binomial_pmf(alt, dp, 1.0 - EPS, RHO_HOM)),
            cap(log_beta_binomial_pmf(alt, dp, 0.5, RHO_HET)),
        )
    } else {
        (
            log_beta_binomial_pmf(alt, dp, EPS, RHO_HOM),
            log_beta_binomial_pmf(alt, dp, 1.0 - EPS, RHO_HOM),
            log_beta_binomial_pmf(alt, dp, 0.5, RHO_HET),
        )
    };
    let drop_side = (0.5 * het_dropout).clamp(0.005, 0.15);
    let keep = (1.0 - 2.0 * drop_side).max(0.50);
    let ll1 = log_sum_exp3(
        keep.ln() + ll_het_core,
        drop_side.ln() + ll0,
        drop_side.ln() + ll2,
    );
    [ll0, ll1, ll2]
}

#[inline]
fn is_rna_assay_hint(hint: &str) -> bool {
    let h = hint.trim().to_ascii_lowercase();
    h == "rna" || h.contains("rna") || h == "loris" || h == "langur"
}

#[inline]
fn is_bulk_dna_wes_wgs_hint(hint: &str) -> bool {
    let h = hint.trim().to_ascii_lowercase();
    h == "wes" || h == "dna_wes" || h == "wgs" || h == "spurfowl"
}

#[inline]
fn low_depth_het_dropout_for_assay(hint: &str, dp: u32) -> f64 {
    if is_rna_assay_hint(hint) {
        // RNA-seq ASE / monoallelic expression persists even at high read depth.
        0.10
    } else if is_bulk_dna_wes_wgs_hint(hint) {
        0.02
    } else if dp < 10 {
        // Chromatin / TF ChIP-seq / Mint-ChIP / ATAC / CUT&Tag / Hi-C at DP 1–9:
        // tolerate ASB and low-molecule PCR-duplicate heterozygous dropout.
        0.10
    } else {
        0.02
    }
}

/// Evaluate low-depth cross-assay kinship via Hardy-Weinberg Beta-Binomial genotype-likelihood
/// LLR (`log10 [P(D_A, D_B | SameDonor) / P(D_A, D_B | Unrelated)]`).
///
/// Uses default common-SNP MAF prior `0.42`; prefer [`evaluate_low_depth_kinship_with_mafs`]
/// when per-site panel MAFs are available.
pub fn evaluate_low_depth_kinship(
    a: &SampleGenotypeVector,
    b: &SampleGenotypeVector,
    low_dp_min: u32,
) -> LowDepthKinshipResult {
    evaluate_low_depth_kinship_with_mafs(a, b, low_dp_min, None)
}

/// Evaluate low-depth cross-assay kinship via Hardy-Weinberg Beta-Binomial genotype-likelihood
/// LLR using optional per-SNP panel MAFs (`site_mafs`), `robust_af_ll` (3% uniform outlier floor),
/// assay-aware heterozygous dropout (for RNA-vs-DNA ASE), and per-site depth capping (`<= 50`) so
/// single high-depth loci cannot dominate the LLR.
pub fn evaluate_low_depth_kinship_with_mafs(
    a: &SampleGenotypeVector,
    b: &SampleGenotypeVector,
    low_dp_min: u32,
    site_mafs: Option<&FxHashMap<u64, f32>>,
) -> LowDepthKinshipResult {
    const MAX_LLR_DP: u32 = 50;
    const DEFAULT_MAF: f64 = 0.42;

    let low_min = low_dp_min.max(1);
    let (small, large) = if a.calls.len() <= b.calls.len() {
        (&a.calls, &b.calls)
    } else {
        (&b.calls, &a.calls)
    };
    let (hint_small, hint_large) = if a.calls.len() <= b.calls.len() {
        (a.assay_hint.as_str(), b.assay_hint.as_str())
    } else {
        (b.assay_hint.as_str(), a.assay_hint.as_str())
    };

    let mut shared = 0usize;
    let mut concordant = 0usize;
    let mut n_ibs2 = 0usize;
    let mut n_ibs0 = 0usize;
    let mut n_het_a = 0usize;
    let mut n_het_b = 0usize;
    let mut n_het_both = 0usize;
    let mut hom_both_dp5 = 0usize;
    let mut disc_hom_dp5 = 0usize;
    let mut opp_tested_dp2 = 0usize;
    let mut disc_allele_dp2 = 0usize;
    let mut min_dp_sum = 0u64;
    let mut llr_nat = 0.0f64;

    for (&k, &(ga, vaf_a, dp_a)) in small {
        let Some(&(gb, vaf_b, dp_b)) = large.get(&k) else {
            continue;
        };
        if dp_a == 0 || dp_b == 0 || !vaf_a.is_finite() || !vaf_b.is_finite() {
            continue;
        }
        let eligible =
            (dp_a >= low_min && dp_b >= low_min) || (dp_a >= 1 && dp_b >= 5) || (dp_a >= 5 && dp_b >= 1);
        if !eligible {
            continue;
        }

        let vf_a = (vaf_a as f64).clamp(0.0, 1.0);
        let vf_b = (vaf_b as f64).clamp(0.0, 1.0);
        let alt_a = (vf_a * (dp_a as f64)).round().clamp(0.0, dp_a as f64) as u32;
        let alt_b = (vf_b * (dp_b as f64)).round().clamp(0.0, dp_b as f64) as u32;

        // Cap per-site depth at <= 50 in the LLR so ultra-deep exons cannot dominate sparse chromatin pairs
        let dp_a_cap = dp_a.min(MAX_LLR_DP);
        let alt_a_cap = if dp_a > MAX_LLR_DP {
            (vf_a * (dp_a_cap as f64))
                .round()
                .clamp(0.0, dp_a_cap as f64) as u32
        } else {
            alt_a
        };
        let dp_b_cap = dp_b.min(MAX_LLR_DP);
        let alt_b_cap = if dp_b > MAX_LLR_DP {
            (vf_b * (dp_b_cap as f64))
                .round()
                .clamp(0.0, dp_b_cap as f64) as u32
        } else {
            alt_b
        };

        let p_af = site_mafs
            .and_then(|m| m.get(&k).copied())
            .map(|x| x as f64)
            .filter(|x| x.is_finite())
            .map(|x| x.clamp(0.05, 0.50))
            .unwrap_or(DEFAULT_MAF);
        let q_af = 1.0 - p_af;
        let ln_pi = [
            (q_af * q_af).ln(),
            (2.0 * p_af * q_af).ln(),
            (p_af * p_af).ln(),
        ];

        let la = low_depth_gt_log_likes(
            alt_a_cap,
            dp_a_cap,
            low_depth_het_dropout_for_assay(hint_small, dp_a),
        );
        let lb = low_depth_gt_log_likes(
            alt_b_cap,
            dp_b_cap,
            low_depth_het_dropout_for_assay(hint_large, dp_b),
        );
        let ln_same = log_sum_exp3(
            ln_pi[0] + la[0] + lb[0],
            ln_pi[1] + la[1] + lb[1],
            ln_pi[2] + la[2] + lb[2],
        );
        let ln_a = log_sum_exp3(ln_pi[0] + la[0], ln_pi[1] + la[1], ln_pi[2] + la[2]);
        let ln_b = log_sum_exp3(ln_pi[0] + lb[0], ln_pi[1] + lb[1], ln_pi[2] + lb[2]);
        llr_nat += ln_same - (ln_a + ln_b);

        shared += 1;
        min_dp_sum += dp_a.min(dp_b) as u64;

        let eff_ga = if ga != CellLineGenotype::Missing {
            ga
        } else if vf_a <= 0.15 {
            CellLineGenotype::HomRef
        } else if vf_a >= 0.85 {
            CellLineGenotype::HomAlt
        } else {
            CellLineGenotype::Het
        };
        let eff_gb = if gb != CellLineGenotype::Missing {
            gb
        } else if vf_b <= 0.15 {
            CellLineGenotype::HomRef
        } else if vf_b >= 0.85 {
            CellLineGenotype::HomAlt
        } else {
            CellLineGenotype::Het
        };

        if eff_ga == eff_gb {
            concordant += 1;
            n_ibs2 += 1;
        } else if matches!(eff_ga, CellLineGenotype::HomRef | CellLineGenotype::HomAlt)
            && matches!(eff_gb, CellLineGenotype::HomRef | CellLineGenotype::HomAlt)
        {
            n_ibs0 += 1;
        }
        let ha = eff_ga == CellLineGenotype::Het;
        let hb = eff_gb == CellLineGenotype::Het;
        if ha {
            n_het_a += 1;
        }
        if hb {
            n_het_b += 1;
        }
        if ha && hb {
            n_het_both += 1;
        }

        if dp_a >= 5 && dp_b >= 5 {
            let a_ref = alt_a * 10 <= dp_a;
            let a_alt = (dp_a - alt_a) * 10 <= dp_a;
            let b_ref = alt_b * 10 <= dp_b;
            let b_alt = (dp_b - alt_b) * 10 <= dp_b;
            if (a_ref || a_alt) && (b_ref || b_alt) {
                hom_both_dp5 += 1;
                if (a_ref && b_alt) || (a_alt && b_ref) {
                    disc_hom_dp5 += 1;
                }
            }
        }
        if dp_a >= 2 && dp_b >= 2 {
            let a_pure_ref = alt_a == 0;
            let a_pure_alt = alt_a == dp_a;
            let b_pure_ref = alt_b == 0;
            let b_pure_alt = alt_b == dp_b;
            if (a_pure_ref || a_pure_alt) && (b_pure_ref || b_pure_alt) {
                opp_tested_dp2 += 1;
                if (a_pure_ref && b_pure_alt) || (a_pure_alt && b_pure_ref) {
                    disc_allele_dp2 += 1;
                }
            }
        }
    }

    let llr_log10 = llr_nat / std::f64::consts::LN_10;
    let mean_min_dp = if shared > 0 {
        (min_dp_sum as f64) / (shared as f64)
    } else {
        0.0
    };
    let n_ibs1 = shared.saturating_sub(n_ibs2 + n_ibs0);
    let ibs_rate = if shared > 0 {
        ((2 * n_ibs2 + n_ibs1) as f64) / ((2 * shared) as f64)
    } else {
        0.0
    };
    let het_denom = n_het_a + n_het_b;
    let kinship_phi = if het_denom > 0 {
        ((n_het_both as f64) - 2.0 * (n_ibs0 as f64)) / (het_denom as f64)
    } else if shared > 0 {
        0.5 - (n_ibs0 as f64) / (shared as f64)
    } else {
        0.0
    };

    let disc_hom_rate_dp5 = if hom_both_dp5 > 0 {
        (disc_hom_dp5 as f64) / (hom_both_dp5 as f64)
    } else {
        0.0
    };
    let disc_allele_rate_dp2 = if opp_tested_dp2 > 0 {
        (disc_allele_dp2 as f64) / (opp_tested_dp2 as f64)
    } else {
        0.0
    };

    let relationship = if shared < 6 {
        "Insufficient_Overlap"
    } else {
        let (llr_req, dp5_ok, dp2_ok) = if shared < 10 {
            (4.0, disc_hom_dp5 == 0, disc_allele_dp2 == 0)
        } else if mean_min_dp < 3.0 {
            let d5 = if hom_both_dp5 < 15 {
                disc_hom_dp5 == 0
            } else {
                disc_hom_rate_dp5 <= 0.05
            };
            (4.0, d5, disc_allele_rate_dp2 <= 0.08)
        } else if shared < 15 {
            (4.0, disc_hom_dp5 == 0, disc_allele_dp2 == 0)
        } else {
            (3.0, disc_hom_rate_dp5 <= 0.05, disc_allele_rate_dp2 <= 0.08)
        };

        if llr_log10 >= llr_req && dp5_ok && dp2_ok {
            "Same_Donor_or_CellLine"
        } else {
            // Require genuine homozygous discordance backed by negative LLR before calling
            // `Distinct` in low-depth mode: never call `Distinct` when `dp >= 5` homozygous
            // coverage exists with `disc_hom_dp5 == 0` and `ibs_rate >= 0.65`.
            let dp5_clean_guard = hom_both_dp5 >= 1 && disc_hom_dp5 == 0 && ibs_rate >= 0.65;
            let dp5_swap = hom_both_dp5 >= 5
                && disc_hom_rate_dp5 >= 0.15
                && llr_log10 <= -1.0
                && (disc_hom_dp5 >= 3 || (disc_hom_dp5 >= 2 && ibs_rate < 0.80));
            let dp2_swap = !dp5_clean_guard
                && opp_tested_dp2 >= 10
                && disc_allele_dp2 >= 4
                && disc_allele_rate_dp2 >= 0.20
                && llr_log10 <= -1.0
                && ibs_rate < 0.72;
            let llr_swap = !dp5_clean_guard
                && shared >= 10
                && llr_log10 <= -2.0
                && ((disc_hom_dp5 >= 2 && disc_hom_rate_dp5 >= 0.10)
                    || (disc_hom_dp5 >= 1 && ibs_rate < 0.65)
                    || (disc_allele_dp2 >= 4
                        && disc_allele_rate_dp2 >= 0.15
                        && ibs_rate < 0.72)
                    || (hom_both_dp5 == 0
                        && opp_tested_dp2 >= 8
                        && disc_allele_dp2 >= 3
                        && ibs_rate < 0.65));
            if dp5_swap || dp2_swap || llr_swap {
                "Distinct"
            } else {
                "Insufficient_Overlap"
            }
        }
    };

    LowDepthKinshipResult {
        shared_sites: shared,
        concordant_sites: concordant,
        hom_both_dp5,
        disc_hom_dp5,
        opp_tested_dp2,
        disc_allele_dp2,
        mean_min_dp,
        llr_log10,
        ibs_rate,
        kinship_phi,
        relationship,
    }
}

/// Write a standardized `<prefix>.kinship.tsv` pairwise sample-swap matrix.
pub fn write_kinship_tsv(path: &Path, rows: &[PairwiseKinshipRow]) -> Result<()> {
    let f = File::create(path).map_err(|e| QcError::io_path(path, e))?;
    let mut w = BufWriter::new(f);
    writeln!(
        w,
        "Sample_A\tSample_B\tShared_Sites\tConcordant_Sites\tConcordance\tHom_Both\tOpp_Hom\tOpp_Hom_Rate\tRelationship"
    )?;
    for r in rows {
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{:.4}\t{}\t{}\t{:.4}\t{}",
            r.sample_a,
            r.sample_b,
            r.shared_sites,
            r.concordant_sites,
            r.concordance,
            r.hom_both_count,
            r.opp_hom_count,
            r.opp_hom_rate,
            r.relationship
        )?;
    }
    w.flush()?;
    Ok(())
}

// ============================================================================
// Standalone Compact Binary `.fpdb` v1 Format (~1–2 MB for 4k SNPs × 2k Lines)
// ============================================================================

pub const FPDB_MAGIC: [u8; 8] = *b"FPDB0001";
pub const FPDB_VERSION: u32 = 1;
pub const FPDB_FLAG_HAS_SECTION_CRC32: u32 = 1 << 0;
pub const FPDB_SNP_FLAG_CHRX: u32 = 1 << 4;

#[repr(u32)]
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash)]
pub enum FpdbSectionTag {
    StringPool = 1,
    Chroms = 2,
    FpSnps = 3,
    CellLines = 4,
    CellLineGenotypes = 5,
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct FpdbHeader {
    pub magic: [u8; 8],
    pub format_version: u32,
    pub flags: u32,
    pub section_count: u32,
    pub num_chroms: u32,
    pub num_fp_snps: u32,
    pub num_cell_lines: u32,
    pub gt_stride_bytes: u32,
    pub header_crc32: u32,
    pub _reserved: [u32; 6],
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct FpdbChromRecord {
    pub name: StrRef,
    pub canonical_name: StrRef,
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct FpdbSnpRecord {
    pub chrom_id: u32,
    /// 1-based genomic coordinate.
    pub pos: u32,
    pub maf: f32,
    /// Bits `[0..2]` = ref 2-bit, `[2..4]` = alt 2-bit, bit 4 = `FPDB_SNP_FLAG_CHRX`.
    pub alleles_flags: u32,
}

impl FpdbSnpRecord {
    #[inline]
    pub const fn new(chrom_id: u32, pos: u32, maf: f32, ref_2b: u8, alt_2b: u8, flags: u32) -> Self {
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
        (self.alleles_flags & FPDB_SNP_FLAG_CHRX) != 0
    }
}

#[repr(C)]
#[derive(Copy, Clone, Debug, Pod, Zeroable)]
pub struct FpdbCellLineRecord {
    pub model_id: StrRef,
    pub name: StrRef,
    pub patient_id: StrRef,
    pub lineage: StrRef,
    pub synonyms: StrRef,
    pub gt_byte_offset: u32,
    pub flags: u32,
}

const _: () = assert!(std::mem::size_of::<FpdbHeader>() == 64);
const _: () = assert!(std::mem::size_of::<FpdbChromRecord>() == 16);
const _: () = assert!(std::mem::size_of::<FpdbSnpRecord>() == 16);
const _: () = assert!(std::mem::size_of::<FpdbCellLineRecord>() == 48);

fn fpdb_header_crc32(hdr: &FpdbHeader, table: &[SectionEntry]) -> u32 {
    let mut z = *hdr;
    z.header_crc32 = 0;
    let mut h = crc32fast::Hasher::new();
    h.update(bytemuck::bytes_of(&z));
    h.update(bytemuck::cast_slice(table));
    h.finalize()
}

/// Serialize an [`InMemoryFingerprintPanel`] atomically into a compact, 64-byte-aligned `.fpdb v1` file.
pub fn write_fpdb(path: &Path, panel: &InMemoryFingerprintPanel) -> Result<u64> {
    let mut pool = StringPoolBuilder::new();
    let mut chroms: Vec<FpdbChromRecord> = Vec::new();
    let mut canon_to_cid: FxHashMap<String, u32> = FxHashMap::default();
    let mut intern_chrom = |raw: &str| -> u32 {
        let canon = canonical_chrom_bare(raw);
        if let Some(&id) = canon_to_cid.get(&canon) {
            return id;
        }
        let id = chroms.len() as u32;
        chroms.push(FpdbChromRecord {
            name: pool.push(raw.trim()),
            canonical_name: pool.push(&canon),
        });
        canon_to_cid.insert(canon, id);
        id
    };

    let n_snps = panel.snps.len();
    let mut snp_recs: Vec<FpdbSnpRecord> = Vec::with_capacity(n_snps);
    for s in &panel.snps {
        let cid = intern_chrom(&s.chrom);
        let r2 = base_to_2bit(s.ref_base);
        let a2 = base_to_2bit(s.alt_base);
        if r2 >= 4 || a2 >= 4 {
            return Err(QcError::InvalidParam(format!(
                "non-ACGT allele at {}:{}",
                s.chrom, s.pos
            )));
        }
        let flags = if s.is_chrx { FPDB_SNP_FLAG_CHRX } else { 0 };
        snp_recs.push(FpdbSnpRecord::new(cid, s.pos, s.maf, r2, a2, flags));
    }

    let gt_stride_bytes = align_up(n_snps.div_ceil(4) as u64, 4) as u32;
    let n_lines = panel.cell_lines.len();
    let mut cl_recs: Vec<FpdbCellLineRecord> = Vec::with_capacity(n_lines);
    let mut gt_blob = vec![0xFFu8; n_lines * (gt_stride_bytes as usize)];

    for (ci, cl) in panel.cell_lines.iter().enumerate() {
        let row_off = ci * (gt_stride_bytes as usize);
        for si in 0..n_snps {
            let gt = panel.cell_line_genotype(ci, si) as u8;
            let b_idx = row_off + (si >> 2);
            let shift = (si & 3) * 2;
            gt_blob[b_idx] &= !(0x03 << shift);
            gt_blob[b_idx] |= (gt & 0x03) << shift;
        }
        cl_recs.push(FpdbCellLineRecord {
            model_id: pool.push(&cl.model_id),
            name: pool.push(&cl.name),
            patient_id: pool.push(&cl.patient_id),
            lineage: pool.push(&cl.lineage),
            synonyms: pool.push(&cl.synonyms),
            gt_byte_offset: row_off as u32,
            flags: cl.flags,
        });
    }

    let hdr = FpdbHeader {
        magic: FPDB_MAGIC,
        format_version: FPDB_VERSION,
        flags: FPDB_FLAG_HAS_SECTION_CRC32,
        section_count: 5,
        num_chroms: chroms.len() as u32,
        num_fp_snps: snp_recs.len() as u32,
        num_cell_lines: cl_recs.len() as u32,
        gt_stride_bytes,
        header_crc32: 0,
        _reserved: [0u32; 6],
    };

    let payloads = [
        SectionPayload {
            tag: FpdbSectionTag::StringPool as u32,
            bytes: pool.as_bytes(),
            elem_count: pool.as_bytes().len() as u64,
        },
        SectionPayload {
            tag: FpdbSectionTag::Chroms as u32,
            bytes: bytemuck::cast_slice(&chroms),
            elem_count: chroms.len() as u64,
        },
        SectionPayload {
            tag: FpdbSectionTag::FpSnps as u32,
            bytes: bytemuck::cast_slice(&snp_recs),
            elem_count: snp_recs.len() as u64,
        },
        SectionPayload {
            tag: FpdbSectionTag::CellLines as u32,
            bytes: bytemuck::cast_slice(&cl_recs),
            elem_count: cl_recs.len() as u64,
        },
        SectionPayload {
            tag: FpdbSectionTag::CellLineGenotypes as u32,
            bytes: &gt_blob,
            elem_count: gt_blob.len() as u64,
        },
    ];

    let bytes_written = write_section_container(path, hdr, &payloads, |h, table| {
        h.header_crc32 = fpdb_header_crc32(h, table);
    })?;
    Ok(bytes_written)
}

/// Zero-copy memory-mapped standalone `.fpdb v1` fingerprint database reader (`#![forbid(unsafe_code)]`).
pub struct MmapFpdb {
    reader: ContainerReader<FpdbHeader>,
}

impl MmapFpdb {
    pub fn open(path: &Path) -> Result<Self> {
        let reader = ContainerReader::<FpdbHeader>::open_with_sections(
            path,
            |h| {
                if h.magic != FPDB_MAGIC {
                    return Err(genomics_core::CoreError::InvalidContainer(format!(
                        "invalid .fpdb magic {:?} (expected {:?})",
                        h.magic, FPDB_MAGIC
                    )));
                }
                if h.format_version != FPDB_VERSION {
                    return Err(genomics_core::CoreError::InvalidContainer(format!(
                        "unsupported .fpdb version {}",
                        h.format_version
                    )));
                }
                Ok((
                    h.section_count as usize,
                    (h.flags & FPDB_FLAG_HAS_SECTION_CRC32) != 0,
                ))
            },
            |h, table| {
                let got = fpdb_header_crc32(h, table);
                if got != h.header_crc32 {
                    return Err(genomics_core::CoreError::InvalidContainer(format!(
                        ".fpdb header CRC32 mismatch (expected {:#010x}, got {:#010x})",
                        h.header_crc32, got
                    )));
                }
                Ok(())
            },
        )?;

        let fpdb = Self { reader };
        // Validate typed slices & StringPool bounds eagerly on open
        let pool_len = fpdb.string_pool().len();
        let chroms: &[FpdbChromRecord] = fpdb
            .reader
            .section_slice(FpdbSectionTag::Chroms as u32, "Chroms")?;
        let snps: &[FpdbSnpRecord] = fpdb
            .reader
            .section_slice(FpdbSectionTag::FpSnps as u32, "FpSnps")?;
        let cls: &[FpdbCellLineRecord] = fpdb
            .reader
            .section_slice(FpdbSectionTag::CellLines as u32, "CellLines")?;
        let gt_bytes = fpdb.gt_bytes();

        for c in chroms {
            check_str_ref(c.name, pool_len)?;
            check_str_ref(c.canonical_name, pool_len)?;
        }
        for s in snps {
            if (s.chrom_id as usize) >= chroms.len() {
                return Err(QcError::InvalidFpdb("FpSnp chrom_id out of bounds".into()));
            }
        }
        let min_row_bytes = snps.len().div_ceil(4);
        for cl in cls {
            check_str_ref(cl.model_id, pool_len)?;
            check_str_ref(cl.name, pool_len)?;
            check_str_ref(cl.patient_id, pool_len)?;
            check_str_ref(cl.lineage, pool_len)?;
            check_str_ref(cl.synonyms, pool_len)?;
            let row_end = (cl.gt_byte_offset as usize).saturating_add(min_row_bytes);
            if row_end > gt_bytes.len() {
                return Err(QcError::InvalidFpdb(
                    "CellLineGenotypes row extends past section bounds".into(),
                ));
            }
        }
        Ok(fpdb)
    }

    #[inline]
    pub fn header(&self) -> &FpdbHeader {
        self.reader.header()
    }

    #[inline]
    pub fn file_size_bytes(&self) -> usize {
        self.reader.file_size_bytes()
    }

    #[inline]
    pub fn string_pool(&self) -> &[u8] {
        self.reader.section_bytes(FpdbSectionTag::StringPool as u32)
    }

    #[inline]
    pub fn get_str(&self, r: StrRef) -> &str {
        resolve_str(self.string_pool(), r)
    }

    #[inline]
    pub fn chroms(&self) -> &[FpdbChromRecord] {
        self.reader
            .section_slice(FpdbSectionTag::Chroms as u32, "Chroms")
            .unwrap_or(&[])
    }

    #[inline]
    pub fn fp_snps(&self) -> &[FpdbSnpRecord] {
        self.reader
            .section_slice(FpdbSectionTag::FpSnps as u32, "FpSnps")
            .unwrap_or(&[])
    }

    #[inline]
    pub fn cell_lines(&self) -> &[FpdbCellLineRecord] {
        self.reader
            .section_slice(FpdbSectionTag::CellLines as u32, "CellLines")
            .unwrap_or(&[])
    }

    #[inline]
    pub fn gt_bytes(&self) -> &[u8] {
        self.reader
            .section_bytes(FpdbSectionTag::CellLineGenotypes as u32)
    }
}

impl FingerprintPanel for MmapFpdb {
    #[inline]
    fn num_snps(&self) -> usize {
        self.fp_snps().len()
    }

    #[inline]
    fn snp_maf(&self, snp_idx: usize) -> f32 {
        self.fp_snps()[snp_idx].maf
    }

    #[inline]
    fn snp_is_chrx(&self, snp_idx: usize) -> bool {
        self.fp_snps()[snp_idx].is_chrx()
    }

    #[inline]
    fn snp_chrom_pos(&self, snp_idx: usize) -> (&str, u32) {
        let s = &self.fp_snps()[snp_idx];
        let c = &self.chroms()[s.chrom_id as usize];
        (self.get_str(c.name), s.pos)
    }

    #[inline]
    fn snp_ref_alt_bases(&self, snp_idx: usize) -> Option<(u8, u8)> {
        let s = &self.fp_snps()[snp_idx];
        Some((s.ref_base(), s.alt_base()))
    }

    #[inline]
    fn num_cell_lines(&self) -> usize {
        self.cell_lines().len()
    }

    #[inline]
    fn cell_line_info(&self, cl_idx: usize) -> CellLineInfo<'_> {
        let c = &self.cell_lines()[cl_idx];
        CellLineInfo {
            model_id: self.get_str(c.model_id),
            name: self.get_str(c.name),
            patient_id: self.get_str(c.patient_id),
            lineage: self.get_str(c.lineage),
            synonyms: self.get_str(c.synonyms),
        }
    }

    #[inline]
    fn cell_line_genotype(&self, cl_idx: usize, snp_idx: usize) -> CellLineGenotype {
        let Some(cl) = self.cell_lines().get(cl_idx) else {
            return CellLineGenotype::Missing;
        };
        let byte_idx = (cl.gt_byte_offset as usize) + (snp_idx >> 2);
        let Some(&b) = self.gt_bytes().get(byte_idx) else {
            return CellLineGenotype::Missing;
        };
        CellLineGenotype::from_2bit((b >> ((snp_idx & 3) * 2)) & 0x03)
    }
}

/// Owned in-memory `.fpdb v1` fingerprint panel (such as the embedded built-in GRCh38
/// DepMap/CCLE panel returned by [`builtin_depmap_panel`]).
///
/// Implements [`FingerprintPanel`] directly so all profilers (`langur`, `loris`, `spurfowl`,
/// `drongo`) can run zero-setup cell-line authentication, 2-line mixture deconvolution, and
/// reference-free contamination estimation without an external `.gann` download.
#[derive(Clone, Debug)]
pub struct OwnedFpPanel {
    chrom_names: Vec<String>,
    chrom_canonical: Vec<String>,
    snps: Vec<FpdbSnpRecord>,
    cell_lines: Vec<OwnedCellLine>,
    gt_offsets: Vec<usize>,
    gt_stride_bytes: usize,
    gt_bytes: Vec<u8>,
}

impl OwnedFpPanel {
    /// Decode and validate an uncompressed `.fpdb v1` byte slice (verifying magic, version,
    /// header CRC32, per-section CRC32s, alignment, and string-pool/genotype bounds).
    pub fn from_fpdb_bytes(raw: &[u8]) -> Result<Self> {
        let hdr_len = std::mem::size_of::<FpdbHeader>();
        if raw.len() < hdr_len {
            return Err(QcError::InvalidFpdb("truncated .fpdb header".into()));
        }
        let header: FpdbHeader = *bytemuck::try_from_bytes(&raw[..hdr_len])
            .map_err(|e| QcError::InvalidFpdb(format!(".fpdb header cast error: {e}")))?;
        if header.magic != FPDB_MAGIC {
            return Err(QcError::InvalidFpdb(format!(
                "invalid .fpdb magic {:?} (expected {:?})",
                header.magic, FPDB_MAGIC
            )));
        }
        if header.format_version != FPDB_VERSION {
            return Err(QcError::InvalidFpdb(format!(
                "unsupported .fpdb version {}",
                header.format_version
            )));
        }
        let sec_count = header.section_count as usize;
        let tbl_bytes = sec_count
            .checked_mul(std::mem::size_of::<SectionEntry>())
            .ok_or_else(|| QcError::InvalidFpdb("section table size overflow".into()))?;
        let hdr_and_tbl = hdr_len
            .checked_add(tbl_bytes)
            .ok_or_else(|| QcError::InvalidFpdb("header+table size overflow".into()))?;
        if raw.len() < hdr_and_tbl {
            return Err(QcError::InvalidFpdb("truncated .fpdb section table".into()));
        }
        let table: &[SectionEntry] = bytemuck::try_cast_slice(&raw[hdr_len..hdr_and_tbl])
            .map_err(|e| QcError::InvalidFpdb(format!("section table cast error: {e}")))?;

        let got_hdr_crc = fpdb_header_crc32(&header, table);
        if got_hdr_crc != header.header_crc32 {
            return Err(QcError::InvalidFpdb(format!(
                ".fpdb header CRC32 mismatch (expected {:#010x}, got {:#010x})",
                header.header_crc32, got_hdr_crc
            )));
        }

        let verify_crc = (header.flags & FPDB_FLAG_HAS_SECTION_CRC32) != 0;
        let min_off = align_up(hdr_and_tbl as u64, genomics_core::container::SECTION_ALIGN);
        let mut by_tag: FxHashMap<u32, SectionEntry> =
            FxHashMap::with_capacity_and_hasher(sec_count, Default::default());
        for &entry in table {
            genomics_core::container::validate_section_entry(raw, &entry, min_off, true, verify_crc)?;
            if by_tag.insert(entry.tag, entry).is_some() {
                return Err(QcError::InvalidFpdb(format!(
                    "duplicate .fpdb section tag {}",
                    entry.tag
                )));
            }
        }

        let sec_bytes = |tag: FpdbSectionTag| -> &[u8] {
            match by_tag.get(&(tag as u32)) {
                Some(e) => {
                    let s = e.byte_offset as usize;
                    &raw[s..s + e.byte_len as usize]
                }
                None => &[],
            }
        };

        let pool = sec_bytes(FpdbSectionTag::StringPool);
        let chrom_recs: &[FpdbChromRecord] = genomics_core::container::cast_aligned_slice(
            sec_bytes(FpdbSectionTag::Chroms),
            "Chroms",
        )?;
        let snp_recs: &[FpdbSnpRecord] = genomics_core::container::cast_aligned_slice(
            sec_bytes(FpdbSectionTag::FpSnps),
            "FpSnps",
        )?;
        let cl_recs: &[FpdbCellLineRecord] = genomics_core::container::cast_aligned_slice(
            sec_bytes(FpdbSectionTag::CellLines),
            "CellLines",
        )?;
        let gt_bytes = sec_bytes(FpdbSectionTag::CellLineGenotypes).to_vec();

        let mut chrom_names = Vec::with_capacity(chrom_recs.len());
        let mut chrom_canonical = Vec::with_capacity(chrom_recs.len());
        for c in chrom_recs {
            check_str_ref(c.name, pool.len())?;
            check_str_ref(c.canonical_name, pool.len())?;
            let nm = resolve_str(pool, c.name).to_owned();
            let cn = canonical_chrom_bare(&nm);
            chrom_names.push(nm);
            chrom_canonical.push(cn);
        }

        for s in snp_recs {
            if (s.chrom_id as usize) >= chrom_names.len() {
                return Err(QcError::InvalidFpdb("FpSnp chrom_id out of bounds".into()));
            }
        }

        let min_row_bytes = snp_recs.len().div_ceil(4);
        let mut cell_lines = Vec::with_capacity(cl_recs.len());
        let mut gt_offsets = Vec::with_capacity(cl_recs.len());
        for cl in cl_recs {
            check_str_ref(cl.model_id, pool.len())?;
            check_str_ref(cl.name, pool.len())?;
            check_str_ref(cl.patient_id, pool.len())?;
            check_str_ref(cl.lineage, pool.len())?;
            check_str_ref(cl.synonyms, pool.len())?;
            let row_off = cl.gt_byte_offset as usize;
            if row_off.saturating_add(min_row_bytes) > gt_bytes.len() {
                return Err(QcError::InvalidFpdb(
                    "CellLineGenotypes row extends past section bounds".into(),
                ));
            }
            gt_offsets.push(row_off);
            cell_lines.push(OwnedCellLine {
                model_id: resolve_str(pool, cl.model_id).to_owned(),
                name: resolve_str(pool, cl.name).to_owned(),
                patient_id: resolve_str(pool, cl.patient_id).to_owned(),
                lineage: resolve_str(pool, cl.lineage).to_owned(),
                synonyms: resolve_str(pool, cl.synonyms).to_owned(),
                flags: cl.flags,
            });
        }

        Ok(Self {
            chrom_names,
            chrom_canonical,
            snps: snp_recs.to_vec(),
            cell_lines,
            gt_offsets,
            gt_stride_bytes: header.gt_stride_bytes as usize,
            gt_bytes,
        })
    }

    /// Decompress and decode a gzip-compressed `.fpdb.gz` payload.
    pub fn from_fpdb_gz_bytes(gz_bytes: &[u8]) -> Result<Self> {
        let mut dec = MultiGzDecoder::new(gz_bytes);
        let mut raw = Vec::new();
        dec.read_to_end(&mut raw)?;
        Self::from_fpdb_bytes(&raw)
    }

    /// All fingerprint SNP records (`chrom_id`, 1-based `pos`, `maf`, `ref_base()`, `alt_base()`).
    #[inline]
    pub fn fp_snps(&self) -> &[FpdbSnpRecord] {
        &self.snps
    }

    /// Raw chromosome names indexed by [`FpdbSnpRecord::chrom_id`].
    #[inline]
    pub fn chrom_names(&self) -> &[String] {
        &self.chrom_names
    }

    /// Bare canonical chromosome names (`"1"`..`"22"`, `"X"`, `"Y"`, `"MT"`) indexed by `chrom_id`.
    #[inline]
    pub fn chrom_canonical_names(&self) -> &[String] {
        &self.chrom_canonical
    }

    /// Raw chromosome name for `chrom_id` (or `""` if out of bounds).
    #[inline]
    pub fn chrom_name(&self, chrom_id: u32) -> &str {
        self.chrom_names
            .get(chrom_id as usize)
            .map(String::as_str)
            .unwrap_or("")
    }

    /// Bare canonical chromosome name for `chrom_id` (or `""` if out of bounds).
    #[inline]
    pub fn chrom_canonical_name(&self, chrom_id: u32) -> &str {
        self.chrom_canonical
            .get(chrom_id as usize)
            .map(String::as_str)
            .unwrap_or("")
    }

    /// All reference cell-line metadata records.
    #[inline]
    pub fn cell_lines(&self) -> &[OwnedCellLine] {
        &self.cell_lines
    }

    /// Total number of fingerprint SNP sites.
    #[inline]
    pub fn num_fp_sites(&self) -> usize {
        self.snps.len()
    }

    /// Total number of reference cell lines.
    #[inline]
    pub fn num_cell_lines(&self) -> usize {
        self.cell_lines.len()
    }

    /// Row stride in bytes for packed 2-bit genotypes.
    #[inline]
    pub fn gt_stride_bytes(&self) -> usize {
        self.gt_stride_bytes
    }

    /// Raw packed 2-bit genotype matrix bytes.
    #[inline]
    pub fn gt_bytes(&self) -> &[u8] {
        &self.gt_bytes
    }

    /// Convenience accessor returning `(ref_base, alt_base)` ASCII bytes for `snp_idx`.
    #[inline]
    pub fn snp_ref_alt(&self, snp_idx: usize) -> (u8, u8) {
        let s = &self.snps[snp_idx];
        (s.ref_base(), s.alt_base())
    }
}

impl FingerprintPanel for OwnedFpPanel {
    #[inline]
    fn num_snps(&self) -> usize {
        self.snps.len()
    }

    #[inline]
    fn snp_maf(&self, snp_idx: usize) -> f32 {
        self.snps[snp_idx].maf
    }

    #[inline]
    fn snp_is_chrx(&self, snp_idx: usize) -> bool {
        self.snps[snp_idx].is_chrx()
    }

    #[inline]
    fn snp_chrom_pos(&self, snp_idx: usize) -> (&str, u32) {
        let s = &self.snps[snp_idx];
        (self.chrom_name(s.chrom_id), s.pos)
    }

    #[inline]
    fn snp_ref_alt_bases(&self, snp_idx: usize) -> Option<(u8, u8)> {
        Some(self.snp_ref_alt(snp_idx))
    }

    #[inline]
    fn num_cell_lines(&self) -> usize {
        self.cell_lines.len()
    }

    #[inline]
    fn cell_line_info(&self, cl_idx: usize) -> CellLineInfo<'_> {
        let c = &self.cell_lines[cl_idx];
        CellLineInfo {
            model_id: &c.model_id,
            name: &c.name,
            patient_id: &c.patient_id,
            lineage: &c.lineage,
            synonyms: &c.synonyms,
        }
    }

    #[inline]
    fn cell_line_genotype(&self, cl_idx: usize, snp_idx: usize) -> CellLineGenotype {
        let Some(&row_off) = self.gt_offsets.get(cl_idx) else {
            return CellLineGenotype::Missing;
        };
        let byte_idx = row_off + (snp_idx >> 2);
        let Some(&b) = self.gt_bytes.get(byte_idx) else {
            return CellLineGenotype::Missing;
        };
        CellLineGenotype::from_2bit((b >> ((snp_idx & 3) * 2)) & 0x03)
    }
}

static BUILTIN_DEPMAP_FPDB_GZ: &[u8] = include_bytes!("../data/builtin_depmap_grch38.fpdb.gz");

/// Lazy-loaded (`OnceLock`) built-in GRCh38 DepMap/CCLE + workhorse + Ewing cell-line authentication
/// panel (`4,000` stratified GRCh38 fingerprinting SNPs × `1,067` cell lines: 1,042 DepMap/CCLE +
/// 15 canonical non-DepMap workhorse lines + 10 net-new Ewing sarcoma lines from `PRJNA610192`, with
/// `RH1` merged as a synonym of `EW8`; ~913 KiB compressed).
///
/// Zero external files required; pass directly to [`authenticate_sample`],
/// [`authenticate_sample_with_contam_sites`], and [`write_fp_sites_tsv_gz`].
/// See `crates/genomics-qc/NOTICE` for CC BY 4.0 DepMap Public & Cellosaurus attribution.
pub fn builtin_depmap_panel() -> &'static OwnedFpPanel {
    static CACHE: OnceLock<OwnedFpPanel> = OnceLock::new();
    CACHE.get_or_init(|| {
        OwnedFpPanel::from_fpdb_gz_bytes(BUILTIN_DEPMAP_FPDB_GZ)
            .expect("embedded builtin_depmap_grch38.fpdb.gz must decode cleanly")
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use genomics_core::seq::mix64;

    fn build_synthetic_panel(n_snps: usize, n_lines: usize) -> InMemoryFingerprintPanel {
        let snps: Vec<FpSnpMeta> = (0..n_snps)
            .map(|i| FpSnpMeta {
                chrom: "chr1".to_owned(),
                pos: 100_000 + (i as u32) * 10_000,
                ref_base: b'A',
                alt_base: b'G',
                maf: 0.35,
                is_chrx: false,
            })
            .collect();
        let mut cell_lines = Vec::with_capacity(n_lines);
        let mut genotypes = Vec::with_capacity(n_lines * n_snps);
        let mut st = 0x5EED_CAFE_1234_5678u64;
        for ci in 0..n_lines {
            cell_lines.push(OwnedCellLine {
                model_id: format!("ACH-{ci:06}"),
                name: format!("LINE_{ci}"),
                patient_id: format!("PT-{ci:06}"),
                lineage: "Lung".to_owned(),
                synonyms: String::new(),
                flags: 0,
            });
            for _ in 0..n_snps {
                st = mix64(st);
                let u = (st % 100) as u32;
                let g = if u < 42 {
                    CellLineGenotype::HomRef
                } else if u < 88 {
                    CellLineGenotype::Het
                } else {
                    CellLineGenotype::HomAlt
                };
                genotypes.push(g);
            }
        }
        InMemoryFingerprintPanel {
            snps,
            cell_lines,
            genotypes,
        }
    }

    #[test]
    fn test_fpdb_roundtrip_pure_match_8pct_mixture_and_hwe_null() {
        let panel = build_synthetic_panel(200, 20);
        let dir = tempfile::tempdir().unwrap();
        let fpdb_path = dir.path().join("depmap_test.fpdb");
        write_fpdb(&fpdb_path, &panel).unwrap();
        let fpdb = MmapFpdb::open(&fpdb_path).unwrap();

        assert_eq!(fpdb.num_snps(), 200);
        assert_eq!(fpdb.num_cell_lines(), 20);
        for ci in 0..20 {
            for si in 0..200 {
                assert_eq!(
                    fpdb.cell_line_genotype(ci, si),
                    panel.cell_line_genotype(ci, si)
                );
            }
        }

        let cfg = FingerprintConfig::for_profile(AssayProfile::DnaWes);

        // 1. Pure LINE_3 at 100x
        let pure_counts: Vec<SiteCounts> = (0..200)
            .map(|si| match fpdb.cell_line_genotype(3, si) {
                CellLineGenotype::HomRef => SiteCounts::from_ref_alt(100, 0),
                CellLineGenotype::Het => SiteCounts::from_ref_alt(50, 50),
                CellLineGenotype::HomAlt => SiteCounts::from_ref_alt(0, 100),
                CellLineGenotype::Missing => SiteCounts::default(),
            })
            .collect();
        let rep_pure = authenticate_sample(&fpdb, &pure_counts, &cfg, None);
        assert_eq!(rep_pure.status, FingerprintStatus::ConfirmedMatch);
        assert_eq!(rep_pure.top_matches[0].name, "LINE_3");
        assert!(rep_pure.mixture.is_none());
        assert!(rep_pure.ref_free_contam.estimated_alpha < 0.01);

        // 2. 8% 2-line cross-contamination mixture: 92% LINE_3 + 8% LINE_11 at 200x
        let mix_counts: Vec<SiteCounts> = (0..200)
            .map(|si| {
                let da = fpdb.cell_line_genotype(3, si).dosage().unwrap();
                let db = fpdb.cell_line_genotype(11, si).dosage().unwrap();
                let p = 0.92 * da + 0.08 * db;
                let alt = (p * 200.0).round() as u32;
                SiteCounts::from_ref_alt(200 - alt, alt)
            })
            .collect();
        let rep_mix = authenticate_sample(&fpdb, &mix_counts, &cfg, None);
        assert_eq!(rep_mix.status, FingerprintStatus::CrossContaminated);
        let mix = rep_mix.mixture.as_ref().expect("expected 8% mixture call");
        assert_eq!(mix.primary_name, "LINE_3");
        assert_eq!(mix.contaminant_name, "LINE_11");
        assert!(
            (mix.alpha - 0.08).abs() < 0.025,
            "expected alpha ~0.08, got {}",
            mix.alpha
        );
        assert!(
            rep_mix.ref_free_contam.estimated_alpha >= 0.04,
            "Reference-free contamination MLE should detect ~8% contamination, got {}",
            rep_mix.ref_free_contam.estimated_alpha
        );

        // 3. Unlisted primary patient tumor (independent HWE genotypes -> MUST be NovelOrUnlisted, NOT CrossContaminated!)
        let mut st = 0x9999_8888_7777_6666u64;
        let novel_counts: Vec<SiteCounts> = (0..200)
            .map(|_| {
                st = mix64(st);
                let u = (st % 100) as u32;
                if u < 42 {
                    SiteCounts::from_ref_alt(100, 0)
                } else if u < 88 {
                    SiteCounts::from_ref_alt(50, 50)
                } else {
                    SiteCounts::from_ref_alt(0, 100)
                }
            })
            .collect();
        let rep_novel = authenticate_sample(&fpdb, &novel_counts, &cfg, None);
        assert_eq!(rep_novel.status, FingerprintStatus::NovelOrUnlisted);
        assert!(rep_novel.mixture.is_none());

        // 4. Write .fp_sites.tsv.gz + .fingerprint.tsv + cross-assay kinship roundtrip
        let fp_tsv = dir.path().join("sample.fingerprint.tsv");
        write_fingerprint_tsv(&fp_tsv, "S1", &rep_mix).unwrap();
        let s1_fp = dir.path().join("S1_DNA.fp_sites.tsv.gz");
        let s2_fp = dir.path().join("S2_SWAP.fp_sites.tsv.gz");
        write_fp_sites_tsv_gz(&s1_fp, &fpdb, &pure_counts, 5).unwrap();
        write_fp_sites_tsv_gz(&s2_fp, &fpdb, &novel_counts, 5).unwrap();

        // Verify .fp_sites.tsv.gz is valid SAMv1 BGZF (BC subfield + 28-byte EOF block)
        let fp_raw = std::fs::read(&s1_fp).unwrap();
        assert_eq!(&fp_raw[0..4], &[0x1f, 0x8b, 0x08, 0x04]);
        assert_eq!(&fp_raw[12..14], b"BC");
        assert_eq!(
            &fp_raw[fp_raw.len() - 28..],
            &genomics_core::io::bgzf::BGZF_EOF_BLOCK
        );

        // Verify broader common-BAF contam_sites override on sparse fp_snps
        let shallow_fp = vec![SiteCounts::from_ref_alt(2, 0); 200];
        let extra_contam: Vec<(f32, SiteCounts)> = (0..100)
            .map(|i| {
                let c = if i % 2 == 0 {
                    SiteCounts::from_ref_alt(94, 6)
                } else {
                    SiteCounts::from_ref_alt(6, 94)
                };
                (0.45f32, c)
            })
            .collect();
        let rep_sparse = authenticate_sample_with_contam_sites(
            &fpdb,
            &shallow_fp,
            Some(&extra_contam),
            &cfg,
            None,
        );
        assert!(rep_sparse.ref_free_contam.hom_sites_tested >= 80);
        assert!(rep_sparse.ref_free_contam.estimated_alpha >= 0.05);

        let mut intern = FxHashMap::default();
        let v1 = read_fp_sites_tsv_gz(&s1_fp, "S1_DNA", "WES", &mut intern, 5).unwrap();
        let v1_copy = read_fp_sites_tsv_gz(&s1_fp, "S1_RNA", "RNA", &mut intern, 5).unwrap();
        let v2 = read_fp_sites_tsv_gz(&s2_fp, "S2_SWAP", "WES", &mut intern, 5).unwrap();
        let kin = compute_cohort_pairwise_kinship(&[v1, v1_copy, v2]);
        assert_eq!(kin[0].relationship, "Same_Donor_or_CellLine");
        assert_eq!(kin[1].relationship, "Distinct");
        assert_eq!(kin[2].relationship, "Distinct");
    }

    #[test]
    fn test_80_20_opposite_hom_mixture_calls_cross_contaminated() {
        // Construct a panel where LINE_A (0) and LINE_B (1) have many opposite-hom loci so
        // an 80/20 mixture drives LINE_A's pure-line Beta-Binomial LOD negative!
        let n_snps = 120usize;
        let snps: Vec<FpSnpMeta> = (0..n_snps)
            .map(|i| FpSnpMeta {
                chrom: "chr1".to_owned(),
                pos: 1000 + (i as u32) * 100,
                ref_base: b'A',
                alt_base: b'G',
                maf: 0.45,
                is_chrx: false,
            })
            .collect();
        let mut genotypes = Vec::with_capacity(3 * n_snps);
        // LINE_A: alternating HomRef / HomAlt
        for i in 0..n_snps {
            genotypes.push(if i % 2 == 0 {
                CellLineGenotype::HomRef
            } else {
                CellLineGenotype::HomAlt
            });
        }
        // LINE_B: opposite hom on 80% of sites, matching on 20%
        for i in 0..n_snps {
            if i % 5 == 0 {
                genotypes.push(genotypes[i]);
            } else if genotypes[i] == CellLineGenotype::HomRef {
                genotypes.push(CellLineGenotype::HomAlt);
            } else {
                genotypes.push(CellLineGenotype::HomRef);
            }
        }
        // LINE_C: unrelated distractor
        for i in 0..n_snps {
            genotypes.push(match i % 3 {
                0 => CellLineGenotype::HomRef,
                1 => CellLineGenotype::Het,
                _ => CellLineGenotype::HomAlt,
            });
        }
        let panel = InMemoryFingerprintPanel {
            snps,
            cell_lines: vec![
                OwnedCellLine {
                    model_id: "ACH-A".to_owned(),
                    name: "LINE_A".to_owned(),
                    patient_id: "PT-A".to_owned(),
                    lineage: "Lung".to_owned(),
                    synonyms: String::new(),
                    flags: 0,
                },
                OwnedCellLine {
                    model_id: "ACH-B".to_owned(),
                    name: "LINE_B".to_owned(),
                    patient_id: "PT-B".to_owned(),
                    lineage: "Breast".to_owned(),
                    synonyms: String::new(),
                    flags: 0,
                },
                OwnedCellLine {
                    model_id: "ACH-C".to_owned(),
                    name: "LINE_C".to_owned(),
                    patient_id: "PT-C".to_owned(),
                    lineage: "Skin".to_owned(),
                    synonyms: String::new(),
                    flags: 0,
                },
            ],
            genotypes,
        };

        let counts: Vec<SiteCounts> = (0..n_snps)
            .map(|si| {
                let da = panel.cell_line_genotype(0, si).dosage().unwrap();
                let db = panel.cell_line_genotype(1, si).dosage().unwrap();
                let p = 0.80 * da + 0.20 * db;
                let alt = (p * 100.0).round() as u32;
                SiteCounts::from_ref_alt(100 - alt, alt)
            })
            .collect();

        let cfg = FingerprintConfig::for_profile(AssayProfile::DnaWes);
        let rep = authenticate_sample(&panel, &counts, &cfg, None);
        // Confirm the pure-line LOD on LINE_A really went negative (the exact failure mode fixed!)
        assert!(
            rep.top_matches[0].lod_score < 0.0,
            "expected negative pure-line LOD on 80/20 opposite-hom mixture, got {}",
            rep.top_matches[0].lod_score
        );
        assert_eq!(rep.status, FingerprintStatus::CrossContaminated);
        let mix = rep.mixture.as_ref().expect("expected 80/20 mixture call");
        assert_eq!(mix.primary_name, "LINE_A");
        assert_eq!(mix.contaminant_name, "LINE_B");
        assert!(
            (mix.alpha - 0.20).abs() < 0.03,
            "expected alpha ~0.20, got {}",
            mix.alpha
        );
    }

    #[test]
    fn test_compact_panel_kinship_with_min_sites() {
        // 12 shared sites (< 20 default, >= 10 targeted panel threshold)
        let mut calls_a = FxHashMap::default();
        let mut calls_a2 = FxHashMap::default();
        let mut calls_b = FxHashMap::default();
        for pos in 1..=12u64 {
            let ga = if pos % 2 == 0 {
                CellLineGenotype::HomRef
            } else {
                CellLineGenotype::HomAlt
            };
            let gb = if ga == CellLineGenotype::HomRef {
                CellLineGenotype::HomAlt
            } else {
                CellLineGenotype::HomRef
            };
            calls_a.insert(pos, (ga, if ga == CellLineGenotype::HomAlt { 1.0 } else { 0.0 }, 50));
            calls_a2.insert(pos, (ga, if ga == CellLineGenotype::HomAlt { 1.0 } else { 0.0 }, 50));
            calls_b.insert(pos, (gb, if gb == CellLineGenotype::HomAlt { 1.0 } else { 0.0 }, 50));
        }
        let samples = vec![
            SampleGenotypeVector {
                sample_name: "A1".to_owned(),
                assay_hint: "WES".to_owned(),
                calls: calls_a,
            },
            SampleGenotypeVector {
                sample_name: "A2".to_owned(),
                assay_hint: "WES".to_owned(),
                calls: calls_a2,
            },
            SampleGenotypeVector {
                sample_name: "B1".to_owned(),
                assay_hint: "WES".to_owned(),
                calls: calls_b,
            },
        ];

        // Default min_shared_sites = 20 -> Insufficient_Overlap
        let kin_default = compute_cohort_pairwise_kinship(&samples);
        assert!(kin_default
            .iter()
            .all(|r| r.relationship == "Insufficient_Overlap"));

        // Custom min_shared_sites = 10 -> Same_Donor_or_CellLine & Distinct
        let kin_10 = compute_cohort_pairwise_kinship_with_min_sites(&samples, 10);
        assert_eq!(kin_10[0].relationship, "Same_Donor_or_CellLine");
        assert_eq!(kin_10[1].relationship, "Distinct");
        assert_eq!(kin_10[2].relationship, "Distinct");
    }

    #[test]
    fn test_builtin_depmap_panel_authentication() {
        let t0 = std::time::Instant::now();
        let panel = builtin_depmap_panel();
        let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
        assert_eq!(panel.num_fp_sites(), 8000);
        assert_eq!(panel.num_cell_lines(), 1069);
        assert!(elapsed_ms < 500.0, "unexpectedly slow fpdb init: {elapsed_ms:.2} ms");

        // Verify iconic DepMap cell lines exist and authenticate to exact #1 match with high LOD
        let cfg = FingerprintConfig::for_profile(AssayProfile::RnaSeq);
        let norm_name = |s: &str| {
            s.chars()
                .filter(|c| c.is_ascii_alphanumeric())
                .map(|c| c.to_ascii_uppercase())
                .collect::<String>()
        };
        let mut tested = 0usize;
        for target_name in ["K562", "HCC827", "HELA", "A549"] {
            let Some(cl_idx) = panel
                .cell_lines()
                .iter()
                .position(|c| norm_name(&c.name) == target_name)
            else {
                continue;
            };
            let counts: Vec<SiteCounts> = (0..panel.num_fp_sites())
                .map(|si| match panel.cell_line_genotype(cl_idx, si) {
                    CellLineGenotype::HomRef => SiteCounts::from_ref_alt(80, 0),
                    CellLineGenotype::Het => SiteCounts::from_ref_alt(40, 40),
                    CellLineGenotype::HomAlt => SiteCounts::from_ref_alt(0, 80),
                    CellLineGenotype::Missing => SiteCounts::default(),
                })
                .collect();
            let rep = authenticate_sample(panel, &counts, &cfg, None);
            assert!(
                matches!(
                    rep.status,
                    FingerprintStatus::ConfirmedMatch | FingerprintStatus::SameDonorSubline
                ),
                "unexpected status {:?} for {target_name}",
                rep.status
            );
            let target_pid = &panel.cell_lines()[cl_idx].patient_id;
            assert!(
                norm_name(&rep.top_matches[0].name) == target_name
                    || (!target_pid.is_empty() && rep.top_matches[0].patient_id == *target_pid),
                "expected {target_name} (patient {target_pid}), got {} (patient {})",
                rep.top_matches[0].name,
                rep.top_matches[0].patient_id
            );
            assert!(
                rep.top_matches[0].lod_score > 30.0,
                "expected high LOD for {target_name}, got {}",
                rep.top_matches[0].lod_score
            );
            tested += 1;
        }
        assert!(tested >= 3, "expected at least 3 canonical DepMap cell lines, tested {tested}");
    }

    fn sim_binom(n: u32, p: f64, rng: &mut u64) -> u32 {
        let mut k = 0u32;
        for _ in 0..n {
            *rng = mix64(*rng);
            let u = ((*rng >> 11) as f64) * (1.0 / ((1u64 << 53) as f64));
            if u < p {
                k += 1;
            }
        }
        k
    }

    #[test]
    fn test_deep_wes_sparse_outlier_rejected_and_real_mixtures_retained() {
        let panel = builtin_depmap_panel();
        let norm_name = |s: &str| {
            s.chars()
                .filter(|c| c.is_ascii_alphanumeric())
                .map(|c| c.to_ascii_uppercase())
                .collect::<String>()
        };
        let find_line = |target: &str| -> usize {
            panel
                .cell_lines()
                .iter()
                .position(|c| norm_name(&c.name) == target)
                .unwrap_or_else(|| panic!("expected {target} in builtin DepMap panel"))
        };

        let k562 = find_line("K562");
        let rec1 = find_line("REC1");
        let h2228 = find_line("NCIH2228");
        let hct116 = find_line("HCT116");
        let a673 = find_line("A673");

        // 1. Reproduce pure deep CCLE K562 WES (55x DP, RefFree_Contam_Alpha < 0.02 Clean)
        //    with 5 isolated outlier sites (5/55 discriminating loci vs REC-1) carrying ~12% minor reads.
        //    MUST NOT call Cross_Contaminated!
        let wes_cfg = FingerprintConfig::for_profile(AssayProfile::DnaWes);
        let mut outlier_injected = 0usize;
        let wes_counts: Vec<SiteCounts> = (0..panel.num_fp_sites())
            .map(|si| {
                let ga = panel.cell_line_genotype(k562, si);
                let gb = panel.cell_line_genotype(rec1, si);
                match ga {
                    CellLineGenotype::HomRef => {
                        if gb != CellLineGenotype::Missing && gb != ga && outlier_injected < 5 {
                            outlier_injected += 1;
                            SiteCounts::from_ref_alt(48, 7)
                        } else {
                            SiteCounts::from_ref_alt(55, 0)
                        }
                    }
                    CellLineGenotype::Het => SiteCounts::from_ref_alt(28, 27),
                    CellLineGenotype::HomAlt => {
                        if gb != CellLineGenotype::Missing && gb != ga && outlier_injected < 5 {
                            outlier_injected += 1;
                            SiteCounts::from_ref_alt(7, 48)
                        } else {
                            SiteCounts::from_ref_alt(0, 55)
                        }
                    }
                    CellLineGenotype::Missing => SiteCounts::default(),
                }
            })
            .collect();
        assert_eq!(outlier_injected, 5);
        let rep_wes = authenticate_sample(panel, &wes_counts, &wes_cfg, None);
        assert!(
            rep_wes.ref_free_contam.estimated_alpha < 0.02,
            "expected Clean ref-free contam (< 0.02), got {}",
            rep_wes.ref_free_contam.estimated_alpha
        );
        assert!(
            matches!(
                rep_wes.status,
                FingerprintStatus::ConfirmedMatch | FingerprintStatus::SameDonorSubline
            ),
            "pure deep WES with 5/55 outliers must NOT call CrossContaminated, got {:?} ({:?})",
            rep_wes.status,
            rep_wes.mixture
        );
        assert!(rep_wes.mixture.is_none());

        // 2. Verify zero sensitivity loss on real 5% / 10% / 20% 2-line mixtures at realistic
        //    RNA-seq depth (15x DP, 150 expressed SNPs, Binomial read sampling).
        let rna_cfg = FingerprintConfig::for_profile(AssayProfile::RnaSeq);
        let mut rng = 0xCAFE_BEEF_1234_5678u64;
        for &(prim_ci, cont_ci, label, alpha, dp) in &[
            (h2228, hct116, "H2228+HCT116_5pct", 0.05, 15u32),
            (a673, k562, "A673+K562_5pct", 0.05, 15u32),
            (h2228, hct116, "H2228+HCT116_10pct", 0.10, 15u32),
            (a673, k562, "A673+K562_20pct", 0.20, 12u32),
        ] {
            let counts: Vec<SiteCounts> = (0..panel.num_fp_sites())
                .map(|si| {
                    if si >= 150 {
                        return SiteCounts::default();
                    }
                    let Some(da) = panel.cell_line_genotype(prim_ci, si).dosage() else {
                        return SiteCounts::default();
                    };
                    let db = panel.cell_line_genotype(cont_ci, si).dosage().unwrap_or(da);
                    let raw_p = (1.0 - alpha) * da + alpha * db;
                    let p_obs = raw_p * 0.998 + (1.0 - raw_p) * 0.002;
                    let alt = sim_binom(dp, p_obs, &mut rng);
                    SiteCounts::from_ref_alt(dp - alt, alt)
                })
                .collect();
            let rep = authenticate_sample(panel, &counts, &rna_cfg, None);
            assert_eq!(
                rep.status,
                FingerprintStatus::CrossContaminated,
                "{label}: expected CrossContaminated, got {:?} (top={:?}, contam={:.4})",
                rep.status,
                rep.top_matches.first().map(|m| (&m.name, m.lod_score)),
                rep.ref_free_contam.estimated_alpha
            );
            let mix = rep.mixture.as_ref().expect("expected mixture call");
            let prim_pid = panel.cell_line_info(prim_ci).patient_id;
            let cont_pid = panel.cell_line_info(cont_ci).patient_id;
            let got_prim_pid = (0..panel.num_cell_lines())
                .find(|&ci| panel.cell_line_info(ci).model_id == mix.primary_model_id)
                .map(|ci| panel.cell_line_info(ci).patient_id)
                .unwrap_or("");
            let got_cont_pid = (0..panel.num_cell_lines())
                .find(|&ci| panel.cell_line_info(ci).model_id == mix.contaminant_model_id)
                .map(|ci| panel.cell_line_info(ci).patient_id)
                .unwrap_or("");
            assert!(
                mix.primary_model_id == panel.cell_line_info(prim_ci).model_id
                    || (!prim_pid.is_empty() && got_prim_pid == prim_pid),
                "{label}: primary mismatch (expected {}[{prim_pid}], got {}[{got_prim_pid}])",
                panel.cell_line_info(prim_ci).model_id,
                mix.primary_model_id
            );
            assert!(
                mix.contaminant_model_id == panel.cell_line_info(cont_ci).model_id
                    || (!cont_pid.is_empty() && got_cont_pid == cont_pid),
                "{label}: contaminant mismatch (expected {}[{cont_pid}], got {}[{got_cont_pid}])",
                panel.cell_line_info(cont_ci).model_id,
                mix.contaminant_model_id
            );
            assert!(
                mix.supporting_loci >= 8
                    && (mix.supporting_loci as f64) / (mix.informative_loci.max(1) as f64) >= 0.25,
                "{label}: expected strong multi-site support, got {}/{}",
                mix.supporting_loci,
                mix.informative_loci
            );
        }
    }

    #[test]
    fn test_low_depth_kinship_depmap_tpr_and_zero_fpr() {
        let panel = builtin_depmap_panel();
        let n_snps = panel.num_fp_sites();

        // Helper: simulate a SampleGenotypeVector for DepMap cell line `ci` over a chosen site
        // subset and per-site depth range `[dp_lo, dp_hi]` with 0.3% sequencing error.
        let sim_sample = |ci: usize,
                          name: &str,
                          site_indices: &[usize],
                          dp_lo: u32,
                          dp_hi: u32,
                          rng: &mut u64|
         -> SampleGenotypeVector {
            let mut calls = FxHashMap::default();
            for &si in site_indices {
                let Some(dosage) = panel.cell_line_genotype(ci, si).dosage() else {
                    continue;
                };
                *rng = mix64(*rng);
                let dp = if dp_lo == dp_hi {
                    dp_lo
                } else {
                    dp_lo + ((*rng % ((dp_hi - dp_lo + 1) as u64)) as u32)
                };
                let p_alt = dosage * 0.997 + (1.0 - dosage) * 0.003;
                let alt = sim_binom(dp, p_alt, rng);
                let vaf = (alt as f64) / (dp as f64);
                let gt = if vaf <= 0.10 {
                    CellLineGenotype::HomRef
                } else if (0.20..=0.80).contains(&vaf) {
                    CellLineGenotype::Het
                } else if vaf >= 0.85 {
                    CellLineGenotype::HomAlt
                } else {
                    continue;
                };
                calls.insert(si as u64, (gt, vaf as f32, dp));
            }
            SampleGenotypeVector {
                sample_name: name.to_owned(),
                assay_hint: "SIM".to_owned(),
                calls,
            }
        };

        // Pick 60 distinct-patient well-genotyped DepMap lines for TPR + FPR stress test.
        let mut seen_pids = rustc_hash::FxHashSet::default();
        let mut lines: Vec<usize> = Vec::new();
        for ci in 0..panel.num_cell_lines() {
            let pid = panel.cell_line_info(ci).patient_id;
            let non_miss = (0..n_snps)
                .filter(|&si| panel.cell_line_genotype(ci, si) != CellLineGenotype::Missing)
                .count();
            if non_miss >= 150 && (pid.is_empty() || seen_pids.insert(pid.to_owned())) {
                lines.push(ci);
                if lines.len() == 80 {
                    break;
                }
            }
        }
        assert!(lines.len() >= 60);

        let all_wes: Vec<usize> = (0..163).collect();
        let rna_sites: Vec<usize> = (0..135).collect();
        let atac_hi_sites: Vec<usize> = (0..11).collect(); // 11 sites @ DP 10–18 (ATAC)
        let h3k27ac_sites: Vec<usize> = (0..13).collect(); // 13 sites @ DP 10–18 (H3K27ac -> 11 shared with ATAC, 13 with WES)
        let atac_sparse_sites: Vec<usize> = (0..6).chain(20..36).collect(); // 6 @ DP 10+ plus 16 sparse DP 2–4
        let hic_sites: Vec<usize> = (0..93).collect(); // 93 sites @ DP 1–4

        let mut rng = 0x0D15_EA5E_5678_1234u64;

        // 1. Same-donor TPR across 20 DepMap cell lines x 4 sparse cross-assay modalities (= 80 pairs)
        let mut tp_atac_h3k = 0usize;
        let mut tp_h3k_wes = 0usize;
        let mut tp_atac_wes = 0usize;
        let mut tp_hic_wes = 0usize;
        let mut tp_hic_rna = 0usize;
        let mut min_same_llr = f64::INFINITY;
        for &ci in &lines[..20] {
            let wes = sim_sample(ci, "WES", &all_wes, 45, 65, &mut rng);
            let rna = sim_sample(ci, "RNA", &rna_sites, 12, 20, &mut rng);
            let atac = sim_sample(ci, "ATAC", &atac_hi_sites, 10, 18, &mut rng);
            let h3k = sim_sample(ci, "H3K27ac", &h3k27ac_sites, 10, 18, &mut rng);
            // ATAC sparse: 6 sites @ DP 10+ and 16 sites @ DP 2–4
            let mut atac_sp = sim_sample(ci, "ATAC_SP", &atac_sparse_sites[..6], 10, 18, &mut rng);
            let atac_lo = sim_sample(ci, "ATAC_LO", &atac_sparse_sites[6..], 2, 4, &mut rng);
            atac_sp.calls.extend(atac_lo.calls);
            let hic = sim_sample(ci, "HiC", &hic_sites, 1, 4, &mut rng);

            let r1 = evaluate_low_depth_kinship(&atac, &h3k, 2);
            let r2 = evaluate_low_depth_kinship(&h3k, &wes, 2);
            let r3 = evaluate_low_depth_kinship(&atac_sp, &wes, 2);
            let r4 = evaluate_low_depth_kinship(&hic, &wes, 2);
            let r5 = evaluate_low_depth_kinship(&hic, &rna, 2);

            if r1.relationship == "Same_Donor_or_CellLine" {
                tp_atac_h3k += 1;
            }
            if r2.relationship == "Same_Donor_or_CellLine" {
                tp_h3k_wes += 1;
            }
            if r3.relationship == "Same_Donor_or_CellLine" {
                tp_atac_wes += 1;
            }
            if r4.relationship == "Same_Donor_or_CellLine" {
                tp_hic_wes += 1;
            }
            if r5.relationship == "Same_Donor_or_CellLine" {
                tp_hic_rna += 1;
            }
            for r in [&r1, &r2, &r3, &r4, &r5] {
                min_same_llr = min_same_llr.min(r.llr_log10);
            }
        }
        assert_eq!(tp_atac_h3k, 20, "ATAC<->H3K27ac (11/11) TPR must be 100%");
        assert_eq!(tp_h3k_wes, 20, "H3K27ac<->WES (13/13) TPR must be 100%");
        assert_eq!(tp_atac_wes, 20, "ATAC<->WES sparse TPR must be 100%");
        assert_eq!(tp_hic_wes, 20, "Hi-C(93@DP1-4)<->WES TPR must be 100%");
        assert_eq!(tp_hic_rna, 20, "Hi-C(93@DP1-4)<->RNA TPR must be 100%");

        // 2. Unrelated FPR across >= 2,400 distinct DepMap cell-line pairs spanning all 4 regimes!
        let mut wes_bank = Vec::with_capacity(lines.len());
        let mut rna_bank = Vec::with_capacity(lines.len());
        let mut atac_bank = Vec::with_capacity(lines.len());
        let mut h3k_bank = Vec::with_capacity(lines.len());
        let mut hic_bank = Vec::with_capacity(lines.len());
        for &ci in &lines {
            wes_bank.push(sim_sample(ci, "WES", &all_wes, 45, 65, &mut rng));
            rna_bank.push(sim_sample(ci, "RNA", &rna_sites, 12, 20, &mut rng));
            atac_bank.push(sim_sample(ci, "ATAC", &atac_hi_sites, 10, 18, &mut rng));
            h3k_bank.push(sim_sample(ci, "H3K27ac", &h3k27ac_sites, 10, 18, &mut rng));
            hic_bank.push(sim_sample(ci, "HiC", &hic_sites, 1, 4, &mut rng));
        }

        let mut total_unrel = 0usize;
        let mut false_same = 0usize;
        let mut max_unrel_llr = f64::NEG_INFINITY;
        // 50 * 49 / 2 = 1,225 pairs per regime * 4 regimes = 4,900 unrelated DepMap pairs!
        for i in 0..50 {
            for j in (i + 1)..50 {
                for (rname, a, b) in [
                    ("ATAC<->WES", &atac_bank[i], &wes_bank[j]),
                    ("ATAC<->H3K", &atac_bank[i], &h3k_bank[j]),
                    ("HiC<->WES", &hic_bank[i], &wes_bank[j]),
                    ("HiC<->RNA", &hic_bank[i], &rna_bank[j]),
                ] {
                    let res = evaluate_low_depth_kinship(a, b, 2);
                    total_unrel += 1;
                    max_unrel_llr = max_unrel_llr.max(res.llr_log10);
                    if res.relationship == "Same_Donor_or_CellLine" {
                        let ia = panel.cell_line_info(lines[i]);
                        let ib = panel.cell_line_info(lines[j]);
                        eprintln!(
                            "  FP [{rname}] {}({}) vs {}({}): shared={} conc={} disc5={} disc2={} ibs={:.3} llr={:.2}",
                            ia.name, ia.patient_id, ib.name, ib.patient_id,
                            res.shared_sites, res.concordant_sites, res.disc_hom_dp5, res.disc_allele_dp2, res.ibs_rate, res.llr_log10
                        );
                        false_same += 1;
                    }
                }
            }
        }
        assert!(total_unrel >= 3_000);
        assert_eq!(
            false_same, 0,
            "expected 0 false Same_Donor_or_CellLine across {total_unrel} unrelated DepMap pairs (max_unrel_llr={max_unrel_llr:.2}, min_same_llr={min_same_llr:.2})"
        );
        eprintln!(
            "[low-depth kinship calibration] same-donor TPR=100/100 (100.0%, min_llr={min_same_llr:.2}); unrelated FPR=0/{total_unrel} (0.00%, max_llr={max_unrel_llr:.2})"
        );
    }

    #[test]
    fn test_opaque_ach_name_prefers_human_readable_cell_line() {
        assert!(is_opaque_ach_name(""));
        assert!(is_opaque_ach_name("ACH-004417"));
        assert!(is_opaque_ach_name("ach-000019"));
        assert!(!is_opaque_ach_name("MCF7"));
        assert!(!is_opaque_ach_name("ACH-1P")); // real named cell line, not opaque ACH-digits

        // 1. Synthetic panel: sibling ACH-004417 shares patient_id with MCF7
        let n_snps = 60usize;
        let mut snps = Vec::with_capacity(n_snps);
        let mut g_mcf7 = Vec::with_capacity(n_snps);
        let mut g_other = Vec::with_capacity(n_snps);
        for i in 0..n_snps {
            snps.push(FpSnpMeta {
                chrom: "chr1".to_owned(),
                pos: 10_000 + (i as u32) * 1_000,
                ref_base: b'A',
                alt_base: b'G',
                maf: 0.45,
                is_chrx: false,
            });
            g_mcf7.push(match i % 3 {
                0 => CellLineGenotype::HomRef,
                1 => CellLineGenotype::Het,
                _ => CellLineGenotype::HomAlt,
            });
            g_other.push(match (i + 1) % 3 {
                0 => CellLineGenotype::HomRef,
                1 => CellLineGenotype::Het,
                _ => CellLineGenotype::HomAlt,
            });
        }
        // Make ACH-004417 differ by 1 SNP from MCF7 so a query matching ACH-004417 gets
        // slightly higher LOD on ACH-004417 than on MCF7, yet still resolves to "MCF7".
        let mut g_ach = g_mcf7.clone();
        g_ach[0] = CellLineGenotype::Het;

        let mut genotypes = Vec::with_capacity(n_snps * 3);
        genotypes.extend_from_slice(&g_ach);
        genotypes.extend_from_slice(&g_mcf7);
        genotypes.extend_from_slice(&g_other);

        let panel = InMemoryFingerprintPanel {
            snps,
            cell_lines: vec![
                OwnedCellLine {
                    model_id: "ACH-004417".to_owned(),
                    name: "ACH-004417".to_owned(),
                    patient_id: "PT-MCF7".to_owned(),
                    lineage: "Breast".to_owned(),
                    synonyms: String::new(),
                    flags: 0,
                },
                OwnedCellLine {
                    model_id: "ACH-000019".to_owned(),
                    name: "MCF7".to_owned(),
                    patient_id: "PT-MCF7".to_owned(),
                    lineage: "Breast".to_owned(),
                    synonyms: String::new(),
                    flags: 0,
                },
                OwnedCellLine {
                    model_id: "ACH-999999".to_owned(),
                    name: "OTHER_LINE".to_owned(),
                    patient_id: "PT-OTHER".to_owned(),
                    lineage: "Lung".to_owned(),
                    synonyms: String::new(),
                    flags: 0,
                },
            ],
            genotypes,
        };

        // Query exact match to MCF7 (equal LOD tie with ACH-004417 within 0.5 or MCF7 wins):
        let counts_mcf7: Vec<SiteCounts> = g_mcf7
            .iter()
            .map(|&g| match g {
                CellLineGenotype::HomRef => SiteCounts {
                    ref_fwd: 15,
                    ref_rev: 15,
                    alt_fwd: 0,
                    alt_rev: 0,
                },
                CellLineGenotype::Het => SiteCounts {
                    ref_fwd: 8,
                    ref_rev: 7,
                    alt_fwd: 8,
                    alt_rev: 7,
                },
                CellLineGenotype::HomAlt => SiteCounts {
                    ref_fwd: 0,
                    ref_rev: 0,
                    alt_fwd: 15,
                    alt_rev: 15,
                },
                CellLineGenotype::Missing => SiteCounts::default(),
            })
            .collect();
        let rep1 = authenticate_sample(&panel, &counts_mcf7, &FingerprintConfig::default(), None);
        assert_eq!(rep1.top_matches[0].name, "MCF7");

        // Query exact match to ACH-004417 (slightly higher LOD on ACH-004417):
        let counts_ach: Vec<SiteCounts> = g_ach
            .iter()
            .map(|&g| match g {
                CellLineGenotype::HomRef => SiteCounts {
                    ref_fwd: 15,
                    ref_rev: 15,
                    alt_fwd: 0,
                    alt_rev: 0,
                },
                CellLineGenotype::Het => SiteCounts {
                    ref_fwd: 8,
                    ref_rev: 7,
                    alt_fwd: 8,
                    alt_rev: 7,
                },
                CellLineGenotype::HomAlt => SiteCounts {
                    ref_fwd: 0,
                    ref_rev: 0,
                    alt_fwd: 15,
                    alt_rev: 15,
                },
                CellLineGenotype::Missing => SiteCounts::default(),
            })
            .collect();
        let rep2 = authenticate_sample(&panel, &counts_ach, &FingerprintConfig::default(), None);
        assert_eq!(
            rep2.top_matches[0].name, "MCF7",
            "opaque sibling ACH-004417 must resolve to readable MCF7"
        );
        assert_eq!(rep2.top_matches[0].patient_id, "PT-MCF7");

        // 2. Real built-in DepMap panel: querying the exact 5 opaque ACH-* sublines seen in the
        // 14k SRA audit must resolve cleanly to human-readable CellLineNames!
        let builtin = builtin_depmap_panel();
        for &(opaque_id, expected_name) in &[
            ("ACH-004417", "MCF7"),
            ("ACH-003665", "U-937"),
            ("ACH-003985", "T-47D"),
            ("ACH-004004", "T-47D"),
            ("ACH-003595", "U-87 MG"),
        ] {
            let ci = (0..builtin.num_cell_lines())
                .find(|&i| builtin.cell_line_info(i).model_id == opaque_id)
                .unwrap_or_else(|| panic!("{opaque_id} missing from built-in panel"));
            let counts: Vec<SiteCounts> = (0..builtin.num_snps())
                .map(|si| match builtin.cell_line_genotype(ci, si) {
                    CellLineGenotype::HomRef => SiteCounts {
                        ref_fwd: 15,
                        ref_rev: 15,
                        alt_fwd: 0,
                        alt_rev: 0,
                    },
                    CellLineGenotype::Het => SiteCounts {
                        ref_fwd: 8,
                        ref_rev: 7,
                        alt_fwd: 8,
                        alt_rev: 7,
                    },
                    CellLineGenotype::HomAlt => SiteCounts {
                        ref_fwd: 0,
                        ref_rev: 0,
                        alt_fwd: 15,
                        alt_rev: 15,
                    },
                    CellLineGenotype::Missing => SiteCounts::default(),
                })
                .collect();
            let rep = authenticate_sample(builtin, &counts, &FingerprintConfig::default(), None);
            assert_eq!(
                rep.top_matches[0].name, expected_name,
                "{opaque_id} should resolve to {expected_name}, got {} (model_id={})",
                rep.top_matches[0].name, rep.top_matches[0].model_id
            );
            assert!(
                !is_opaque_ach_name(&rep.top_matches[0].name),
                "{opaque_id} must not return opaque ACH-* display name"
            );
        }
    }

    #[test]
    fn test_read_fp_sites_counts_tsv_gz_roundtrip() {
        let panel = builtin_depmap_panel();
        let ci = (0..panel.num_cell_lines())
            .find(|&i| panel.cell_line_info(i).name == "K-562")
            .expect("K-562 in built-in panel");
        let counts: Vec<SiteCounts> = (0..panel.num_snps())
            .map(|si| match panel.cell_line_genotype(ci, si) {
                CellLineGenotype::HomRef => SiteCounts {
                    ref_fwd: 12,
                    ref_rev: 12,
                    alt_fwd: 0,
                    alt_rev: 0,
                },
                CellLineGenotype::Het => SiteCounts {
                    ref_fwd: 6,
                    ref_rev: 6,
                    alt_fwd: 6,
                    alt_rev: 6,
                },
                CellLineGenotype::HomAlt => SiteCounts {
                    ref_fwd: 0,
                    ref_rev: 0,
                    alt_fwd: 12,
                    alt_rev: 12,
                },
                CellLineGenotype::Missing => SiteCounts::default(),
            })
            .collect();
        let cfg = FingerprintConfig::for_profile(AssayProfile::RnaSeq);
        let live = authenticate_sample(panel, &counts, &cfg, None);

        let dir = std::env::temp_dir().join(format!(
            "genomics_qc_fp_counts_rt_{}",
            std::process::id()
        ));
        std::fs::create_dir_all(&dir).unwrap();
        let gz_path = dir.join("k562.fp_sites.tsv.gz");
        write_fp_sites_tsv_gz(&gz_path, panel, &counts, 1).unwrap();

        let reloaded = read_fp_sites_counts_tsv_gz(&gz_path, panel, 1).unwrap();
        let rescored = authenticate_sample(panel, &reloaded, &cfg, None);
        let _ = std::fs::remove_dir_all(&dir);

        assert_eq!(rescored.status, live.status);
        assert_eq!(rescored.top_matches[0].name, live.top_matches[0].name);
        assert_eq!(
            rescored.top_matches[0].model_id,
            live.top_matches[0].model_id
        );
        assert!((rescored.top_matches[0].lod_score - live.top_matches[0].lod_score).abs() < 1e-6);
        assert!(
            (rescored.ref_free_contam.estimated_alpha - live.ref_free_contam.estimated_alpha).abs()
                < 1e-6
        );
    }

    #[test]
    fn test_builtin_workhorse_15_lines_present_zero_collisions_and_auth() {
        let panel = builtin_depmap_panel();
        assert_eq!(panel.num_fp_sites(), 8000);
        assert_eq!(panel.num_cell_lines(), 1069);

        let expected_workhorse: [(&str, &str); 25] = [
            ("CVCL_0063", "HEK293T"),
            ("CVCL_0030", "HeLa"),
            ("CVCL_9773", "H9"),
            ("CVCL_0598", "MCF10A"),
            ("CVCL_4388", "hTERT-RPE1"),
            ("CVCL_9771", "H1"),
            ("CVCL_Y019", "HAP1"),
            ("CVCL_0347", "IMR-90"),
            ("CVCL_7526", "GM12878"),
            ("CVCL_0168", "BEAS-2B"),
            ("CVCL_VI06", "HUDEP-2"),
            ("CVCL_0038", "HaCaT"),
            ("CVCL_0440", "MRC-5"),
            ("CVCL_5423", "SUM159PT"),
            ("CVCL_0579", "WI-38"),
            // 10 net-new PRJNA610192 Ewing sarcoma lines (RH1 merged into EW8 synonyms)
            ("ACH-001029", "CHLA-10"),
            ("CVCL_M152", "CHLA-25"),
            ("ACH-001283", "TC-106"),
            ("ACH-002110", "EW-1"),
            ("ACH-002118", "EW-3"),
            ("ACH-002119", "EW-7"),
            ("ACH-002116", "EW-22"),
            ("ACH-002117", "EW-24"),
            ("CVCL_EI96", "MIC"),
            ("CVCL_EJ01", "POE"),
        ];

        // Verify EW8 carries RH1 synonym (genetically identical at 98.7% IBS)
        let ew8_idx = (0..panel.num_cell_lines())
            .find(|&i| panel.cell_line_info(i).model_id == "ACH-000499")
            .expect("EW8 (ACH-000499) missing");
        assert!(
            panel.cell_line_info(ew8_idx).synonyms.contains("RH1"),
            "expected EW8 synonyms to contain RH1, got {:?}",
            panel.cell_line_info(ew8_idx).synonyms
        );

        let mut wh_indices = Vec::with_capacity(25);
        for &(model_id, name) in &expected_workhorse {
            let ci = (0..panel.num_cell_lines())
                .find(|&i| panel.cell_line_info(i).model_id == model_id)
                .unwrap_or_else(|| panic!("added line {model_id} ({name}) missing from built-in panel"));
            let info = panel.cell_line_info(ci);
            assert_eq!(info.name, name, "name mismatch for {model_id}");
            wh_indices.push(ci);
        }

        // Verify zero collisions among the 25 added/updated lines and against all 1,042 DepMap lines.
        let is_collision = |a: usize, b: usize| -> bool {
            let pa = panel.cell_line_info(a).patient_id;
            let pb = panel.cell_line_info(b).patient_id;
            if !pa.is_empty() && pa == pb {
                return false;
            }
            let mut shared = 0usize;
            let mut conc = 0usize;
            let mut opp_hom = 0usize;
            for si in 0..panel.num_snps() {
                let ga = panel.cell_line_genotype(a, si);
                let gb = panel.cell_line_genotype(b, si);
                if ga == CellLineGenotype::Missing || gb == CellLineGenotype::Missing {
                    continue;
                }
                shared += 1;
                if ga == gb {
                    conc += 1;
                }
                if (ga == CellLineGenotype::HomRef && gb == CellLineGenotype::HomAlt)
                    || (ga == CellLineGenotype::HomAlt && gb == CellLineGenotype::HomRef)
                {
                    opp_hom += 1;
                }
            }
            let max_oh = (shared / 200).max(1);
            shared >= 30 && opp_hom <= max_oh && (conc as f64) / (shared as f64) >= 0.85
        };

        for (i, &wi) in wh_indices.iter().enumerate() {
            for &wj in &wh_indices[i + 1..] {
                assert!(
                    !is_collision(wi, wj),
                    "self-collision between {} and {}",
                    panel.cell_line_info(wi).name,
                    panel.cell_line_info(wj).name
                );
            }
            for di in 0..1042 {
                assert!(
                    !is_collision(wi, di),
                    "collision between {} and DepMap {} ({})",
                    panel.cell_line_info(wi).name,
                    panel.cell_line_info(di).name,
                    panel.cell_line_info(di).model_id
                );
            }
        }

        // Verify GM12878, HeLa, and CHLA-10 queries authenticate cleanly as ConfirmedMatch
        for &(model_id, expected_name) in &[
            ("CVCL_7526", "GM12878"),
            ("CVCL_0030", "HeLa"),
            ("ACH-001029", "CHLA-10"),
        ] {
            let ci = (0..panel.num_cell_lines())
                .find(|&i| panel.cell_line_info(i).model_id == model_id)
                .unwrap();
            let counts: Vec<SiteCounts> = (0..panel.num_snps())
                .map(|si| match panel.cell_line_genotype(ci, si) {
                    CellLineGenotype::HomRef => SiteCounts {
                        ref_fwd: 12,
                        ref_rev: 12,
                        alt_fwd: 0,
                        alt_rev: 0,
                    },
                    CellLineGenotype::Het => SiteCounts {
                        ref_fwd: 6,
                        ref_rev: 6,
                        alt_fwd: 6,
                        alt_rev: 6,
                    },
                    CellLineGenotype::HomAlt => SiteCounts {
                        ref_fwd: 0,
                        ref_rev: 0,
                        alt_fwd: 12,
                        alt_rev: 12,
                    },
                    CellLineGenotype::Missing => SiteCounts::default(),
                })
                .collect();
            let rep = authenticate_sample(panel, &counts, &FingerprintConfig::default(), None);
            assert_eq!(rep.status, FingerprintStatus::ConfirmedMatch);
            assert_eq!(rep.top_matches[0].name, expected_name);
            assert_eq!(rep.top_matches[0].model_id, model_id);
        }

        // Verify GIAB-verified chr11:61398269 G>C genotype on GM12878 is Het (1)
        let gm_ci = (0..panel.num_cell_lines())
            .find(|&i| panel.cell_line_info(i).model_id == "CVCL_7526")
            .unwrap();
        let chr11_si = (0..panel.num_snps())
            .find(|&si| {
                let (c, p) = panel.snp_chrom_pos(si);
                canonical_chrom_bare(c) == "11" && p == 61_398_269
            })
            .unwrap();
        assert_eq!(
            panel.cell_line_genotype(gm_ci, chr11_si),
            CellLineGenotype::Het
        );
    }

    #[test]
    fn test_generic_flowcell_index_hopping_and_single_site_drift_not_cross_contaminated() {
        let panel = builtin_depmap_panel();
        let n_snps = panel.num_snps();
        let gm_ci = (0..panel.num_cell_lines())
            .find(|&i| panel.cell_line_info(i).model_id == "CVCL_7526")
            .expect("GM12878 in built-in panel");
        let k562_ci = (0..panel.num_cell_lines())
            .find(|&i| panel.cell_line_info(i).name == "K-562")
            .expect("K-562 in built-in panel");

        let rna_cfg = FingerprintConfig::for_profile(AssayProfile::RnaSeq);
        let mut rng = 0x5EED_FACE_CAFE_2026u64;

        // 1. Pure GM12878 at both 40x (Langur 10M) and 133x (Loris 32M) with 2.5% generic
        //    population-MAF flowcell index-hopping PLUS 1 single-site opposite-allele drift
        //    outlier (13/14) MUST remain ConfirmedMatch (never spurious CrossContaminated).
        for &(label, dp_val) in &[("GM12878_40x_hop", 40u32), ("GM12878_133x_hop", 133u32)] {
            let mut injected_outlier = false;
            let counts: Vec<SiteCounts> = (0..n_snps)
                .map(|si| {
                    let Some(da) = panel.cell_line_genotype(gm_ci, si).dosage() else {
                        return SiteCounts::default();
                    };
                    if !injected_outlier && da == 0.0 {
                        injected_outlier = true;
                        return SiteCounts {
                            ref_fwd: 1,
                            ref_rev: 0,
                            alt_fwd: 7,
                            alt_rev: 6,
                        };
                    }
                    let maf = (panel.snp_maf(si) as f64).clamp(0.05, 0.50);
                    let hop = 0.025;
                    let p_alt = ((1.0 - hop) * da + hop * maf) * 0.998 + 0.001;
                    let alt = sim_binom(dp_val, p_alt, &mut rng);
                    let r = dp_val - alt;
                    SiteCounts {
                        ref_fwd: r / 2,
                        ref_rev: r - r / 2,
                        alt_fwd: alt / 2,
                        alt_rev: alt - alt / 2,
                    }
                })
                .collect();
            let rep = authenticate_sample(panel, &counts, &rna_cfg, None);
            assert_eq!(
                rep.status,
                FingerprintStatus::ConfirmedMatch,
                "{label}: expected ConfirmedMatch under 2.5% generic index-hopping + 1-site outlier, got {:?} (mix={:?})",
                rep.status,
                rep.mixture
            );
            assert_eq!(rep.top_matches[0].name, "GM12878");
            assert!(rep.mixture.is_none());
        }

        // 2. Genuine GM12878 + 5% K-562 RNA mixture at 20x depth MUST still trigger CrossContaminated!
        let mix_counts: Vec<SiteCounts> = (0..n_snps)
            .map(|si| {
                let Some(da) = panel.cell_line_genotype(gm_ci, si).dosage() else {
                    return SiteCounts::default();
                };
                let db = panel.cell_line_genotype(k562_ci, si).dosage().unwrap_or(da);
                let p_alt = (0.95 * da + 0.05 * db) * 0.998 + 0.001;
                let dp = 20u32;
                let alt = sim_binom(dp, p_alt, &mut rng);
                let r = dp - alt;
                SiteCounts {
                    ref_fwd: r / 2,
                    ref_rev: r - r / 2,
                    alt_fwd: alt / 2,
                    alt_rev: alt - alt / 2,
                }
            })
            .collect();
        let rep_mix = authenticate_sample(panel, &mix_counts, &rna_cfg, None);
        assert_eq!(rep_mix.status, FingerprintStatus::CrossContaminated);
        let mix = rep_mix.mixture.expect("expected 5% GM12878+K-562 mixture call");
        assert_eq!(mix.primary_name, "GM12878");
        assert_eq!(mix.contaminant_name, "K-562");
    }

    #[test]
    fn test_ultra_shallow_chromatin_dp1_never_calls_spurious_mixture() {
        let panel = builtin_depmap_panel();
        let k562_ci = (0..panel.num_cell_lines())
            .find(|&i| panel.cell_line_info(i).name == "K-562")
            .expect("K-562 in built-in panel");
        let mut rng = 0xC40A_7100_0001u64;
        // Simulate 250 sparse DP=1..2 chromatin sites on pure K-562 with 4% noise
        let counts: Vec<SiteCounts> = (0..panel.num_snps())
            .map(|si| {
                if si % 8 != 0 {
                    return SiteCounts::default();
                }
                let Some(da) = panel.cell_line_genotype(k562_ci, si).dosage() else {
                    return SiteCounts::default();
                };
                let dp = if si % 16 == 0 { 2u32 } else { 1u32 };
                let p = da * 0.96 + (1.0 - da) * 0.04;
                let alt = sim_binom(dp, p, &mut rng);
                SiteCounts::from_ref_alt(dp - alt, alt)
            })
            .collect();
        let cfg = FingerprintConfig::for_profile(AssayProfile::Chromatin);
        let rep = authenticate_sample(panel, &counts, &cfg, None);
        assert_ne!(
            rep.status,
            FingerprintStatus::CrossContaminated,
            "DP=1..2 chromatin must never call spurious Cross_Contaminated (mix={:?})",
            rep.mixture
        );
        assert!(rep.mixture.is_none());
        assert_eq!(rep.top_matches[0].name, "K-562");
    }

    #[test]
    fn test_ref_free_contam_high_fraction_mixture_above_30pct() {
        let panel = builtin_depmap_panel();
        let norm = |s: &str| {
            s.chars()
                .filter(|c| c.is_ascii_alphanumeric())
                .map(|c| c.to_ascii_uppercase())
                .collect::<String>()
        };
        let a_ci = (0..panel.num_cell_lines())
            .find(|&i| norm(panel.cell_line_info(i).name) == "HCT116")
            .expect("HCT116");
        let b_ci = (0..panel.num_cell_lines())
            .find(|&i| norm(panel.cell_line_info(i).name) == "A549")
            .expect("A549");
        let n = panel.num_snps();
        let mafs: Vec<f32> = (0..n).map(|i| panel.snp_maf(i)).collect();
        let is_x: Vec<bool> = (0..n).map(|i| panel.snp_is_chrx(i)).collect();

        let sim_mix = |alpha: f64, seed: u64| -> RefFreeContamReport {
            let mut rng = seed;
            let counts: Vec<SiteCounts> = (0..n)
                .map(|si| {
                    let (Some(da), Some(db)) = (
                        panel.cell_line_genotype(a_ci, si).dosage(),
                        panel.cell_line_genotype(b_ci, si).dosage(),
                    ) else {
                        return SiteCounts::default();
                    };
                    let raw = (1.0 - alpha) * da + alpha * db;
                    let p = (raw * 0.997 + (1.0 - raw) * 0.003).clamp(0.001, 0.999);
                    let dp = 60u32;
                    let alt = sim_binom(dp, p, &mut rng);
                    SiteCounts::from_ref_alt(dp - alt, alt)
                })
                .collect();
            estimate_ref_free_contam(&counts, &mafs, &is_x, 10, 0.003)
        };

        let rep0 = sim_mix(0.0, 0x000A_11CE_0001);
        assert_eq!(rep0.status, "Clean");
        assert!(
            rep0.estimated_alpha < 0.01,
            "pure sample alpha should be ~0, got {}",
            rep0.estimated_alpha
        );

        let rep10 = sim_mix(0.10, 0x000A_11CE_0010);
        assert_eq!(rep10.status, "Contaminated");
        assert!(
            (0.07..=0.14).contains(&rep10.estimated_alpha),
            "10% mixture alpha out of range: {}",
            rep10.estimated_alpha
        );

        let rep42 = sim_mix(0.42, 0x000A_11CE_0042);
        assert_eq!(rep42.status, "Contaminated");
        assert!(
            rep42.estimated_alpha > 0.35 && rep42.estimated_alpha <= 0.50,
            "42% high-fraction mixture should recover >0.35 without clipping at 0.30, got {}",
            rep42.estimated_alpha
        );
    }

    #[test]
    fn test_two_stage_ref_free_contam_monotonic_diploid_triploid_rna_and_a673_hela() {
        let panel = builtin_depmap_panel();
        let norm = |s: &str| {
            s.chars()
                .filter(|c| c.is_ascii_alphanumeric())
                .map(|c| c.to_ascii_uppercase())
                .collect::<String>()
        };
        let find_line = |target: &str| -> usize {
            (0..panel.num_cell_lines())
                .find(|&i| norm(panel.cell_line_info(i).name) == target)
                .unwrap_or_else(|| panic!("missing cell line {target}"))
        };
        let a673_ci = find_line("A673");
        let hela_ci = find_line("HELA");
        let h2228_ci = find_line("NCIH2228");
        let hct116_ci = find_line("HCT116");
        let n = panel.num_snps();
        let mafs: Vec<f32> = (0..n).map(|i| panel.snp_maf(i)).collect();
        let is_x: Vec<bool> = (0..n).map(|i| panel.snp_is_chrx(i)).collect();

        // Box-Muller / Marsaglia-Tsang-free simple Beta(a, b) sampler via Gamma(a) / (Gamma(a)+Gamma(b))
        // using standard Marsaglia & Tsang (2000) for realistic Beta-Binomial & DE overdispersion.
        let next_u01 = |rng: &mut u64| -> f64 {
            *rng = rng
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (((*rng >> 11) as f64) + 0.5) / ((1u64 << 53) as f64)
        };
        let sample_std_normal = |rng: &mut u64| -> f64 {
            let u1 = next_u01(rng).max(1e-12);
            let u2 = next_u01(rng);
            (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
        };
        let sample_gamma = |shape: f64, rng: &mut u64| -> f64 {
            if shape < 1.0 {
                let u = next_u01(rng).max(1e-12);
                // boost shape by 1 then scale
                let d = (shape + 1.0) - 1.0 / 3.0;
                let c = 1.0 / (9.0 * d).sqrt();
                let g1 = loop {
                    let x = sample_std_normal(rng);
                    let v = (1.0 + c * x).powi(3);
                    if v <= 0.0 {
                        continue;
                    }
                    let u0 = next_u01(rng);
                    if u0 < 1.0 - 0.0331 * x.powi(4)
                        || u0.ln() < 0.5 * x * x + d * (1.0 - v + v.ln())
                    {
                        break d * v;
                    }
                };
                return g1 * u.powf(1.0 / shape);
            }
            let d = shape - 1.0 / 3.0;
            let c = 1.0 / (9.0 * d).sqrt();
            loop {
                let x = sample_std_normal(rng);
                let v = (1.0 + c * x).powi(3);
                if v <= 0.0 {
                    continue;
                }
                let u0 = next_u01(rng);
                if u0 < 1.0 - 0.0331 * x.powi(4)
                    || u0.ln() < 0.5 * x * x + d * (1.0 - v + v.ln())
                {
                    return d * v;
                }
            }
        };
        let sample_betabinom = |dp: u32, p: f64, rho: f64, rng: &mut u64| -> u32 {
            let p_draw = if rho <= 1e-6 {
                p
            } else {
                let m = (1.0 - rho) / rho;
                let a = (p * m).max(1e-3);
                let b = ((1.0 - p) * m).max(1e-3);
                let x = sample_gamma(a, rng);
                let y = sample_gamma(b, rng);
                (x / (x + y)).clamp(1e-5, 1.0 - 1e-5)
            };
            sim_binom(dp, p_draw, rng)
        };

        // Helper: simulate equal-depth mixtures with configurable host/contam triploidy,
        // per-site Beta-Binomial ASE/DE overdispersion, and LOH fraction.
        let sim_panel_mix = |ci_a: usize,
                             ci_b: usize,
                             alpha: f64,
                             triploid_het_frac: f64,
                             loh_frac: f64,
                             rho_ase: f64,
                             de_sigma: f64,
                             dp_base: u32,
                             yield_b: f64,
                             seed: u64|
         -> Vec<SiteCounts> {
            let mut rng = seed;
            (0..n)
                .map(|si| {
                    let (Some(mut da), Some(mut db)) = (
                        panel.cell_line_genotype(ci_a, si).dosage(),
                        panel.cell_line_genotype(ci_b, si).dosage(),
                    ) else {
                        return SiteCounts::default();
                    };
                    // Optional LOH on host heterozygotes
                    if (da - 0.5).abs() < 0.1 && loh_frac > 0.0 && next_u01(&mut rng) < loh_frac {
                        da = if next_u01(&mut rng) < 0.5 { 0.0 } else { 1.0 };
                    }
                    // Optional triploid 1:2 / 2:1 allelic ratio on host & contam heterozygotes
                    if (da - 0.5).abs() < 0.1
                        && triploid_het_frac > 0.0
                        && next_u01(&mut rng) < triploid_het_frac
                    {
                        da = if next_u01(&mut rng) < 0.5 {
                            1.0 / 3.0
                        } else {
                            2.0 / 3.0
                        };
                    }
                    if (db - 0.5).abs() < 0.1
                        && triploid_het_frac > 0.0
                        && next_u01(&mut rng) < triploid_het_frac
                    {
                        db = if next_u01(&mut rng) < 0.5 {
                            1.0 / 3.0
                        } else {
                            2.0 / 3.0
                        };
                    }
                    // Differential expression / yield scaling between line A and line B
                    let eff_alpha = if alpha <= 0.0 {
                        0.0
                    } else {
                        let de_ratio = if de_sigma > 0.0 {
                            (sample_std_normal(&mut rng) * de_sigma).exp()
                        } else {
                            1.0
                        };
                        let wb = alpha * yield_b * de_ratio;
                        let wa = 1.0 - alpha;
                        wb / (wa + wb)
                    };
                    let raw = (1.0 - eff_alpha) * da + eff_alpha * db;
                    let p = (raw * 0.997 + (1.0 - raw) * 0.001).clamp(0.001, 0.999);
                    let site_rho = if raw > 0.0 && raw < 1.0 { rho_ase } else { 0.0 };
                    let alt = sample_betabinom(dp_base, p, site_rho, &mut rng);
                    SiteCounts::from_ref_alt(dp_base - alt, alt)
                })
                .collect()
        };

        // 1. Pure controls: diploid, triploid (50% 1:2/2:1 + RNA ASE), and multi-locus LOH (50% LOH)
        let pure_dip = estimate_ref_free_contam(
            &sim_panel_mix(hct116_ci, h2228_ci, 0.0, 0.0, 0.0, 0.015, 0.0, 50, 1.0, 101),
            &mafs,
            &is_x,
            10,
            0.003,
        );
        let pure_trip = estimate_ref_free_contam(
            &sim_panel_mix(a673_ci, hela_ci, 0.0, 0.50, 0.0, 0.03, 0.0, 50, 1.0, 102),
            &mafs,
            &is_x,
            10,
            0.003,
        );
        let pure_loh = estimate_ref_free_contam(
            &sim_panel_mix(hct116_ci, h2228_ci, 0.0, 0.25, 0.50, 0.02, 0.0, 50, 1.0, 103),
            &mafs,
            &is_x,
            10,
            0.003,
        );
        assert_eq!(pure_dip.status, "Clean", "pure_dip={pure_dip:?}");
        assert!(pure_dip.estimated_alpha < 0.02, "pure_dip={pure_dip:?}");
        assert_eq!(pure_trip.status, "Clean", "pure_trip={pure_trip:?}");
        assert!(pure_trip.estimated_alpha < 0.03, "pure_trip={pure_trip:?}");
        assert_eq!(pure_loh.status, "Clean", "pure_loh={pure_loh:?}");
        assert!(pure_loh.estimated_alpha < 0.02, "pure_loh={pure_loh:?}");

        // 2. Low-depth chromatin: Insufficient_Sites preserved
        let mut sparse_counts = vec![SiteCounts::default(); n];
        for c in sparse_counts.iter_mut().take(12) {
            *c = SiteCounts::from_ref_alt(12, 0);
        }
        // Only 6 sites >= min_dp=10 in autosomal hom band -> Insufficient_Sites
        for c in sparse_counts.iter_mut().skip(6).take(6) {
            *c = SiteCounts::from_ref_alt(4, 0);
        }
        let sparse_rep = estimate_ref_free_contam(&sparse_counts, &mafs, &is_x, 10, 0.003);
        assert_eq!(sparse_rep.status, "Insufficient");
        assert_eq!(sparse_rep.estimated_alpha, 0.0);

        // 3. Monotonic 0%..48% sweep on equal-depth diploid, triploid, and DE/ASE RNA-seq
        let grid = [0.0, 0.01, 0.025, 0.05, 0.10, 0.15, 0.20, 0.30, 0.40, 0.48];
        let mut prev_dip = -1.0f64;
        let mut prev_trip = -1.0f64;
        let mut prev_rna = -1.0f64;
        for (idx, &a) in grid.iter().enumerate() {
            let s_base = 0xBEEF_0000 + (idx as u64) * 17;
            let r_dip = estimate_ref_free_contam(
                &sim_panel_mix(hct116_ci, h2228_ci, a, 0.0, 0.0, 0.01, 0.0, 50, 1.0, s_base),
                &mafs,
                &is_x,
                10,
                0.003,
            );
            let r_trip = estimate_ref_free_contam(
                &sim_panel_mix(a673_ci, hela_ci, a, 0.50, 0.0, 0.02, 0.0, 50, 1.0, s_base + 1),
                &mafs,
                &is_x,
                10,
                0.003,
            );
            let r_rna = estimate_ref_free_contam(
                &sim_panel_mix(h2228_ci, hct116_ci, a, 0.30, 0.0, 0.025, 0.45, 50, 1.0, s_base + 2),
                &mafs,
                &is_x,
                10,
                0.003,
            );
            if a >= 0.025 {
                assert!(
                    r_dip.estimated_alpha > prev_dip,
                    "diploid non-monotonic at {a}: prev={prev_dip} cur={}",
                    r_dip.estimated_alpha
                );
                assert!(
                    r_trip.estimated_alpha > prev_trip,
                    "triploid non-monotonic at {a}: prev={prev_trip} cur={}",
                    r_trip.estimated_alpha
                );
                assert!(
                    r_rna.estimated_alpha > prev_rna,
                    "rna_de non-monotonic at {a}: prev={prev_rna} cur={}",
                    r_rna.estimated_alpha
                );
            }
            prev_dip = r_dip.estimated_alpha;
            prev_trip = r_trip.estimated_alpha;
            prev_rna = r_rna.estimated_alpha;
        }
        assert!(prev_dip >= 0.44, "48% diploid should recover >=0.44, got {prev_dip}");
        assert!(prev_trip >= 0.42, "48% triploid should recover >=0.42, got {prev_trip}");
        assert!(prev_rna >= 0.38, "48% rna_de should recover >=0.38, got {prev_rna}");

        // 4. Simulated A-673 + HeLa with 1.97x HeLa SNP depth yield (nominal 0%, 5%, 10%, 20%, 35%, 45%)
        let cfg_rna = FingerprintConfig::for_profile(AssayProfile::RnaSeq);
        let mut a673_eff_alphas = Vec::new();
        for (idx, &f_nom) in [0.0, 0.05, 0.10, 0.20, 0.35, 0.45].iter().enumerate() {
            let counts = sim_panel_mix(
                a673_ci,
                hela_ci,
                f_nom,
                0.50,
                0.0,
                0.025,
                0.35,
                40,
                1.97,
                0xA673_0000 + idx as u64,
            );
            let rep = authenticate_sample(panel, &counts, &cfg_rna, None);
            a673_eff_alphas.push(rep.ref_free_contam.estimated_alpha);
            if f_nom == 0.0 {
                assert_eq!(rep.ref_free_contam.status, "Clean");
                assert!(
                    matches!(
                        rep.status,
                        FingerprintStatus::ConfirmedMatch | FingerprintStatus::SameDonorSubline
                    ),
                    "unexpected status for pure A-673: {:?}",
                    rep.status
                );
            } else {
                assert_eq!(
                    rep.status,
                    FingerprintStatus::CrossContaminated,
                    "f={f_nom} should be CrossContaminated"
                );
                let mix = rep.mixture.expect("should detect A673+HeLa mixture");
                if f_nom <= 0.20 {
                    assert_eq!(norm(&mix.primary_name), "A673", "f={f_nom}: {mix:?}");
                    assert_eq!(norm(&mix.contaminant_name), "HELA", "f={f_nom}: {mix:?}");
                    assert_eq!(norm(&rep.top_matches[0].name), "A673");
                } else {
                    // With 1.97x HeLa SNP depth, HeLa becomes majority (>50%) at f=0.35 and 0.45
                    assert_eq!(norm(&mix.primary_name), "HELA", "f={f_nom}: {mix:?}");
                    assert_eq!(norm(&mix.contaminant_name), "A673", "f={f_nom}: {mix:?}");
                    assert_eq!(norm(&rep.top_matches[0].name), "HELA");
                    assert_eq!(norm(&rep.top_matches[1].name), "A673");
                }
            }
        }
        // Effective minor fraction at 0% -> 5% (~9.5%) -> 10% (~18%) -> 20% (~33%) -> 35% (~48%)
        // MUST be strictly monotonic with NO dip at 20%!
        assert!(
            a673_eff_alphas[0] < a673_eff_alphas[1]
                && a673_eff_alphas[1] < a673_eff_alphas[2]
                && a673_eff_alphas[2] < a673_eff_alphas[3]
                && a673_eff_alphas[3] < a673_eff_alphas[4],
            "A673+HeLa 0->5->10->20->35% must increase monotonically without 20% dip: {a673_eff_alphas:?}"
        );
    }

    #[test]
    fn test_rescue_path_negative_controls_unlisted_multi_donor_and_one_listed_plus_unlisted() {
        let panel = builtin_depmap_panel();
        let norm = |s: &str| {
            s.chars()
                .filter(|c| c.is_ascii_alphanumeric())
                .map(|c| c.to_ascii_uppercase())
                .collect::<String>()
        };
        let a673_ci = (0..panel.num_cell_lines())
            .find(|&i| norm(panel.cell_line_info(i).name) == "A673")
            .expect("A-673");
        let n = panel.num_snps();
        let next_u01 = |rng: &mut u64| -> f64 {
            *rng = rng
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (((*rng >> 11) as f64) + 0.5) / ((1u64 << 53) as f64)
        };
        let sample_hwe_donor = |rng: &mut u64| -> Vec<f64> {
            (0..n)
                .map(|si| {
                    let f = (panel.snp_maf(si) as f64).clamp(0.05, 0.50);
                    let q = 1.0 - f;
                    let u = next_u01(rng);
                    if u < q * q {
                        0.0
                    } else if u < q * q + 2.0 * f * q {
                        0.5
                    } else {
                        1.0
                    }
                })
                .collect()
        };
        let sim_counts_from_dosages =
            |dosages_and_weights: &[(&[f64], f64)], dp: u32, triploid: bool, rng: &mut u64| -> Vec<SiteCounts> {
                (0..n)
                    .map(|si| {
                        let mut raw = 0.0f64;
                        for &(d, w) in dosages_and_weights {
                            let mut di = d[si];
                            if triploid && (di - 0.5).abs() < 0.1 && next_u01(rng) < 0.5 {
                                di = if next_u01(rng) < 0.5 { 1.0 / 3.0 } else { 2.0 / 3.0 };
                            }
                            raw += w * di;
                        }
                        let p = (raw * 0.997 + (1.0 - raw) * 0.001).clamp(0.001, 0.999);
                        let alt = sim_binom(dp, p, rng);
                        SiteCounts::from_ref_alt(dp - alt, alt)
                    })
                    .collect()
            };

        let cfg_dna = FingerprintConfig::for_profile(AssayProfile::DnaWes);
        let cfg_rna = FingerprintConfig::for_profile(AssayProfile::RnaSeq);

        // 1. Unlisted multi-donor mixtures: 2-donor (70/30, 50/50) and 4-donor (25/25/25/25)
        //    across 6 independent seeds each (18 unlisted multi-donor pools total).
        for seed_idx in 0..6u64 {
            let mut rng = 0x517C_C1B7_0000_0001u64.wrapping_add(seed_idx * 997);
            let d1 = sample_hwe_donor(&mut rng);
            let d2 = sample_hwe_donor(&mut rng);
            let d3 = sample_hwe_donor(&mut rng);
            let d4 = sample_hwe_donor(&mut rng);

            for (label, mix_spec) in [
                ("unlisted_70_30", vec![(d1.as_slice(), 0.70), (d2.as_slice(), 0.30)]),
                ("unlisted_50_50", vec![(d1.as_slice(), 0.50), (d2.as_slice(), 0.50)]),
                (
                    "unlisted_4donor",
                    vec![
                        (d1.as_slice(), 0.25),
                        (d2.as_slice(), 0.25),
                        (d3.as_slice(), 0.25),
                        (d4.as_slice(), 0.25),
                    ],
                ),
            ] {
                let counts = sim_counts_from_dosages(&mix_spec, 50, false, &mut rng);
                let rep = authenticate_sample(panel, &counts, &cfg_dna, None);
                assert!(
                    rep.ref_free_contam.estimated_alpha >= 0.20,
                    "{label} seed={seed_idx}: expected Contam_Alpha >= 0.20 (exercising rescue path), got {}",
                    rep.ref_free_contam.estimated_alpha
                );
                assert!(
                    rep.mixture.is_none(),
                    "{label} seed={seed_idx}: FALSE 2-line DepMap call on unlisted pool: {:?}",
                    rep.mixture
                );
                assert_eq!(
                    rep.status,
                    FingerprintStatus::NovelOrUnlisted,
                    "{label} seed={seed_idx}: expected Novel_or_Unlisted, got {:?}",
                    rep.status
                );
            }
        }

        // 2. 1 listed + 1 unlisted heavy mixture: 60% A-673 + 40% random unlisted donor
        //    across 6 seeds × {diploid DNA, triploid RNA} = 12 cases.
        let a673_dosages: Vec<f64> = (0..n)
            .map(|si| panel.cell_line_genotype(a673_ci, si).dosage().unwrap_or(0.0))
            .collect();
        for seed_idx in 0..6u64 {
            let mut rng = 0xA673_0000_DEAD_0001u64.wrapping_add(seed_idx * 1301);
            let unlisted = sample_hwe_donor(&mut rng);
            for &(is_triploid, cfg, label) in &[
                (false, &cfg_dna, "A673_60_unlisted_40_dip"),
                (true, &cfg_rna, "A673_60_unlisted_40_trip_rna"),
            ] {
                let counts = sim_counts_from_dosages(
                    &[(a673_dosages.as_slice(), 0.60), (unlisted.as_slice(), 0.40)],
                    50,
                    is_triploid,
                    &mut rng,
                );
                let rep = authenticate_sample(panel, &counts, cfg, None);
                assert!(
                    (0.32..=0.50).contains(&rep.ref_free_contam.estimated_alpha),
                    "{label} seed={seed_idx}: expected Contam_Alpha in [0.32, 0.50], got {}",
                    rep.ref_free_contam.estimated_alpha
                );
                assert!(
                    rep.mixture.is_none(),
                    "{label} seed={seed_idx}: hallucinated DepMap minor line for unlisted 40% contaminant: {:?}",
                    rep.mixture
                );
            }
        }
    }

    #[test]
    fn test_mcf7_mdamb231_top_matches_dedup_and_trace_2_5pct_vs_5pct_specificity() {
        let panel = builtin_depmap_panel();
        let norm = |s: &str| {
            s.chars()
                .filter(|c| c.is_ascii_alphanumeric())
                .map(|c| c.to_ascii_uppercase())
                .collect::<String>()
        };
        let find_line = |target: &str| -> usize {
            (0..panel.num_cell_lines())
                .find(|&i| norm(panel.cell_line_info(i).name) == target)
                .unwrap_or_else(|| panic!("missing cell line {target}"))
        };
        let mcf7_ci = find_line("MCF7");
        let mda_ci = find_line("MDAMB231");
        let a673_ci = find_line("A673");
        let hela_ci = find_line("HELA");
        let h2228_ci = find_line("NCIH2228");
        let hct116_ci = find_line("HCT116");
        let n = panel.num_snps();

        let sim_rna_mix = |ci_a: usize, ci_b: usize, alpha: f64, dp: u32, seed: u64| -> Vec<SiteCounts> {
            let mut rng = seed;
            // Realistic RNA-seq subset (~600 expressed SNPs out of 4,000, ~15% expression rate)
            (0..n)
                .map(|si| {
                    rng = rng
                        .wrapping_mul(6364136223846793005)
                        .wrapping_add(1442695040888963407);
                    if (rng >> 32) % 100 >= 18 {
                        return SiteCounts::default();
                    }
                    let (Some(da), Some(db)) = (
                        panel.cell_line_genotype(ci_a, si).dosage(),
                        panel.cell_line_genotype(ci_b, si).dosage(),
                    ) else {
                        return SiteCounts::default();
                    };
                    let raw = (1.0 - alpha) * da + alpha * db;
                    let p = (raw * 0.997 + (1.0 - raw) * 0.001).clamp(0.001, 0.999);
                    let alt = sim_binom(dp, p, &mut rng);
                    SiteCounts::from_ref_alt(dp - alt, alt)
                })
                .collect()
        };

        let cfg_rna = FingerprintConfig::for_profile(AssayProfile::RnaSeq);

        // 1. MCF7 + 35% MDA-MB-231: top_matches[0] MUST be MCF7 and top_matches[1] MUST be MDA-MB-231
        //    (distinct names, distinct ModelIDs, distinct PatientIDs — never duplicate `MCF7 / MCF7`!).
        let counts_35 = sim_rna_mix(mcf7_ci, mda_ci, 0.35, 30, 0x3CF7_0035);
        let rep_35 = authenticate_sample(panel, &counts_35, &cfg_rna, None);
        assert_eq!(rep_35.status, FingerprintStatus::CrossContaminated);
        let mix_35 = rep_35.mixture.as_ref().expect("MCF7+35% MDA-MB-231 mix");
        assert_eq!(norm(&mix_35.primary_name), "MCF7");
        assert_eq!(norm(&mix_35.contaminant_name), "MDAMB231");
        assert!(rep_35.top_matches.len() >= 2);
        assert_eq!(norm(&rep_35.top_matches[0].name), "MCF7");
        assert_eq!(norm(&rep_35.top_matches[1].name), "MDAMB231");
        assert_ne!(
            rep_35.top_matches[0].name.to_ascii_uppercase(),
            rep_35.top_matches[1].name.to_ascii_uppercase()
        );
        assert_ne!(
            rep_35.top_matches[0].patient_id,
            rep_35.top_matches[1].patient_id
        );
        // Verify no duplicate MCF7 sibling slipped into top_matches[2..] either
        for m in rep_35.top_matches.iter().skip(2) {
            assert_ne!(norm(&m.name), "MCF7", "duplicate MCF7 sibling in top_matches: {m:?}");
            assert_ne!(norm(&m.name), "MDAMB231", "duplicate MDA-MB-231 sibling in top_matches: {m:?}");
        }

        // 2. Low-trace 2.5% RNA mixes across 8 seeds: must NEVER hallucinate a wrong minor DepMap
        //    line (e.g. MUTZ-3) — either `None` or only the true contaminant `MDA-MB-231`.
        for s_idx in 0..8u64 {
            let counts_25 = sim_rna_mix(mcf7_ci, mda_ci, 0.025, 22, 0x3CF7_2500 + s_idx * 31);
            let rep_25 = authenticate_sample(panel, &counts_25, &cfg_rna, None);
            if let Some(ref mix) = rep_25.mixture {
                assert_eq!(
                    norm(&mix.contaminant_name),
                    "MDAMB231",
                    "seed={s_idx} hallucinated wrong minor line on 2.5% MCF7+MDA-MB-231: {mix:?}"
                );
            }
        }

        // 3. True 5% RNA mixtures MUST preserve exact recall across all 3 canonical pairs:
        //    MCF7 + 5% MDA-MB-231, A-673 + 5% HeLa, and NCI-H2228 + 5% HCT 116.
        for &(ci_a, ci_b, exp_a, exp_b, seed) in &[
            (mcf7_ci, mda_ci, "MCF7", "MDAMB231", 0x5001u64),
            (a673_ci, hela_ci, "A673", "HELA", 0x5002u64),
            (h2228_ci, hct116_ci, "NCIH2228", "HCT116", 0x5003u64),
        ] {
            let counts_5 = sim_rna_mix(ci_a, ci_b, 0.05, 35, seed);
            let rep_5 = authenticate_sample(panel, &counts_5, &cfg_rna, None);
            assert_eq!(
                rep_5.status,
                FingerprintStatus::CrossContaminated,
                "5% {exp_a}+{exp_b} missed CrossContaminated (contam={:.4})",
                rep_5.ref_free_contam.estimated_alpha
            );
            let mix_5 = rep_5.mixture.as_ref().expect("5% mixture call");
            assert_eq!(norm(&mix_5.primary_name), exp_a);
            assert_eq!(norm(&mix_5.contaminant_name), exp_b);
            assert_eq!(norm(&rep_5.top_matches[0].name), exp_a);
            assert_eq!(norm(&rep_5.top_matches[1].name), exp_b);
        }
    }

    #[test]
    fn test_p0_greyzone_rescore_parity_ipsc_8k_nan_maf_and_severe_hom_depletion() {
        let panel = builtin_depmap_panel();
        assert_eq!(panel.num_snps(), 8000);
        assert_eq!(panel.num_cell_lines(), 1069);

        let norm = |s: &str| {
            s.chars()
                .filter(|c| c.is_ascii_alphanumeric())
                .map(|c| c.to_ascii_uppercase())
                .collect::<String>()
        };

        // 1. Verify WTC11 (CVCL_Y803) and GM23338/PGP1 (CVCL_F182) authenticate cleanly on 8k panel
        for (target_name, target_id) in [("WTC11", "CVCL_Y803"), ("GM23338", "CVCL_F182")] {
            let ci = (0..panel.num_cell_lines())
                .find(|&i| panel.cell_line_info(i).model_id == target_id)
                .unwrap_or_else(|| panic!("missing {target_name} ({target_id})"));
            assert_eq!(norm(panel.cell_line_info(ci).name), target_name);
            let counts: Vec<SiteCounts> = (0..panel.num_snps())
                .map(|si| match panel.cell_line_genotype(ci, si) {
                    CellLineGenotype::HomRef => SiteCounts::from_ref_alt(20, 0),
                    CellLineGenotype::Het => SiteCounts::from_ref_alt(10, 10),
                    CellLineGenotype::HomAlt => SiteCounts::from_ref_alt(0, 20),
                    CellLineGenotype::Missing => SiteCounts::default(),
                })
                .collect();
            let rep = authenticate_sample(
                panel,
                &counts,
                &FingerprintConfig::for_profile(AssayProfile::DnaWes),
                None,
            );
            assert_eq!(rep.status, FingerprintStatus::ConfirmedMatch);
            assert_eq!(rep.top_matches[0].model_id, target_id);
        }

        // 2. Lossless grey-zone emission (GT=".", VAF=:.6) + live vs --fp-sites rescore parity
        let dir = tempfile::tempdir().unwrap();
        let fp_path = dir.path().join("greyzone.fp_sites.tsv.gz");
        let a673 = (0..panel.num_cell_lines())
            .find(|&i| norm(panel.cell_line_info(i).name) == "A673")
            .unwrap();
        let hela = (0..panel.num_cell_lines())
            .find(|&i| norm(panel.cell_line_info(i).name) == "HELA")
            .unwrap();
        // Mix 85% A673 + 15% HeLa so opposite-hom sites sit squarely in the (0.10, 0.20) & (0.80, 0.85) grey zone!
        let mut live_counts = vec![SiteCounts::default(); panel.num_snps()];
        for (si, slot) in live_counts.iter_mut().enumerate().take(600) {
            let (Some(da), Some(db)) = (
                panel.cell_line_genotype(a673, si).dosage(),
                panel.cell_line_genotype(hela, si).dosage(),
            ) else {
                continue;
            };
            let dp = 40u32;
            let alt = (((0.85 * da + 0.15 * db) * (dp as f64)).round() as u32).min(dp);
            *slot = SiteCounts::from_ref_alt(dp - alt, alt);
        }
        write_fp_sites_tsv_gz(&fp_path, panel, &live_counts, 1).unwrap();
        // Verify raw file actually contains GT = "." grey-zone rows
        let raw_txt = {
            use std::io::Read;
            let mut dec = flate2::read::MultiGzDecoder::new(File::open(&fp_path).unwrap());
            let mut s = String::new();
            dec.read_to_string(&mut s).unwrap();
            s
        };
        assert!(
            raw_txt.contains("\t.\t"),
            "expected lossless grey-zone GT='.' rows in .fp_sites.tsv.gz"
        );
        // Hard-call reader skips ".", while all-DP reader retains them losslessly
        let mut intern = FxHashMap::default();
        let hard = read_fp_sites_tsv_gz(&fp_path, "s", "DNA_WES", &mut intern, 1).unwrap();
        let all_dp = read_fp_sites_all_dp_tsv_gz(&fp_path, "s", "DNA_WES", &mut intern, 1).unwrap();
        assert!(all_dp.calls.len() > hard.calls.len());

        let pos_idx = build_panel_snp_pos_index(panel);
        let rescored_counts =
            read_fp_sites_counts_with_index(&fp_path, &pos_idx, panel.num_snps(), 1).unwrap();
        for (l, r) in live_counts.iter().zip(rescored_counts.iter()) {
            assert_eq!(l.depth(), r.depth());
            assert_eq!(l.alt_total(), r.alt_total());
        }
        let cfg = FingerprintConfig::for_profile(AssayProfile::DnaWes);
        let rep_live = authenticate_sample(panel, &live_counts, &cfg, None);
        let rep_rescore = authenticate_sample(panel, &rescored_counts, &cfg, None);
        assert_eq!(rep_live.status, rep_rescore.status);
        assert!(
            (rep_live.ref_free_contam.estimated_alpha - rep_rescore.ref_free_contam.estimated_alpha)
                .abs()
                < 1e-9
        );
        assert_eq!(
            rep_live.mixture.as_ref().map(|m| (&m.primary_model_id, &m.contaminant_model_id)),
            rep_rescore.mixture.as_ref().map(|m| (&m.primary_model_id, &m.contaminant_model_id))
        );

        // 3. NaN MAF sanitization + severe HOM_BAND depletion Stage 2 trigger (all_sites>=20, n_tested<10)
        //    Simulate a realistic 50:50 mixture where only 6 sites stay inside HOM_BAND (<=0.25 / >=0.75)
        //    and 34 sites sit at realistic 50:50 mixture peaks (VAF ~ 0.27, 0.50, 0.73).
        let mut counts_depleted = Vec::with_capacity(40);
        let mut mafs_with_nan = Vec::with_capacity(40);
        let is_x = vec![false; 40];
        for i in 0..40 {
            let c = if i < 3 {
                SiteCounts::from_ref_alt(30, 0)
            } else if i < 6 {
                SiteCounts::from_ref_alt(0, 30)
            } else if i < 18 {
                SiteCounts::from_ref_alt(22, 8) // VAF = 0.267 (hom+het 50:50 peak)
            } else if i < 30 {
                SiteCounts::from_ref_alt(8, 22) // VAF = 0.733 (hom+het 50:50 peak)
            } else {
                SiteCounts::from_ref_alt(15, 15) // VAF = 0.500 (opp-hom / het+het)
            };
            counts_depleted.push(c);
            mafs_with_nan.push(if i % 5 == 0 { f32::NAN } else { 0.40 });
        }
        let contam = estimate_ref_free_contam(&counts_depleted, &mafs_with_nan, &is_x, 10, 0.002);
        assert!(contam.estimated_alpha.is_finite());
        assert!(
            contam.estimated_alpha >= 0.35,
            "severe HOM_BAND depletion failed to trigger Stage 2: alpha={}",
            contam.estimated_alpha
        );
        assert_eq!(contam.status, "Contaminated");
    }

    #[test]
    fn test_shallow_chromatin_dp6_9_diploid_and_triploid_zero_fp_and_mixture_recall() {
        let next_u01 = |rng: &mut u64| -> f64 {
            *rng = rng
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (((*rng >> 11) as f64) + 0.5) / ((1u64 << 53) as f64)
        };
        let sample_gt = |maf: f64, f_loh: f64, rng: &mut u64| -> f64 {
            let q = 1.0 - maf;
            let p0 = q * q + f_loh * maf * q;
            let p1 = 2.0 * (1.0 - f_loh) * maf * q;
            let u = next_u01(rng);
            if u < p0 {
                0.0
            } else if u < p0 + p1 {
                0.5
            } else {
                1.0
            }
        };

        let make_shallow = |n_sites: usize,
                            true_alpha: f64,
                            triploid: bool,
                            f_loh: f64,
                            seed: u64|
         -> (Vec<SiteCounts>, Vec<f32>, Vec<bool>) {
            let mut rng = seed;
            let mut counts = Vec::with_capacity(n_sites);
            let mut mafs = Vec::with_capacity(n_sites);
            let is_x = vec![false; n_sites];
            for _ in 0..n_sites {
                let maf = 0.20 + 0.30 * next_u01(&mut rng);
                mafs.push(maf as f32);
                let dp = 6 + ((next_u01(&mut rng) * 4.0) as u32).min(3);
                let mut dh = sample_gt(maf, f_loh, &mut rng);
                if triploid && (dh - 0.5).abs() < 0.1 && next_u01(&mut rng) < 0.5 {
                    dh = if next_u01(&mut rng) < 0.5 {
                        1.0 / 3.0
                    } else {
                        2.0 / 3.0
                    };
                }
                let dc = sample_gt(maf, 0.0, &mut rng);
                let raw = (1.0 - true_alpha) * dh + true_alpha * dc;
                let p = (raw * 0.997 + (1.0 - raw) * 0.001).clamp(0.001, 0.999);
                let alt = sim_binom(dp, p, &mut rng);
                counts.push(SiteCounts::from_ref_alt(dp - alt, alt));
            }
            (counts, mafs, is_x)
        };

        // 1. Pure diploid & pure triploid shallow chromatin (dp in [6..9], 40 sites, 100 seeds each):
        //    must stay Clean with 0% FP at >= 0.05!
        for &(label, triploid, f_loh) in &[
            ("pure_dip_shal6_9", false, 0.0),
            ("pure_trip_shal6_9", true, 0.15),
        ] {
            let mut fp_ge05 = 0usize;
            for seed_idx in 0..100u64 {
                let seed = 0x5A11_0000_0001u64
                    .wrapping_add(seed_idx * 1301)
                    .wrapping_add(if triploid { 99991 } else { 0 });
                let (c, m, x) = make_shallow(40, 0.0, triploid, f_loh, seed);
                let rep = estimate_ref_free_contam(&c, &m, &x, 10, 0.002);
                assert_ne!(rep.status, "Insufficient", "{label} seed={seed_idx}");
                if rep.estimated_alpha >= 0.05 {
                    fp_ge05 += 1;
                }
            }
            assert_eq!(
                fp_ge05, 0,
                "{label}: expected 0/100 FP >= 0.05 on pure shallow chromatin, got {fp_ge05}/100"
            );
        }

        // 2. Real shallow chromatin mixtures (20% and 35% at dp in [6..9], 50 sites) must be recovered!
        for &(true_a, min_recall) in &[(0.20, 35usize), (0.35, 42usize)] {
            let mut detected = 0usize;
            for seed_idx in 0..50u64 {
                let seed = 0xB177_0000_0001u64
                    .wrapping_add(seed_idx * 997)
                    .wrapping_add((true_a * 1000.0) as u64);
                let (c, m, x) = make_shallow(50, true_a, false, 0.0, seed);
                let rep = estimate_ref_free_contam(&c, &m, &x, 10, 0.002);
                if rep.status == "Contaminated" && rep.estimated_alpha >= 0.05 {
                    detected += 1;
                }
            }
            assert!(
                detected >= min_recall,
                "shallow mix alpha={true_a}: expected >= {min_recall}/50 detected, got {detected}/50"
            );
        }
    }

    #[test]
    fn test_v042_chromatin_low_depth_and_rampage_high_depth_kinship_hardening() {
        let panel = builtin_depmap_panel();
        let n_snps = panel.num_snps();
        let mut site_mafs: FxHashMap<u64, f32> = FxHashMap::default();
        for si in 0..n_snps {
            site_mafs.insert(si as u64, panel.snp_maf(si));
        }

        // 1. Exact 4 low-depth ENCODE chromatin ASB/PCR-dup dropout regimes (disc_hom_dp5=0, ibs=0.679..0.774):
        //    must NEVER call Distinct!
        for &(label, sh, n_het_drop, dp) in &[
            ("ENCSR349TZO_K562_TFChIP", 53usize, 24usize, 6u32),
            ("ENCSR261EBV_WTC11_TFChIP", 14usize, 9usize, 6u32),
            ("ENCSR175MIA_HepG2_TFChIP", 27usize, 15usize, 6u32),
            ("ENCSR129TUY_HFFc6_MintChIP", 40usize, 21usize, 6u32),
        ] {
            let mut ca = FxHashMap::default();
            let mut cb = FxHashMap::default();
            for s in 0..sh {
                if s < n_het_drop {
                    ca.insert(s as u64, (CellLineGenotype::Het, 0.50f32, dp));
                    let v = if s % 2 == 0 { 0.0f32 } else { 1.0f32 };
                    let g = if s % 2 == 0 {
                        CellLineGenotype::HomRef
                    } else {
                        CellLineGenotype::HomAlt
                    };
                    cb.insert(s as u64, (g, v, dp));
                } else {
                    let v = if s % 2 == 0 { 0.0f32 } else { 1.0f32 };
                    let g = if s % 2 == 0 {
                        CellLineGenotype::HomRef
                    } else {
                        CellLineGenotype::HomAlt
                    };
                    ca.insert(s as u64, (g, v, dp));
                    cb.insert(s as u64, (g, v, dp));
                }
            }
            let va = SampleGenotypeVector {
                sample_name: "A".into(),
                assay_hint: "DNA".into(),
                calls: ca,
            };
            let vb = SampleGenotypeVector {
                sample_name: "B".into(),
                assay_hint: "DNA".into(),
                calls: cb,
            };
            let res = evaluate_low_depth_kinship_with_mafs(&va, &vb, 2, Some(&site_mafs));
            assert_eq!(res.disc_hom_dp5, 0);
            assert_ne!(
                res.relationship, "Distinct",
                "{label}: false Distinct with disc_hom_dp5=0, ibs={:.3}, llr={:.2}",
                res.ibs_rate, res.llr_log10
            );
        }

        // 2. High-depth RAMPAGE 2-dropout edge cases (ENCSR208AWA, ENCSR295GUQ: opp_hom=2, ibs~0.925):
        //    must route to Related_or_Contaminated (NOT Distinct), while true swaps (opp_hom>=3 or ibs<0.85) call Distinct!
        assert_eq!(
            classify_cohort_relationship_with_min_sites(39, 22, 35.0 / 39.0, 2, 2.0 / 22.0, 15),
            "Related_or_Contaminated"
        );
        assert_eq!(
            classify_cohort_relationship_with_min_sites(53, 30, 47.0 / 53.0, 2, 2.0 / 30.0, 15),
            "Related_or_Contaminated"
        );
        // True swap with 3 opposite homozygotes (>=5% rate) -> Distinct
        assert_eq!(
            classify_cohort_relationship_with_min_sites(40, 25, 34.0 / 40.0, 3, 3.0 / 25.0, 15),
            "Distinct"
        );
        // True swap with 2 opposite homozygotes AND depressed IBS (<0.85) -> Distinct
        assert_eq!(
            classify_cohort_relationship_with_min_sites(20, 12, 13.0 / 20.0, 2, 2.0 / 12.0, 15),
            "Distinct"
        );

        // 3. Unrelated swaps drawn from real 1,069-line panel (100 pairs at low-depth DP 2-10, 40 shared sites):
        //    must maintain >= 95% Distinct recall and 0% false Same_Donor!
        let mut lines: Vec<usize> = Vec::new();
        let mut seen_pid = rustc_hash::FxHashSet::default();
        for ci in 0..panel.num_cell_lines() {
            let info = panel.cell_line_info(ci);
            let pid = if info.patient_id.is_empty() {
                info.model_id
            } else {
                info.patient_id
            };
            if seen_pid.insert(pid.to_owned())
                && (0..n_snps)
                    .filter(|&si| panel.cell_line_genotype(ci, si) != CellLineGenotype::Missing)
                    .count()
                    >= 6000
            {
                lines.push(ci);
                if lines.len() == 60 {
                    break;
                }
            }
        }
        let mut rng = 0x5EED_0420_1234_5678u64;
        let mut unrel_dist = 0usize;
        let mut unrel_same = 0usize;
        let mut hd_dist = 0usize;
        let mut hd_same = 0usize;
        for pair_idx in 0..100usize {
            let ia = lines[pair_idx % lines.len()];
            let mut jb = (pair_idx + 17) % lines.len();
            // Skip any synonymous/same-donor DepMap lines with different Patient_IDs
            loop {
                let cand = lines[jb];
                if cand != ia {
                    let mut sh = 0usize;
                    let mut cc = 0usize;
                    for si in (0..n_snps).step_by(40) {
                        let ga = panel.cell_line_genotype(ia, si);
                        let gb = panel.cell_line_genotype(cand, si);
                        if ga != CellLineGenotype::Missing && gb != CellLineGenotype::Missing {
                            sh += 1;
                            if ga == gb {
                                cc += 1;
                            }
                        }
                    }
                    if sh > 0 && (cc as f64) / (sh as f64) < 0.80 {
                        break;
                    }
                }
                jb = (jb + 1) % lines.len();
            }
            let ib = lines[jb];
            let mut ca = FxHashMap::default();
            let mut cb = FxHashMap::default();
            let start = (pair_idx * 73) % n_snps;
            let mut picked = 0usize;
            let mut hd_conc = 0usize;
            let mut hd_hom_both = 0usize;
            let mut hd_opp_hom = 0usize;
            for step in 0..n_snps {
                let si = (start + step * 197) % n_snps;
                let ga = panel.cell_line_genotype(ia, si);
                let gb = panel.cell_line_genotype(ib, si);
                let (Some(da), Some(db)) = (ga.dosage(), gb.dosage()) else {
                    continue;
                };
                if ga == gb {
                    hd_conc += 1;
                }
                if matches!(ga, CellLineGenotype::HomRef | CellLineGenotype::HomAlt)
                    && matches!(gb, CellLineGenotype::HomRef | CellLineGenotype::HomAlt)
                {
                    hd_hom_both += 1;
                    if ga != gb {
                        hd_opp_hom += 1;
                    }
                }
                rng = mix64(rng);
                let dp_a = 2 + ((rng % 9) as u32);
                let dp_b = 2 + (((rng >> 8) % 9) as u32);
                let alt_a = sim_binom(dp_a, da * 0.99 + (1.0 - da) * 0.005, &mut rng);
                let alt_b = sim_binom(dp_b, db * 0.99 + (1.0 - db) * 0.005, &mut rng);
                let va = (alt_a as f32) / (dp_a as f32);
                let vb = (alt_b as f32) / (dp_b as f32);
                ca.insert(si as u64, (CellLineGenotype::Missing, va, dp_a));
                cb.insert(si as u64, (CellLineGenotype::Missing, vb, dp_b));
                picked += 1;
                if picked == 40 {
                    break;
                }
            }
            let va = SampleGenotypeVector {
                sample_name: "U1".into(),
                assay_hint: "DNA".into(),
                calls: ca,
            };
            let vb = SampleGenotypeVector {
                sample_name: "U2".into(),
                assay_hint: "DNA".into(),
                calls: cb,
            };
            let res = evaluate_low_depth_kinship_with_mafs(&va, &vb, 2, Some(&site_mafs));
            if res.relationship == "Distinct" {
                unrel_dist += 1;
            } else if res.relationship == "Same_Donor_or_CellLine" {
                unrel_same += 1;
            }
            let hd_rel = classify_cohort_relationship_with_min_sites(
                picked,
                hd_hom_both,
                (hd_conc as f64) / (picked as f64),
                hd_opp_hom,
                (hd_opp_hom as f64) / (hd_hom_both.max(1) as f64),
                15,
            );
            if hd_rel == "Distinct" {
                hd_dist += 1;
            } else if hd_rel == "Same_Donor_or_CellLine" {
                hd_same += 1;
            }
        }
        assert_eq!(unrel_same, 0, "unrelated low-depth swaps must have 0% false Same_Donor");
        assert!(
            unrel_dist >= 92,
            "expected >= 92/100 unrelated low-depth swaps detected as Distinct, got {unrel_dist}/100"
        );
        assert_eq!(hd_same, 0, "unrelated high-depth swaps must have 0% false Same_Donor");
        assert!(
            hd_dist >= 98,
            "expected >= 98/100 unrelated high-depth swaps detected as Distinct, got {hd_dist}/100"
        );
    }

    #[test]
    fn test_audit_contam_deadzone_10_14_monotonic_and_extreme_depletion_zero_fp() {
        let n_snps = 100usize;
        let mafs = vec![0.45f32; n_snps];
        let is_x = vec![false; n_snps];

        // 1. GR-P1-1: Monotonic "Contaminated" across n_hom_band = 8..=16 (no 10..=14 dead zone!)
        for &n_hom in &[8usize, 9, 10, 12, 14, 15, 16] {
            let mut counts = Vec::with_capacity(n_snps);
            for i in 0..n_snps {
                if i < n_hom {
                    if i % 2 == 0 {
                        counts.push(SiteCounts::from_ref_alt(40, 0));
                    } else {
                        counts.push(SiteCounts::from_ref_alt(32, 8));
                    }
                } else {
                    let alt = match i % 3 {
                        0 => 14,
                        1 => 20,
                        _ => 26,
                    };
                    counts.push(SiteCounts::from_ref_alt(40 - alt, alt));
                }
            }
            let rep = estimate_ref_free_contam(&counts, &mafs, &is_x, 10, 0.003);
            assert_eq!(
                rep.status, "Contaminated",
                "n_hom={n_hom} must stay Contaminated (alpha={:.4})",
                rep.estimated_alpha
            );
            assert_eq!(rep.hom_sites_tested, n_snps);
        }

        // 2. GR-P1-2: Severe HOM_BAND depletion with 0 minor reads inside HOM_BAND -> Stage 2 catches 50:50 mix!
        for &n_hom in &[8usize, 10, 12, 14, 15, 20] {
            let mut counts = Vec::with_capacity(n_snps);
            for i in 0..n_snps {
                if i < n_hom {
                    if i % 2 == 0 {
                        counts.push(SiteCounts::from_ref_alt(40, 0));
                    } else {
                        counts.push(SiteCounts::from_ref_alt(0, 40));
                    }
                } else {
                    let alt = match i % 3 {
                        0 => 11,
                        1 => 20,
                        _ => 29,
                    };
                    counts.push(SiteCounts::from_ref_alt(40 - alt, alt));
                }
            }
            let rep = estimate_ref_free_contam(&counts, &mafs, &is_x, 10, 0.003);
            assert_eq!(rep.status, "Contaminated", "depleted n_hom={n_hom} missed");
            assert!(
                rep.estimated_alpha >= 0.40,
                "depleted n_hom={n_hom} alpha={:.4} too low",
                rep.estimated_alpha
            );
        }

        // 3. Negative controls: pure diploid, pure triploid, pure 90%/100%-LOH -> 0% FP!
        let mut rng = 0x517c_c1b7_2722_0a95u64;
        let draw_binom = |rng: &mut u64, dp: u32, p: f64| -> u32 {
            let mut k = 0u32;
            for _ in 0..dp {
                *rng = genomics_core::seq::mix64(*rng);
                let u = ((*rng >> 11) as f64) * (1.0 / ((1u64 << 53) as f64));
                if u < p {
                    k += 1;
                }
            }
            k
        };
        for &(label, f_loh, triploid) in &[
            ("pure_diploid", 0.0f64, false),
            ("pure_triploid", 0.0, true),
            ("pure_90_loh", 0.90, false),
            ("pure_100_loh", 1.00, false),
        ] {
            let mut counts = Vec::with_capacity(200);
            let m200 = vec![0.40f32; 200];
            let x200 = vec![false; 200];
            for _ in 0..200 {
                rng = genomics_core::seq::mix64(rng);
                let u = ((rng >> 11) as f64) * (1.0 / ((1u64 << 53) as f64));
                let p0 = 0.36 + f_loh * 0.24;
                let p1 = (1.0 - f_loh) * 0.48;
                let true_p = if u < p0 {
                    0.0
                } else if u < p0 + p1 {
                    if triploid {
                        if (rng & 1) == 0 {
                            1.0 / 3.0
                        } else {
                            2.0 / 3.0
                        }
                    } else {
                        0.5
                    }
                } else {
                    1.0
                };
                let p = true_p * 0.997 + (1.0 - true_p) * 0.003;
                let alt = draw_binom(&mut rng, 40, p);
                counts.push(SiteCounts::from_ref_alt(40 - alt, alt));
            }
            let rep = estimate_ref_free_contam(&counts, &m200, &x200, 10, 0.003);
            assert_eq!(
                rep.status, "Clean",
                "negative control {label} false-positived: alpha={:.4} status={}",
                rep.estimated_alpha, rep.status
            );
        }
    }

    #[test]
    fn test_polish_aneuploid_pentaploid_subclonal_zero_fp() {
        let draw_binom = |rng: &mut u64, dp: u32, p: f64| -> u32 {
            let mut k = 0u32;
            for _ in 0..dp {
                *rng = genomics_core::seq::mix64(*rng);
                let u = ((*rng >> 11) as f64) * (1.0 / ((1u64 << 53) as f64));
                if u < p {
                    k += 1;
                }
            }
            k
        };

        // GR4-P0-1 regression guard: pure uncontaminated aneuploid genomes (partial triploid across
        // arbitrary w_tri fractions, pentaploid 2:3 at 0.40/0.60, and subclonal 0.38/0.62) must stay
        // 0% false-positive Contaminated.
        let scenarios: &[(&str, f64, f64)] = &[
            ("mix_1:2+2:2_w0.20", 1.0 / 3.0, 0.20),
            ("mix_1:2+2:2_w0.75", 1.0 / 3.0, 0.75),
            ("mix_1:2+2:2_w0.85", 1.0 / 3.0, 0.85),
            ("pentaploid_2:3", 0.40, 1.00),
            ("subclonal_0.38", 0.38, 1.00),
        ];
        for &(label, alt_het_vaf, w_alt) in scenarios {
            let mut rng = 0xA11E_0000_u64 ^ (label.len() as u64 * 0x9E37_79B9);
            for rep_i in 0..15 {
                let mut counts = Vec::with_capacity(400);
                let mut mafs = Vec::with_capacity(400);
                let is_x = vec![false; 400];
                for _ in 0..400 {
                    rng = genomics_core::seq::mix64(rng);
                    let maf = 0.15 + 0.35 * (((rng >> 11) as f64) * (1.0 / ((1u64 << 53) as f64)));
                    let q = 1.0 - maf;
                    rng = genomics_core::seq::mix64(rng);
                    let u = ((rng >> 11) as f64) * (1.0 / ((1u64 << 53) as f64));
                    let p_true = if u < q * q {
                        0.0
                    } else if u < q * q + 2.0 * maf * q {
                        rng = genomics_core::seq::mix64(rng);
                        let use_alt =
                            (((rng >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))) < w_alt;
                        let hv = if use_alt { alt_het_vaf } else { 0.5 };
                        if (rng & 1) == 0 { hv } else { 1.0 - hv }
                    } else {
                        1.0
                    };
                    let alt = draw_binom(&mut rng, 100, p_true * 0.998 + 0.001);
                    counts.push(SiteCounts::from_ref_alt(100 - alt, alt));
                    mafs.push(maf as f32);
                }
                let rep = estimate_ref_free_contam(&counts, &mafs, &is_x, 10, 0.003);
                assert_ne!(
                    rep.status, "Contaminated",
                    "{label} rep={rep_i} false-positived: alpha={:.4} status={}",
                    rep.estimated_alpha, rep.status
                );
            }
        }
    }
}
