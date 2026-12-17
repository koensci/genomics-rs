//! Assay-agnostic DepMap/CCLE cell-line authentication, 2-line BIC-penalized cross-contamination
//! mixture deconvolution, truncation-conditioned VerifyBamID `Contam_Alpha` MLE, cross-assay
//! `.fp_sites.tsv.gz` / `.kinship.tsv` sample-swap detection, and standalone zero-copy **`.fpdb v1`**
//! binary fingerprint database format.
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
    binomial_cdf, ln_choose, log_beta_binomial_pmf, log_sum_exp2, log_sum_exp3,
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

/// Truncation-conditioned VerifyBamID reference-free `Contam_Alpha` MLE report.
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
            status: "Insufficient_Sites",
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

/// Truncation-conditioned VerifyBamID 3-component contaminant genotype mixture MLE over
/// `alpha in [0.000 ..= 0.300]` (step `0.002`) with a 2% uniform LOH/outlier floor.
///
/// Accepts `(minor_count, dp, pop_other_af)` observations or computes them directly from
/// `&[SiteCounts]` + per-site population MAFs (`&[f32]`) on autosomal sites (`!is_chrx`).
pub fn estimate_verifybamid_contam(
    site_counts: &[SiteCounts],
    mafs: &[f32],
    is_chrx: &[bool],
    min_dp: u32,
    seq_err: f64,
) -> RefFreeContamReport {
    const HOM_BAND: f64 = 0.25;
    let n_sites = site_counts.len().min(mafs.len()).min(is_chrx.len());
    let mut obs_sites: Vec<(u32, u32, f64)> = Vec::new();
    let mut hom_with_minor = 0usize;
    let mut minor_frac_sum = 0.0f64;

    for i in 0..n_sites {
        if is_chrx[i] {
            continue;
        }
        let c = site_counts[i];
        let dp = c.depth();
        if dp < min_dp {
            continue;
        }
        let alt = c.alt_total();
        let vaf = (alt as f64) / (dp as f64);
        let maf = (mafs[i] as f64).clamp(0.01, 0.50);
        if vaf <= HOM_BAND {
            if alt >= 2 && vaf >= 0.02 {
                hom_with_minor += 1;
            }
            minor_frac_sum += vaf;
            obs_sites.push((alt, dp, maf));
        } else if vaf >= 1.0 - HOM_BAND {
            let minor = dp - alt;
            let mf = (minor as f64) / (dp as f64);
            if minor >= 2 && mf >= 0.02 {
                hom_with_minor += 1;
            }
            minor_frac_sum += mf;
            obs_sites.push((minor, dp, 1.0 - maf));
        }
    }

    let n_tested = obs_sites.len();
    if n_tested < 10 {
        return RefFreeContamReport {
            estimated_alpha: 0.0,
            hom_sites_tested: n_tested,
            hom_sites_with_minor: hom_with_minor,
            mean_hom_minor_frac: if n_tested > 0 {
                minor_frac_sum / (n_tested as f64)
            } else {
                0.0
            },
            status: "Insufficient_Sites",
        };
    }

    let eps = seq_err.clamp(0.001, 0.01);
    let p_err = eps / 3.0;
    let ln_p_err = p_err.ln();
    let ln_1m_p_err = (1.0 - p_err).ln();
    let ln_098 = (0.98f64).ln();
    let ln_002 = (0.02f64).ln();

    struct PrecompSite {
        dp: u32,
        k_max: u32,
        mf: f64,
        rf: f64,
        lb: f64,
        two_fq: f64,
        ff: f64,
        ln_two_fq: f64,
        ln_ff: f64,
        t0: f64,
        z0: f64,
        unif_term: f64,
    }
    let precomp: Vec<PrecompSite> = obs_sites
        .iter()
        .map(|&(m, dp, f_pop)| {
            let f = f_pop.clamp(0.01, 0.99);
            let q = 1.0 - f;
            let k_max = ((dp as f64) * HOM_BAND).floor() as u32;
            let lb = ln_choose(dp, m);
            let mf = m as f64;
            let rf = (dp - m) as f64;
            let qq = q * q;
            let two_fq = 2.0 * f * q;
            let ff = f * f;
            let t0 = qq.ln() + lb + mf * ln_p_err + rf * ln_1m_p_err;
            let z0 = qq * binomial_cdf(dp, k_max, p_err);
            let unif_term = ln_002 - ((k_max + 1) as f64).ln();
            PrecompSite {
                dp,
                k_max,
                mf,
                rf,
                lb,
                two_fq,
                ff,
                ln_two_fq: two_fq.ln(),
                ln_ff: ff.ln(),
                t0,
                z0,
                unif_term,
            }
        })
        .collect();

    let eval_ll = |alpha: f64| -> f64 {
        let p_het = ((1.0 - eps) * (0.5 * alpha) + p_err * (1.0 - 0.5 * alpha)).clamp(1e-6, 0.999);
        let p_hom = ((1.0 - eps) * alpha + p_err * (1.0 - alpha)).clamp(1e-6, 0.999);
        let ln_p_het = p_het.ln();
        let ln_1m_p_het = (1.0 - p_het).ln();
        let ln_p_hom = p_hom.ln();
        let ln_1m_p_hom = (1.0 - p_hom).ln();
        let mut ll = 0.0f64;
        for s in &precomp {
            let t1 = s.ln_two_fq + s.lb + s.mf * ln_p_het + s.rf * ln_1m_p_het;
            let t2 = s.ln_ff + s.lb + s.mf * ln_p_hom + s.rf * ln_1m_p_hom;
            let raw_ll = log_sum_exp3(s.t0, t1, t2);
            let z = s.z0
                + s.two_fq * binomial_cdf(s.dp, s.k_max, p_het)
                + s.ff * binomial_cdf(s.dp, s.k_max, p_hom);
            let cond_term = ln_098 + (raw_ll - z.max(1e-6).ln());
            ll += log_sum_exp2(cond_term, s.unif_term);
        }
        ll
    };

    let ll0 = eval_ll(0.0);
    let mut best_alpha = 0.0f64;
    let mut best_ll = ll0;
    for step in 1..=150 {
        let alpha = (step as f64) * 0.002;
        let ll = eval_ll(alpha);
        if ll > best_ll {
            best_ll = ll;
            best_alpha = alpha;
        }
    }
    if best_ll - ll0 < 3.0 {
        best_alpha = 0.0;
    }

    let status = if best_alpha >= 0.05 {
        "Contaminated"
    } else if best_alpha >= 0.02 {
        "Borderline"
    } else {
        "Clean"
    };

    RefFreeContamReport {
        estimated_alpha: best_alpha,
        hom_sites_tested: n_tested,
        hom_sites_with_minor: hom_with_minor,
        mean_hom_minor_frac: minor_frac_sum / (n_tested as f64),
        status,
    }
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
/// slice `(maf, SiteCounts)` for VerifyBamID `ref_free_contam` estimation (useful on sparse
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
        estimate_verifybamid_contam(
            &extra_counts,
            &extra_mafs,
            &extra_is_x,
            cfg.min_hom_dp.max(10),
            cfg.seq_err,
        )
    } else {
        let mafs: Vec<f32> = (0..n_avail).map(|i| panel.snp_maf(i)).collect();
        let is_x: Vec<bool> = (0..n_avail).map(|i| panel.snp_is_chrx(i)).collect();
        estimate_verifybamid_contam(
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
        || count_at_dp(cfg.min_dp) >= cfg.min_sites_for_call.max(30)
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
        let maf = (panel.snp_maf(fi) as f64).clamp(0.05, 0.50);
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

    let mixture = solve_mixture_top2(panel, &scored, &sites, cfg);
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

fn solve_mixture_top2<P: FingerprintPanel + ?Sized>(
    panel: &P,
    scored: &[CellLineMatch],
    sites: &[FpObsSite],
    cfg: &FingerprintConfig,
) -> Option<MixtureCall> {
    if scored.len() < 2 || sites.len() < 20 {
        return None;
    }
    let eps = cfg.seq_err.clamp(0.001, 0.01);
    let rho = cfg.het_rho;
    let ln10 = std::f64::consts::LN_10;

    // Check homozygous minor-allele sites on top line BEFORE pure-line early exit so 5–14% mixtures
    // (whose minor AF stays below the 0.15 concordance threshold) are never skipped!
    let top_ci = scored[0].cell_line_idx;
    let top_minor_hom = sites
        .iter()
        .filter(|s| {
            let vaf = (s.k_alt as f64) / (s.dp as f64);
            match panel.cell_line_genotype(top_ci, s.fp_idx) {
                CellLineGenotype::HomRef => s.k_alt >= 2 && vaf >= 0.025,
                CellLineGenotype::HomAlt => (s.dp - s.k_alt) >= 2 && (1.0 - vaf) >= 0.025,
                _ => false,
            }
        })
        .count();
    if scored[0].lod_score >= 10.0
        && scored[0].concordance >= 0.96
        && scored[0].opp_hom_count == 0
        && top_minor_hom < cfg.min_mixture_loci
    {
        return None;
    }

    let n_prim = scored.len().min(2);
    let n_lines = panel.num_cell_lines();
    let mut best: Option<MixtureCall> = None;

    let min_mix_lod = if sites.len() >= 30 {
        cfg.min_confirm_lod
    } else {
        (cfg.min_confirm_lod * 0.5).max(5.0)
    };

    for prim in scored.iter().take(n_prim) {
        let cl_a = prim.cell_line_idx;
        let a_pid = &prim.patient_id;

        let mut a_hom_minor: Vec<(&FpObsSite, CellLineGenotype)> = Vec::new();
        for s in sites {
            let ga = panel.cell_line_genotype(cl_a, s.fp_idx);
            let vaf = (s.k_alt as f64) / (s.dp as f64);
            match ga {
                CellLineGenotype::HomRef if s.k_alt >= 2 && vaf >= 0.025 => {
                    a_hom_minor.push((s, ga));
                }
                CellLineGenotype::HomAlt if (s.dp - s.k_alt) >= 2 && (1.0 - vaf) >= 0.025 => {
                    a_hom_minor.push((s, ga));
                }
                _ => {}
            }
        }
        if a_hom_minor.len() < cfg.min_mixture_loci {
            continue;
        }

        let mut ll_single_a = 0.0f64;
        let mut ll_null_a = 0.0f64;
        let mut n_a = 0usize;
        for s in sites {
            let Some(da) = panel.cell_line_genotype(cl_a, s.fp_idx).dosage() else {
                continue;
            };
            let af0 = da.clamp(eps, 1.0 - eps);
            ll_single_a += robust_af_ll(s.k_alt, s.dp, af0, rho);
            ll_null_a += s.ll_null_bb;
            n_a += 1;
        }
        if n_a < 20 {
            continue;
        }
        let bic_pen = 2.0 * (n_a as f64).ln();

        let cand_b: Option<MixtureCall> = (0..n_lines)
            .into_par_iter()
            .filter(|&cl_b| cl_b != cl_a)
            .filter_map(|cl_b| {
                let cl_b_info = panel.cell_line_info(cl_b);
                if !a_pid.is_empty() && cl_b_info.patient_id == a_pid.as_str() {
                    return None;
                }
                // Discordant-hom gate: B must explain >= min_mixture_loci of A's minor-allele hom sites
                let mut supporting = 0usize;
                for &(s, ga) in &a_hom_minor {
                    let gb = panel.cell_line_genotype(cl_b, s.fp_idx);
                    if gb != CellLineGenotype::Missing && gb != ga {
                        supporting += 1;
                    }
                }
                if supporting < cfg.min_mixture_loci {
                    return None;
                }

                let eval_pair = |alpha: f64| -> (f64, usize) {
                    let mut ll = 0.0f64;
                    let mut informative = 0usize;
                    for s in sites {
                        let Some(da) = panel.cell_line_genotype(cl_a, s.fp_idx).dosage() else {
                            continue;
                        };
                        let db = panel
                            .cell_line_genotype(cl_b, s.fp_idx)
                            .dosage()
                            .unwrap_or(da);
                        if (da - db).abs() > 0.01 && (da == 0.0 || da == 1.0) {
                            informative += 1;
                        }
                        let raw_p = (1.0 - alpha) * da + alpha * db;
                        let af = (raw_p * (1.0 - eps) + (1.0 - raw_p) * eps).clamp(eps, 1.0 - eps);
                        ll += robust_af_ll(s.k_alt, s.dp, af, rho);
                    }
                    (ll, informative)
                };

                let mut best_a = cfg.min_mixture_alpha;
                let mut best_ll = f64::NEG_INFINITY;
                let mut best_inf = 0usize;
                for step in 1..=25 {
                    let a = (step as f64) * 0.02;
                    if a < cfg.min_mixture_alpha {
                        continue;
                    }
                    let (ll, inf) = eval_pair(a);
                    if ll > best_ll {
                        best_ll = ll;
                        best_a = a;
                        best_inf = inf;
                    }
                }
                let lo = (best_a - 0.02).max(cfg.min_mixture_alpha);
                let hi = (best_a + 0.02).min(0.50);
                for step in 0..=8 {
                    let a = lo + (hi - lo) * (step as f64) / 8.0;
                    let (ll, inf) = eval_pair(a);
                    if ll > best_ll {
                        best_ll = ll;
                        best_a = a;
                        best_inf = inf;
                    }
                }

                // Compare against BOTH best single-line model AND HWE population null
                let delta_bic = 2.0 * (best_ll - ll_single_a) - bic_pen;
                let mix_lod = (best_ll - ll_null_a) / ln10;
                if delta_bic < cfg.min_mixture_delta_bic || mix_lod < min_mix_lod {
                    return None;
                }
                Some(MixtureCall {
                    primary_model_id: prim.model_id.clone(),
                    primary_name: prim.name.clone(),
                    contaminant_model_id: cl_b_info.model_id.to_owned(),
                    contaminant_name: cl_b_info.name.to_owned(),
                    alpha: best_a,
                    mixture_lod: mix_lod,
                    delta_bic,
                    supporting_loci: supporting,
                    informative_loci: best_inf,
                })
            })
            .reduce_with(|x, y| {
                match x.delta_bic.total_cmp(&y.delta_bic) {
                    std::cmp::Ordering::Greater => x,
                    std::cmp::Ordering::Less => y,
                    std::cmp::Ordering::Equal => {
                        if x.contaminant_model_id <= y.contaminant_model_id {
                            x
                        } else {
                            y
                        }
                    }
                }
            });

        if let Some(m) = cand_b {
            if best
                .as_ref()
                .is_none_or(|b| m.delta_bic > b.delta_bic)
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
        let gt_code: u8 = if vaf <= 0.10 {
            0
        } else if (0.20..=0.80).contains(&vaf) {
            1
        } else if vaf >= 0.85 {
            2
        } else {
            continue;
        };
        let (chrom, pos) = panel.snp_chrom_pos(fi);
        writeln!(w, "{chrom}\t{pos}\t{gt_code}\t{vaf:.4}\t{dp}")?;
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
    let swap_supported = opp_hom_rate >= 0.05 && (hom_both_count >= 25 || opp_hom_count >= 2);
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
        let vaf = vaf_s.parse::<f32>().unwrap_or(0.0);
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
/// VerifyBamID contamination QC without an external `.gann` download.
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

/// Lazy-loaded (`OnceLock`) built-in GRCh38 DepMap/CCLE cell-line authentication panel
/// (`180` GRCh38 fingerprinting SNPs × `1,042` DepMap/CCLE cell lines, ~64 KiB compressed).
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
            "VerifyBamID MLE should detect ~8% contamination, got {}",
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
        assert_eq!(panel.num_fp_sites(), 180);
        assert_eq!(panel.num_cell_lines(), 1042);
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
}
