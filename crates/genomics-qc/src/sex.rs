//! Canonical GRCh38 sex-chromosome coordinate tables (non-PAR `chrX` and X-degenerate MSY `chrY`
//! excluding PAR1/PAR2, XTR `2.90–6.65 Mb`, pericentromeric satellite, and Yq palindromes)
//! plus DNA sex dosage, `chrX` het-SNP rescue, and optional `XIST` / `chrY` RNA-seq sex QC.

use genomics_core::seq::canonical_chrom_bare;

/// GRCh38 non-PAR `chrX` interval (0-based half-open `[start, end)`), excluding PAR1 (`< 2.78 Mb`)
/// and PAR2 (`>= 155.70 Mb`).
pub const GRCH38_CHRX_NON_PAR: (u32, u32) = (2_781_480, 155_701_382);

/// GRCh38 high-confidence X-degenerate MSY `chrY` intervals (0-based half-open `[start, end)`),
/// strictly excluding PAR1 (`< 2.78 Mb`), the X-transposed region (`2.90–6.65 Mb`, >98.7% identical
/// to `Xq21.3`), pericentromeric satellite (`10.0–12.6 Mb`), and Yq ampliconic palindromes (`> 16.0 Mb`).
pub const GRCH38_CHRY_MSY_XDEG: &[(u32, u32)] = &[
    (2_781_480, 2_900_000),   // SRY / RPS4Y1 / ZFY proximal Yp
    (6_650_000, 10_000_000),  // AMELY / TBL1Y / USP9Y-flank Yp
    (12_600_000, 16_000_000), // DDX3Y / UTY / TMSB4Y / KDM5D / EIF1AY proximal Yq
];

/// GRCh38 non-PAR `chrY` span (0-based half-open `[start, end)`), excluding PAR1 and PAR2.
pub const GRCH38_CHRY_NON_PAR: (u32, u32) = (2_781_480, 56_887_902);

/// Canonical male-specific X-degenerate `chrY` transcripts used for RNA-seq sex QC (Loris).
pub const GRCH38_CHRY_RNA_MARKERS: &[&str] =
    &["RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "ZFY"];

/// Returns `true` if 0-based half-open `[start, end)` lies completely within GRCh38 non-PAR `chrX`.
#[inline]
pub fn is_grch38_chrx_non_par(start: u32, end: u32) -> bool {
    start >= GRCH38_CHRX_NON_PAR.0 && end <= GRCH38_CHRX_NON_PAR.1
}

/// Returns `true` if 0-based half-open `[start, end)` lies completely within GRCh38 MSY X-degenerate `chrY`.
#[inline]
pub fn is_grch38_chry_msy_xdeg(start: u32, end: u32) -> bool {
    GRCH38_CHRY_MSY_XDEG
        .iter()
        .any(|&(s, e)| start >= s && end <= e)
}

/// Returns `true` if a 1-based coordinate lies inside GRCh38 non-PAR `chrX`.
#[inline]
pub fn is_grch38_chrx_non_par_pos1(pos_1based: u32) -> bool {
    pos_1based >= GRCH38_CHRX_NON_PAR.0 && pos_1based <= GRCH38_CHRX_NON_PAR.1
}

/// Standard GRCh38 centromere midpoints (1-based). Accepts UCSC or bare chromosome names.
pub fn grch38_centromere(chrom: &str) -> u32 {
    match canonical_chrom_bare(chrom).as_str() {
        "1" => 123_400_000,
        "2" => 93_900_000,
        "3" => 90_900_000,
        "4" => 50_000_000,
        "5" => 48_800_000,
        "6" => 59_800_000,
        "7" => 60_100_000,
        "8" => 45_200_000,
        "9" => 43_000_000,
        "10" => 39_800_000,
        "11" => 53_400_000,
        "12" => 35_500_000,
        "13" => 17_700_000,
        "14" => 17_200_000,
        "15" => 19_000_000,
        "16" => 36_800_000,
        "17" => 25_100_000,
        "18" => 18_500_000,
        "19" => 26_200_000,
        "20" => 28_100_000,
        "21" => 12_000_000,
        "22" => 15_000_000,
        "X" => 60_600_000,
        "Y" => 10_400_000,
        _ => 0,
    }
}

/// Input measurements for DNA sex dosage + non-PAR `chrX` het-SNP rescue classification.
#[derive(Copy, Clone, Debug, Default)]
pub struct DnaSexInput {
    pub auto_frags: u64,
    pub chrx_non_par_frags: u64,
    pub chry_msy_xdeg_frags: u64,
    /// Effective mappable Mb (or target bp / 1e6) across autosomal bins/targets.
    pub auto_eff_mb: f64,
    /// Effective mappable Mb across non-PAR `chrX` bins/targets.
    pub chrx_eff_mb: f64,
    /// Effective mappable Mb across MSY X-degenerate `chrY` bins/targets.
    pub chry_eff_mb: f64,
    pub chrx_het_snps: usize,
    pub chrx_covered_snps: usize,
    /// Optional RNA-seq `XIST` expression (TPM) hook for hybrid / Loris workflows.
    pub xist_tpm: Option<f64>,
    /// Optional RNA-seq male-specific `chrY` marker TPM sum hook.
    pub chry_tpm_sum: Option<f64>,
}

/// Xi/XTR-immune DNA (or DNA+RNA) genetic sex QC report.
#[derive(Clone, Debug)]
pub struct DnaSexQcReport {
    pub inferred_sex: &'static str,
    pub auto_frags: u64,
    pub chrx_non_par_frags: u64,
    pub chry_msy_xdeg_frags: u64,
    pub chrx_auto_ratio: f64,
    pub chry_auto_ratio: f64,
    pub chrx_het_snps: usize,
    pub chrx_covered_snps: usize,
    pub chrx_het_rate: f64,
    pub xist_tpm: Option<f64>,
    pub chry_tpm_sum: Option<f64>,
}

impl Default for DnaSexQcReport {
    fn default() -> Self {
        Self {
            inferred_sex: "Uncertain",
            auto_frags: 0,
            chrx_non_par_frags: 0,
            chry_msy_xdeg_frags: 0,
            chrx_auto_ratio: 0.0,
            chry_auto_ratio: 0.0,
            chrx_het_snps: 0,
            chrx_covered_snps: 0,
            chrx_het_rate: 0.0,
            xist_tpm: None,
            chry_tpm_sum: None,
        }
    }
}

/// Classify genetic sex from DNA autosomal / non-PAR `chrX` / MSY X-degenerate `chrY` fragment
/// dosage plus non-PAR `chrX` het-SNP rescue (immune to Xi chromatin condensation in ATAC-seq)
/// and optional `XIST` / `chrY` TPM expression hook.
pub fn classify_dna_sex(input: &DnaSexInput) -> DnaSexQcReport {
    let auto_rate = if input.auto_eff_mb > 1e-6 {
        (input.auto_frags as f64) / input.auto_eff_mb
    } else {
        0.0
    };
    let chrx_ratio = if auto_rate > 1e-9 && input.chrx_eff_mb > 1e-6 {
        ((input.chrx_non_par_frags as f64) / input.chrx_eff_mb) / auto_rate
    } else {
        0.0
    };
    let chry_ratio = if auto_rate > 1e-9 && input.chry_eff_mb > 1e-6 {
        ((input.chry_msy_xdeg_frags as f64) / input.chry_eff_mb) / auto_rate
    } else {
        0.0
    };
    let chrx_het_rate = if input.chrx_covered_snps > 0 {
        (input.chrx_het_snps as f64) / (input.chrx_covered_snps as f64)
    } else {
        0.0
    };

    // If RNA-only (no DNA fragment coverage) and XIST/chrY TPMs are provided, delegate to RNA rule.
    if input.auto_frags == 0 && (input.xist_tpm.is_some() || input.chry_tpm_sum.is_some()) {
        let inferred_sex = classify_rna_sex(
            input.chry_tpm_sum.unwrap_or(0.0),
            input.xist_tpm.unwrap_or(0.0),
            input.chrx_covered_snps,
            chrx_het_rate,
        );
        return DnaSexQcReport {
            inferred_sex,
            auto_frags: 0,
            chrx_non_par_frags: 0,
            chry_msy_xdeg_frags: 0,
            chrx_auto_ratio: 0.0,
            chry_auto_ratio: 0.0,
            chrx_het_snps: input.chrx_het_snps,
            chrx_covered_snps: input.chrx_covered_snps,
            chrx_het_rate,
            xist_tpm: input.xist_tpm,
            chry_tpm_sum: input.chry_tpm_sum,
        };
    }

    let xist_female = input.xist_tpm.is_some_and(|x| x >= 5.0);
    let inferred_sex = if input.auto_frags < 500 || input.auto_eff_mb < 1e-3 {
        "Uncertain"
    } else if chry_ratio >= 0.12 && input.chry_msy_xdeg_frags >= 5 {
        if (chrx_ratio >= 0.85 && input.chrx_het_snps >= 5 && chrx_het_rate >= 0.08) || xist_female
        {
            "XXY_or_Mixed_Sex"
        } else {
            "XY"
        }
    } else if chry_ratio >= 0.05 && input.chry_msy_xdeg_frags >= 5 {
        "Mixed_Sex_or_ChrY_Loss"
    } else if chrx_ratio >= 0.70
        || (input.chrx_covered_snps >= 15 && chrx_het_rate >= 0.08)
        || xist_female
    {
        "XX"
    } else if chrx_ratio >= 0.45 {
        "XX_or_X0"
    } else {
        "X0_or_Uncertain"
    };

    DnaSexQcReport {
        inferred_sex,
        auto_frags: input.auto_frags,
        chrx_non_par_frags: input.chrx_non_par_frags,
        chry_msy_xdeg_frags: input.chry_msy_xdeg_frags,
        chrx_auto_ratio: chrx_ratio,
        chry_auto_ratio: chry_ratio,
        chrx_het_snps: input.chrx_het_snps,
        chrx_covered_snps: input.chrx_covered_snps,
        chrx_het_rate,
        xist_tpm: input.xist_tpm,
        chry_tpm_sum: input.chry_tpm_sum,
    }
}

/// RNA-seq genetic sex classifier combining `chrY` X-degenerate TPM sum, `XIST` TPM, and
/// non-PAR `chrX` heterozygous SNP rate (matching Loris `infer_genetic_sex`, with 5x dominance
/// guard against 1–2% flowcell index-hopping and X–Y gametolog cross-mapping).
pub fn classify_rna_sex(
    chry_tpm_sum: f64,
    xist_tpm: f64,
    chrx_covered_snps: usize,
    chrx_het_rate: f64,
) -> &'static str {
    let chry_pos = chry_tpm_sum >= 5.0;
    let xist_pos = xist_tpm >= 5.0;
    let chrx_het_female = chrx_covered_snps >= 20 && chrx_het_rate >= 0.25;

    if chry_pos && xist_pos {
        if xist_tpm >= 5.0 * chry_tpm_sum {
            "XX_Female"
        } else if chry_tpm_sum >= 5.0 * xist_tpm {
            "XY_Male"
        } else if xist_tpm >= 10.0 && chry_tpm_sum >= 10.0 {
            "Ambiguous_XX_XY"
        } else if xist_tpm >= chry_tpm_sum {
            "XX_Female"
        } else {
            "XY_Male"
        }
    } else if chry_pos {
        if chry_tpm_sum < 15.0 && chrx_het_female {
            "XX_Female"
        } else {
            "XY_Male"
        }
    } else if xist_pos || chrx_het_female {
        "XX_Female"
    } else if chry_tpm_sum < 1.0
        && xist_tpm < 1.0
        && chrx_covered_snps >= 20
        && chrx_het_rate < 0.12
    {
        "XO_or_LOY"
    } else {
        "Indeterminate"
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_grch38_sex_intervals_and_classifiers() {
        assert!(!is_grch38_chrx_non_par(1_000_000, 1_100_000)); // PAR1
        assert!(is_grch38_chrx_non_par(50_000_000, 50_100_000));
        assert!(!is_grch38_chrx_non_par(155_800_000, 155_900_000)); // PAR2

        // XTR (2.90–6.65 Mb) must be excluded from MSY X-degenerate chrY!
        assert!(!is_grch38_chry_msy_xdeg(3_500_000, 3_600_000));
        assert!(is_grch38_chry_msy_xdeg(7_000_000, 7_100_000));
        assert!(is_grch38_chry_msy_xdeg(13_000_000, 13_100_000));

        // XY male DNA
        let xy = classify_dna_sex(&DnaSexInput {
            auto_frags: 100_000,
            chrx_non_par_frags: 2_500,
            chry_msy_xdeg_frags: 150,
            auto_eff_mb: 2500.0,
            chrx_eff_mb: 120.0,
            chry_eff_mb: 6.0,
            chrx_het_snps: 0,
            chrx_covered_snps: 40,
            xist_tpm: None,
            chry_tpm_sum: None,
        });
        assert_eq!(xy.inferred_sex, "XY");

        // XX female ATAC-seq with Xi condensation (chrX ratio 0.55) rescued by chrX het SNPs!
        let xx_xi = classify_dna_sex(&DnaSexInput {
            auto_frags: 100_000,
            chrx_non_par_frags: 2_640,
            chry_msy_xdeg_frags: 0,
            auto_eff_mb: 2500.0,
            chrx_eff_mb: 120.0,
            chry_eff_mb: 6.0,
            chrx_het_snps: 12,
            chrx_covered_snps: 40,
            xist_tpm: None,
            chry_tpm_sum: None,
        });
        assert_eq!(xx_xi.inferred_sex, "XX");

        // RNA-seq XIST hook
        assert_eq!(classify_rna_sex(0.2, 45.0, 5, 0.0), "XX_Female");
        assert_eq!(classify_rna_sex(25.0, 0.1, 30, 0.02), "XY_Male");
        assert_eq!(classify_rna_sex(0.0, 0.0, 30, 0.05), "XO_or_LOY");

        // Regression: pure XX Female GM12878 with strong XIST (70.5 TPM) and ~1-2% index-hopped /
        // gametolog chrY bleed (7.2 TPM) MUST call XX_Female, never XY_Male!
        assert_eq!(classify_rna_sex(7.16, 70.54, 0, 0.0), "XX_Female");
        // Male with minor XIST bleed (120 chrY vs 8 XIST) stays XY_Male
        assert_eq!(classify_rna_sex(120.0, 8.0, 20, 0.0), "XY_Male");
        // True mixed-sex / XXY (40 XIST vs 35 chrY) calls Ambiguous_XX_XY
        assert_eq!(classify_rna_sex(35.0, 40.0, 25, 0.30), "Ambiguous_XX_XY");
        // XIST-silenced XX female with 7 TPM chrY bleed rescued by non-PAR chrX het SNPs
        assert_eq!(classify_rna_sex(7.0, 0.0, 30, 0.35), "XX_Female");
    }
}
