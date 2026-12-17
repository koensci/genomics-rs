//! Pure-Rust statistical kernels with zero external math crate dependencies (`statrs`-free):
//! - 15-digit Lanczos [`ln_gamma`]
//! - High-accuracy [`erfc`]
//! - [`ln_choose`], [`log_binomial_pmf`], [`binomial_cdf`], [`log_beta_binomial_pmf`]
//! - [`betabinom_variant_qual`], [`fisher_exact_2x2`], [`benjamini_hochberg`]
//! - Numerically stable [`log_sum_exp2`] and [`log_sum_exp3`]

use std::f64::consts::PI;

/// Pure-Rust Lanczos approximation to `ln(Gamma(x))` for `x > 0` (g = 7, 9-term Godfrey coefficients).
///
/// Relative accuracy `< 1e-13` across all `x > 0`, eliminating any dependency on `statrs`.
#[inline]
pub fn ln_gamma(x: f64) -> f64 {
    const G: f64 = 7.0;
    const COEFFS: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    // Half of ln(2 * pi)
    const HALF_LN_2PI: f64 = 0.918_938_533_204_672_7;

    if x <= 0.0 || !x.is_finite() {
        return f64::NAN;
    }
    if x < 0.5 {
        // Reflection formula: Gamma(x) * Gamma(1 - x) = pi / sin(pi * x)
        let sin_px = (PI * x).sin();
        if sin_px <= 0.0 {
            return f64::INFINITY;
        }
        return PI.ln() - sin_px.ln() - ln_gamma(1.0 - x);
    }

    let z = x - 1.0;
    let mut sum = COEFFS[0];
    for (i, &c) in COEFFS.iter().enumerate().skip(1) {
        sum += c / (z + (i as f64));
    }
    let t = z + G + 0.5;
    HALF_LN_2PI + (z + 0.5) * t.ln() - t + sum.ln()
}

/// Complementary error function `erfc(x)` using the Cody/Abramowitz-Stegun Chebyshev rational
/// approximation (max absolute error `< 1.2e-7`, suitable for chi-square df=1 tail p-values).
#[inline]
pub fn erfc(x: f64) -> f64 {
    let z = x.abs();
    let t = 1.0 / (1.0 + 0.5 * z);
    let poly = -1.265_512_23
        + t * (1.000_023_68
            + t * (0.374_091_96
                + t * (0.096_784_18
                    + t * (-0.186_288_06
                        + t * (0.278_868_07
                            + t * (-1.135_203_98
                                + t * (1.488_515_87
                                    + t * (-0.822_152_23 + t * 0.170_872_77))))))));
    let ans = t * (-z * z + poly).exp();
    if x >= 0.0 {
        ans
    } else {
        2.0 - ans
    }
}

/// Exact log binomial coefficient `ln(C(n, k))`.
#[inline]
pub fn ln_choose(n: u32, k: u32) -> f64 {
    if k > n {
        return f64::NEG_INFINITY;
    }
    if k == 0 || k == n {
        return 0.0;
    }
    ln_gamma((n + 1) as f64) - ln_gamma((k + 1) as f64) - ln_gamma((n - k + 1) as f64)
}

/// Log-PMF of `Binomial(n, p)` evaluated at `k` successes.
#[inline]
pub fn log_binomial_pmf(k: u32, n: u32, p: f64) -> f64 {
    if k > n {
        return f64::NEG_INFINITY;
    }
    let pc = p.clamp(1e-12, 1.0 - 1e-12);
    ln_choose(n, k) + (k as f64) * pc.ln() + ((n - k) as f64) * (1.0 - pc).ln()
}

/// Exact lower-tail CDF `P(X <= k_max)` for `X ~ Binomial(n, p)`.
#[inline]
pub fn binomial_cdf(n: u32, k_max: u32, p: f64) -> f64 {
    if k_max >= n {
        return 1.0;
    }
    let pc = p.clamp(1e-12, 1.0 - 1e-12);
    let lp = pc.ln();
    let lq = (1.0 - pc).ln();
    let mut s = 0.0f64;
    for k in 0..=k_max {
        let v = (ln_choose(n, k) + (k as f64) * lp + ((n - k) as f64) * lq).exp();
        s += v;
        if s >= 1.0 {
            return 1.0;
        }
    }
    s.clamp(1e-15, 1.0)
}

/// Exact Beta-Binomial log-PMF parameterized by mean `mu` in `(0, 1)` and overdispersion
/// `rho = 1 / (alpha + beta + 1)` in `[0, 1)` (collapses smoothly to Binomial when `rho <= 1e-9`).
#[inline]
pub fn log_beta_binomial_pmf(k: u32, n: u32, mu: f64, rho: f64) -> f64 {
    if k > n {
        return f64::NEG_INFINITY;
    }
    if rho <= 1e-9 {
        return log_binomial_pmf(k, n, mu);
    }
    let mu_c = mu.clamp(1e-9, 1.0 - 1e-9);
    let m = (1.0 - rho) / rho;
    let a = mu_c * m;
    let b = (1.0 - mu_c) * m;
    ln_choose(n, k)
        + ln_gamma((k as f64) + a)
        + ln_gamma(((n - k) as f64) + b)
        - ln_gamma((n as f64) + a + b)
        - ln_gamma(a)
        - ln_gamma(b)
        + ln_gamma(a + b)
}

/// Numerically stable `ln(exp(a) + exp(b))`.
#[inline]
pub fn log_sum_exp2(a: f64, b: f64) -> f64 {
    let m = a.max(b);
    if !m.is_finite() {
        return m;
    }
    m + ((a - m).exp() + (b - m).exp()).ln()
}

/// Numerically stable `ln(exp(a) + exp(b) + exp(c))`.
#[inline]
pub fn log_sum_exp3(a: f64, b: f64, c: f64) -> f64 {
    let m = a.max(b).max(c);
    if !m.is_finite() {
        return m;
    }
    m + ((a - m).exp() + (b - m).exp() + (c - m).exp()).ln()
}

/// Exact two-sided 2×2 Fisher's exact test p-value for contingency table `[[a, b], [c, d]]`.
pub fn fisher_exact_2x2(a: u32, b: u32, c: u32, d: u32) -> f64 {
    let r1 = (a as usize) + (b as usize);
    let r2 = (c as usize) + (d as usize);
    let c1 = (a as usize) + (c as usize);
    let n = r1 + r2;
    if n == 0 || r1 == 0 || r2 == 0 || c1 == 0 || c1 == n {
        return 1.0;
    }
    let const_ln = ln_gamma((r1 + 1) as f64)
        + ln_gamma((r2 + 1) as f64)
        + ln_gamma((c1 + 1) as f64)
        + ln_gamma((n - c1 + 1) as f64)
        - ln_gamma((n + 1) as f64);
    let hyper_ln_p = |x: usize| -> f64 {
        let y = r1 - x;
        let z = c1 - x;
        let w = r2 - z;
        const_ln
            - ln_gamma((x + 1) as f64)
            - ln_gamma((y + 1) as f64)
            - ln_gamma((z + 1) as f64)
            - ln_gamma((w + 1) as f64)
    };
    let obs_ln = hyper_ln_p(a as usize) + 1e-12;
    let lo = c1.saturating_sub(r2);
    let hi = r1.min(c1);
    let mut p_sum = 0.0_f64;
    for x in lo..=hi {
        let lp = hyper_ln_p(x);
        if lp <= obs_ln {
            p_sum += lp.exp();
        }
    }
    p_sum.clamp(0.0, 1.0)
}

/// Benjamini-Hochberg FDR adjustment returning q-values in original input order.
pub fn benjamini_hochberg(pvalues: &[f64]) -> Vec<f64> {
    let m = pvalues.len();
    if m == 0 {
        return Vec::new();
    }
    let mut order: Vec<usize> = (0..m).collect();
    order.sort_by(|&a, &b| pvalues[a].total_cmp(&pvalues[b]).then_with(|| a.cmp(&b)));
    let mut q = vec![1.0_f64; m];
    let mut running_min = 1.0_f64;
    for rank_rev in (0..m).rev() {
        let idx = order[rank_rev];
        let rank = (rank_rev + 1) as f64;
        let adj = (pvalues[idx] * (m as f64) / rank).min(1.0);
        if adj < running_min {
            running_min = adj;
        }
        q[idx] = running_min;
    }
    q
}

/// Beta-Binomial Phred `QUAL` score testing `alt / dp` against a sequencing-error null
/// (`p_err = 0.002`, overdispersion `rho = 0.005`), capped at `999.0`.
pub fn betabinom_variant_qual(dp: u32, alt: u32) -> f64 {
    if dp == 0 || alt == 0 {
        return 0.0;
    }
    let k = alt.min(dp);
    let p_hat = (k as f64 / dp as f64).clamp(0.002, 0.999);
    if p_hat <= 0.002 {
        return 0.0;
    }
    let rho = 0.005;
    let ll_alt = log_beta_binomial_pmf(k, dp, p_hat, rho);
    let ll_null = log_beta_binomial_pmf(k, dp, 0.002, rho);
    let llr = (ll_alt - ll_null).max(0.0);
    (llr * 4.342_944_819_032_518).min(999.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_lanczos_ln_gamma_accuracy() {
        // Known exact values: Gamma(1)=1, Gamma(5)=24, Gamma(0.5)=sqrt(pi), Gamma(10)=362880
        assert!(ln_gamma(1.0).abs() < 1e-13);
        assert!((ln_gamma(5.0) - 24.0_f64.ln()).abs() < 1e-13);
        assert!((ln_gamma(0.5) - PI.sqrt().ln()).abs() < 1e-13);
        assert!((ln_gamma(0.25) - 3.625_609_908_221_908_f64.ln()).abs() < 1e-12);
        assert!((ln_gamma(10.0) - 362_880.0_f64.ln()).abs() < 1e-12);
        // Stirling check at x = 100
        let mut fact99 = 0.0;
        for i in 1..=99 {
            fact99 += (i as f64).ln();
        }
        assert!((ln_gamma(100.0) - fact99).abs() < 1e-11);
    }

    #[test]
    fn test_ln_choose_and_betabinom_sum_to_one() {
        assert!((ln_choose(10, 3) - 120.0_f64.ln()).abs() < 1e-12);
        let n = 25u32;
        let sum_bin: f64 = (0..=n).map(|k| log_binomial_pmf(k, n, 0.35).exp()).sum();
        assert!((sum_bin - 1.0).abs() < 1e-11);
        let sum_bb: f64 = (0..=n)
            .map(|k| log_beta_binomial_pmf(k, n, 0.5, 0.04).exp())
            .sum();
        assert!((sum_bb - 1.0).abs() < 1e-11);
    }

    #[test]
    fn test_fisher_exact_and_bh_fdr() {
        // Classic Lady Tasting Tea 2x2 table [[4, 0], [0, 4]] -> two-sided p = 2 / C(8,4) = 2/70
        let p_tea = fisher_exact_2x2(4, 0, 0, 4);
        assert!((p_tea - 2.0 / 70.0).abs() < 1e-12);
        // Balanced table -> p = 1.0
        assert!((fisher_exact_2x2(10, 10, 10, 10) - 1.0).abs() < 1e-12);

        let pvals = [0.001, 0.04, 0.03, 0.5];
        let q = benjamini_hochberg(&pvals);
        assert!((q[0] - 0.004).abs() < 1e-12);
        assert!((q[2] - 0.053_333_333_333_333_34).abs() < 1e-12);
        assert!((q[1] - 0.053_333_333_333_333_34).abs() < 1e-12);
        assert!((q[3] - 0.5).abs() < 1e-12);
    }

    #[test]
    fn test_erfc_chi2_tails() {
        assert!((erfc(0.0) - 1.0).abs() < 1e-6);
        // Chi2(1) = 3.841459 -> p = 0.05 -> erfc(sqrt(3.841459 / 2))
        let p05 = erfc((3.841_459_f64 * 0.5).sqrt());
        assert!((p05 - 0.05).abs() < 1e-4);
    }
}
