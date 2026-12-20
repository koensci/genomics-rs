//! Pure-Rust statistical kernels with zero external math crate dependencies (`statrs`-free):
//! - 15-digit unrolled Lanczos [`ln_gamma`] and Bernoulli asymptotic [`digamma`]
//! - Regularized incomplete gamma [`regularized_gamma_p`] / [`regularized_gamma_q`]
//! - Regularized incomplete beta [`regularized_beta`] / [`beta_cdf`], [`beta_inverse_cdf`], and [`f_dist_sf`]
//! - Tail-safe standard normal [`normal_cdf`], [`normal_sf`], and Acklam+Halley [`normal_inverse_cdf`]
//! - Exact [`poisson_cdf`], [`poisson_sf`], and arbitrary-df [`chi2_sf`]
//! - High-accuracy [`erfc`]
//! - [`ln_choose`], [`log_binomial_pmf`], [`binomial_cdf`], [`log_beta_binomial_pmf`]
//! - [`betabinom_variant_qual`], [`betabinom_variant_qual_with_params`], [`fisher_exact_2x2`], [`benjamini_hochberg`]
//! - Numerically stable [`log_sum_exp2`] and [`log_sum_exp3`]

use std::f64::consts::PI;

/// Pure-Rust Lanczos approximation to `ln(Gamma(x))` for `x > 0` (g = 7, 9-term Godfrey coefficients).
///
/// Relative accuracy `< 1e-13` across all `x > 0`, eliminating any dependency on `statrs`.
#[inline(always)]
pub fn ln_gamma(x: f64) -> f64 {
    const G: f64 = 7.0;
    const HALF_LN_2PI: f64 = 0.918_938_533_204_672_7;

    if x <= 0.0 || !x.is_finite() {
        return f64::NAN;
    }
    if x < 0.5 {
        return ln_gamma_reflect(x);
    }

    let z = x - 1.0;
    let sum = 0.999_999_999_999_809_9
        + 676.520_368_121_885_1 / (z + 1.0)
        - 1_259.139_216_722_402_8 / (z + 2.0)
        + 771.323_428_777_653_1 / (z + 3.0)
        - 176.615_029_162_140_6 / (z + 4.0)
        + 12.507_343_278_686_905 / (z + 5.0)
        - 0.138_571_095_265_720_12 / (z + 6.0)
        + 9.984_369_578_019_572e-6 / (z + 7.0)
        + 1.505_632_735_149_311_6e-7 / (z + 8.0);
    let t = z + G + 0.5;
    HALF_LN_2PI + (z + 0.5) * t.ln() - t + sum.ln()
}

#[cold]
#[inline(never)]
fn ln_gamma_reflect(x: f64) -> f64 {
    let sin_px = (PI * x).sin();
    if sin_px <= 0.0 {
        return f64::INFINITY;
    }
    PI.ln() - sin_px.ln() - ln_gamma(1.0 - x)
}

/// Digamma function `psi(x) = d/dx ln(Gamma(x))` via recurrence shift and 7-term Bernoulli
/// asymptotic expansion (accuracy `< 1e-15` for all `x > 0`).
///
/// Uses Euler's reflection formula for negative non-integers, returns `NaN` at non-positive
/// integers (and `NaN` / `-inf`), and `+inf` at `+inf`.
#[inline]
pub fn digamma(x: f64) -> f64 {
    if x.is_nan() {
        return f64::NAN;
    }
    if x.is_infinite() {
        return if x.is_sign_positive() {
            f64::INFINITY
        } else {
            f64::NAN
        };
    }
    if x <= 0.0 {
        let fl = x.floor();
        if x == fl {
            return f64::NAN;
        }
        // Reflection: psi(x) = psi(1 - x) - pi * cot(pi * x)
        let r = x - fl; // strictly in (0, 1)
        let pr = PI * r;
        return digamma_pos(1.0 - x) - PI * (pr.cos() / pr.sin());
    }
    digamma_pos(x)
}

#[inline]
fn digamma_pos(x: f64) -> f64 {
    let mut acc = 0.0_f64;
    let mut y = x;
    while y < 10.0 {
        acc -= 1.0 / y;
        y += 1.0;
    }
    let inv = 1.0 / y;
    let inv2 = inv * inv;
    // 7-term Bernoulli asymptotic series:
    // ln(y) - 1/(2y) - 1/(12y^2) + 1/(120y^4) - 1/(252y^6) + 1/(240y^8)
    //        - 5/(660y^10) + 691/(32760y^12) - 1/(12y^14)
    let poly = inv2
        * (-1.0 / 12.0
            + inv2
                * (1.0 / 120.0
                    + inv2
                        * (-1.0 / 252.0
                            + inv2
                                * (1.0 / 240.0
                                    + inv2
                                        * (-5.0 / 660.0
                                            + inv2
                                                * (691.0 / 32_760.0
                                                    + inv2 * (-1.0 / 12.0)))))));
    acc + y.ln() - 0.5 * inv + poly
}

/// Lower regularized incomplete gamma function `P(a, x) = gamma(a, x) / Gamma(a)` for `a > 0, x >= 0`.
///
/// Uses the power series expansion when `x < a + 1` and modified Lentz continued fraction
/// (`1 - Q(a, x)`) when `x >= a + 1`, achieving `< 1e-13` accuracy without `statrs`.
#[inline]
pub fn regularized_gamma_p(a: f64, x: f64) -> f64 {
    if a <= 0.0 || x < 0.0 || !a.is_finite() || !x.is_finite() {
        return f64::NAN;
    }
    if x == 0.0 {
        return 0.0;
    }
    if x < a + 1.0 {
        gamma_p_series(a, x)
    } else {
        (1.0 - gamma_q_cf(a, x)).clamp(0.0, 1.0)
    }
}

/// Upper regularized incomplete gamma function `Q(a, x) = 1 - P(a, x)` for `a > 0, x >= 0`.
///
/// Computes directly via modified Lentz continued fraction when `x >= a + 1` to avoid
/// catastrophic cancellation in extreme upper tails (`< 1e-13` relative accuracy).
#[inline]
pub fn regularized_gamma_q(a: f64, x: f64) -> f64 {
    if a <= 0.0 || x < 0.0 || !a.is_finite() || !x.is_finite() {
        return f64::NAN;
    }
    if x == 0.0 {
        return 1.0;
    }
    if x < a + 1.0 {
        (1.0 - gamma_p_series(a, x)).clamp(0.0, 1.0)
    } else {
        gamma_q_cf(a, x)
    }
}

fn gamma_p_series(a: f64, x: f64) -> f64 {
    const MAX_ITERS: usize = 500;
    const EPS: f64 = 1e-15;
    let gln = ln_gamma(a);
    let mut ap = a;
    let mut sum = 1.0 / a;
    let mut del = sum;
    for _ in 0..MAX_ITERS {
        ap += 1.0;
        del *= x / ap;
        sum += del;
        if del.abs() <= sum.abs() * EPS {
            break;
        }
    }
    let log_pref = -x + a * x.ln() - gln;
    (sum * log_pref.exp()).clamp(0.0, 1.0)
}

fn gamma_q_cf(a: f64, x: f64) -> f64 {
    const MAX_ITERS: usize = 500;
    const EPS: f64 = 1e-15;
    const FPMIN: f64 = 1e-300;
    let gln = ln_gamma(a);
    let mut b = x + 1.0 - a;
    let mut c = 1.0 / FPMIN;
    let mut d = 1.0 / b.max(FPMIN);
    let mut h = d;
    for i in 1..=MAX_ITERS {
        let an = -(i as f64) * ((i as f64) - a);
        b += 2.0;
        d = an * d + b;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = b + an / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() <= EPS {
            break;
        }
    }
    let log_pref = -x + a * x.ln() - gln;
    (h * log_pref.exp()).clamp(0.0, 1.0)
}

/// Exact Poisson cumulative distribution function `P(X <= k)` for `X ~ Poisson(lambda)`.
#[inline]
pub fn poisson_cdf(k: u64, lambda: f64) -> f64 {
    if !lambda.is_finite() || lambda < 0.0 {
        return f64::NAN;
    }
    if lambda == 0.0 {
        return 1.0;
    }
    regularized_gamma_q((k as f64) + 1.0, lambda)
}

/// Exact Poisson survival function `P(X > k) = P(X >= k + 1)` for `X ~ Poisson(lambda)`.
///
/// Computes directly via [`regularized_gamma_p`] without `1.0 - cdf` cancellation in deep tails.
#[inline]
pub fn poisson_sf(k: u64, lambda: f64) -> f64 {
    if !lambda.is_finite() || lambda < 0.0 {
        return f64::NAN;
    }
    if lambda == 0.0 {
        return 0.0;
    }
    regularized_gamma_p((k as f64) + 1.0, lambda)
}

/// Upper-tail chi-square survival function `P(Chi2(df) >= x)` for arbitrary `df > 0`.
#[inline]
pub fn chi2_sf(x: f64, df: f64) -> f64 {
    if !x.is_finite() || !df.is_finite() || df <= 0.0 {
        return f64::NAN;
    }
    if x <= 0.0 {
        return 1.0;
    }
    regularized_gamma_q(0.5 * df, 0.5 * x)
}

/// Standard normal cumulative distribution function `Phi(z) = P(Z <= z)` for `Z ~ N(0, 1)`.
///
/// Computed via [`regularized_gamma_p`] (`z > 0`) and [`regularized_gamma_q`] (`z < 0`) so
/// extreme lower tails stay accurate (`< 1e-13`) without `1 - cdf` cancellation.
#[inline]
pub fn normal_cdf(z: f64) -> f64 {
    if z.is_nan() {
        return f64::NAN;
    }
    if z.is_infinite() {
        return if z.is_sign_positive() { 1.0 } else { 0.0 };
    }
    if z == 0.0 {
        return 0.5;
    }
    let x = 0.5 * z * z;
    if !x.is_finite() {
        return if z > 0.0 { 1.0 } else { 0.0 };
    }
    if z > 0.0 {
        (0.5 + 0.5 * regularized_gamma_p(0.5, x)).clamp(0.0, 1.0)
    } else {
        (0.5 * regularized_gamma_q(0.5, x)).clamp(0.0, 1.0)
    }
}

/// Standard normal survival function `P(Z >= z) = 1 - Phi(z)` for `Z ~ N(0, 1)`.
///
/// Evaluates `normal_cdf(-z)` directly so extreme upper tails stay free of `1 - cdf` cancellation.
#[inline]
pub fn normal_sf(z: f64) -> f64 {
    normal_cdf(-z)
}

/// Standard normal inverse CDF (probit / quantile function `Phi^{-1}(p)`) for `p in [0, 1]`.
///
/// Uses Peter Acklam's rational approximation followed by one log-safe Halley refinement step
/// to reach full `f64` precision (`< 1e-15`). Returns `-inf` at `0.0`, `+inf` at `1.0`, and
/// `NaN` for out-of-range or `NaN` inputs.
#[inline]
pub fn normal_inverse_cdf(p: f64) -> f64 {
    if p.is_nan() || !(0.0..=1.0).contains(&p) {
        return f64::NAN;
    }
    if p == 0.0 {
        return f64::NEG_INFINITY;
    }
    if p == 1.0 {
        return f64::INFINITY;
    }
    if p == 0.5 {
        return 0.0;
    }
    if p > 0.5 {
        // Sterbenz's lemma: `1.0 - p` is exact for p in [0.5, 1.0].
        -normal_inverse_cdf_lower(1.0 - p)
    } else {
        normal_inverse_cdf_lower(p)
    }
}

fn normal_inverse_cdf_lower(p: f64) -> f64 {
    const A: [f64; 6] = [
        -3.969_683_028_665_376e1,
        2.209_460_984_245_205e2,
        -2.759_285_104_469_687e2,
        1.383_577_518_672_69e2,
        -3.066_479_806_614_716e1,
        2.506_628_277_459_239,
    ];
    const B: [f64; 5] = [
        -5.447_609_879_822_406e1,
        1.615_858_368_580_409e2,
        -1.556_989_798_598_866e2,
        6.680_131_188_771_972e1,
        -1.328_068_155_288_572e1,
    ];
    const C: [f64; 6] = [
        -7.784_894_002_430_293e-3,
        -3.223_964_580_411_365e-1,
        -2.400_758_277_161_838,
        -2.549_732_539_343_734,
        4.374_664_141_464_968,
        2.938_163_982_698_783,
    ];
    const D: [f64; 4] = [
        7.784_695_709_041_462e-3,
        3.224_671_290_700_398e-1,
        2.445_134_137_142_996,
        3.754_408_661_907_416,
    ];
    const P_LOW: f64 = 0.02425;
    const HALF_LN_2PI: f64 = 0.918_938_533_204_672_7;

    let mut x = if p < P_LOW {
        let q = (-2.0 * p.ln()).sqrt();
        (((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5])
            / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    } else {
        let q = p - 0.5;
        let r = q * q;
        (((((A[0] * r + A[1]) * r + A[2]) * r + A[3]) * r + A[4]) * r + A[5]) * q
            / (((((B[0] * r + B[1]) * r + B[2]) * r + B[3]) * r + B[4]) * r + 1.0)
    };

    // One log-safe Halley refinement step (cubic convergence from ~1e-9 -> full f64 precision).
    let err = normal_cdf(x) - p;
    if err != 0.0 && err.is_finite() {
        let half_x2 = 0.5 * x * x;
        let u = if half_x2 < 700.0 {
            err * (2.0 * PI).sqrt() * half_x2.exp()
        } else {
            let mag = (err.abs().ln() + HALF_LN_2PI + half_x2).exp();
            err.signum() * mag
        };
        let denom = 1.0 + 0.5 * x * u;
        if u.is_finite() && denom.is_finite() && denom != 0.0 {
            x -= u / denom;
        }
    }
    x
}

/// Regularized incomplete beta function `I_x(a, b) = B(x; a, b) / B(a, b)` for `a > 0, b > 0`.
///
/// Uses [`ln_gamma`] and the modified Lentz continued fraction with symmetry reflection when
/// `x > (a + 1) / (a + b + 2)`, achieving `< 1e-14` accuracy across standard parameter ranges.
#[inline]
pub fn regularized_beta(x: f64, a: f64, b: f64) -> f64 {
    if x.is_nan() || a.is_nan() || b.is_nan() || a <= 0.0 || b <= 0.0 || !a.is_finite() || !b.is_finite() {
        return f64::NAN;
    }
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    regularized_beta_xy(x, 1.0 - x, a, b)
}

/// Beta distribution cumulative distribution function `P(X <= x)` for `X ~ Beta(a, b)`.
///
/// Equivalent to [`regularized_beta`].
#[inline]
pub fn beta_cdf(x: f64, a: f64, b: f64) -> f64 {
    regularized_beta(x, a, b)
}

#[inline]
fn regularized_beta_xy(x: f64, one_minus_x: f64, a: f64, b: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if one_minus_x <= 0.0 {
        return 1.0;
    }
    let ln_x = if x < 0.5 { x.ln() } else { (-one_minus_x).ln_1p() };
    let ln_1mx = if one_minus_x < 0.5 {
        one_minus_x.ln()
    } else {
        (-x).ln_1p()
    };
    let log_bt = ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * ln_x + b * ln_1mx;
    let bt = log_bt.exp();
    let use_direct = x < (a + 1.0) / (a + b + 2.0);
    if bt == 0.0 {
        return if use_direct { 0.0 } else { 1.0 };
    }
    if use_direct {
        (bt * beta_cf(a, b, x) / a).clamp(0.0, 1.0)
    } else {
        (1.0 - bt * beta_cf(b, a, one_minus_x) / b).clamp(0.0, 1.0)
    }
}

fn beta_cf(a: f64, b: f64, x: f64) -> f64 {
    const MAX_ITERS: usize = 1000;
    const EPS: f64 = 1e-15;
    const FPMIN: f64 = 1e-300;

    let qab = a + b;
    let qap = a + 1.0;
    let qam = a - 1.0;
    let mut c = 1.0_f64;
    let mut d = 1.0 - qab * x / qap;
    if d.abs() < FPMIN {
        d = FPMIN;
    }
    d = 1.0 / d;
    let mut h = d;
    for m in 1..=MAX_ITERS {
        let mf = m as f64;
        let m2 = 2.0 * mf;
        let aa = mf * (b - mf) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        h *= d * c;

        let aa = -(a + mf) * (qab + mf) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() <= EPS {
            break;
        }
    }
    h
}

/// Upper-tail F-distribution survival function `P(F_{d1, d2} >= f)` for `d1 > 0, d2 > 0`.
///
/// Computed via `I_{d2 / (d2 + d1 * f)}(d2 / 2, d1 / 2)` keeping both `x` and `1 - x` exact
/// so large `d2` (e.g., `d1 = 1, d2 = 1e6`) avoids `1 - x` cancellation.
#[inline]
pub fn f_dist_sf(f: f64, d1: f64, d2: f64) -> f64 {
    if f.is_nan()
        || d1.is_nan()
        || d2.is_nan()
        || d1 <= 0.0
        || d2 <= 0.0
        || !d1.is_finite()
        || !d2.is_finite()
    {
        return f64::NAN;
    }
    if f <= 0.0 {
        return 1.0;
    }
    if f.is_infinite() {
        return 0.0;
    }
    let ratio = (d1 / d2) * f;
    if !ratio.is_finite() {
        return 0.0;
    }
    let denom = 1.0 + ratio;
    let x = 1.0 / denom;
    let one_minus_x = ratio / denom;
    regularized_beta_xy(x, one_minus_x, 0.5 * d2, 0.5 * d1)
}

/// Inverse cumulative distribution function (quantile) of `Beta(a, b)` for `p in [0, 1]`.
///
/// Uses exact closed forms for `a == 1` or `b == 1`, symmetry reduction for `p > 0.5`,
/// asymptotic/normal initial estimation, and safeguarded log-safe Newton-Raphson with
/// geometric/arithmetic bisection fallback, achieving `< 1e-12` accuracy across small,
/// moderate, and large shape parameters (including extreme `a, b >= 1e-6`).
pub fn beta_inverse_cdf(p: f64, a: f64, b: f64) -> f64 {
    if p.is_nan()
        || a.is_nan()
        || b.is_nan()
        || !(0.0..=1.0).contains(&p)
        || a <= 0.0
        || b <= 0.0
        || !a.is_finite()
        || !b.is_finite()
    {
        return f64::NAN;
    }
    if p == 0.0 {
        return 0.0;
    }
    if p == 1.0 {
        return 1.0;
    }
    if p == 0.5 && (a - b).abs() == 0.0 {
        return 0.5;
    }
    // Always solve for the tail in [0, 0.5] so quantiles near 1.0 benefit from full f64
    // exponent range near 0.0 (exact symmetry: Q(p; a, b) == 1 - Q(1 - p; b, a)).
    if regularized_beta(0.5, a, b) < p {
        return 1.0 - beta_inverse_cdf_lower(1.0 - p, b, a);
    }
    beta_inverse_cdf_lower(p, a, b)
}

fn beta_inverse_cdf_lower(p: f64, a: f64, b: f64) -> f64 {
    // Exact closed forms when either shape parameter is 1.
    if (b - 1.0).abs() == 0.0 {
        return (p.ln() / a).exp().clamp(0.0, 1.0);
    }
    if (a - 1.0).abs() == 0.0 {
        // 1 - (1 - p)^(1 / b) = -expm1(ln1p(-p) / b)
        return (-((-p).ln_1p() / b).exp_m1()).clamp(0.0, 1.0);
    }
    if p == 0.5 && (a - b).abs() == 0.0 {
        return 0.5;
    }

    let ln_beta = ln_gamma(a) + ln_gamma(b) - ln_gamma(a + b);

    // Initial guess x0 in (0, 0.5].
    let mut x = if a >= 1.0 && b >= 1.0 {
        let z = normal_inverse_cdf(p);
        let al = (z * z - 3.0) / 6.0;
        let h = 2.0 / (1.0 / (2.0 * a - 1.0) + 1.0 / (2.0 * b - 1.0));
        let w = (z * (h + al).sqrt() / h)
            - (1.0 / (2.0 * b - 1.0) - 1.0 / (2.0 * a - 1.0)) * (al + 5.0 / 6.0 - 2.0 / (3.0 * h));
        let cand = a / (a + b * (2.0 * w).exp());
        if cand.is_finite() && cand > 0.0 && cand < 0.5 {
            cand
        } else {
            (a / (a + b)).min(0.49)
        }
    } else {
        // Small-shape asymptotic approximation: I_x(a, b) ~ x^a / (a * B(a, b)) near x -> 0.
        let log_x_asymp = (p.ln() + a.ln() + ln_beta) / a;
        if log_x_asymp < -708.0 {
            if regularized_beta(f64::MIN_POSITIVE, a, b) >= p {
                return 0.0;
            }
            1e-150
        } else if log_x_asymp < -0.7 {
            log_x_asymp.exp()
        } else {
            (a / (a + b)).clamp(1e-12, 0.49)
        }
    };

    if x <= f64::MIN_POSITIVE {
        if regularized_beta(f64::MIN_POSITIVE, a, b) >= p {
            return 0.0;
        }
        x = f64::MIN_POSITIVE.sqrt();
    } else if x >= 0.5 {
        x = 0.25;
    }

    let mut lo = 0.0_f64;
    let mut hi = 0.5_f64;
    let tol_p = 1e-14 * p;

    for _ in 0..128 {
        let cdf = regularized_beta(x, a, b);
        let err = cdf - p;
        if err == 0.0 || err.abs() <= tol_p {
            return x;
        }
        if err < 0.0 {
            lo = x;
        } else {
            hi = x;
        }
        if hi - lo <= 4.0 * f64::EPSILON * hi.max(f64::MIN_POSITIVE) {
            return 0.5 * (lo + hi);
        }

        // Log-safe Newton-Raphson step using ln(pdf(x)).
        let log_pdf = (a - 1.0) * x.ln() + (b - 1.0) * (-x).ln_1p() - ln_beta;
        let newton_cand = if log_pdf.is_finite() {
            let log_step = err.abs().ln() - log_pdf;
            if log_step < 700.0 {
                let step = err.signum() * log_step.exp();
                x - step
            } else {
                f64::NAN
            }
        } else {
            f64::NAN
        };

        let next = if newton_cand.is_finite() && newton_cand > lo && newton_cand < hi {
            newton_cand
        } else if lo > 0.0 && hi / lo > 1e4 {
            // Geometric bisection when bracket spans many orders of magnitude.
            (0.5 * (lo.ln() + hi.ln())).exp()
        } else if lo == 0.0 && hi > f64::MIN_POSITIVE && a < 0.5 {
            // Rapidly bracket tiny quantiles near 0 for small `a`.
            let probe = (0.5 * (hi.ln() + (-708.0_f64))).exp();
            if probe > lo && probe < hi {
                probe
            } else {
                0.5 * hi
            }
        } else {
            0.5 * (lo + hi)
        };

        if (next - x).abs() <= 1e-14 * x.max(f64::MIN_POSITIVE) && err.abs() <= 1e-12 * p {
            return next;
        }
        x = next;
    }
    x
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
    ln_gamma((n as f64) + 1.0)
        - ln_gamma((k as f64) + 1.0)
        - ln_gamma(((n - k) as f64) + 1.0)
}

/// Log-PMF of `Binomial(n, p)` evaluated at `k` successes.
#[inline]
pub fn log_binomial_pmf(k: u32, n: u32, p: f64) -> f64 {
    if k > n {
        return f64::NEG_INFINITY;
    }
    if !p.is_finite() {
        return f64::NAN;
    }
    let pc = p.clamp(1e-12, 1.0 - 1e-12);
    ln_choose(n, k) + (k as f64) * pc.ln() + ((n - k) as f64) * (1.0 - pc).ln()
}

/// Exact $O(1)$ lower-tail CDF `P(X <= k_max)` for `X ~ Binomial(n, p)` via
/// `I_{1 - p}(n - k_max, k_max + 1)` ([`regularized_beta`]).
#[inline]
pub fn binomial_cdf(n: u32, k_max: u32, p: f64) -> f64 {
    if !p.is_finite() {
        return f64::NAN;
    }
    if k_max >= n {
        return 1.0;
    }
    let pc = p.clamp(1e-12, 1.0 - 1e-12);
    let cdf = regularized_beta(1.0 - pc, (n - k_max) as f64, (k_max as f64) + 1.0);
    if !cdf.is_finite() {
        return 1e-15;
    }
    cdf.clamp(1e-15, 1.0)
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
///
/// Non-finite (`NaN`/±Inf) inputs are excluded from `m` and preserved as `f64::NAN`
/// in their original output positions.
pub fn benjamini_hochberg(pvalues: &[f64]) -> Vec<f64> {
    let n = pvalues.len();
    if n == 0 {
        return Vec::new();
    }
    let mut order: Vec<usize> = (0..n).filter(|&i| pvalues[i].is_finite()).collect();
    let m = order.len();
    let mut q = vec![f64::NAN; n];
    if m == 0 {
        return q;
    }
    order.sort_by(|&a, &b| pvalues[a].total_cmp(&pvalues[b]).then_with(|| a.cmp(&b)));
    let mut running_min = 1.0_f64;
    for rank_rev in (0..m).rev() {
        let idx = order[rank_rev];
        let rank = (rank_rev + 1) as f64;
        let p = pvalues[idx].clamp(0.0, 1.0);
        let adj = (p * (m as f64) / rank).min(1.0);
        if adj < running_min {
            running_min = adj;
        }
        q[idx] = running_min;
    }
    q
}

/// Beta-Binomial Phred `QUAL` score testing `alt / dp` against a configurable sequencing-error
/// null `(p_err, rho)`, capped at `999.0`.
pub fn betabinom_variant_qual_with_params(dp: u32, alt: u32, p_err: f64, rho: f64) -> f64 {
    if dp == 0 || alt == 0 {
        return 0.0;
    }
    let k = alt.min(dp);
    let pe = p_err.clamp(1e-6, 0.5);
    let p_hat = (k as f64 / dp as f64).clamp(pe, 0.999);
    if p_hat <= pe {
        return 0.0;
    }
    let ll_alt = log_beta_binomial_pmf(k, dp, p_hat, rho);
    let ll_null = log_beta_binomial_pmf(k, dp, pe, rho);
    let llr = (ll_alt - ll_null).max(0.0);
    (llr * 4.342_944_819_032_518).min(999.0)
}

/// Beta-Binomial Phred `QUAL` score testing `alt / dp` against a sequencing-error null
/// (`p_err = 0.002`, overdispersion `rho = 0.005`), capped at `999.0`.
pub fn betabinom_variant_qual(dp: u32, alt: u32) -> f64 {
    betabinom_variant_qual_with_params(dp, alt, 0.002, 0.005)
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

        // NaN / Inf values must NOT inflate m and must stay NaN in-place!
        let pvals_nan = [0.001, f64::NAN, 0.04, 0.03, f64::INFINITY, 0.5];
        let q_nan = benjamini_hochberg(&pvals_nan);
        assert!(q_nan[1].is_nan());
        assert!(q_nan[4].is_nan());
        assert!((q_nan[0] - q[0]).abs() < 1e-12);
        assert!((q_nan[2] - q[1]).abs() < 1e-12);
        assert!((q_nan[3] - q[2]).abs() < 1e-12);
        assert!((q_nan[5] - q[3]).abs() < 1e-12);
    }

    #[test]
    fn test_poisson_cdf_sf_and_chi2_sf() {
        // Exact Poisson(lambda=2.0): P(X=0)=e^-2, P(X<=1)=3*e^-2, P(X>1)=1-3*e^-2
        let e_m2 = (-2.0_f64).exp();
        assert!((poisson_cdf(0, 2.0) - e_m2).abs() < 1e-13);
        assert!((poisson_cdf(1, 2.0) - 3.0 * e_m2).abs() < 1e-13);
        assert!((poisson_sf(1, 2.0) - (1.0 - 3.0 * e_m2)).abs() < 1e-13);
        // Deep upper tail: Poisson(lambda=1.5), P(X >= 15) = poisson_sf(14, 1.5) ~ 5.511e-11
        let tail = poisson_sf(14, 1.5);
        assert!(tail > 1e-12 && tail < 1e-9, "unexpected tail {tail}");
        assert!((poisson_cdf(14, 1.5) + tail - 1.0).abs() < 1e-12);

        // Exact Chi2(df=2): SF(x) = exp(-x/2)
        for &x in &[0.5_f64, 2.0, 5.991_464_5, 13.815_510_6] {
            assert!((chi2_sf(x, 2.0) - (-0.5 * x).exp()).abs() < 1e-12);
        }
        // Chi2(df=1): x = 3.84145882 -> p = 0.05; Chi2(df=5): x = 11.0704977 -> p = 0.05
        assert!((chi2_sf(3.841_458_82, 1.0) - 0.05).abs() < 1e-7);
        assert!((chi2_sf(11.070_497_7, 5.0) - 0.05).abs() < 1e-7);
        assert!((chi2_sf(18.307_038_1, 10.0) - 0.05).abs() < 1e-7);

        // Parameterized betabinom QUAL
        assert!(
            betabinom_variant_qual_with_params(100, 10, 0.002, 0.005)
                > betabinom_variant_qual_with_params(100, 10, 0.05, 0.005)
        );
    }

    #[test]
    fn test_erfc_chi2_tails() {
        assert!((erfc(0.0) - 1.0).abs() < 1e-6);
        // Chi2(1) = 3.841459 -> p = 0.05 -> erfc(sqrt(3.841459 / 2))
        let p05 = erfc((3.841_459_f64 * 0.5).sqrt());
        assert!((p05 - 0.05).abs() < 1e-4);
    }

    #[test]
    fn test_digamma_accuracy_and_edge_cases() {
        // Euler-Mascheroni constant gamma = 0.57721566490153286060...
        const GAMMA: f64 = 0.577_215_664_901_532_9;
        // Exact identities:
        // psi(1) = -gamma
        assert!((digamma(1.0) + GAMMA).abs() < 1e-15);
        // psi(2) = 1 - gamma
        assert!((digamma(2.0) - (1.0 - GAMMA)).abs() < 1e-15);
        // psi(0.5) = -gamma - 2*ln(2)
        assert!((digamma(0.5) - (-GAMMA - 2.0 * std::f64::consts::LN_2)).abs() < 1e-15);
        // psi(0.25) = -gamma - pi/2 - 3*ln(2)
        let psi_quarter = -GAMMA - 0.5 * PI - 3.0 * std::f64::consts::LN_2;
        assert!((digamma(0.25) - psi_quarter).abs() < 1e-15);
        // psi(10) = H_9 - gamma
        let h9: f64 = (1..=9).map(|k| 1.0 / (k as f64)).sum();
        assert!((digamma(10.0) - (h9 - GAMMA)).abs() < 1e-15);
        // psi(100) = H_99 - gamma
        let h99: f64 = (1..=99).map(|k| 1.0 / (k as f64)).sum();
        assert!((digamma(100.0) - (h99 - GAMMA)).abs() < 1e-14);
        // Recurrence check at small x = 1e-6: psi(x + 1) - psi(x) == 1/x
        let x = 1e-6;
        assert!(((digamma(x + 1.0) - digamma(x)) - 1.0 / x).abs() / (1.0 / x) < 1e-14);
        // Negative non-integer via reflection: psi(-0.5) = psi(1.5) = 2 - gamma - 2*ln(2)
        assert!((digamma(-0.5) - (2.0 - GAMMA - 2.0 * std::f64::consts::LN_2)).abs() < 1e-14);
        // Non-positive integers, NaN, +/-inf
        assert!(digamma(0.0).is_nan());
        assert!(digamma(-1.0).is_nan());
        assert!(digamma(-5.0).is_nan());
        assert!(digamma(f64::NAN).is_nan());
        assert!(digamma(f64::NEG_INFINITY).is_nan());
        assert_eq!(digamma(f64::INFINITY), f64::INFINITY);
    }

    #[test]
    fn test_normal_cdf_sf_and_inverse_cdf() {
        assert_eq!(normal_cdf(0.0), 0.5);
        assert_eq!(normal_sf(0.0), 0.5);
        assert!((normal_cdf(1.959_963_984_540_054) - 0.975).abs() < 1e-13);
        assert!((normal_sf(1.959_963_984_540_054) - 0.025).abs() < 1e-13);
        assert!((normal_cdf(-1.644_853_626_951_472_2) - 0.05).abs() < 1e-13);
        assert!((normal_sf(1.644_853_626_951_472_2) - 0.05).abs() < 1e-13);

        // Deep tails without 1 - cdf cancellation (z = 8.0 -> sf ~ 6.220960574271785e-16)
        let sf8 = normal_sf(8.0);
        assert!(((sf8 - 6.220_960_574_271_785e-16) / 6.220_960_574_271_785e-16).abs() < 1e-12);
        assert!(((normal_cdf(-8.0) - sf8) / sf8).abs() < 1e-15);

        // Extreme tail z = 20.0 -> sf ~ 2.753624118606155e-89
        let sf20 = normal_sf(20.0);
        assert!(((sf20 - 2.753_624_118_606_155e-89) / 2.753_624_118_606_155e-89).abs() < 1e-12);

        // Roundtrip normal_cdf(normal_inverse_cdf(p)) == p across wide range including deep tails
        for &p in &[
            1e-15_f64,
            1e-12,
            1e-8,
            1e-4,
            0.001,
            0.025,
            0.05,
            0.25,
            0.5,
            0.75,
            0.95,
            0.975,
            0.999,
            1.0 - 1e-8,
            1.0 - 1e-12,
        ] {
            let z = normal_inverse_cdf(p);
            let p_back = normal_cdf(z);
            assert!(
                (p_back - p).abs() <= 1e-13 * p.min(1.0 - p).max(1e-15),
                "normal roundtrip failed at p={p}: z={z}, p_back={p_back}"
            );
        }
        // Specific known quantiles to < 1e-14
        assert!((normal_inverse_cdf(0.975) - 1.959_963_984_540_054).abs() < 1e-13);
        assert!((normal_inverse_cdf(0.05) + 1.644_853_626_951_472_2).abs() < 1e-13);

        // Edge cases
        assert_eq!(normal_inverse_cdf(0.0), f64::NEG_INFINITY);
        assert_eq!(normal_inverse_cdf(1.0), f64::INFINITY);
        assert_eq!(normal_inverse_cdf(0.5), 0.0);
        assert!(normal_inverse_cdf(-0.1).is_nan());
        assert!(normal_inverse_cdf(1.1).is_nan());
        assert!(normal_inverse_cdf(f64::NAN).is_nan());
        assert_eq!(normal_cdf(f64::INFINITY), 1.0);
        assert_eq!(normal_cdf(f64::NEG_INFINITY), 0.0);
        assert!(normal_cdf(f64::NAN).is_nan());
    }

    #[test]
    fn test_regularized_beta_and_f_dist_sf() {
        // Exact closed forms:
        // I_x(1, b) = 1 - (1 - x)^b ; I_x(a, 1) = x^a
        assert!((regularized_beta(0.3, 1.0, 5.0) - (1.0 - 0.7_f64.powi(5))).abs() < 1e-14);
        assert!((regularized_beta(0.3, 4.0, 1.0) - 0.3_f64.powi(4)).abs() < 1e-14);
        // Arcsine: I_x(0.5, 0.5) = (2/pi) * asin(sqrt(x))
        for &x in &[0.1_f64, 0.25, 0.5, 0.75, 0.9] {
            let exact = (2.0 / PI) * x.sqrt().asin();
            assert!((regularized_beta(x, 0.5, 0.5) - exact).abs() < 1e-14);
        }
        // Symmetry: I_x(a, b) + I_{1-x}(b, a) == 1
        assert!((regularized_beta(0.37, 2.5, 7.3) + regularized_beta(0.63, 7.3, 2.5) - 1.0).abs() < 1e-14);
        // Beta(2, 3) polynomial: I_x(2, 3) = x^2 * (6 - 8x + 3x^2)
        for &x in &[0.05_f64, 0.4, 0.85] {
            let exact = x * x * (6.0 - 8.0 * x + 3.0 * x * x);
            assert!((beta_cdf(x, 2.0, 3.0) - exact).abs() < 1e-14);
        }
        // Bounds & invalid inputs
        assert_eq!(regularized_beta(0.0, 2.0, 3.0), 0.0);
        assert_eq!(regularized_beta(-1.0, 2.0, 3.0), 0.0);
        assert_eq!(regularized_beta(1.0, 2.0, 3.0), 1.0);
        assert_eq!(regularized_beta(2.0, 2.0, 3.0), 1.0);
        assert!(regularized_beta(0.5, 0.0, 1.0).is_nan());
        assert!(regularized_beta(0.5, 1.0, -1.0).is_nan());
        assert!(regularized_beta(f64::NAN, 1.0, 1.0).is_nan());

        // F-distribution survival function:
        // F(1, d2) as d2 -> 1e6 converges tightly to Chi2(1): f = 3.84145882 -> p ~ 0.05
        let p_large_d2 = f_dist_sf(3.841_458_82, 1.0, 1e6);
        assert!((p_large_d2 - 0.05).abs() < 1e-5, "F(1, 1e6) got {p_large_d2}");
        // F(2, 2): SF(f) = 1 / (1 + f) exact!
        for &f in &[0.25_f64, 1.0, 4.0, 19.0, 99.0] {
            assert!((f_dist_sf(f, 2.0, 2.0) - 1.0 / (1.0 + f)).abs() < 1e-14);
        }
        // F(5, 10) at f = 3.32583453 -> p = 0.05
        assert!((f_dist_sf(3.325_834_53, 5.0, 10.0) - 0.05).abs() < 1e-7);
        // Edge cases
        assert_eq!(f_dist_sf(0.0, 2.0, 10.0), 1.0);
        assert_eq!(f_dist_sf(-5.0, 2.0, 10.0), 1.0);
        assert_eq!(f_dist_sf(f64::INFINITY, 2.0, 10.0), 0.0);
        assert!(f_dist_sf(1.0, 0.0, 10.0).is_nan());
        assert!(f_dist_sf(1.0, 2.0, -1.0).is_nan());
        assert!(f_dist_sf(f64::NAN, 2.0, 10.0).is_nan());
    }

    #[test]
    fn test_beta_inverse_cdf_accuracy_and_extremes() {
        // Exact closed-form checks:
        // Beta(0.5, 0.5) inverse CDF = sin^2(pi * p / 2)
        for &p in &[0.05_f64, 0.25, 0.5, 0.75, 0.95] {
            let exact = (0.5 * PI * p).sin().powi(2);
            let got = beta_inverse_cdf(p, 0.5, 0.5);
            assert!((got - exact).abs() < 1e-13, "arcsine p={p}: got={got}, exact={exact}");
        }
        // Beta(1, 5) and Beta(5, 1)
        assert!((beta_inverse_cdf(0.05, 1.0, 5.0) - (1.0 - 0.95_f64.powf(0.2))).abs() < 1e-14);
        assert!((beta_inverse_cdf(0.95, 5.0, 1.0) - 0.95_f64.powf(0.2)).abs() < 1e-14);

        // Roundtrip beta_cdf(beta_inverse_cdf(p, a, b), a, b) == p across diverse & extreme shapes
        let cases: &[(f64, f64)] = &[
            (0.01, 10.0),
            (0.1, 0.1),
            (0.5, 5.0),
            (2.0, 5.0),
            (5.0, 2.0),
            (10.0, 10.0),
            (50.0, 200.0),
            (5000.0, 5000.0),
            (100.0, 0.5),
            (0.5, 100.0),
        ];
        for &(a, b) in cases {
            for &p in &[0.01_f64, 0.05, 0.5, 0.95, 0.99] {
                let x = beta_inverse_cdf(p, a, b);
                assert!(
                    x.is_finite() && (0.0..=1.0).contains(&x),
                    "invalid x={x} for a={a}, b={b}, p={p}"
                );
                let p_back = beta_cdf(x, a, b);
                // When b < 1 and x is very close to 1.0, pdf(x) diverges so a 0.5-ULP f64
                // rounding of x changes beta_cdf(x) by O(eps * (1-x)^(b-1)); verify exact
                // 1-ULP bracketing in that singular corner, and < 1e-12 everywhere else.
                let tol_ok = (p_back - p).abs() < 1e-12;
                let ulp_bracket_ok = {
                    let eps = 2.0 * f64::EPSILON * x.max(1.0);
                    let p_lo = beta_cdf((x - eps).max(0.0), a, b);
                    let p_hi = beta_cdf((x + eps).min(1.0), a, b);
                    p_lo <= p + 1e-12 && p_hi >= p - 1e-12
                };
                assert!(
                    tol_ok || ulp_bracket_ok,
                    "beta inverse roundtrip failed for a={a}, b={b}, p={p}: x={x}, p_back={p_back}"
                );
            }
        }
        // Extreme mirror Beta(10, 0.01): mass is ~1e-31 from 1.0 at p=0.5 (rounds to 1.0 in f64)
        assert_eq!(beta_inverse_cdf(0.5, 10.0, 0.01), 1.0);
        let x_low = beta_inverse_cdf(0.01, 10.0, 0.01);
        assert!((beta_cdf(x_low, 10.0, 0.01) - 0.01).abs() < 1e-12);

        // Langur extreme posterior CI shapes (a or b == 1e-6, p = 0.05 and 0.95):
        // Must terminate cleanly without NaN and preserve monotonicity lo <= hi.
        let lo_tiny_a = beta_inverse_cdf(0.05, 1e-6, 10.0);
        let hi_tiny_a = beta_inverse_cdf(0.95, 1e-6, 10.0);
        assert!(lo_tiny_a.is_finite() && hi_tiny_a.is_finite());
        assert!(lo_tiny_a >= 0.0 && lo_tiny_a <= hi_tiny_a && hi_tiny_a <= 1.0);
        let lo_tiny_b = beta_inverse_cdf(0.05, 10.0, 1e-6);
        let hi_tiny_b = beta_inverse_cdf(0.95, 10.0, 1e-6);
        assert!(lo_tiny_b.is_finite() && hi_tiny_b.is_finite());
        assert!(lo_tiny_b >= 0.0 && lo_tiny_b <= hi_tiny_b && hi_tiny_b <= 1.0);
        assert_eq!(beta_inverse_cdf(0.5, 1e-6, 1e-6), 0.5);
        assert_eq!(beta_inverse_cdf(0.05, 1e-6, 1e-6), 0.0);
        assert_eq!(beta_inverse_cdf(0.95, 1e-6, 1e-6), 1.0);

        // Edge cases
        assert_eq!(beta_inverse_cdf(0.0, 2.0, 3.0), 0.0);
        assert_eq!(beta_inverse_cdf(1.0, 2.0, 3.0), 1.0);
        assert!(beta_inverse_cdf(-0.1, 2.0, 3.0).is_nan());
        assert!(beta_inverse_cdf(1.1, 2.0, 3.0).is_nan());
        assert!(beta_inverse_cdf(0.5, 0.0, 3.0).is_nan());
        assert!(beta_inverse_cdf(0.5, 2.0, -1.0).is_nan());
        assert!(beta_inverse_cdf(f64::NAN, 2.0, 3.0).is_nan());
    }

    #[test]
    fn test_ln_choose_u32_max_and_binomial_cdf_o1_parity() {
        // u32::MAX must not overflow when computing n + 1
        let lc_max = ln_choose(u32::MAX, 1);
        assert!(lc_max.is_finite());
        assert!(
            (lc_max - (u32::MAX as f64).ln()).abs() < 1e-6,
            "ln_choose(u32::MAX, 1) = {lc_max}"
        );
        assert_eq!(ln_choose(u32::MAX, 0), 0.0);
        assert_eq!(ln_choose(u32::MAX, u32::MAX), 0.0);

        // O(1) regularized_beta binomial_cdf must match direct PMF summation across n=10, 50, 300
        for &(n, p) in &[(10u32, 0.05), (10, 0.5), (50, 0.25), (300, 0.15), (300, 0.5)] {
            let mut direct_sum = 0.0f64;
            for k in 0..=n {
                direct_sum += log_binomial_pmf(k, n, p).exp();
                if k == 0 || k == n / 4 || k == n / 2 || k == n {
                    let expected = direct_sum.clamp(1e-15, 1.0);
                    let got = binomial_cdf(n, k, p);
                    assert!(
                        (got - expected).abs() < 1e-11,
                        "binomial_cdf(n={n}, k={k}, p={p}): got={got}, direct={expected}"
                    );
                }
            }
        }
        assert!(binomial_cdf(20, 5, f64::NAN).is_nan());
        assert!(log_binomial_pmf(5, 20, f64::NAN).is_nan());
    }
}
