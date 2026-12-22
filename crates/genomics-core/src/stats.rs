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

    if x.is_nan() || x <= 0.0 {
        return f64::NAN;
    }
    if x.is_infinite() {
        return f64::INFINITY;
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

/// Stirling remainder `delta(x) = ln_gamma(x) - ((x - 0.5) * ln(x) - x + 0.5 * ln(2*pi))`
/// for `x >= 10.0` (accuracy `< 1e-16`).
#[inline]
fn stirling_delta(x: f64) -> f64 {
    let inv = 1.0 / x;
    let inv2 = inv * inv;
    inv * (1.0 / 12.0
        + inv2
            * (-1.0 / 360.0
                + inv2 * (1.0 / 1260.0 + inv2 * (-1.0 / 1680.0 + inv2 * (1.0 / 1188.0)))))
}

/// Cancellation-free `phi(mu) = mu - ln(1 + mu) >= 0` for `mu > -1.0`.
#[inline]
fn phi_mu(mu: f64) -> f64 {
    if mu.abs() < 0.05 {
        // Taylor series: mu^2/2 - mu^3/3 + mu^4/4 - ... (error < 1e-18 for |mu| < 0.05)
        let mut sum = 0.0_f64;
        let mut term = mu * mu;
        for k in 2..=16 {
            let dk = k as f64;
            if k & 1 == 0 {
                sum += term / dk;
            } else {
                sum -= term / dk;
            }
            term *= mu;
        }
        sum
    } else {
        mu - mu.ln_1p()
    }
}

/// Exact `log(-x + a * ln(x) - ln_gamma(a))` without `O(a * ln(a))` cancellation for large `a`.
#[inline]
fn gamma_log_pref(a: f64, x: f64) -> f64 {
    const HALF_LN_2PI: f64 = 0.918_938_533_204_672_7;
    if a >= 20.0 {
        let mu = (x - a) / a;
        -a * phi_mu(mu) - HALF_LN_2PI + 0.5 * a.ln() - stirling_delta(a)
    } else {
        -x + a * x.ln() - ln_gamma(a)
    }
}

/// Full-precision `0.5 * erfc(u)` for `u >= 0.0` via `regularized_gamma_q(0.5, u^2)` (< 1e-15).
#[inline]
fn half_erfc_pos(u: f64) -> f64 {
    if u == 0.0 {
        return 0.5;
    }
    let u2 = u * u;
    if u2 < 1.5 {
        0.5 * (1.0 - gamma_p_series(0.5, u2))
    } else {
        0.5 * gamma_q_cf(0.5, u2)
    }
}

/// Temme's uniform asymptotic expansion for `(P(a, x), Q(a, x))` when `a >= 100.0` and
/// `|x / a - 1.0| <= 0.35`, achieving `< 1e-13` relative accuracy up to `a >= 1e12`.
fn gamma_pq_temme(a: f64, x: f64) -> (f64, f64) {
    const C0: [f64; 15] = [
        -3.333_333_333_333_333e-01,
        8.333_333_333_333_333e-02,
        -1.481_481_481_481_481_5e-02,
        1.157_407_407_407_407_3e-03,
        3.527_336_860_670_194e-04,
        -1.787_551_440_329_218e-04,
        3.919_263_178_522_438e-05,
        -2.185_448_510_679_992e-06,
        -1.854_062_210_715_16e-06,
        8.296_711_340_953_087e-07,
        -1.766_595_273_682_607_8e-07,
        6.707_853_543_401_498e-09,
        1.026_180_978_424_030_9e-08,
        -4.382_036_018_453_353e-09,
        9.147_699_582_236_79e-10,
    ];
    const C1: [f64; 13] = [
        -2.962_962_962_962_963e-02,
        3.472_222_222_222_222e-03,
        1.410_934_744_268_077_7e-03,
        -8.937_757_201_646_09e-04,
        2.351_557_907_113_462_7e-04,
        -1.529_813_957_475_994_4e-05,
        -1.483_249_768_572_128e-05,
        7.467_040_206_857_778e-06,
        -1.766_595_273_682_608e-06,
        7.378_638_897_741_648e-08,
        1.231_417_174_108_837e-07,
        -5.696_646_823_989_359e-08,
        1.280_677_941_513_150_7e-08,
    ];
    const C2: [f64; 11] = [
        2.821_869_488_536_155_4e-03,
        -2.681_327_160_493_827_3e-03,
        9.406_231_628_453_851e-04,
        -7.649_069_787_379_973e-05,
        -8.899_498_611_432_768e-05,
        5.226_928_144_800_444e-05,
        -1.413_276_218_946_086_4e-05,
        6.640_775_007_967_483e-07,
        1.231_417_174_108_837e-06,
        -6.266_311_506_388_295e-07,
        1.536_813_529_815_781e-07,
    ];
    const C3: [f64; 9] = [
        1.881_246_325_690_770_2e-03,
        -2.294_720_936_213_991_7e-04,
        -3.559_799_444_573_107e-04,
        2.613_464_072_400_222e-04,
        -8.479_657_313_676_519e-05,
        4.648_542_505_577_238_5e-06,
        9.851_337_392_870_696e-06,
        -5.639_680_355_749_465e-06,
        1.536_813_529_815_780_7e-06,
    ];
    const C4: [f64; 7] = [
        -7.119_598_889_146_215e-04,
        7.840_392_217_200_666e-04,
        -3.391_862_925_470_607_4e-04,
        2.324_271_252_788_619_3e-05,
        5.910_802_435_722_417_5e-05,
        -3.947_776_249_024_626e-05,
        1.229_450_823_852_624_6e-05,
    ];
    const C5: [f64; 5] = [
        -6.783_725_850_941_215e-04,
        6.972_813_758_365_857e-05,
        2.364_320_974_288_967e-04,
        -1.973_888_124_512_313e-04,
        7.376_704_943_115_748e-05,
    ];

    #[inline(always)]
    fn horner(coefs: &[f64], eta: f64) -> f64 {
        let mut acc = 0.0_f64;
        for &c in coefs.iter().rev() {
            acc = acc * eta + c;
        }
        acc
    }

    let mu = (x - a) / a;
    let phi = phi_mu(mu);
    let eta = (2.0 * phi).sqrt().copysign(mu);
    let inv_a = 1.0 / a;
    let s = horner(&C0, eta)
        + inv_a
            * (horner(&C1, eta)
                + inv_a
                    * (horner(&C2, eta)
                        + inv_a
                            * (horner(&C3, eta)
                                + inv_a * (horner(&C4, eta) + inv_a * horner(&C5, eta)))));
    let log_r = -a * phi - stirling_delta(a);
    let r = (log_r.exp() / (2.0 * PI * a).sqrt()) * s;
    let u = eta * (0.5 * a).sqrt();
    if u >= 0.0 {
        let q = (half_erfc_pos(u) + r).clamp(0.0, 1.0);
        ((1.0 - q).clamp(0.0, 1.0), q)
    } else {
        let p = (half_erfc_pos(-u) - r).clamp(0.0, 1.0);
        (p, (1.0 - p).clamp(0.0, 1.0))
    }
}

/// Lower regularized incomplete gamma function `P(a, x) = gamma(a, x) / Gamma(a)` for `a > 0, x >= 0`.
///
/// Uses Temme's uniform asymptotic expansion for large `a >= 100` near `x ≈ a`, power series
/// when `x < a + 1`, and modified Lentz continued fraction (`1 - Q(a, x)`) when `x >= a + 1`,
/// achieving `< 1e-13` accuracy across small and extreme parameters (`a` up to `>= 1e10`).
#[inline]
pub fn regularized_gamma_p(a: f64, x: f64) -> f64 {
    if a <= 0.0 || x < 0.0 || !a.is_finite() || x.is_nan() {
        return f64::NAN;
    }
    if x == 0.0 {
        return 0.0;
    }
    if x.is_infinite() {
        return 1.0;
    }
    if a >= 100.0 && ((x - a) / a).abs() <= 0.35 {
        return gamma_pq_temme(a, x).0;
    }
    if x < a + 1.0 {
        gamma_p_series(a, x)
    } else {
        (1.0 - gamma_q_cf(a, x)).clamp(0.0, 1.0)
    }
}

/// Upper regularized incomplete gamma function `Q(a, x) = 1 - P(a, x)` for `a > 0, x >= 0`.
///
/// Computes directly via Temme's uniform asymptotic expansion (`a >= 100`, `|x/a - 1| <= 0.35`)
/// or modified Lentz continued fraction when `x >= a + 1` to avoid catastrophic cancellation in
/// extreme upper tails (`< 1e-13` relative accuracy).
#[inline]
pub fn regularized_gamma_q(a: f64, x: f64) -> f64 {
    if a <= 0.0 || x < 0.0 || !a.is_finite() || x.is_nan() {
        return f64::NAN;
    }
    if x == 0.0 {
        return 1.0;
    }
    if x.is_infinite() {
        return 0.0;
    }
    if a >= 100.0 && ((x - a) / a).abs() <= 0.35 {
        return gamma_pq_temme(a, x).1;
    }
    if x < a + 1.0 {
        (1.0 - gamma_p_series(a, x)).clamp(0.0, 1.0)
    } else {
        gamma_q_cf(a, x)
    }
}

fn gamma_p_series(a: f64, x: f64) -> f64 {
    const MAX_ITERS: usize = 2000;
    const EPS: f64 = 1e-15;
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
    let log_pref = gamma_log_pref(a, x);
    (sum * log_pref.exp()).clamp(0.0, 1.0)
}

fn gamma_q_cf(a: f64, x: f64) -> f64 {
    const MAX_ITERS: usize = 2000;
    const EPS: f64 = 1e-15;
    const FPMIN: f64 = 1e-300;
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
    let log_pref = gamma_log_pref(a, x);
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
    if x.is_nan() || !df.is_finite() || df <= 0.0 {
        return f64::NAN;
    }
    if x <= 0.0 {
        return 1.0;
    }
    if x.is_infinite() {
        return 0.0;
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
fn beta_log_bt(x: f64, one_minus_x: f64, a: f64, b: f64) -> f64 {
    const HALF_LN_2PI: f64 = 0.918_938_533_204_672_7;
    if a >= 10.0 && b >= 10.0 {
        // Exact cancellation-free identity:
        // ln(x^a * (1-x)^b / B(a,b)) = -0.5*ln(2*pi) + 0.5*ln(a*b/(a+b))
        //   + (delta(a+b) - delta(a) - delta(b)) - a*phi(u) - b*phi(v)
        // where u = (x*b - (1-x)*a) / a, v = -(x*b - (1-x)*a) / b.
        // Near the mode (`|u| < 0.25 && |v| < 0.25`), `phi_mu` avoids `a*ln(...) + b*ln(...)`
        // cancellation. In the deep tails (`|u| >= 0.25 || |v| >= 0.25`), `1 + u = x*(a+b)/a`
        // can lose precision in `x*b - (1-x)*a`, so evaluate the identical algebraic form
        // `a*(ln(x) + ln1p(b/a)) + b*(ln(1-x) + ln1p(a/b))` directly.
        let diff = x * b - one_minus_x * a;
        let u = diff / a;
        let v = -diff / b;
        let log_pow_term = if u.abs() < 0.25 && v.abs() < 0.25 {
            -a * phi_mu(u) - b * phi_mu(v)
        } else {
            let ln_x = if x < 0.5 { x.ln() } else { (-one_minus_x).ln_1p() };
            let ln_1mx = if one_minus_x < 0.5 {
                one_minus_x.ln()
            } else {
                (-x).ln_1p()
            };
            a * (ln_x + (b / a).ln_1p()) + b * (ln_1mx + (a / b).ln_1p())
        };
        -HALF_LN_2PI
            + 0.5 * (a * (b / (a + b))).ln()
            + (stirling_delta(a + b) - stirling_delta(a) - stirling_delta(b))
            + log_pow_term
    } else if a >= 10.0 && b < 10.0 {
        // Cancellation-free when `a` is huge and `b` is moderate/small (e.g. F(1, 1e8)):
        // ln_gamma(a+b) - ln_gamma(a) = b*ln(a) + (b - 0.5)*ln1p(b/a) - a*phi(b/a) + delta(a+b) - delta(a)
        let r = b / a;
        let lg_diff = (b - 0.5) * r.ln_1p() - a * phi_mu(r)
            + (stirling_delta(a + b) - stirling_delta(a));
        let ln_x = if x < 0.5 { x.ln() } else { (-one_minus_x).ln_1p() };
        let ln_a_1mx = if one_minus_x < 0.5 {
            (a * one_minus_x).ln()
        } else {
            a.ln() + (-x).ln_1p()
        };
        lg_diff - ln_gamma(b) + a * ln_x + b * ln_a_1mx
    } else if b >= 10.0 && a < 10.0 {
        let r = a / b;
        let lg_diff = (a - 0.5) * r.ln_1p() - b * phi_mu(r)
            + (stirling_delta(a + b) - stirling_delta(b));
        let ln_1mx = if one_minus_x < 0.5 {
            one_minus_x.ln()
        } else {
            (-x).ln_1p()
        };
        let ln_b_x = if x < 0.5 {
            (b * x).ln()
        } else {
            b.ln() + (-one_minus_x).ln_1p()
        };
        lg_diff - ln_gamma(a) + b * ln_1mx + a * ln_b_x
    } else {
        let ln_x = if x < 0.5 { x.ln() } else { (-one_minus_x).ln_1p() };
        let ln_1mx = if one_minus_x < 0.5 {
            one_minus_x.ln()
        } else {
            (-x).ln_1p()
        };
        ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * ln_x + b * ln_1mx
    }
}

#[inline]
fn regularized_beta_xy(x: f64, one_minus_x: f64, a: f64, b: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if one_minus_x <= 0.0 {
        return 1.0;
    }
    if a == b && x == one_minus_x {
        return 0.5;
    }
    let log_bt = beta_log_bt(x, one_minus_x, a, b);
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
    const MAX_ITERS: usize = 10_000;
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
    // Check exact closed forms BEFORE reflection so extreme tails with `a == 1` or `b == 1`
    // (e.g. `p = 1e-100, a = 1000, b = 1`) never suffer `1 - p` rounding to `1.0`.
    if (b - 1.0).abs() == 0.0 {
        return if p <= 0.5 {
            (p.ln() / a).exp().clamp(0.0, 1.0)
        } else {
            ((-(1.0 - p)).ln_1p() / a).exp().clamp(0.0, 1.0)
        };
    }
    if (a - 1.0).abs() == 0.0 {
        return if p <= 0.5 {
            (-((-p).ln_1p() / b).exp_m1()).clamp(0.0, 1.0)
        } else {
            (1.0 - ((1.0 - p).ln() / b).exp()).clamp(0.0, 1.0)
        };
    }
    // Reflect strictly on `p > 0.5` (or `p == 0.5 && a > b`, where `1 - p == 0.5` is exact and
    // reflection places the median near 0 instead of 1) so `beta_inverse_cdf_lower` always
    // receives `p in (0, 0.5]` with full exponent precision.
    if p > 0.5 || (p == 0.5 && a > b) {
        return (1.0 - beta_inverse_cdf_lower(1.0 - p, b, a)).clamp(0.0, 1.0);
    }
    beta_inverse_cdf_lower(p, a, b)
}

/// Compute `(ln(I_x(a, b)), d/d(ln x) ln(I_x(a, b)))` without underflow even in extreme tails
/// (`I_x << 1e-308`).
#[inline]
fn ln_regularized_beta_and_deriv(x: f64, one_minus_x: f64, a: f64, b: f64) -> (f64, f64) {
    if x <= 0.0 {
        return (f64::NEG_INFINITY, a);
    }
    if one_minus_x <= 0.0 {
        return (0.0, 0.0);
    }
    let log_bt = beta_log_bt(x, one_minus_x, a, b);
    if x < (a + 1.0) / (a + b + 2.0) {
        let cf = beta_cf(a, b, x);
        let ln_cdf = log_bt + (cf / a).ln();
        // Exact identity: x * pdf(x) / I_x(a, b) = (bt / (1 - x)) / (bt * cf / a) = a / ((1 - x) * cf)
        let deriv = a / (one_minus_x * cf);
        (ln_cdf, deriv)
    } else {
        let q_tail = regularized_beta_xy(one_minus_x, x, b, a);
        let ln_cdf = if q_tail < 0.5 {
            (-q_tail).ln_1p()
        } else {
            (1.0 - q_tail).max(f64::MIN_POSITIVE).ln()
        };
        let log_x_pdf = log_bt - one_minus_x.ln();
        let deriv = (log_x_pdf - ln_cdf).exp();
        (ln_cdf, deriv)
    }
}

fn beta_inverse_cdf_lower(p: f64, a: f64, b: f64) -> f64 {
    if p == 0.5 && (a - b).abs() == 0.0 {
        return 0.5;
    }

    let ln_p = p.ln();
    let ln_beta = ln_gamma(a) + ln_gamma(b) - ln_gamma(a + b);

    // Tail asymptote: I_x(a, b) ~ x^a / (a * B(a, b)) as x -> 0.
    let log_x_asymp = (ln_p + a.ln() + ln_beta) / a;
    let asymp_cand = if log_x_asymp.is_finite() && log_x_asymp < -1e-6 && log_x_asymp > -708.0 {
        let v = log_x_asymp.exp();
        if v.is_finite() && v > 0.0 && v < 1.0 {
            Some(v)
        } else {
            None
        }
    } else {
        None
    };

    // Initial guess x0 in (0, 1). Note `x` can exceed 0.5 even when `p <= 0.5` (e.g., `a >> b`).
    let mut x = if a >= 1.0 && b >= 1.0 {
        let z = normal_inverse_cdf(p);
        let al = (z * z - 3.0) / 6.0;
        let h = 2.0 / (1.0 / (2.0 * a - 1.0) + 1.0 / (2.0 * b - 1.0));
        let w = (z * (h + al).sqrt() / h)
            - (1.0 / (2.0 * b - 1.0) - 1.0 / (2.0 * a - 1.0)) * (al + 5.0 / 6.0 - 2.0 / (3.0 * h));
        let cf_cand = a / (a + b * (2.0 * w).exp());
        let cf_valid = if cf_cand.is_finite() && cf_cand > 0.0 && cf_cand < 1.0 {
            Some(cf_cand)
        } else {
            None
        };
        if p < 1e-12 {
            match (asymp_cand, cf_valid) {
                (Some(xa), Some(xc)) => {
                    let ea = (ln_regularized_beta_and_deriv(xa, 1.0 - xa, a, b).0 - ln_p).abs();
                    let ec = (ln_regularized_beta_and_deriv(xc, 1.0 - xc, a, b).0 - ln_p).abs();
                    if ea.is_finite() && (!ec.is_finite() || ea <= ec) {
                        xa
                    } else {
                        xc
                    }
                }
                (Some(xa), None) => xa,
                (None, Some(xc)) => xc,
                (None, None) => (a / (a + b)).clamp(1e-12, 1.0 - 1e-12),
            }
        } else {
            cf_valid
                .or(asymp_cand)
                .unwrap_or_else(|| (a / (a + b)).clamp(1e-12, 1.0 - 1e-12))
        }
    } else if log_x_asymp < -708.0 {
        if ln_regularized_beta_and_deriv(f64::MIN_POSITIVE, 1.0, a, b).0 >= ln_p {
            return 0.0;
        }
        1e-150
    } else {
        asymp_cand.unwrap_or_else(|| (a / (a + b)).clamp(1e-12, 1.0 - 1e-12))
    };

    if x <= f64::MIN_POSITIVE {
        if ln_regularized_beta_and_deriv(f64::MIN_POSITIVE, 1.0, a, b).0 >= ln_p {
            return 0.0;
        }
        x = f64::MIN_POSITIVE.sqrt();
    } else if x >= 1.0 {
        x = 1.0 - 1e-12;
    }

    let mut lo = 0.0_f64;
    let mut hi = 1.0_f64;
    let mut prev_abs_err = f64::INFINITY;
    let mut stall_steps = 0u32;

    for _ in 0..128 {
        let one_minus_x = 1.0 - x;
        let (ln_cdf, deriv) = ln_regularized_beta_and_deriv(x, one_minus_x, a, b);
        let ln_err = ln_cdf - ln_p;
        let abs_err = ln_err.abs();
        if ln_err == 0.0 || abs_err <= 1e-14 {
            return x;
        }
        if ln_err < 0.0 {
            lo = x;
        } else {
            hi = x;
        }
        if hi - lo <= 4.0 * f64::EPSILON * hi.max(f64::MIN_POSITIVE) {
            return 0.5 * (lo + hi);
        }

        if abs_err > 0.5 * prev_abs_err {
            stall_steps += 1;
        } else {
            stall_steps = 0;
        }
        prev_abs_err = abs_err;

        // Newton step in log-x / log-probability space: u_next = ln(x) - (ln I_x - ln p) / deriv.
        let newton_cand = if stall_steps < 2 && ln_err.is_finite() && deriv.is_finite() && deriv > 0.0
        {
            let du = ln_err / deriv;
            if du.abs() < 1e-4 {
                x * (1.0 - du)
            } else {
                let next_u = x.ln() - du;
                if next_u > -708.0 && next_u < 0.0 {
                    next_u.exp()
                } else {
                    f64::NAN
                }
            }
        } else {
            f64::NAN
        };

        let next = if newton_cand.is_finite() && newton_cand > lo && newton_cand < hi {
            newton_cand
        } else {
            stall_steps = 0;
            if lo > 0.0 && hi / lo > 1.5 {
                // Geometric bisection when bracket spans wide scales.
                let mid = (0.5 * (lo.ln() + hi.ln())).exp();
                if mid > lo && mid < hi {
                    mid
                } else {
                    0.5 * (lo + hi)
                }
            } else if lo == 0.0 && hi > f64::MIN_POSITIVE {
                let target_u = if log_x_asymp.is_finite() && log_x_asymp < hi.ln() {
                    0.5 * (hi.ln() + log_x_asymp.max(-708.0))
                } else {
                    0.5 * (hi.ln() + (-708.0_f64))
                };
                let probe = target_u.exp();
                if probe > lo && probe < hi {
                    probe
                } else {
                    0.5 * hi
                }
            } else {
                0.5 * (lo + hi)
            }
        };

        if (next - x).abs() <= 4.0 * f64::EPSILON * x.max(f64::MIN_POSITIVE) && abs_err <= 1e-11 {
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
    if !p.is_finite() || !(0.0..=1.0).contains(&p) {
        return f64::NAN;
    }
    if k_max >= n || p == 0.0 {
        return 1.0;
    }
    if p == 1.0 {
        return 0.0;
    }
    let cdf = regularized_beta_xy(1.0 - p, p, (n - k_max) as f64, (k_max as f64) + 1.0);
    if !cdf.is_finite() {
        return 0.0;
    }
    cdf.clamp(0.0, 1.0)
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

    #[test]
    fn test_audit_extreme_tails_temme_gamma_beta_inv_and_boundaries() {
        // GR-P2-2: extreme boundaries
        assert_eq!(ln_gamma(f64::INFINITY), f64::INFINITY);
        assert_eq!(chi2_sf(f64::INFINITY, 1.0), 0.0);
        assert_eq!(regularized_gamma_p(5.0, f64::INFINITY), 1.0);
        assert_eq!(regularized_gamma_q(5.0, f64::INFINITY), 0.0);
        assert_eq!(regularized_beta(0.5, 1e8, 1e8), 0.5);
        assert!((f_dist_sf(1.0005, 1e8, 1e8) - 6.220_625_758_116_538e-3).abs() < 1e-11);
        assert_eq!(binomial_cdf(1_000_000_000, 0, 0.0), 1.0);
        assert_eq!(binomial_cdf(1_000_000_000, 999_999_999, 1.0), 0.0);
        assert!(binomial_cdf(10, 3, -0.5).is_nan());
        assert!(binomial_cdf(10, 3, 1.5).is_nan());

        // GR-P0-4: Temme uniform asymptotic expansion for large a / df / lambda up to 1e8
        assert!((chi2_sf(100.0, 100.0) - 0.481_191_684_528_09).abs() < 1e-11);
        assert!((chi2_sf(1e5, 1e5) - 0.499_405_291_895_206_7).abs() < 1e-11);
        assert!((chi2_sf(1e6, 1e6) - 0.499_811_936_803_394_5).abs() < 1e-11);
        assert!((chi2_sf(1e8, 1e8) - 0.499_981_193_680_546_3).abs() < 1e-11);
        assert!((poisson_cdf(100_000, 1e5) - 0.500_841_043_099_340_1).abs() < 1e-11);
        assert!((poisson_sf(100_000, 1e5) - 0.499_158_956_900_659_9).abs() < 1e-11);
        assert!((poisson_cdf(100_000_000, 1e8) - 0.500_026_596_151_992_7).abs() < 1e-11);
        assert!((poisson_sf(100_000_000, 1e8) - 0.499_973_403_848_007_2).abs() < 1e-11);

        // GR-P0-3: beta_inverse_cdf extreme tails (closed forms + p > 0.5 reflection + [0, 1] bracket)
        assert!((beta_inverse_cdf(1e-17, 60.0, 1.0) - 0.520_794_832_859_546_3).abs() < 1e-12);
        assert!((beta_inverse_cdf(1e-100, 1000.0, 1.0) - 0.794_328_234_724_281_5).abs() < 1e-12);
        assert!((beta_inverse_cdf(1e-200, 1000.0, 2.0) - 0.627_230_829_476_228_1).abs() < 1e-11);
        assert!(
            (beta_inverse_cdf(1.0 - 1e-15, 2.0, 1000.0) - 0.037_469_417_764_888_32).abs() < 1e-11
        );
        assert!(
            (beta_inverse_cdf(1.0 - 1e-15, 0.5, 100.0) - 0.275_986_209_102_702_1).abs() < 1e-11
        );

        // GR2-P1-2: extreme-tail monotonicity and accuracy for p down to 1e-300, a up to 1e6, b up to 1e6
        let cases = [
            (1e-30, 10.0, 1000.0, 4.510_306_231_9e-6_f64),
            (1e-50, 10.0, 1000.0, 4.508_477_596_2e-8),
            (1e-100, 10.0, 1000.0, 4.508_459_136_4e-13),
            (1e-300, 10.0, 1000.0, 4.508_459_136_2e-33),
            (1e-100, 100.0, 100.0, 2.660_211_283_5e-2),
            (1e-300, 100.0, 100.0, 2.591_503_618_5e-4),
            (1e-300, 10.0, 1e6, 4.528_708_308_9e-36),
        ];
        for (p, a, b, expected) in cases {
            let x = beta_inverse_cdf(p, a, b);
            let rel = (x - expected).abs() / expected;
            assert!(
                rel < 1e-10,
                "beta_inverse_cdf({p:e}, {a}, {b}) = {x:e}, expected {expected:e} (rel={rel:e})"
            );
            let rt = regularized_beta(x, a, b);
            let rt_rel = (rt - p).abs() / p;
            assert!(
                rt_rel < 1e-10,
                "roundtrip regularized_beta({x:e}, {a}, {b}) = {rt:e}, target {p:e} (rel={rt_rel:e})"
            );
        }
        assert!(beta_inverse_cdf(1e-300, 10.0, 1000.0) < beta_inverse_cdf(1e-100, 10.0, 1000.0));
        assert!(beta_inverse_cdf(1e-300, 100.0, 100.0) < beta_inverse_cdf(1e-100, 100.0, 100.0));
        // Exact finite-polynomial check for a=1e6, b=10, p=1e-300: ln(I_x) == ln(1e-300)
        let x_hi = beta_inverse_cdf(1e-300, 1e6, 10.0);
        let (ln_cdf_hi, _) = ln_regularized_beta_and_deriv(x_hi, 1.0 - x_hi, 1e6, 10.0);
        assert!(
            (ln_cdf_hi - (1e-300_f64).ln()).abs() < 1e-8,
            "ln_cdf_hi={ln_cdf_hi}, target={}",
            (1e-300_f64).ln()
        );
    }
}
