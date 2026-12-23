//! Literal ports of the commons-math3 3.5 special functions and distributions used by FilterMutectCalls and
//! LearnReadOrientationModel: `Gamma`, `Beta`, `ContinuedFraction`, `SaddlePointExpansion`,
//! `BinomialDistribution`, `CombinatoricsUtils.binomialCoefficientLog`, `BrentOptimizer`, `Precision.equals`,
//! plus GATK's `BetaBinomialDistribution`. Everything goes through [`crate::fastmath`] exactly where the Java
//! code calls `FastMath`, so results are bit-identical to the JVM (see tests/java_math.rs).

use crate::fastmath as fm;
use std::sync::OnceLock;

// ------------------------------------------------------------------------------------------------
// Gamma
// ------------------------------------------------------------------------------------------------

/// `Gamma.GAMMA` (Euler-Mascheroni)
pub const GAMMA: f64 = 0.577215664901532860606512090082;
const LANCZOS_G: f64 = 607.0 / 128.0;
const LANCZOS: [f64; 15] = [
    0.99999999999999709182,
    57.156235665862923517,
    -59.597960355475491248,
    14.136097974741747174,
    -0.49191381609762019978,
    0.33994649984811888699e-4,
    0.46523628927048575665e-4,
    -0.98374475304879564677e-4,
    0.15808870322491248884e-3,
    -0.21026444172410488319e-3,
    0.21743961811521264320e-3,
    -0.16431810653676389022e-3,
    0.84418223983852743293e-4,
    -0.26190838401581408670e-4,
    0.36899182659531622704e-5,
];
const C_LIMIT: f64 = 49.0;
const S_LIMIT: f64 = 1e-5;

/// `Gamma.HALF_LOG_2_PI = 0.5 * FastMath.log(2.0 * FastMath.PI)`
fn half_log_2_pi() -> f64 {
    static V: OnceLock<f64> = OnceLock::new();
    *V.get_or_init(|| 0.5 * fm::log(2.0 * fm::PI))
}

const A0: f64 = 0.611609510448141581788E-08;
const A1: f64 = 0.624730830116465516210E-08;
const B1: f64 = 0.203610414066806987300E+00;
const B2: f64 = 0.266205348428949217746E-01;
const B3: f64 = 0.493944979382446875238E-03;
const B4: f64 = -0.851419432440314906588E-05;
const B5: f64 = -0.643045481779353022248E-05;
const B6: f64 = 0.992641840672773722196E-06;
const B7: f64 = -0.607761895722825260739E-07;
const B8: f64 = 0.195755836614639731882E-09;
const P0: f64 = 0.6116095104481415817861E-08;
const P1: f64 = 0.6871674113067198736152E-08;
const P2: f64 = 0.6820161668496170657918E-09;
const P3: f64 = 0.4686843322948848031080E-10;
const P4: f64 = 0.1572833027710446286995E-11;
const P5: f64 = -0.1249441572276366213222E-12;
const P6: f64 = 0.4343529937408594255178E-14;
const Q1: f64 = 0.3056961078365221025009E+00;
const Q2: f64 = 0.5464213086042296536016E-01;
const Q3: f64 = 0.4956830093825887312020E-02;
const Q4: f64 = 0.2692369466186361192876E-03;
const C: f64 = -0.422784335098467139393487909917598E+00;
const C0: f64 = 0.577215664901532860606512090082402E+00;
const C1: f64 = -0.655878071520253881077019515145390E+00;
const C2: f64 = -0.420026350340952355290039348754298E-01;
const C3: f64 = 0.166538611382291489501700795102105E+00;
const C4: f64 = -0.421977345555443367482083012891874E-01;
const C5: f64 = -0.962197152787697356211492167234820E-02;
const C6: f64 = 0.721894324666309954239501034044657E-02;
const C7: f64 = -0.116516759185906511211397108401839E-02;
const C8: f64 = -0.215241674114950972815729963053648E-03;
const C9: f64 = 0.128050282388116186153198626328164E-03;
const C10: f64 = -0.201348547807882386556893914210218E-04;
const C11: f64 = -0.125049348214267065734535947383309E-05;
const C12: f64 = 0.113302723198169588237412962033074E-05;
const C13: f64 = -0.205633841697760710345015413002057E-06;

/// `Gamma.lanczos`
pub fn lanczos(x: f64) -> f64 {
    let mut sum = 0.0;
    for i in (1..LANCZOS.len()).rev() {
        sum += LANCZOS[i] / (x + i as f64);
    }
    sum + LANCZOS[0]
}

/// `Gamma.invGamma1pm1` (argument must be in [-0.5, 1.5]; NaN otherwise instead of the Java exception)
pub fn inv_gamma1p_m1(x: f64) -> f64 {
    if !(-0.5..=1.5).contains(&x) {
        return f64::NAN;
    }
    let t = if x <= 0.5 { x } else { (x - 0.5) - 0.5 };
    if t < 0.0 {
        let a = A0 + t * A1;
        let mut b = B8;
        b = B7 + t * b;
        b = B6 + t * b;
        b = B5 + t * b;
        b = B4 + t * b;
        b = B3 + t * b;
        b = B2 + t * b;
        b = B1 + t * b;
        b = 1.0 + t * b;

        let mut c = C13 + t * (a / b);
        c = C12 + t * c;
        c = C11 + t * c;
        c = C10 + t * c;
        c = C9 + t * c;
        c = C8 + t * c;
        c = C7 + t * c;
        c = C6 + t * c;
        c = C5 + t * c;
        c = C4 + t * c;
        c = C3 + t * c;
        c = C2 + t * c;
        c = C1 + t * c;
        c = C + t * c;
        if x > 0.5 { t * c / x } else { x * ((c + 0.5) + 0.5) }
    } else {
        let mut p = P6;
        p = P5 + t * p;
        p = P4 + t * p;
        p = P3 + t * p;
        p = P2 + t * p;
        p = P1 + t * p;
        p = P0 + t * p;

        let mut q = Q4;
        q = Q3 + t * q;
        q = Q2 + t * q;
        q = Q1 + t * q;
        q = 1.0 + t * q;

        let mut c = C13 + (p / q) * t;
        c = C12 + t * c;
        c = C11 + t * c;
        c = C10 + t * c;
        c = C9 + t * c;
        c = C8 + t * c;
        c = C7 + t * c;
        c = C6 + t * c;
        c = C5 + t * c;
        c = C4 + t * c;
        c = C3 + t * c;
        c = C2 + t * c;
        c = C1 + t * c;
        c = C0 + t * c;

        if x > 0.5 { (t / x) * ((c - 0.5) - 0.5) } else { x * c }
    }
}

/// `Gamma.logGamma1p`
pub fn log_gamma1p(x: f64) -> f64 {
    -fm::log1p(inv_gamma1p_m1(x))
}

/// `Gamma.logGamma`
pub fn log_gamma(x: f64) -> f64 {
    if x.is_nan() || x <= 0.0 {
        f64::NAN
    } else if x < 0.5 {
        log_gamma1p(x) - fm::log(x)
    } else if x <= 2.5 {
        log_gamma1p((x - 0.5) - 0.5)
    } else if x <= 8.0 {
        let n = (x - 1.5).floor() as i32;
        let mut prod = 1.0;
        for i in 1..=n {
            prod *= x - i as f64;
        }
        log_gamma1p(x - (n + 1) as f64) + fm::log(prod)
    } else {
        let sum = lanczos(x);
        let tmp = x + LANCZOS_G + 0.5;
        ((x + 0.5) * fm::log(tmp)) - tmp + half_log_2_pi() + fm::log(sum / x)
    }
}

/// `Gamma.gamma` for `0 < x <= 20` (the only range reachable from `Beta.logBeta`); NaN outside.
pub fn gamma(x: f64) -> f64 {
    if !(x > 0.0 && x <= 20.0) {
        return f64::NAN;
    }
    if x >= 1.0 {
        let mut prod = 1.0;
        let mut t = x;
        while t > 2.5 {
            t -= 1.0;
            prod *= t;
        }
        prod / (1.0 + inv_gamma1p_m1(t - 1.0))
    } else {
        // x in (0, 1): the `while (t < -0.5)` loop never runs
        1.0 / (x * (1.0 + inv_gamma1p_m1(x)))
    }
}

/// `Gamma.digamma`
pub fn digamma(x: f64) -> f64 {
    // iterative form of the Java recursion `digamma(x + 1) - 1 / x` (same operations, innermost first)
    if x.is_nan() || x.is_infinite() {
        return x;
    }
    let mut stack: Vec<f64> = Vec::new();
    let mut y = x;
    let base = loop {
        if y > 0.0 && y <= S_LIMIT {
            break -GAMMA - 1.0 / y;
        }
        if y >= C_LIMIT {
            let inv = 1.0 / (y * y);
            break fm::log(y) - 0.5 / y - inv * ((1.0 / 12.0) + inv * (1.0 / 120.0 - inv / 252.0));
        }
        stack.push(y);
        y += 1.0;
    };
    let mut r = base;
    while let Some(v) = stack.pop() {
        r -= 1.0 / v;
    }
    r
}

// ------------------------------------------------------------------------------------------------
// Precision / ContinuedFraction
// ------------------------------------------------------------------------------------------------

/// `Precision.equals(double, double, int maxUlps)`
pub fn precision_equals_ulps(x: f64, y: f64, max_ulps: i64) -> bool {
    const SGN_MASK: i64 = i64::MIN;
    let x_int = x.to_bits() as i64;
    let y_int = y.to_bits() as i64;
    let is_equal = if ((x_int ^ y_int) & SGN_MASK) == 0 {
        (x_int.wrapping_sub(y_int)).wrapping_abs() <= max_ulps
    } else {
        let (delta_plus, delta_minus) = if x_int < y_int { (y_int, x_int.wrapping_sub(i64::MIN)) } else { (x_int, y_int.wrapping_sub(i64::MIN)) };
        if delta_plus > max_ulps { false } else { delta_minus <= (max_ulps - delta_plus) }
    };
    is_equal && !x.is_nan() && !y.is_nan()
}

/// `Precision.equals(double, double)`
pub fn precision_equals(x: f64, y: f64) -> bool {
    precision_equals_ulps(x, y, 1)
}

/// `Precision.equals(double, double, double eps)`
fn precision_equals_eps(x: f64, y: f64, eps: f64) -> bool {
    precision_equals_ulps(x, y, 1) || (y - x).abs() <= eps
}

/// `ContinuedFraction.evaluate(x, epsilon, Integer.MAX_VALUE)`; returns NaN where Java throws
/// `ConvergenceException`.
fn continued_fraction(get_a: impl Fn(i32, f64) -> f64, get_b: impl Fn(i32, f64) -> f64, x: f64, epsilon: f64) -> f64 {
    let small = 1e-50;
    let mut h_prev = get_a(0, x);
    if precision_equals_eps(h_prev, 0.0, small) {
        h_prev = small;
    }
    let mut n: i32 = 1;
    let mut d_prev = 0.0;
    let mut c_prev = h_prev;
    let mut h_n = h_prev;
    while n < i32::MAX {
        let a = get_a(n, x);
        let b = get_b(n, x);
        let mut d_n = a + b * d_prev;
        if precision_equals_eps(d_n, 0.0, small) {
            d_n = small;
        }
        let mut c_n = a + b / c_prev;
        if precision_equals_eps(c_n, 0.0, small) {
            c_n = small;
        }
        d_n = 1.0 / d_n;
        let delta_n = c_n * d_n;
        h_n = h_prev * delta_n;
        if h_n.is_infinite() || h_n.is_nan() {
            return f64::NAN;
        }
        if (delta_n - 1.0).abs() < epsilon {
            break;
        }
        d_prev = d_n;
        c_prev = c_n;
        h_prev = h_n;
        n += 1;
    }
    h_n
}

// ------------------------------------------------------------------------------------------------
// Beta
// ------------------------------------------------------------------------------------------------

const HALF_LOG_TWO_PI: f64 = 0.9189385332046727;
const DELTA: [f64; 15] = [
    0.833333333333333333333333333333E-01,
    -0.277777777777777777777777752282E-04,
    0.793650793650793650791732130419E-07,
    -0.595238095238095232389839236182E-09,
    0.841750841750832853294451671990E-11,
    -0.191752691751854612334149171243E-12,
    0.641025640510325475730918472625E-14,
    -0.295506514125338232839867823991E-15,
    0.179643716359402238723287696452E-16,
    -0.139228964661627791231203060395E-17,
    0.133802855014020915603275339093E-18,
    -0.154246009867966094273710216533E-19,
    0.197701992980957427278370133333E-20,
    -0.234065664793997056856992426667E-21,
    0.171348014966398575409015466667E-22,
];

/// `Beta.logGammaSum` (1 <= a, b <= 2)
fn log_gamma_sum(a: f64, b: f64) -> f64 {
    let x = (a - 1.0) + (b - 1.0);
    if x <= 0.5 {
        log_gamma1p(1.0 + x)
    } else if x <= 1.5 {
        log_gamma1p(x) + fm::log1p(x)
    } else {
        log_gamma1p(x - 1.0) + fm::log(x * (1.0 + x))
    }
}

/// `Beta.logGammaMinusLogGammaSum` (a >= 0, b >= 10)
fn log_gamma_minus_log_gamma_sum(a: f64, b: f64) -> f64 {
    let d;
    let w;
    if a <= b {
        d = b + (a - 0.5);
        w = delta_minus_delta_sum(a, b);
    } else {
        d = a + (b - 0.5);
        w = delta_minus_delta_sum(b, a);
    }
    let u = d * fm::log1p(a / b);
    let v = a * (fm::log(b) - 1.0);
    if u <= v { (w - u) - v } else { (w - v) - u }
}

/// `Beta.deltaMinusDeltaSum` (0 <= a <= b, b >= 10)
fn delta_minus_delta_sum(a: f64, b: f64) -> f64 {
    let h = a / b;
    let p = h / (1.0 + h);
    let q = 1.0 / (1.0 + h);
    let q2 = q * q;
    let mut s = [0.0f64; 15];
    s[0] = 1.0;
    for i in 1..s.len() {
        s[i] = 1.0 + (q + q2 * s[i - 1]);
    }
    let sqrt_t = 10.0 / b;
    let t = sqrt_t * sqrt_t;
    let mut w = DELTA[DELTA.len() - 1] * s[s.len() - 1];
    for i in (0..DELTA.len() - 1).rev() {
        w = t * w + DELTA[i] * s[i];
    }
    w * p / b
}

/// `Beta.sumDeltaMinusDeltaSum` (p, q >= 10)
fn sum_delta_minus_delta_sum(p: f64, q: f64) -> f64 {
    let a = p.min(q);
    let b = p.max(q);
    let sqrt_t = 10.0 / a;
    let t = sqrt_t * sqrt_t;
    let mut z = DELTA[DELTA.len() - 1];
    for i in (0..DELTA.len() - 1).rev() {
        z = t * z + DELTA[i];
    }
    z / a + delta_minus_delta_sum(a, b)
}

/// `Beta.logBeta(p, q)`
pub fn log_beta(p: f64, q: f64) -> f64 {
    if p.is_nan() || q.is_nan() || p <= 0.0 || q <= 0.0 {
        return f64::NAN;
    }
    let a = p.min(q);
    let b = p.max(q);
    if a >= 10.0 {
        let w = sum_delta_minus_delta_sum(a, b);
        let h = a / b;
        let c = h / (1.0 + h);
        let u = -(a - 0.5) * fm::log(c);
        let v = b * fm::log1p(h);
        if u <= v {
            (((-0.5 * fm::log(b) + HALF_LOG_TWO_PI) + w) - u) - v
        } else {
            (((-0.5 * fm::log(b) + HALF_LOG_TWO_PI) + w) - v) - u
        }
    } else if a > 2.0 {
        if b > 1000.0 {
            let n = (a - 1.0).floor() as i32;
            let mut prod = 1.0;
            let mut ared = a;
            for _ in 0..n {
                ared -= 1.0;
                prod *= ared / (1.0 + ared / b);
            }
            (fm::log(prod) - n as f64 * fm::log(b)) + (log_gamma(ared) + log_gamma_minus_log_gamma_sum(ared, b))
        } else {
            let mut prod1 = 1.0;
            let mut ared = a;
            while ared > 2.0 {
                ared -= 1.0;
                let h = ared / b;
                prod1 *= h / (1.0 + h);
            }
            if b < 10.0 {
                let mut prod2 = 1.0;
                let mut bred = b;
                while bred > 2.0 {
                    bred -= 1.0;
                    prod2 *= bred / (ared + bred);
                }
                fm::log(prod1) + fm::log(prod2) + (log_gamma(ared) + (log_gamma(bred) - log_gamma_sum(ared, bred)))
            } else {
                fm::log(prod1) + log_gamma(ared) + log_gamma_minus_log_gamma_sum(ared, b)
            }
        }
    } else if a >= 1.0 {
        if b > 2.0 {
            if b < 10.0 {
                let mut prod = 1.0;
                let mut bred = b;
                while bred > 2.0 {
                    bred -= 1.0;
                    prod *= bred / (a + bred);
                }
                fm::log(prod) + (log_gamma(a) + (log_gamma(bred) - log_gamma_sum(a, bred)))
            } else {
                log_gamma(a) + log_gamma_minus_log_gamma_sum(a, b)
            }
        } else {
            log_gamma(a) + log_gamma(b) - log_gamma_sum(a, b)
        }
    } else if b >= 10.0 {
        log_gamma(a) + log_gamma_minus_log_gamma_sum(a, b)
    } else {
        fm::log(gamma(a) * gamma(b) / gamma(a + b))
    }
}

/// `Beta.regularizedBeta(x, a, b)` (epsilon 1e-14, unlimited iterations)
pub fn regularized_beta(x: f64, a: f64, b: f64) -> f64 {
    const DEFAULT_EPSILON: f64 = 1e-14;
    if x.is_nan() || a.is_nan() || b.is_nan() || x < 0.0 || x > 1.0 || a <= 0.0 || b <= 0.0 {
        f64::NAN
    } else if x > (a + 1.0) / (2.0 + b + a) && 1.0 - x <= (b + 1.0) / (2.0 + b + a) {
        1.0 - regularized_beta(1.0 - x, b, a)
    } else {
        let get_b = |n: i32, x: f64| -> f64 {
            if n % 2 == 0 {
                let m = n as f64 / 2.0;
                (m * (b - m) * x) / ((a + (2.0 * m) - 1.0) * (a + (2.0 * m)))
            } else {
                let m = (n as f64 - 1.0) / 2.0;
                -((a + m) * (a + b + m) * x) / ((a + (2.0 * m)) * (a + (2.0 * m) + 1.0))
            }
        };
        let frac = continued_fraction(|_, _| 1.0, get_b, x, DEFAULT_EPSILON);
        fm::exp((a * fm::log(x)) + (b * fm::log1p(-x)) - fm::log(a) - log_beta(a, b)) * 1.0 / frac
    }
}

// ------------------------------------------------------------------------------------------------
// CombinatoricsUtils
// ------------------------------------------------------------------------------------------------

/// commons-math3 `CombinatoricsUtils.binomialCoefficientLog(n, k)`; NaN where Java throws (k > n or negative).
pub fn binomial_coefficient_log(n: i32, k: i32) -> f64 {
    if n < 0 || k < 0 || k > n {
        return f64::NAN;
    }
    if n == k || k == 0 {
        return 0.0;
    }
    if k == 1 || k == n - 1 {
        return fm::log(n as f64);
    }
    if n < 1030 {
        // n < 67: exact long coefficient; otherwise binomialCoefficientDouble (m2-math handles both)
        return fm::log(m2_math::mathutils::binomial_coefficient_double(n, k));
    }
    if k > n / 2 {
        return binomial_coefficient_log(n, n - k);
    }
    let mut log_sum = 0.0;
    for i in (n - k + 1)..=n {
        log_sum += fm::log(i as f64);
    }
    for i in 2..=k {
        log_sum -= fm::log(i as f64);
    }
    log_sum
}

// ------------------------------------------------------------------------------------------------
// SaddlePointExpansion / BinomialDistribution
// ------------------------------------------------------------------------------------------------

const EXACT_STIRLING_ERRORS: [f64; 31] = [
    0.0,
    0.1534264097200273452913848,
    0.0810614667953272582196702,
    0.0548141210519176538961390,
    0.0413406959554092940938221,
    0.03316287351993628748511048,
    0.02767792568499833914878929,
    0.02374616365629749597132920,
    0.02079067210376509311152277,
    0.01848845053267318523077934,
    0.01664469118982119216319487,
    0.01513497322191737887351255,
    0.01387612882307074799874573,
    0.01281046524292022692424986,
    0.01189670994589177009505572,
    0.01110455975820691732662991,
    0.010411265261972096497478567,
    0.009799416126158803298389475,
    0.009255462182712732917728637,
    0.008768700134139385462952823,
    0.008330563433362871256469318,
    0.007934114564314020547248100,
    0.007573675487951840794972024,
    0.007244554301320383179543912,
    0.006942840107209529865664152,
    0.006665247032707682442354394,
    0.006408994188004207068439631,
    0.006171712263039457647532867,
    0.005951370112758847735624416,
    0.005746216513010115682023589,
    0.005554733551962801371038690,
];

/// `SaddlePointExpansion.HALF_LOG_2_PI = 0.5 * FastMath.log(MathUtils.TWO_PI)`
fn spe_half_log_2_pi() -> f64 {
    static V: OnceLock<f64> = OnceLock::new();
    *V.get_or_init(|| 0.5 * fm::log(fm::TWO_PI))
}

fn get_stirling_error(z: f64) -> f64 {
    if z < 15.0 {
        let z2 = 2.0 * z;
        if z2.floor() == z2 {
            EXACT_STIRLING_ERRORS[z2 as usize]
        } else {
            log_gamma(z + 1.0) - (z + 0.5) * fm::log(z) + z - spe_half_log_2_pi()
        }
    } else {
        let z2 = z * z;
        (0.083333333333333333333 - (0.00277777777777777777778 - (0.00079365079365079365079365 - (0.000595238095238095238095238 - 0.0008417508417508417508417508 / z2) / z2) / z2) / z2) / z
    }
}

fn get_deviance_part(x: f64, mu: f64) -> f64 {
    if (x - mu).abs() < 0.1 * (x + mu) {
        let d = x - mu;
        let mut v = d / (x + mu);
        let mut s1 = v * d;
        let mut s = f64::NAN;
        let mut ej = 2.0 * x * v;
        v *= v;
        let mut j = 1;
        while s1 != s {
            s = s1;
            ej *= v;
            s1 = s + ej / ((j * 2) + 1) as f64;
            j += 1;
        }
        s1
    } else {
        x * fm::log(x / mu) + mu - x
    }
}

/// `SaddlePointExpansion.logBinomialProbability(x, n, p, q)`
fn log_binomial_probability(x: i32, n: i32, p: f64, q: f64) -> f64 {
    let nf = n as f64;
    let xf = x as f64;
    if x == 0 {
        if p < 0.1 { -get_deviance_part(nf, nf * q) - nf * p } else { nf * fm::log(q) }
    } else if x == n {
        if q < 0.1 { -get_deviance_part(nf, nf * p) - nf * q } else { nf * fm::log(p) }
    } else {
        let ret = get_stirling_error(nf) - get_stirling_error(xf) - get_stirling_error((n - x) as f64) - get_deviance_part(xf, nf * p) - get_deviance_part((n - x) as f64, nf * q);
        let f = (fm::TWO_PI * xf * (n - x) as f64) / nf;
        -0.5 * fm::log(f) + ret
    }
}

/// `new BinomialDistribution(null, n, p)`
#[derive(Clone, Copy, Debug)]
pub struct BinomialDistribution {
    pub n: i32,
    pub p: f64,
}

impl BinomialDistribution {
    pub fn new(n: i32, p: f64) -> Self {
        BinomialDistribution { n, p }
    }

    /// `logProbability(x)`
    pub fn log_probability(&self, x: i32) -> f64 {
        if self.n == 0 {
            return if x == 0 { 0.0 } else { f64::NEG_INFINITY };
        }
        if x < 0 || x > self.n { f64::NEG_INFINITY } else { log_binomial_probability(x, self.n, self.p, 1.0 - self.p) }
    }

    /// `probability(x)`
    pub fn probability(&self, x: i32) -> f64 {
        let lp = self.log_probability(x);
        if lp == f64::NEG_INFINITY { 0.0 } else { fm::exp(lp) }
    }

    /// `cumulativeProbability(x)`
    pub fn cumulative_probability(&self, x: i32) -> f64 {
        if x < 0 {
            0.0
        } else if x >= self.n {
            1.0
        } else {
            1.0 - regularized_beta(self.p, x as f64 + 1.0, (self.n - x) as f64)
        }
    }
}

/// GATK `MathUtils.binomialProbability(n, k, p)`
pub fn binomial_probability(n: i32, k: i32, p: f64) -> f64 {
    BinomialDistribution::new(n, p).probability(k)
}

/// GATK `new BetaBinomialDistribution(null, alpha, beta, n).logProbability(k)`
pub fn beta_binomial_log_probability(alpha: f64, beta: f64, n: i32, k: i32) -> f64 {
    if k > n {
        f64::NEG_INFINITY
    } else {
        binomial_coefficient_log(n, k) + log_beta(k as f64 + alpha, (n - k) as f64 + beta) - log_beta(alpha, beta)
    }
}

// ------------------------------------------------------------------------------------------------
// BrentOptimizer
// ------------------------------------------------------------------------------------------------

/// GATK `OptimizationUtils.max(function, min, max, guess, relTol, absTol, maxEvaluations).getPoint()`:
/// commons-math3 `BrentOptimizer` with `GoalType.MAXIMIZE`. `max_eval` is honoured by returning the best
/// point so far (Java would throw `TooManyEvaluationsException`).
pub fn brent_argmax(mut f: impl FnMut(f64) -> f64, lo: f64, hi: f64, start: f64, relative_threshold: f64, absolute_threshold: f64, max_eval: usize) -> f64 {
    let golden_section: f64 = 0.5 * (3.0 - 5.0f64.sqrt());
    let (mut a, mut b) = if lo < hi { (lo, hi) } else { (hi, lo) };
    let mut x = start;
    let mut v = x;
    let mut w = x;
    let mut d: f64 = 0.0;
    let mut e: f64 = 0.0;
    let mut evals = 1usize;
    let mut fx = -f(x);
    let mut fv = fx;
    let mut fw = fx;

    // (point, objective value); `best(a, b)` keeps `a` on ties
    let mut previous: Option<(f64, f64)> = None;
    let mut current: (f64, f64) = (x, -fx);
    let mut best: (f64, f64) = current;
    let pick = |a: Option<(f64, f64)>, b: Option<(f64, f64)>| -> Option<(f64, f64)> {
        match (a, b) {
            (None, b) => b,
            (a, None) => a,
            (Some(a), Some(b)) => Some(if a.1 >= b.1 { a } else { b }),
        }
    };

    loop {
        let m = 0.5 * (a + b);
        let tol1 = relative_threshold * x.abs() + absolute_threshold;
        let tol2 = 2.0 * tol1;
        let stop = (x - m).abs() <= tol2 - 0.5 * (b - a);
        if !stop {
            let mut p;
            let mut q;
            let mut r;
            let u;

            if e.abs() > tol1 {
                r = (x - w) * (fx - fv);
                q = (x - v) * (fx - fw);
                p = (x - v) * q - (x - w) * r;
                q = 2.0 * (q - r);
                if q > 0.0 {
                    p = -p;
                } else {
                    q = -q;
                }
                r = e;
                e = d;
                if p > q * (a - x) && p < q * (b - x) && p.abs() < (0.5 * q * r).abs() {
                    d = p / q;
                    let uu = x + d;
                    if uu - a < tol2 || b - uu < tol2 {
                        d = if x <= m { tol1 } else { -tol1 };
                    }
                } else {
                    e = if x < m { b - x } else { a - x };
                    d = golden_section * e;
                }
            } else {
                e = if x < m { b - x } else { a - x };
                d = golden_section * e;
            }

            if d.abs() < tol1 {
                u = if d >= 0.0 { x + tol1 } else { x - tol1 };
            } else {
                u = x + d;
            }

            if evals >= max_eval {
                return best.0;
            }
            evals += 1;
            let fu = -f(u);

            previous = Some(current);
            current = (u, -fu);
            best = pick(Some(best), pick(previous, Some(current))).unwrap();

            if fu <= fx {
                if u < x {
                    b = x;
                } else {
                    a = x;
                }
                v = w;
                fv = fw;
                w = x;
                fw = fx;
                x = u;
                fx = fu;
            } else {
                if u < x {
                    a = u;
                } else {
                    b = u;
                }
                if fu <= fw || precision_equals(w, x) {
                    v = w;
                    fv = fw;
                    w = u;
                    fw = fu;
                } else if fu <= fv || precision_equals(v, x) || precision_equals(v, w) {
                    v = u;
                    fv = fu;
                }
            }
        } else {
            return pick(Some(best), pick(previous, Some(current))).unwrap().0;
        }
    }
}
