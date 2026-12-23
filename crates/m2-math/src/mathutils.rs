//! Ports of the numeric helpers Mutect2 needs from GATK `MathUtils`, `NaturalLogUtils`, `QualityUtils`,
//! `Dirichlet`, `DigammaCache`, `BetaDistributionShape`, plus the commons-math3 (3.5) routines GATK calls
//! (`Gamma.digamma`, `Gamma.logGamma`, `CombinatoricsUtils.binomialCoefficientLog`/`factorialLog`,
//! `Median`).
//!
//! Function names are the snake_case of the Java method; overloads get a suffix. Formulae and the order of
//! floating-point operations follow Java. Elementary functions (`ln`, `exp`, `powf`, `log10`, `ln_1p`)
//! come from the platform libm whereas Java uses HotSpot intrinsics / commons-math `FastMath`; these can
//! differ in the last ulp, which is the only source of deviation from Java in this module.

use crate::java_tables::{QUAL_TO_ERROR_PROB, QUAL_TO_LOG_PROB, QUAL_TO_PROB_LOG10};
use std::sync::OnceLock;

// ------------------------------------------------------------------------------------------------
// constants (values are the ones the JVM computes; checked against Java in tests/java_math.rs)
// ------------------------------------------------------------------------------------------------

/// `MathUtils.LOG10_ONE_HALF = Math.log10(0.5)`
pub const LOG10_ONE_HALF: f64 = -0.3010299956639812;
/// `MathUtils.LOG10_ONE_THIRD = -Math.log10(3.0)`
pub const LOG10_ONE_THIRD: f64 = -0.47712125471966244;
/// `MathUtils.LOG_ONE_THIRD = -Math.log(3.0)`
pub const LOG_ONE_THIRD: f64 = -1.0986122886681098;
/// `MathUtils.LOG_2 = Math.log(2.0)`
pub const LOG_2: f64 = 0.6931471805599453;
/// `MathUtils.INV_LOG_2 = 1.0 / Math.log(2.0)`
pub const INV_LOG_2: f64 = 1.0 / LOG_2;
/// `MathUtils.LOG_10 = Math.log(10)`
pub const LOG_10: f64 = 2.302585092994046;
/// `MathUtils.INV_LOG_10 = 1.0 / LOG_10`
pub const INV_LOG_10: f64 = 1.0 / LOG_10;
/// `MathUtils.LOG10_E = Math.log10(Math.E)`
pub const LOG10_E: f64 = 0.4342944819032518;
/// `NaturalLogUtils.LOG_ONE_HALF = Math.log(0.5)`
pub const LOG_ONE_HALF: f64 = -0.6931471805599453;
/// `MathUtils.LONG_OVERFLOW`
pub const LONG_OVERFLOW: i32 = -1;

/// `QualityUtils.MAX_SAM_QUAL_SCORE` (htsjdk `SAMUtils.MAX_PHRED_SCORE`)
pub const MAX_SAM_QUAL_SCORE: u8 = 93;
/// `QualityUtils.PHRED_TO_LOG_PROB_MULTIPLIER = -Math.log(10)/10.0`
pub const PHRED_TO_LOG_PROB_MULTIPLIER: f64 = -LOG_10 / 10.0;
/// `QualityUtils.LOG_PROB_TO_PHRED_MULTIPLIER`
pub const LOG_PROB_TO_PHRED_MULTIPLIER: f64 = 1.0 / PHRED_TO_LOG_PROB_MULTIPLIER;
/// `QualityUtils.MIN_LOG10_SCALED_QUAL = Math.log10(Double.MIN_VALUE)`
pub const MIN_LOG10_SCALED_QUAL: f64 = -323.3062153431158;
/// `QualityUtils.MIN_PHRED_SCALED_QUAL`
pub const MIN_PHRED_SCALED_QUAL: f64 = -10.0 * MIN_LOG10_SCALED_QUAL;
/// `QualityUtils.MAX_REASONABLE_Q_SCORE`
pub const MAX_REASONABLE_Q_SCORE: u8 = 60;
/// `QualityUtils.MIN_USABLE_Q_SCORE`
pub const MIN_USABLE_Q_SCORE: u8 = 6;
/// `QualityUtils.MAPPING_QUALITY_UNAVAILABLE`
pub const MAPPING_QUALITY_UNAVAILABLE: i32 = 255;
/// `QualityUtils.MAX_QUAL`
pub const MAX_QUAL: usize = 254;

// ------------------------------------------------------------------------------------------------
// commons-math3 Gamma
// ------------------------------------------------------------------------------------------------

/// Euler-Mascheroni constant (`Gamma.GAMMA`)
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
/// `Gamma.HALF_LOG_2_PI = 0.5 * FastMath.log(2π)`
const HALF_LOG_2_PI: f64 = 0.9189385332046727;
const C_LIMIT: f64 = 49.0;
const S_LIMIT: f64 = 1e-5;

const INV_GAMMA1P_M1_A0: f64 = 0.611609510448141581788E-08;
const INV_GAMMA1P_M1_A1: f64 = 0.624730830116465516210E-08;
const INV_GAMMA1P_M1_B1: f64 = 0.203610414066806987300E+00;
const INV_GAMMA1P_M1_B2: f64 = 0.266205348428949217746E-01;
const INV_GAMMA1P_M1_B3: f64 = 0.493944979382446875238E-03;
const INV_GAMMA1P_M1_B4: f64 = -0.851419432440314906588E-05;
const INV_GAMMA1P_M1_B5: f64 = -0.643045481779353022248E-05;
const INV_GAMMA1P_M1_B6: f64 = 0.992641840672773722196E-06;
const INV_GAMMA1P_M1_B7: f64 = -0.607761895722825260739E-07;
const INV_GAMMA1P_M1_B8: f64 = 0.195755836614639731882E-09;
const INV_GAMMA1P_M1_P0: f64 = 0.6116095104481415817861E-08;
const INV_GAMMA1P_M1_P1: f64 = 0.6871674113067198736152E-08;
const INV_GAMMA1P_M1_P2: f64 = 0.6820161668496170657918E-09;
const INV_GAMMA1P_M1_P3: f64 = 0.4686843322948848031080E-10;
const INV_GAMMA1P_M1_P4: f64 = 0.1572833027710446286995E-11;
const INV_GAMMA1P_M1_P5: f64 = -0.1249441572276366213222E-12;
const INV_GAMMA1P_M1_P6: f64 = 0.4343529937408594255178E-14;
const INV_GAMMA1P_M1_Q1: f64 = 0.3056961078365221025009E+00;
const INV_GAMMA1P_M1_Q2: f64 = 0.5464213086042296536016E-01;
const INV_GAMMA1P_M1_Q3: f64 = 0.4956830093825887312020E-02;
const INV_GAMMA1P_M1_Q4: f64 = 0.2692369466186361192876E-03;
const INV_GAMMA1P_M1_C: f64 = -0.422784335098467139393487909917598E+00;
const INV_GAMMA1P_M1_C0: f64 = 0.577215664901532860606512090082402E+00;
const INV_GAMMA1P_M1_C1: f64 = -0.655878071520253881077019515145390E+00;
const INV_GAMMA1P_M1_C2: f64 = -0.420026350340952355290039348754298E-01;
const INV_GAMMA1P_M1_C3: f64 = 0.166538611382291489501700795102105E+00;
const INV_GAMMA1P_M1_C4: f64 = -0.421977345555443367482083012891874E-01;
const INV_GAMMA1P_M1_C5: f64 = -0.962197152787697356211492167234820E-02;
const INV_GAMMA1P_M1_C6: f64 = 0.721894324666309954239501034044657E-02;
const INV_GAMMA1P_M1_C7: f64 = -0.116516759185906511211397108401839E-02;
const INV_GAMMA1P_M1_C8: f64 = -0.215241674114950972815729963053648E-03;
const INV_GAMMA1P_M1_C9: f64 = 0.128050282388116186153198626328164E-03;
const INV_GAMMA1P_M1_C10: f64 = -0.201348547807882386556893914210218E-04;
const INV_GAMMA1P_M1_C11: f64 = -0.125049348214267065734535947383309E-05;
const INV_GAMMA1P_M1_C12: f64 = 0.113302723198169588237412962033074E-05;
const INV_GAMMA1P_M1_C13: f64 = -0.205633841697760710345015413002057E-06;

/// commons-math3 `Gamma.lanczos(x)`
fn lanczos(x: f64) -> f64 {
    let mut sum = 0.0;
    let mut i = LANCZOS.len() - 1;
    while i > 0 {
        sum += LANCZOS[i] / (x + i as f64);
        i -= 1;
    }
    sum + LANCZOS[0]
}

/// commons-math3 `Gamma.invGamma1pm1(x)`: 1/Γ(1+x) - 1 for -0.5 <= x <= 1.5.
/// (Java throws outside this range; callers in this module never do that.)
pub fn inv_gamma1p_m1(x: f64) -> f64 {
    debug_assert!((-0.5..=1.5).contains(&x));
    let t = if x <= 0.5 { x } else { (x - 0.5) - 0.5 };
    if t < 0.0 {
        let a = INV_GAMMA1P_M1_A0 + t * INV_GAMMA1P_M1_A1;
        let mut b = INV_GAMMA1P_M1_B8;
        b = INV_GAMMA1P_M1_B7 + t * b;
        b = INV_GAMMA1P_M1_B6 + t * b;
        b = INV_GAMMA1P_M1_B5 + t * b;
        b = INV_GAMMA1P_M1_B4 + t * b;
        b = INV_GAMMA1P_M1_B3 + t * b;
        b = INV_GAMMA1P_M1_B2 + t * b;
        b = INV_GAMMA1P_M1_B1 + t * b;
        b = 1.0 + t * b;

        let mut c = INV_GAMMA1P_M1_C13 + t * (a / b);
        c = INV_GAMMA1P_M1_C12 + t * c;
        c = INV_GAMMA1P_M1_C11 + t * c;
        c = INV_GAMMA1P_M1_C10 + t * c;
        c = INV_GAMMA1P_M1_C9 + t * c;
        c = INV_GAMMA1P_M1_C8 + t * c;
        c = INV_GAMMA1P_M1_C7 + t * c;
        c = INV_GAMMA1P_M1_C6 + t * c;
        c = INV_GAMMA1P_M1_C5 + t * c;
        c = INV_GAMMA1P_M1_C4 + t * c;
        c = INV_GAMMA1P_M1_C3 + t * c;
        c = INV_GAMMA1P_M1_C2 + t * c;
        c = INV_GAMMA1P_M1_C1 + t * c;
        c = INV_GAMMA1P_M1_C + t * c;
        if x > 0.5 { t * c / x } else { x * ((c + 0.5) + 0.5) }
    } else {
        let mut p = INV_GAMMA1P_M1_P6;
        p = INV_GAMMA1P_M1_P5 + t * p;
        p = INV_GAMMA1P_M1_P4 + t * p;
        p = INV_GAMMA1P_M1_P3 + t * p;
        p = INV_GAMMA1P_M1_P2 + t * p;
        p = INV_GAMMA1P_M1_P1 + t * p;
        p = INV_GAMMA1P_M1_P0 + t * p;

        let mut q = INV_GAMMA1P_M1_Q4;
        q = INV_GAMMA1P_M1_Q3 + t * q;
        q = INV_GAMMA1P_M1_Q2 + t * q;
        q = INV_GAMMA1P_M1_Q1 + t * q;
        q = 1.0 + t * q;

        let mut c = INV_GAMMA1P_M1_C13 + (p / q) * t;
        c = INV_GAMMA1P_M1_C12 + t * c;
        c = INV_GAMMA1P_M1_C11 + t * c;
        c = INV_GAMMA1P_M1_C10 + t * c;
        c = INV_GAMMA1P_M1_C9 + t * c;
        c = INV_GAMMA1P_M1_C8 + t * c;
        c = INV_GAMMA1P_M1_C7 + t * c;
        c = INV_GAMMA1P_M1_C6 + t * c;
        c = INV_GAMMA1P_M1_C5 + t * c;
        c = INV_GAMMA1P_M1_C4 + t * c;
        c = INV_GAMMA1P_M1_C3 + t * c;
        c = INV_GAMMA1P_M1_C2 + t * c;
        c = INV_GAMMA1P_M1_C1 + t * c;
        c = INV_GAMMA1P_M1_C0 + t * c;

        if x > 0.5 { (t / x) * ((c - 0.5) - 0.5) } else { x * c }
    }
}

/// commons-math3 `Gamma.logGamma1p(x)`: log Γ(1+x) for -0.5 <= x <= 1.5.
pub fn log_gamma1p(x: f64) -> f64 {
    -inv_gamma1p_m1(x).ln_1p()
}

/// commons-math3 (3.5) `Gamma.logGamma(x)`. NaN for `x <= 0` or NaN.
pub fn log_gamma(x: f64) -> f64 {
    if x.is_nan() || x <= 0.0 {
        f64::NAN
    } else if x < 0.5 {
        log_gamma1p(x) - x.ln()
    } else if x <= 2.5 {
        log_gamma1p((x - 0.5) - 0.5)
    } else if x <= 8.0 {
        let n = (x - 1.5).floor() as i32;
        let mut prod = 1.0;
        for i in 1..=n {
            prod *= x - i as f64;
        }
        log_gamma1p(x - (n + 1) as f64) + prod.ln()
    } else {
        let sum = lanczos(x);
        let tmp = x + LANCZOS_G + 0.5;
        ((x + 0.5) * tmp.ln()) - tmp + HALF_LOG_2_PI + (sum / x).ln()
    }
}

/// commons-math3 (3.5) `Gamma.digamma(x)`. The Java code is recursive (`digamma(x+1) - 1/x`); this is the
/// same arithmetic unrolled. NaN input returns NaN (Java 3.5 would overflow the stack).
pub fn digamma(x: f64) -> f64 {
    if x.is_nan() {
        return f64::NAN;
    }
    // climb until one of the two closed-form branches applies, remembering the visited arguments
    let mut small = [0.0f64; 64];
    let mut spill: Vec<f64> = Vec::new();
    let mut n = 0usize;
    let mut y = x;
    let base = loop {
        if y > 0.0 && y <= S_LIMIT {
            break -GAMMA - 1.0 / y;
        }
        if y >= C_LIMIT {
            let inv = 1.0 / (y * y);
            break y.ln() - 0.5 / y - inv * ((1.0 / 12.0) + inv * (1.0 / 120.0 - inv / 252.0));
        }
        if n < small.len() {
            small[n] = y;
        } else {
            spill.push(y);
        }
        n += 1;
        let next = y + 1.0;
        if next == y {
            // huge negative argument: Java would recurse forever
            return f64::NAN;
        }
        y = next;
    };
    let mut r = base;
    while n > 0 {
        n -= 1;
        let v = if n < small.len() { small[n] } else { spill[n - small.len()] };
        r -= 1.0 / v;
    }
    r
}

const DIGAMMA_TABLE_SIZE: usize = 4096;
static DIGAMMA_TABLE: OnceLock<Vec<f64>> = OnceLock::new();

/// `MathUtils.digamma(int)` (GATK `DigammaCache`): `Gamma.digamma(i)` with a lookup table for small `i`.
/// The table only caches; values are identical to [`digamma`].
pub fn digamma_int(i: i32) -> f64 {
    debug_assert!(i >= 0, "Cache doesn't apply to negative number {i}");
    let t = DIGAMMA_TABLE.get_or_init(|| (0..DIGAMMA_TABLE_SIZE).map(|n| digamma(n as f64)).collect());
    match t.get(i as usize) {
        Some(&v) if i >= 0 => v,
        _ => digamma(i as f64),
    }
}

/// `MathUtils.log10Gamma(x)`
pub fn log10_gamma(x: f64) -> f64 {
    log_to_log10(log_gamma(x))
}

// ------------------------------------------------------------------------------------------------
// commons-math3 CombinatoricsUtils
// ------------------------------------------------------------------------------------------------

const FACTORIALS: [i64; 21] = [
    1, 1, 2, 6, 24, 120, 720, 5040, 40320, 362880, 3628800, 39916800, 479001600, 6227020800, 87178291200,
    1307674368000, 20922789888000, 355687428096000, 6402373705728000, 121645100408832000, 2432902008176640000,
];

/// commons-math3 `CombinatoricsUtils.factorialLog(n)`
pub fn factorial_log(n: i32) -> f64 {
    debug_assert!(n >= 0);
    if n < 21 {
        return (FACTORIALS[n.max(0) as usize] as f64).ln();
    }
    let mut log_sum = 0.0;
    for i in 2..=n {
        log_sum += (i as f64).ln();
    }
    log_sum
}

fn gcd(mut a: i64, mut b: i64) -> i64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// commons-math3 `CombinatoricsUtils.binomialCoefficient(n, k)` for `n <= 66` (exact in a long).
fn binomial_coefficient_small(n: i32, k: i32) -> i64 {
    if n == k || k == 0 {
        return 1;
    }
    if k == 1 || k == n - 1 {
        return n as i64;
    }
    if k > n / 2 {
        return binomial_coefficient_small(n, n - k);
    }
    let mut result: i64 = 1;
    let mut i = (n - k + 1) as i64;
    if n <= 61 {
        for j in 1..=k as i64 {
            result = result * i / j;
            i += 1;
        }
    } else {
        for j in 1..=k as i64 {
            let d = gcd(i, j);
            result = (result / (j / d)) * (i / d);
            i += 1;
        }
    }
    result
}

/// commons-math3 `CombinatoricsUtils.binomialCoefficientDouble(n, k)`
pub fn binomial_coefficient_double(n: i32, k: i32) -> f64 {
    if n == k || k == 0 {
        return 1.0;
    }
    if k == 1 || k == n - 1 {
        return n as f64;
    }
    if k > n / 2 {
        return binomial_coefficient_double(n, n - k);
    }
    if n < 67 {
        return binomial_coefficient_small(n, k) as f64;
    }
    let mut result = 1.0f64;
    for i in 1..=k {
        result *= (n - k + i) as f64 / i as f64;
    }
    (result + 0.5).floor()
}

/// commons-math3 `CombinatoricsUtils.binomialCoefficientLog(n, k)` (requires `0 <= k <= n`).
pub fn binomial_coefficient_log(n: i32, k: i32) -> f64 {
    debug_assert!(n >= 0 && k >= 0 && k <= n);
    if n == k || k == 0 {
        return 0.0;
    }
    if k == 1 || k == n - 1 {
        return (n as f64).ln();
    }
    if n < 67 {
        return (binomial_coefficient_small(n, k) as f64).ln();
    }
    if n < 1030 {
        return binomial_coefficient_double(n, k).ln();
    }
    if k > n / 2 {
        return binomial_coefficient_log(n, n - k);
    }
    let mut log_sum = 0.0;
    for i in (n - k + 1)..=n {
        log_sum += (i as f64).ln();
    }
    for i in 2..=k {
        log_sum -= (i as f64).ln();
    }
    log_sum
}

// ------------------------------------------------------------------------------------------------
// MathUtils: simple array helpers
// ------------------------------------------------------------------------------------------------

/// `MathUtils.sum(double[])` (plain left-to-right summation)
#[inline]
pub fn sum(values: &[f64]) -> f64 {
    let mut s = 0.0;
    for &v in values {
        s += v;
    }
    s
}

/// `MathUtils.sum(int[])`
#[inline]
pub fn sum_int(values: &[i32]) -> i64 {
    values.iter().map(|&v| v as i64).sum()
}

/// `java.util.stream.DoubleStream.sum()` as implemented in JDK 17+ (Kahan-compensated summation).
/// GATK uses stream sums in a few places (e.g. `SomaticLikelihoodsEngine.logEvidence`).
pub fn java_double_stream_sum(values: impl IntoIterator<Item = f64>) -> f64 {
    let mut sum = 0.0f64;
    let mut c = 0.0f64;
    let mut simple = 0.0f64;
    for v in values {
        let tmp = v - c;
        let velvel = sum + tmp;
        c = (velvel - sum) - tmp;
        sum = velvel;
        simple += v;
    }
    let tmp = sum - c;
    if tmp.is_nan() && simple.is_infinite() { simple } else { tmp }
}

/// `MathUtils.square`
#[inline]
pub fn square(x: f64) -> f64 {
    x * x
}

/// `MathUtils.maxElementIndex(double[])`: index of the first maximum (strict `>` comparison).
#[inline]
pub fn max_element_index(array: &[f64]) -> usize {
    max_element_index_range(array, 0, array.len())
}

/// `MathUtils.maxElementIndex(double[], start, endIndex)`
#[inline]
pub fn max_element_index_range(array: &[f64], start: usize, end: usize) -> usize {
    let mut max_i = start;
    for i in (start + 1)..end {
        if array[i] > array[max_i] {
            max_i = i;
        }
    }
    max_i
}

/// `MathUtils.maxElementIndex(int[])`: first maximum; 0 for an empty array or if all are `i32::MIN`.
pub fn max_element_index_int(array: &[i32]) -> usize {
    let mut max_index = 0;
    let mut current_max = i32::MIN;
    for (i, &v) in array.iter().enumerate() {
        if v > current_max {
            max_index = i;
            current_max = v;
        }
    }
    max_index
}

/// `MathUtils.minElementIndex(int[])`: first minimum.
pub fn min_element_index_int(array: &[i32]) -> usize {
    let mut min_i = 0;
    for i in 1..array.len() {
        if array[i] < array[min_i] {
            min_i = i;
        }
    }
    min_i
}

/// `MathUtils.arrayMax(double[])`
pub fn array_max(array: &[f64]) -> f64 {
    array[max_element_index(array)]
}

/// `MathUtils.arrayMax(int[])`
pub fn array_max_int(array: &[i32]) -> i32 {
    array[max_element_index_int(array)]
}

/// `MathUtils.arrayMin(int[])`
pub fn array_min_int(array: &[i32]) -> i32 {
    let mut min = array[0];
    for &v in array {
        if v < min {
            min = v;
        }
    }
    min
}

/// `MathUtils.secondSmallestMinusSmallest`
pub fn second_smallest_minus_smallest(values: &[i32], default_value: i32) -> i32 {
    if values.len() <= 1 {
        return default_value;
    }
    let mut smallest = values[0];
    let mut second_smallest = i32::MAX;
    for &v in &values[1..] {
        if v < smallest {
            second_smallest = smallest;
            smallest = v;
        } else if v < second_smallest {
            second_smallest = v;
        }
    }
    second_smallest.wrapping_sub(smallest)
}

/// `MathUtils.normalizePLs`
pub fn normalize_pls(pls: &[i32]) -> Vec<i32> {
    let smallest = array_min_int(pls);
    pls.iter().map(|&p| p - smallest).collect()
}

/// `MathUtils.applyToArray`
pub fn apply_to_array(array: &[f64], func: impl Fn(f64) -> f64) -> Vec<f64> {
    array.iter().map(|&x| func(x)).collect()
}

/// `MathUtils.applyToArrayInPlace`
pub fn apply_to_array_in_place(array: &mut [f64], func: impl Fn(f64) -> f64) {
    for x in array.iter_mut() {
        *x = func(*x);
    }
}

/// `MathUtils.addToArrayInPlace`
pub fn add_to_array_in_place(array: &mut [f64], summand: &[f64]) {
    debug_assert_eq!(array.len(), summand.len());
    for (a, &s) in array.iter_mut().zip(summand) {
        *a += s;
    }
}

/// `MathUtils.sumArrayFunction(min, max, function)`: element-wise sum of `function(n)` for `min <= n < max`.
/// As in Java, `function(min)` is evaluated even when `max == min`.
pub fn sum_array_function(min: usize, max: usize, mut function: impl FnMut(usize) -> Vec<f64>) -> Vec<f64> {
    let mut result = function(min);
    for n in (min + 1)..max {
        let new_values = function(n);
        debug_assert_eq!(new_values.len(), result.len());
        for (r, v) in result.iter_mut().zip(new_values) {
            *r += v;
        }
    }
    result
}

/// `MathUtils.dotProduct`
pub fn dot_product(a: &[f64], b: &[f64]) -> f64 {
    let mut s = 0.0;
    for (x, y) in a.iter().zip(b) {
        s += x * y;
    }
    s
}

/// `MathUtils.normalizeSumToOne`
pub fn normalize_sum_to_one(array: &[f64]) -> Vec<f64> {
    if array.is_empty() {
        return Vec::new();
    }
    let s = sum(array);
    debug_assert!(s >= 0.0, "Values in probability array sum to a negative number {s}");
    array.iter().map(|&x| x / s).collect()
}

/// commons-math3 `Median` (default LEGACY percentile estimation, p = 50) of unsorted data.
/// NaN for empty input, as in commons-math.
pub fn median_f64(values: &[f64]) -> f64 {
    let n = values.len();
    if n == 0 {
        return f64::NAN;
    }
    if n == 1 {
        return values[0];
    }
    let mut sorted = values.to_vec();
    sorted.sort_by(|a, b| a.total_cmp(b));
    let pos = 0.5 * (n as f64 + 1.0);
    let fpos = pos.floor();
    let int_pos = fpos as usize;
    let dif = pos - fpos;
    if pos < 1.0 {
        return sorted[0];
    }
    if pos >= n as f64 {
        return sorted[n - 1];
    }
    let lower = sorted[int_pos - 1];
    let upper = sorted[int_pos];
    lower + dif * (upper - lower)
}

/// `MathUtils.median(int[])`: commons-math median rounded with `FastMath.round` (half up, i.e.
/// `floor(x + 0.5)`). Java returns `(int) Math.round(NaN) == 0` for an empty array.
pub fn median_int(values: &[i32]) -> i32 {
    if values.is_empty() {
        return 0;
    }
    let v: Vec<f64> = values.iter().map(|&x| x as f64).collect();
    (median_f64(&v) + 0.5).floor() as i32
}

/// `MathUtils.median(Collection<T extends Number>)` (double result; Java throws for empty input).
pub fn median_collection(values: &[i32]) -> f64 {
    let v: Vec<f64> = values.iter().map(|&x| x as f64).collect();
    median_f64(&v)
}

/// `MathUtils.fastRound`
#[inline]
pub fn fast_round(d: f64) -> i32 {
    if d > 0.0 { (d + 0.5) as i32 } else { (d - 0.5) as i32 }
}

/// `MathUtils.roundToNDecimalPlaces` (`Math.round` semantics: floor(x + 0.5), saturating to the i64 range)
pub fn round_to_n_decimal_places(x: f64, n: i32) -> f64 {
    debug_assert!(n > 0, "must round to at least one decimal place");
    let mult = 10f64.powi(n);
    java_math_round((x + ulp(x)) * mult) as f64 / mult
}

/// `Math.round(double)`: closest long, ties toward positive infinity; NaN -> 0; saturating.
pub fn java_math_round(x: f64) -> i64 {
    if x.is_nan() {
        return 0;
    }
    // floor(x + 0.5) is wrong for 0.49999999999999994 and for |x| >= 2^52; handle like the JDK.
    let r = x.floor();
    let diff = x - r;
    let v = if diff >= 0.5 { r + 1.0 } else { r };
    v as i64
}

/// `Math.ulp(double)`
pub fn ulp(x: f64) -> f64 {
    if x.is_nan() {
        return f64::NAN;
    }
    if x.is_infinite() {
        return f64::INFINITY;
    }
    let a = x.abs();
    if a == f64::MAX {
        return a - f64::from_bits(a.to_bits() - 1);
    }
    f64::from_bits(a.to_bits() + 1) - a
}

/// `MathUtils.compareDoubles(a, b, epsilon)`: 0 if |a-b| < epsilon, -1 if a > b, else 1.
pub fn compare_doubles(a: f64, b: f64, epsilon: f64) -> i8 {
    if (a - b).abs() < epsilon {
        0
    } else if a > b {
        -1
    } else {
        1
    }
}

/// `MathUtils.isValidLog10Probability`
#[inline]
pub fn is_valid_log10_probability(x: f64) -> bool {
    x <= 0.0
}

/// `MathUtils.isValidProbability`
#[inline]
pub fn is_valid_probability(x: f64) -> bool {
    (0.0..=1.0).contains(&x)
}

/// `MathUtils.fastBernoulliEntropy`
#[inline]
pub fn fast_bernoulli_entropy(p: f64) -> f64 {
    let product = p * (1.0 - p);
    product * (11.0 + 33.0 * product) / (2.0 + 20.0 * product)
}

/// `MathUtils.RunningAverage`
#[derive(Clone, Debug, Default)]
pub struct RunningAverage {
    mean: f64,
    s: f64,
    obs_count: i64,
}

impl RunningAverage {
    pub fn new() -> Self {
        Self::default()
    }
    pub fn add(&mut self, obs: f64) {
        self.obs_count += 1;
        let old_mean = self.mean;
        self.mean += (obs - self.mean) / self.obs_count as f64;
        self.s += (obs - old_mean) * (obs - self.mean);
    }
    pub fn mean(&self) -> f64 {
        self.mean
    }
    pub fn stddev(&self) -> f64 {
        (self.s / (self.obs_count - 1) as f64).sqrt()
    }
    pub fn var(&self) -> f64 {
        self.s / (self.obs_count - 1) as f64
    }
    pub fn observation_count(&self) -> i64 {
        self.obs_count
    }
    pub fn merge(&mut self, other: &RunningAverage) {
        if self.obs_count > 0 || other.obs_count > 0 {
            self.mean = (self.mean * self.obs_count as f64 + other.mean * other.obs_count as f64)
                / (self.obs_count + other.obs_count) as f64;
            self.s += other.s;
        }
        self.obs_count += other.obs_count;
    }
}

// ------------------------------------------------------------------------------------------------
// MathUtils: log-space arithmetic
// ------------------------------------------------------------------------------------------------

/// `MathUtils.log10ToLog`
#[inline]
pub fn log10_to_log(log10: f64) -> f64 {
    log10 * LOG_10
}

/// `MathUtils.logToLog10`
#[inline]
pub fn log_to_log10(ln: f64) -> f64 {
    ln * LOG10_E
}

/// `MathUtils.log10SumLog10(double[])` - EXACT (no table) log10(sum 10^x). Used e.g. by
/// `normalizeLog10` and `QualityUtils.phredSum`. Java throws if the sum is NaN/+inf; this returns the
/// non-finite value instead.
pub fn log10_sum_log10(log10_values: &[f64]) -> f64 {
    log10_sum_log10_range(log10_values, 0, log10_values.len())
}

/// `MathUtils.log10SumLog10(double[], start, finish)`
pub fn log10_sum_log10_range(log10_values: &[f64], start: usize, finish: usize) -> f64 {
    if start >= finish {
        return f64::NEG_INFINITY;
    }
    let max_element_index = max_element_index_range(log10_values, start, finish);
    let max_value = log10_values[max_element_index];
    if max_value == f64::NEG_INFINITY {
        return max_value;
    }
    let mut sum = 1.0;
    for i in start..finish {
        let cur_val = log10_values[i];
        if i == max_element_index || cur_val == f64::NEG_INFINITY {
            continue;
        }
        let scaled_val = cur_val - max_value;
        sum += 10f64.powf(scaled_val);
    }
    debug_assert!(!sum.is_nan() && sum != f64::INFINITY, "log10 p: Values must be non-infinite and non-NAN");
    max_value + if sum != 1.0 { sum.log10() } else { 0.0 }
}

/// `MathUtils.log10SumLog10(double a, double b)` (exact)
pub fn log10_sum_log10_2(a: f64, b: f64) -> f64 {
    if a > b { a + (1.0 + 10f64.powf(b - a)).log10() } else { b + (1.0 + 10f64.powf(a - b)).log10() }
}

/// `MathUtils.log10SumLog10(double a, double b, double c)` (exact)
pub fn log10_sum_log10_3(a: f64, b: f64, c: f64) -> f64 {
    if a >= b && a >= c {
        a + (1.0 + 10f64.powf(b - a) + 10f64.powf(c - a)).log10()
    } else if b >= c {
        b + (1.0 + 10f64.powf(a - b) + 10f64.powf(c - b)).log10()
    } else {
        c + (1.0 + 10f64.powf(a - c) + 10f64.powf(b - c)).log10()
    }
}

/// `MathUtils.log10sumLog10(double[])` (lower-case "sum": the older exact variant; differs from
/// [`log10_sum_log10`] only in not skipping -inf terms and not special-casing sum == 1).
pub fn log10sum_log10(log10p: &[f64]) -> f64 {
    log10sum_log10_range(log10p, 0, log10p.len())
}

/// `MathUtils.log10sumLog10(double[], start, finish)`
pub fn log10sum_log10_range(log10p: &[f64], start: usize, finish: usize) -> f64 {
    if finish < start + 2 {
        return if finish == start { f64::NEG_INFINITY } else { log10p[start] };
    }
    let max_element_index = max_element_index_range(log10p, start, finish);
    let max_value = log10p[max_element_index];
    if max_value == f64::NEG_INFINITY {
        return max_value;
    }
    let mut s = 0.0;
    for i in start..finish {
        s += if i == max_element_index { 0.0 } else { 10f64.powf(log10p[i] - max_value) };
    }
    let sum = 1.0 + s;
    max_value + sum.log10()
}

/// `MathUtils.sumLog10`
pub fn sum_log10(log10_values: &[f64]) -> f64 {
    10f64.powf(log10_sum_log10(log10_values))
}

const JACOBIAN_MAX_TOLERANCE: f64 = 8.0;
const JACOBIAN_TABLE_STEP: f64 = 0.0001;
const JACOBIAN_INV_STEP: f64 = 1.0 / JACOBIAN_TABLE_STEP;
static JACOBIAN_LOG_TABLE: OnceLock<Vec<f64>> = OnceLock::new();

/// `MathUtils.JacobianLogTable.cache`: `log10(1 + 10^(-k * 0.0001))` for k in 0..=80000.
pub(crate) fn jacobian_log_table() -> &'static [f64] {
    JACOBIAN_LOG_TABLE.get_or_init(|| {
        let n = (JACOBIAN_MAX_TOLERANCE / JACOBIAN_TABLE_STEP) as i32 + 1;
        (0..n).map(|k| (1.0 + 10f64.powf(-(k as f64) * JACOBIAN_TABLE_STEP)).log10()).collect()
    })
}

#[inline]
fn jacobian_get(difference: f64) -> f64 {
    let index = fast_round(difference * JACOBIAN_INV_STEP);
    jacobian_log_table()[index as usize]
}

/// `MathUtils.approximateLog10SumLog10(double[])` - APPROXIMATE (Jacobian-log table with step 1e-4 and
/// cut-off 8.0). This is what `PairHMMModel` (match-to-match transition table), the HaplotypeCaller
/// genotype likelihood calculators and `ReferenceConfidenceModel` use.
pub fn approximate_log10_sum_log10(vals: &[f64]) -> f64 {
    approximate_log10_sum_log10_end(vals, vals.len())
}

/// `MathUtils.approximateLog10SumLog10(double[] vals, int endIndex)`
pub fn approximate_log10_sum_log10_end(vals: &[f64], end_index: usize) -> f64 {
    let max_element_index = max_element_index_range(vals, 0, end_index);
    let mut approx_sum = vals[max_element_index];
    for i in 0..end_index {
        if i == max_element_index || vals[i] == f64::NEG_INFINITY {
            continue;
        }
        let diff = approx_sum - vals[i];
        approx_sum += if diff < JACOBIAN_MAX_TOLERANCE { jacobian_get(diff) } else { 0.0 };
    }
    approx_sum
}

/// `MathUtils.approximateLog10SumLog10(double[] vals, int fromIndex, int toIndex)`
pub fn approximate_log10_sum_log10_range(vals: &[f64], from_index: usize, to_index: usize) -> f64 {
    if from_index == to_index {
        return f64::NEG_INFINITY;
    }
    let max_element_index = max_element_index_range(vals, from_index, to_index);
    let mut approx_sum = vals[max_element_index];
    for i in from_index..to_index {
        let val = vals[i];
        if i == max_element_index || val == f64::NEG_INFINITY {
            continue;
        }
        let diff = approx_sum - val;
        if diff < JACOBIAN_MAX_TOLERANCE {
            approx_sum += jacobian_get(diff);
        }
    }
    approx_sum
}

/// `MathUtils.approximateLog10SumLog10(double a, double b)`
pub fn approximate_log10_sum_log10_2(a: f64, b: f64) -> f64 {
    let (a, b) = if a > b { (b, a) } else { (a, b) };
    if a == f64::NEG_INFINITY {
        return b;
    }
    let diff = b - a;
    b + if diff < JACOBIAN_MAX_TOLERANCE { jacobian_get(diff) } else { 0.0 }
}

/// `MathUtils.approximateLog10SumLog10(double a, double b, double c)`
pub fn approximate_log10_sum_log10_3(a: f64, b: f64, c: f64) -> f64 {
    approximate_log10_sum_log10_2(a, approximate_log10_sum_log10_2(b, c))
}

/// `MathUtils.normalizeLog10(array, takeLog10OfOutput, inPlace)` operating in place.
pub fn normalize_log10_in_place(array: &mut [f64], take_log10_of_output: bool) {
    let log10_sum = log10_sum_log10(array);
    for x in array.iter_mut() {
        *x -= log10_sum;
    }
    if !take_log10_of_output {
        for x in array.iter_mut() {
            *x = 10f64.powf(*x);
        }
    }
}

/// `MathUtils.normalizeLog10(double[])`: normalized log10 values (sum of 10^x is 1).
pub fn normalize_log10(array: &[f64]) -> Vec<f64> {
    let mut v = array.to_vec();
    normalize_log10_in_place(&mut v, true);
    v
}

/// `MathUtils.normalizeFromLog10ToLinearSpace(double[])`
pub fn normalize_from_log10_to_linear_space(array: &[f64]) -> Vec<f64> {
    let mut v = array.to_vec();
    normalize_log10_in_place(&mut v, false);
    v
}

/// `MathUtils.scaleLogSpaceArrayForNumericalStability` (in place: subtract the maximum)
pub fn scale_log_space_array_for_numerical_stability(array: &mut [f64]) {
    let max_value = array_max(array);
    for x in array.iter_mut() {
        *x -= max_value;
    }
}

/// `MathUtils.log10OneMinusPow10`
pub fn log10_one_minus_pow10(a: f64) -> f64 {
    if a > 0.0 {
        return f64::NAN;
    }
    if a == 0.0 {
        return f64::NEG_INFINITY;
    }
    let b = a * LOG_10;
    log1mexp(b) * INV_LOG_10
}

/// `MathUtils.log10OneMinusX`
pub fn log10_one_minus_x(x: f64) -> f64 {
    if x == 1.0 {
        f64::NEG_INFINITY
    } else if x == 0.0 {
        0.0
    } else {
        let d = (1.0 / x - 1.0).log10() + x.log10();
        if d.is_infinite() || d > 0.0 { 0.0 } else { d }
    }
}

/// `MathUtils.dirichletMultinomial(params, counts)` (log10 of the Dirichlet-multinomial pmf)
pub fn dirichlet_multinomial(params: &[f64], counts: &[i32]) -> f64 {
    debug_assert_eq!(params.len(), counts.len());
    let dirichlet_sum = sum(params);
    let count_sum = sum_int(counts) as i32;
    let mut s = 0.0;
    for n in 0..counts.len() {
        s += log_gamma(counts[n] as f64 + params[n]) - log_gamma(params[n]) - log_gamma((counts[n] + 1) as f64);
    }
    log_to_log10(
        log_gamma((count_sum + 1) as f64) + log_gamma(dirichlet_sum) - log_gamma(dirichlet_sum + count_sum as f64) + s,
    )
}

// ------------------------------------------------------------------------------------------------
// NaturalLogUtils
// ------------------------------------------------------------------------------------------------

/// `NaturalLogUtils.logSumExp(double...)`. Java throws if the sum is NaN/+inf; this returns it.
pub fn log_sum_exp(log_values: &[f64]) -> f64 {
    let max_element_index = max_element_index(log_values);
    let max_value = log_values[max_element_index];
    if max_value == f64::NEG_INFINITY {
        return max_value;
    }
    let mut sum = 1.0;
    for (i, &cur_val) in log_values.iter().enumerate() {
        if i == max_element_index || cur_val == f64::NEG_INFINITY {
            continue;
        }
        let scaled_val = cur_val - max_value;
        sum += scaled_val.exp();
    }
    debug_assert!(!sum.is_nan() && sum != f64::INFINITY, "logValues must be non-infinite and non-NAN");
    max_value + if sum != 1.0 { sum.ln() } else { 0.0 }
}

/// `NaturalLogUtils.normalizeLog(array, takeLogOfOutput, inPlace)` operating in place.
pub fn normalize_log_in_place(array: &mut [f64], take_log_of_output: bool) {
    let log_sum = log_sum_exp(array);
    for x in array.iter_mut() {
        *x -= log_sum;
    }
    if !take_log_of_output {
        for x in array.iter_mut() {
            *x = x.exp();
        }
    }
}

/// `NaturalLogUtils.normalizeLog(double[])`
pub fn normalize_log(array: &[f64]) -> Vec<f64> {
    let mut v = array.to_vec();
    normalize_log_in_place(&mut v, true);
    v
}

/// `NaturalLogUtils.normalizeFromLogToLinearSpace(double[])`
pub fn normalize_from_log_to_linear_space(array: &[f64]) -> Vec<f64> {
    let mut v = array.to_vec();
    normalize_log_in_place(&mut v, false);
    v
}

/// `NaturalLogUtils.posteriors(logPriors, logLikelihoods)`
pub fn posteriors(log_priors: &[f64], log_likelihoods: &[f64]) -> Vec<f64> {
    debug_assert_eq!(log_priors.len(), log_likelihoods.len());
    let mut v: Vec<f64> = log_priors.iter().zip(log_likelihoods).map(|(a, b)| a + b).collect();
    normalize_log_in_place(&mut v, false);
    v
}

/// `NaturalLogUtils.log1mexp(a)`: log(1 - exp(a)) for a <= 0.
pub fn log1mexp(a: f64) -> f64 {
    if a > 0.0 {
        return f64::NAN;
    }
    if a == 0.0 {
        return f64::NEG_INFINITY;
    }
    if a < LOG_ONE_HALF { (-a.exp()).ln_1p() } else { (-a.exp_m1()).ln() }
}

/// `NaturalLogUtils.logSumLog(a, b)` (Java uses `FastMath.exp` here)
pub fn log_sum_log(a: f64, b: f64) -> f64 {
    if a > b { a + (1.0 + (b - a).exp()).ln() } else { b + (1.0 + (a - b).exp()).ln() }
}

/// `NaturalLogUtils.qualToLogErrorProb(double)` / `(byte)`
#[inline]
pub fn qual_to_log_error_prob(qual: f64) -> f64 {
    debug_assert!(qual >= 0.0);
    qual * (-LOG_10 / 10.0)
}

/// `NaturalLogUtils.qualToLogProb(byte)`: log(1 - 10^(-q/10)), lookup in the JVM-computed table.
pub fn qual_to_log_prob(qual: u8) -> f64 {
    debug_assert!(qual != 255);
    QUAL_TO_LOG_PROB[(qual as usize).min(MAX_QUAL)]
}

// ------------------------------------------------------------------------------------------------
// QualityUtils
// ------------------------------------------------------------------------------------------------

/// `QualityUtils.qualToErrorProb(double)`: `Math.pow(10.0, qual / -10.0)`
#[inline]
pub fn qual_to_error_prob_f64(qual: f64) -> f64 {
    debug_assert!(qual >= 0.0);
    10f64.powf(qual / -10.0)
}

/// `QualityUtils.qualToErrorProb(byte)`: lookup in `qualToErrorProbCache`. The table holds the values
/// the JVM computes (see `java_tables.rs`), so this is bit-identical to GATK. Java's cache has 255 entries
/// (quality 255 throws); here 255 is clamped to 254.
#[inline]
pub fn qual_to_error_prob(qual: u8) -> f64 {
    debug_assert!(qual != 255);
    QUAL_TO_ERROR_PROB[(qual as usize).min(MAX_QUAL)]
}

/// The whole `QualityUtils.qualToErrorProbCache` table (index = quality, 0..=254).
#[inline]
pub fn qual_to_error_prob_table() -> &'static [f64; 255] {
    &QUAL_TO_ERROR_PROB
}

/// `QualityUtils.qualToProb(byte)`: `1.0 - qualToErrorProb(qual)`
#[inline]
pub fn qual_to_prob(qual: u8) -> f64 {
    1.0 - qual_to_error_prob(qual)
}

/// `QualityUtils.qualToProb(double)`
#[inline]
pub fn qual_to_prob_f64(qual: f64) -> f64 {
    1.0 - qual_to_error_prob_f64(qual)
}

/// `QualityUtils.qualToProbLog10(byte)`
#[inline]
pub fn qual_to_prob_log10(qual: u8) -> f64 {
    debug_assert!(qual != 255);
    QUAL_TO_PROB_LOG10[(qual as usize).min(MAX_QUAL)]
}

/// `QualityUtils.qualToErrorProbLog10(byte)` / `(double)`: `qual * -0.1`
#[inline]
pub fn qual_to_error_prob_log10(qual: f64) -> f64 {
    qual * -0.1
}

/// `QualityUtils.logProbToPhred`
#[inline]
pub fn log_prob_to_phred(prob: f64) -> f64 {
    prob * LOG_PROB_TO_PHRED_MULTIPLIER
}

/// `QualityUtils.boundQual(qual, maxQual)`: clamp to [1, maxQual]
#[inline]
pub fn bound_qual(qual: i32, max_qual: u8) -> u8 {
    qual.min(max_qual as i32).max(1) as u8
}

/// `QualityUtils.errorProbToQual(errorRate)` with the default cap `MAX_SAM_QUAL_SCORE` (93).
pub fn error_prob_to_qual(error_rate: f64) -> u8 {
    error_prob_to_qual_max(error_rate, MAX_SAM_QUAL_SCORE)
}

/// `QualityUtils.errorProbToQual(errorRate, maxQual)`: `Math.round(-10 log10(p))` bounded to [1, maxQual].
pub fn error_prob_to_qual_max(error_rate: f64, max_qual: u8) -> u8 {
    debug_assert!(is_valid_probability(error_rate), "errorRate must be good probability but got {error_rate}");
    let d = java_math_round(-10.0 * error_rate.log10()) as f64;
    bound_qual(java_d2i(d), max_qual)
}

/// `QualityUtils.trueProbToQual(trueProb)` with the default cap 93.
pub fn true_prob_to_qual(true_prob: f64) -> u8 {
    true_prob_to_qual_max(true_prob, MAX_SAM_QUAL_SCORE)
}

/// `QualityUtils.trueProbToQual(trueProb, maxQual)`
pub fn true_prob_to_qual_max(true_prob: f64, max_qual: u8) -> u8 {
    debug_assert!(is_valid_probability(true_prob), "trueProb must be good probability but got {true_prob}");
    let lp = java_math_round(-10.0 * log10_one_minus_x(true_prob)) as f64;
    bound_qual(java_d2i(lp), max_qual)
}

/// Java `(int) double` conversion (saturating, NaN -> 0) - same as Rust `as i32`.
#[inline]
fn java_d2i(d: f64) -> i32 {
    d as i32
}

/// `QualityUtils.phredScaleLog10ErrorRate`
pub fn phred_scale_log10_error_rate(error_rate_log10: f64) -> f64 {
    debug_assert!(is_valid_log10_probability(error_rate_log10));
    (-10.0 * error_rate_log10.max(MIN_LOG10_SCALED_QUAL)).abs()
}

/// `QualityUtils.phredScaleErrorRate`
pub fn phred_scale_error_rate(error_rate: f64) -> f64 {
    phred_scale_log10_error_rate(error_rate.log10())
}

/// `QualityUtils.phredScaleCorrectRate`
pub fn phred_scale_correct_rate(true_rate: f64) -> f64 {
    phred_scale_log10_error_rate(log10_one_minus_x(true_rate))
}

/// `QualityUtils.phredScaleLog10CorrectRate`
pub fn phred_scale_log10_correct_rate(true_rate_log10: f64) -> f64 {
    phred_scale_correct_rate(10f64.powf(true_rate_log10))
}

/// `QualityUtils.phredSum(double[])`
pub fn phred_sum(phreds: &[f64]) -> f64 {
    match phreds.len() {
        0 => f64::MAX,
        1 => phreds[0],
        2 => -10.0 * log10_sum_log10_2(phreds[0] * -0.1, phreds[1] * -0.1),
        3 => -10.0 * log10_sum_log10_3(phreds[0] * -0.1, phreds[1] * -0.1, phreds[2] * -0.1),
        _ => {
            let log10_vals: Vec<f64> = phreds.iter().map(|&p| p * -0.1).collect();
            -10.0 * log10_sum_log10(&log10_vals)
        }
    }
}

// ------------------------------------------------------------------------------------------------
// Dirichlet / BetaDistributionShape
// ------------------------------------------------------------------------------------------------

/// GATK `utils.Dirichlet`
#[derive(Clone, Debug)]
pub struct Dirichlet {
    alpha: Vec<f64>,
}

impl Dirichlet {
    /// `new Dirichlet(alpha...)`: parameters must be finite, non-negative and non-empty.
    pub fn new(alpha: &[f64]) -> Self {
        debug_assert!(!alpha.is_empty(), "Dirichlet parameters must have at least one element");
        debug_assert!(alpha.iter().all(|&x| x >= 0.0 && x.is_finite()), "Dirichlet parameters must be finite and non-negative");
        Dirichlet { alpha: alpha.to_vec() }
    }

    /// `Dirichlet.symmetricDirichlet(numStates, concentration)`
    pub fn symmetric_dirichlet(num_states: usize, concentration: f64) -> Self {
        debug_assert!(num_states > 0 && concentration > 0.0);
        Dirichlet { alpha: vec![concentration / num_states as f64; num_states] }
    }

    /// `effectiveMultinomialWeights()`: exp(E[log w])
    pub fn effective_multinomial_weights(&self) -> Vec<f64> {
        let digamma_of_sum = digamma(sum(&self.alpha));
        self.alpha.iter().map(|&a| (digamma(a) - digamma_of_sum).exp()).collect()
    }

    /// `effectiveLog10MultinomialWeights()`
    pub fn effective_log10_multinomial_weights(&self) -> Vec<f64> {
        let digamma_of_sum = digamma(sum(&self.alpha));
        self.alpha.iter().map(|&a| (digamma(a) - digamma_of_sum) * LOG10_E).collect()
    }

    /// `effectiveLogMultinomialWeights()`
    pub fn effective_log_multinomial_weights(&self) -> Vec<f64> {
        let mut out = vec![0.0; self.alpha.len()];
        effective_log_multinomial_weights_into(&self.alpha, &mut out);
        out
    }

    /// `meanWeights()`
    pub fn mean_weights(&self) -> Vec<f64> {
        let s = sum(&self.alpha);
        self.alpha.iter().map(|&x| x / s).collect()
    }

    /// `log10MeanWeights()`
    pub fn log10_mean_weights(&self) -> Vec<f64> {
        let s = sum(&self.alpha);
        self.alpha.iter().map(|&x| (x / s).log10()).collect()
    }

    pub fn size(&self) -> usize {
        self.alpha.len()
    }
}

/// Allocation-free `new Dirichlet(alpha).effectiveLogMultinomialWeights()`.
pub fn effective_log_multinomial_weights_into(alpha: &[f64], out: &mut [f64]) {
    let digamma_of_sum = digamma(sum(alpha));
    for (o, &a) in out.iter_mut().zip(alpha) {
        *o = digamma(a) - digamma_of_sum;
    }
}

/// GATK `BetaDistributionShape` (alpha, beta > 0)
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BetaDistributionShape {
    pub alpha: f64,
    pub beta: f64,
}

impl BetaDistributionShape {
    /// `BetaDistributionShape.FLAT_BETA`
    pub const FLAT_BETA: BetaDistributionShape = BetaDistributionShape { alpha: 1.0, beta: 1.0 };

    pub fn new(alpha: f64, beta: f64) -> Self {
        debug_assert!(alpha > 0.0, "alpha must be greater than 0 but got {alpha}");
        debug_assert!(beta > 0.0, "beta must be greater than 0 but got {beta}");
        BetaDistributionShape { alpha, beta }
    }
}
