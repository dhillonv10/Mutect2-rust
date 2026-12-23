//! `java.lang.Math` elementary functions and the GATK `NaturalLogUtils` / `MathUtils` helpers built on them.
//!
//! All transcendental calls made where Java calls `Math.*` are funnelled through this module so that their
//! rounding behaviour is defined in one place (see NOTES.md, "floating point").

/// `MathUtils.LOG_10 = Math.log(10)`
pub const LOG_10: f64 = 2.302585092994046;
/// `MathUtils.LOG10_E = Math.log10(Math.E)`
pub const LOG10_E: f64 = 0.4342944819032518;
/// `NaturalLogUtils.LOG_ONE_HALF = Math.log(0.5)`
pub const LOG_ONE_HALF: f64 = -0.6931471805599453;
/// `MathUtils.LOG_ONE_THIRD = -Math.log(3)`
pub const LOG_ONE_THIRD: f64 = -1.0986122886681098;

/// `Math.log`
#[inline]
pub fn log(x: f64) -> f64 {
    crate::jintrinsics::log(x)
}

/// `Math.exp`
#[inline]
pub fn exp(x: f64) -> f64 {
    crate::jintrinsics::exp(x)
}

/// `Math.log10`
#[inline]
pub fn log10(x: f64) -> f64 {
    crate::jintrinsics::log10(x)
}

/// `Math.pow`
#[inline]
pub fn pow(x: f64, y: f64) -> f64 {
    crate::jintrinsics::pow(x, y)
}

/// `Math.log1p` (= `StrictMath.log1p`, fdlibm)
#[inline]
pub fn log1p(x: f64) -> f64 {
    crate::jintrinsics::log1p(x)
}

/// `Math.expm1` (= `StrictMath.expm1`, fdlibm)
#[inline]
pub fn expm1(x: f64) -> f64 {
    crate::jintrinsics::expm1(x)
}

/// `Math.min(double, double)` (NaN-propagating)
#[inline]
pub fn jmin(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() { f64::NAN } else if a < b { a } else if b < a { b } else if a == 0.0 && a.is_sign_negative() { a } else { b }
}

/// `Math.max(double, double)` (NaN-propagating)
#[inline]
pub fn jmax(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() { f64::NAN } else if a > b { a } else if b > a { b } else if a == 0.0 && a.is_sign_positive() { a } else { b }
}

/// `MathUtils.log10ToLog`
#[inline]
pub fn log10_to_log(x: f64) -> f64 {
    x * LOG_10
}

/// `MathUtils.maxElementIndex(double[])`
pub fn max_element_index(a: &[f64]) -> usize {
    let mut m = 0;
    for i in 1..a.len() {
        if a[i] > a[m] {
            m = i;
        }
    }
    m
}

/// `MathUtils.sum(double[])`
pub fn sum(a: &[f64]) -> f64 {
    let mut s = 0.0;
    for &x in a {
        s += x;
    }
    s
}

/// `DoubleStream.sum()` (JDK 17+: Kahan summation plus the simple-sum fallback for non-finite results)
pub fn stream_sum(values: impl IntoIterator<Item = f64>) -> f64 {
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

/// `NaturalLogUtils.logSumExp`
pub fn log_sum_exp(log_values: &[f64]) -> f64 {
    let mi = max_element_index(log_values);
    let max_value = log_values[mi];
    if max_value == f64::NEG_INFINITY {
        return max_value;
    }
    let mut sum = 1.0;
    for (i, &cur) in log_values.iter().enumerate() {
        if i == mi || cur == f64::NEG_INFINITY {
            continue;
        }
        sum += exp(cur - max_value);
    }
    max_value + if sum != 1.0 { log(sum) } else { 0.0 }
}

/// `NaturalLogUtils.normalizeFromLogToLinearSpace`
pub fn normalize_from_log_to_linear_space(array: &[f64]) -> Vec<f64> {
    let log_sum = log_sum_exp(array);
    array.iter().map(|&x| exp(x - log_sum)).collect()
}

/// `NaturalLogUtils.normalizeLog(array, true, ..)`
pub fn normalize_log(array: &[f64]) -> Vec<f64> {
    let log_sum = log_sum_exp(array);
    array.iter().map(|&x| x - log_sum).collect()
}

/// `NaturalLogUtils.log1mexp`
pub fn log1mexp(a: f64) -> f64 {
    if a > 0.0 {
        return f64::NAN;
    }
    if a == 0.0 {
        return f64::NEG_INFINITY;
    }
    if a < LOG_ONE_HALF { log1p(-exp(a)) } else { log(-expm1(a)) }
}

/// `MathUtils.log10SumLog10(double[])`
pub fn log10_sum_log10(v: &[f64]) -> f64 {
    if v.is_empty() {
        return f64::NEG_INFINITY;
    }
    let mi = max_element_index(v);
    let max_value = v[mi];
    if max_value == f64::NEG_INFINITY {
        return max_value;
    }
    let mut sum = 1.0;
    for (i, &cur) in v.iter().enumerate() {
        if i == mi || cur == f64::NEG_INFINITY {
            continue;
        }
        sum += pow(10.0, cur - max_value);
    }
    max_value + if sum != 1.0 { log10(sum) } else { 0.0 }
}

/// `MathUtils.normalizeLog10(array, false, true)`: linear-space probabilities from log10 values
pub fn normalize_from_log10_to_linear_space(array: &[f64]) -> Vec<f64> {
    let s = log10_sum_log10(array);
    array.iter().map(|&x| pow(10.0, x - s)).collect()
}

/// `MathUtils.normalizeSumToOne`
pub fn normalize_sum_to_one(array: &[f64]) -> Vec<f64> {
    if array.is_empty() {
        return Vec::new();
    }
    let s = sum(array);
    array.iter().map(|&x| x / s).collect()
}

/// `Math.round(double)`
pub fn round(x: f64) -> i64 {
    if x.is_nan() {
        return 0;
    }
    let r = x.floor();
    let v = if x - r >= 0.5 { r + 1.0 } else { r };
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

/// `MathUtils.roundToNDecimalPlaces`
pub fn round_to_n_decimal_places(x: f64, n: i32) -> f64 {
    let mult = 10f64.powi(n);
    round((x + ulp(x)) * mult) as f64 / mult
}

/// `QualityUtils.errorProbToQual(p)` (cap 93, floor 1)
pub fn error_prob_to_qual(error_rate: f64) -> u8 {
    let d = round(-10.0 * log10(error_rate)) as f64;
    // (int) d saturates
    let q = if d >= i32::MAX as f64 { i32::MAX } else if d <= i32::MIN as f64 { i32::MIN } else { d as i32 };
    q.min(93).max(1) as u8
}

/// `Double.toString(double)` (JDK 19+: shortest decimal that round-trips).
pub fn double_to_string(d: f64) -> String {
    if d.is_nan() {
        return "NaN".to_string();
    }
    if d.is_infinite() {
        return if d > 0.0 { "Infinity".to_string() } else { "-Infinity".to_string() };
    }
    if d == 0.0 {
        return if d.is_sign_negative() { "-0.0".to_string() } else { "0.0".to_string() };
    }
    // Rust's `{:e}` prints the shortest round-trip digits: d[.ddd]e[-]x
    let s = format!("{:e}", d.abs());
    let (mant, exp) = s.split_once('e').unwrap();
    let exp: i32 = exp.parse().unwrap();
    let mut digits: String = mant.chars().filter(|c| *c != '.').collect();
    if digits.len() == 1 {
        // Java renders at least two digits and then picks the 2-digit decimal closest to the exact value
        // (only differs from "d.0" for subnormals such as Double.MIN_VALUE = 4.9E-324)
        let s2 = format!("{:.1e}", d.abs());
        if s2.parse::<f64>().ok() == Some(d.abs()) {
            let (m2, e2) = s2.split_once('e').unwrap();
            if e2.parse::<i32>().ok() == Some(exp) && !m2.ends_with('0') {
                digits = m2.chars().filter(|c| *c != '.').collect();
            }
        }
    } else {
        // Exact ties between two shortest candidates: Java takes the even last digit, Rust rounds half up.
        let n = digits.len();
        let last = digits.as_bytes()[n - 1] - b'0';
        if last % 2 == 1 {
            let exact = format!("{:.800e}", d.abs());
            let exact_digits: Vec<u8> = exact.split_once('e').unwrap().0.bytes().filter(|c| *c != b'.').collect();
            if exact_digits.len() > n && exact_digits[n] == b'5' && exact_digits[n + 1..].iter().all(|&c| c == b'0') && exact_digits[..n - 1] == digits.as_bytes()[..n - 1] {
                digits.pop();
                digits.push((b'0' + last - 1) as char);
            }
        }
    }
    let mut out = String::new();
    if d < 0.0 {
        out.push('-');
    }
    if (-3..7).contains(&exp) {
        if exp >= 0 {
            let int_len = exp as usize + 1;
            if digits.len() <= int_len {
                out.push_str(&digits);
                for _ in digits.len()..int_len {
                    out.push('0');
                }
                out.push_str(".0");
            } else {
                out.push_str(&digits[..int_len]);
                out.push('.');
                out.push_str(&digits[int_len..]);
            }
        } else {
            out.push_str("0.");
            for _ in 0..(-exp - 1) {
                out.push('0');
            }
            out.push_str(&digits);
        }
    } else {
        out.push_str(&digits[..1]);
        out.push('.');
        if digits.len() > 1 {
            out.push_str(&digits[1..]);
        } else {
            out.push('0');
        }
        out.push('E');
        out.push_str(&exp.to_string());
    }
    out
}
