//! Java number formatting as used by htsjdk `VCFEncoder`: `String.format("%.2f" / "%.3f" / "%.3e", d)`.
//!
//! `java.util.Formatter` does not round the exact binary value: it takes the decimal digits of
//! `FloatingDecimal` (the shortest string that round-trips, as `Double.toString`) and rounds THOSE half-up
//! (`FormattedFloatingDecimal.applyPrecision`). E.g. `String.format("%.2f", 1.005)` is `1.01` although the
//! double is slightly below 1.005. This module reproduces that.

/// Shortest round-trip decimal digits of a finite positive double: `(digits, dec_exp)` with
/// value = 0.d1d2d3... x 10^dec_exp. Zero gives (`[0]`, 1) like `FloatingDecimal`.
fn shortest_digits(d: f64) -> (Vec<u8>, i32) {
    debug_assert!(d.is_finite() && d >= 0.0);
    if d == 0.0 {
        return (vec![0], 1);
    }
    let s = format!("{:e}", d); // e.g. "1.2345e-3", "5e0"
    let (mantissa, exp) = s.split_once('e').unwrap();
    let exp: i32 = exp.parse().unwrap();
    let digits: Vec<u8> = mantissa.bytes().filter(|b| b.is_ascii_digit()).map(|b| b - b'0').collect();
    (digits, exp + 1)
}

/// `FormattedFloatingDecimal.applyPrecision(decExp, digits, nDigits, prec)`: round half-up to `prec` digits.
fn apply_precision(digits: &[u8], dec_exp: i32, prec: i32) -> (Vec<u8>, i32) {
    let n = digits.len() as i32;
    if prec >= n || prec < 0 {
        // no rounding necessary
        return (digits.to_vec(), dec_exp);
    }
    if prec == 0 {
        // only one digit (0 or 1) is returned because the precision excludes all significant digits
        return if digits[0] >= 5 { (vec![1], dec_exp + 1) } else { (vec![0], dec_exp) };
    }
    let p = prec as usize;
    let mut out = digits[..p].to_vec();
    if digits[p] >= 5 {
        let mut i = p;
        loop {
            if i == 0 {
                // carry out of the first digit: 999 -> 1000
                out.insert(0, 1);
                out.pop();
                return (out, dec_exp + 1);
            }
            i -= 1;
            if out[i] == 9 {
                out[i] = 0;
            } else {
                out[i] += 1;
                break;
            }
        }
    }
    (out, dec_exp)
}

fn non_finite(d: f64) -> Option<String> {
    if d.is_nan() {
        Some("NaN".to_string())
    } else if d == f64::INFINITY {
        Some("Infinity".to_string())
    } else if d == f64::NEG_INFINITY {
        Some("-Infinity".to_string())
    } else {
        None
    }
}

/// `String.format(Locale.US, "%.<prec>f", d)`
pub fn format_fixed(d: f64, prec: usize) -> String {
    if let Some(s) = non_finite(d) {
        return s;
    }
    let mut out = String::new();
    if d.is_sign_negative() {
        out.push('-');
    }
    let (digits, dec_exp) = shortest_digits(d.abs());
    let (digits, dec_exp) = apply_precision(&digits, dec_exp, dec_exp + prec as i32);
    // integer part
    if dec_exp <= 0 {
        out.push('0');
    } else {
        for i in 0..dec_exp as usize {
            out.push((b'0' + digits.get(i).copied().unwrap_or(0)) as char);
        }
    }
    if prec > 0 {
        out.push('.');
        for k in 0..prec as i32 {
            // k-th fractional digit is digit index dec_exp + k
            let idx = dec_exp + k;
            let dg = if idx < 0 { 0 } else { digits.get(idx as usize).copied().unwrap_or(0) };
            out.push((b'0' + dg) as char);
        }
    }
    out
}

/// `String.format(Locale.US, "%.<prec>e", d)`
pub fn format_sci(d: f64, prec: usize) -> String {
    if let Some(s) = non_finite(d) {
        return s;
    }
    let mut out = String::new();
    if d.is_sign_negative() {
        out.push('-');
    }
    let (digits, dec_exp) = shortest_digits(d.abs());
    let (digits, dec_exp) = apply_precision(&digits, dec_exp, prec as i32 + 1);
    out.push((b'0' + digits[0]) as char);
    if prec > 0 {
        out.push('.');
        for k in 1..=prec {
            out.push((b'0' + digits.get(k).copied().unwrap_or(0)) as char);
        }
    }
    let e = if d == 0.0 { 0 } else { dec_exp - 1 };
    out.push('e');
    out.push(if e < 0 { '-' } else { '+' });
    let ea = e.abs();
    if ea < 10 {
        out.push('0');
    }
    out.push_str(&ea.to_string());
    out
}

/// htsjdk `VCFEncoder.formatVCFDouble`
pub fn format_vcf_double(d: f64) -> String {
    if d < 1.0 {
        if d < 0.01 {
            if d.abs() >= 1e-20 { format_sci(d, 3) } else { "0.00".to_string() }
        } else {
            format_fixed(d, 3)
        }
    } else {
        format_fixed(d, 2)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn java_examples() {
        // values printed by Java 21: String.format(Locale.US, fmt, d)
        assert_eq!(format_fixed(1.005, 2), "1.01");
        assert_eq!(format_fixed(0.125, 2), "0.13");
        assert_eq!(format_fixed(28.365, 2), "28.37");
        assert_eq!(format_fixed(6.0, 2), "6.00");
        assert_eq!(format_fixed(0.0315, 3), "0.032");
        assert_eq!(format_fixed(0.9996, 3), "1.000");
        assert_eq!(format_fixed(99.995, 2), "100.00");
        assert_eq!(format_fixed(123456.789, 2), "123456.79");
        assert_eq!(format_sci(-1.498, 3), "-1.498e+00");
        assert_eq!(format_sci(-33.06, 3), "-3.306e+01");
        assert_eq!(format_sci(0.0099995, 3), "1.000e-02");
        assert_eq!(format_sci(1.2345e-7, 3), "1.235e-07");
        assert_eq!(format_sci(-0.40094, 3), "-4.009e-01");
        assert_eq!(format_vcf_double(0.0), "0.00");
        assert_eq!(format_vcf_double(1e-21), "0.00");
        assert_eq!(format_vcf_double(-1e-21), "0.00");
        assert_eq!(format_vcf_double(0.5), "0.500");
        assert_eq!(format_vcf_double(1.0), "1.00");
        assert_eq!(format_vcf_double(f64::NAN), "NaN");
        assert_eq!(format_vcf_double(f64::NEG_INFINITY), "-Infinity");
    }
}
