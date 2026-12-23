//! Bit-exact stand-ins for `java.lang.Math` functions whose HotSpot results differ from glibc.
//!
//! `Math.log10` on HotSpot/x86_64 is the Intel-libm derived `dlog10` stub. For integer arguments it returns the
//! correctly rounded result (verified for every integer in 1..=3,000,000 against 50-digit arithmetic), whereas
//! glibc's `log10` is off by one ulp for ~1.4% of them. The k-best path scores of
//! `KBestHaplotype.computeLogPenaltyScore` are sums of such values and are compared exactly (ties are frequent
//! and are then broken on the bases), so the last bit matters.

use std::sync::atomic::{AtomicU64, Ordering};

#[inline]
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let bb = s - a;
    (s, (a - (s - bb)) + (b - bb))
}
#[inline]
fn quick_two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    (s, b - (s - a))
}
#[inline]
fn split(a: f64) -> (f64, f64) {
    let t = 134217729.0 * a;
    let hi = t - (t - a);
    (hi, a - hi)
}
#[inline]
fn two_prod(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    let (ah, al) = split(a);
    let (bh, bl) = split(b);
    (p, ((ah * bh - p) + ah * bl + al * bh) + al * bl)
}
type DD = (f64, f64);
#[inline]
fn dd_add(a: DD, b: DD) -> DD {
    let (s, e) = two_sum(a.0, b.0);
    let (t, f) = two_sum(a.1, b.1);
    let (s, e) = quick_two_sum(s, e + t);
    quick_two_sum(s, e + f)
}
#[inline]
fn dd_mul(a: DD, b: DD) -> DD {
    let (p, e) = two_prod(a.0, b.0);
    quick_two_sum(p, e + (a.0 * b.1 + a.1 * b.0))
}
#[inline]
fn dd_div(a: DD, b: DD) -> DD {
    let q1 = a.0 / b.0;
    let r = dd_add(a, dd_neg(dd_mul(b, (q1, 0.0))));
    let q2 = r.0 / b.0;
    let r = dd_add(r, dd_neg(dd_mul(b, (q2, 0.0))));
    let q3 = r.0 / b.0;
    let (q, e) = quick_two_sum(q1, q2);
    dd_add((q, e), (q3, 0.0))
}
#[inline]
fn dd_neg(a: DD) -> DD { (-a.0, -a.1) }

// ln(2) and ln(10) as double-doubles
const LN2: DD = (6.931471805599452862e-01, 2.319046813846299558e-17);
const LN10: DD = (2.302585092994045901e+00, -2.170756223382249351e-16);

fn log10_dd(n: u32) -> f64 {
    // n = m * 2^e with m in [sqrt(1/2), sqrt(2))
    let x = n as f64;
    let mut e = x.log2().floor() as i32;
    let mut m = x / 2f64.powi(e); // exact
    if m > std::f64::consts::SQRT_2 { m *= 0.5; e += 1; }
    // ln(m) = 2 atanh(z), z = (m-1)/(m+1); m-1 and m+1 are exact in double-double
    let z = dd_div(two_sum(m, -1.0), two_sum(m, 1.0));
    let z2 = dd_mul(z, z);
    // Horner on sum_{k=0..K} z2^k / (2k+1); |z2| <= 0.0295 so 24 terms give > 110 bits
    let mut acc: DD = (0.0, 0.0);
    let mut k = 24i32;
    while k >= 0 {
        acc = dd_add(dd_mul(acc, z2), dd_div((1.0, 0.0), ((2 * k + 1) as f64, 0.0)));
        k -= 1;
    }
    let ln_m = dd_mul(dd_mul(z, acc), (2.0, 0.0));
    let ln_x = dd_add(dd_mul(LN2, (e as f64, 0.0)), ln_m);
    let r = dd_div(ln_x, LN10);
    r.0 + r.1
}

const CACHE_SIZE: usize = 1 << 14;
static CACHE: [AtomicU64; CACHE_SIZE] = [const { AtomicU64::new(0) }; CACHE_SIZE];

/// `Math.log10(int)` as computed by HotSpot (correctly rounded); `-inf` for 0, NaN for negatives.
pub fn java_log10_int(n: i32) -> f64 {
    if n <= 0 { return if n == 0 { f64::NEG_INFINITY } else { f64::NAN }; }
    if n == 1 { return 0.0; }
    let i = n as usize;
    if i < CACHE_SIZE {
        // write-once memo of a pure function: racing threads store the same bits
        let bits = CACHE[i].load(Ordering::Relaxed);
        if bits != 0 { return f64::from_bits(bits); }
        let v = log10_dd(n as u32);
        CACHE[i].store(v.to_bits(), Ordering::Relaxed);
        return v;
    }
    log10_dd(n as u32)
}

/// `Double.compare(a, b)`
#[inline]
pub fn java_double_compare(a: f64, b: f64) -> std::cmp::Ordering {
    use std::cmp::Ordering::*;
    if a < b { return Less; }
    if a > b { return Greater; }
    // Double.doubleToLongBits canonicalises NaN
    let canon = |x: f64| -> i64 { if x.is_nan() { 0x7ff8000000000000u64 as i64 } else { x.to_bits() as i64 } };
    canon(a).cmp(&canon(b))
}
