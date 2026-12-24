#![allow(dead_code)]
//! Literal port of the parts of commons-math3 3.5 `org.apache.commons.math3.util.FastMath` that the
//! filtering code reaches through `Gamma`, `Beta`, `SaddlePointExpansion`, `BinomialDistribution` and
//! `CombinatoricsUtils`: `log`, `log1p`, `exp`. These are *not* the JDK's `Math.log`/`Math.exp`; they are
//! table-driven double-double algorithms with their own rounding behaviour, so they are transcribed
//! operation by operation (tables dumped from the jar into `fastmath_tables.rs`).

use crate::fastmath_tables::*;

const LN_2_A: f64 = 0.693147063255310059;
const LN_2_B: f64 = 1.17304635250823482e-7;
const HEX_40000000: f64 = 1073741824.0;
const TWO_POWER_52: f64 = 4503599627370496.0;
const F_1_3: f64 = 1.0 / 3.0;
const F_1_2: f64 = 1.0 / 2.0;
const EXP_INT_TABLE_MAX_INDEX: i32 = 750;

/// `FastMath.PI`
pub const PI: f64 = 105414357.0 / 33554432.0 + 1.984187159361080883e-9;
/// `MathUtils.TWO_PI` (commons-math)
pub const TWO_PI: f64 = 2.0 * PI;

const LN_QUICK_COEF: [[f64; 2]; 9] = [
    [1.0, 5.669184079525E-24],
    [-0.25, -0.25],
    [0.3333333134651184, 1.986821492305628E-8],
    [-0.25, -6.663542893624021E-14],
    [0.19999998807907104, 1.1921056801463227E-8],
    [-0.1666666567325592, -7.800414592973399E-9],
    [0.1428571343421936, 5.650007086920087E-9],
    [-0.12502530217170715, -7.44321345601866E-11],
    [0.11113807559013367, 9.219544613762692E-9],
];

const LN_HI_PREC_COEF: [[f64; 2]; 6] = [
    [1.0, -6.032174644509064E-23],
    [-0.25, -0.25],
    [0.3333333134651184, 1.9868161777724352E-8],
    [-0.2499999701976776, -2.957007209750105E-8],
    [0.19999954104423523, 1.5830993332061267E-10],
    [-0.16624879837036133, -2.6033824355191673E-8],
];

/// `FastMath.exp(double)`
pub fn exp(x: f64) -> f64 {
    let mut int_val = x as i32;
    if x < 0.0 {
        if x < -746.0 {
            return 0.0;
        }
        if int_val < -709 {
            return exp(x + 40.19140625) / 285040095144011776.0;
        }
        if int_val == -709 {
            return exp(x + 1.494140625) / 4.455505956692756620;
        }
        int_val -= 1;
    } else if int_val > 709 {
        return f64::INFINITY;
    }
    if x.is_nan() {
        return f64::NAN;
    }
    let int_part_a = f64::from_bits(EXP_INT_TABLE_A[(EXP_INT_TABLE_MAX_INDEX + int_val) as usize]);
    let int_part_b = f64::from_bits(EXP_INT_TABLE_B[(EXP_INT_TABLE_MAX_INDEX + int_val) as usize]);

    let int_frac = ((x - int_val as f64) * 1024.0) as i32;
    let frac_part_a = f64::from_bits(EXP_FRAC_TABLE_A[int_frac as usize]);
    let frac_part_b = f64::from_bits(EXP_FRAC_TABLE_B[int_frac as usize]);

    let epsilon = x - (int_val as f64 + int_frac as f64 / 1024.0);

    let mut z = 0.04168701738764507;
    z = z * epsilon + 0.1666666505023083;
    z = z * epsilon + 0.5000000000042687;
    z = z * epsilon + 1.0;
    z = z * epsilon + -3.940510424527919E-20;

    let temp_a = int_part_a * frac_part_a;
    let temp_b = int_part_a * frac_part_b + int_part_b * frac_part_a + int_part_b * frac_part_b;
    let temp_c = temp_b + temp_a;
    temp_c * z + temp_b + temp_a
}

/// `FastMath.log(double)`
pub fn log(x: f64) -> f64 {
    log_impl(x, None)
}

/// `FastMath.log(double, double[] hiPrec)`
fn log_impl(x: f64, hi_prec: Option<&mut [f64; 2]>) -> f64 {
    if x == 0.0 {
        return f64::NEG_INFINITY;
    }
    let mut bits = x.to_bits() as i64;

    if (bits < 0 || x.is_nan()) && x != 0.0 {
        if let Some(h) = hi_prec {
            h[0] = f64::NAN;
        }
        return f64::NAN;
    }
    if x == f64::INFINITY {
        if let Some(h) = hi_prec {
            h[0] = f64::INFINITY;
        }
        return f64::INFINITY;
    }

    let mut exp = (bits >> 52) as i32 - 1023;

    if (bits & 0x7ff0000000000000u64 as i64) == 0 {
        // subnormal
        bits <<= 1;
        while (bits & 0x0010000000000000i64) == 0 {
            exp -= 1;
            bits <<= 1;
        }
    }

    if (exp == -1 || exp == 0) && x < 1.01 && x > 0.99 && hi_prec.is_none() {
        let mut xa = x - 1.0;
        #[allow(unused_assignments)]
        let mut xb = xa - x + 1.0;
        let mut tmp = xa * HEX_40000000;
        let mut aa = xa + tmp - tmp;
        let mut ab = xa - aa;
        xa = aa;
        xb = ab;

        let last = LN_QUICK_COEF[LN_QUICK_COEF.len() - 1];
        let mut ya = last[0];
        let mut yb = last[1];

        for i in (0..LN_QUICK_COEF.len() - 1).rev() {
            aa = ya * xa;
            ab = ya * xb + yb * xa + yb * xb;
            tmp = aa * HEX_40000000;
            ya = aa + tmp - tmp;
            yb = aa - ya + ab;

            let c = LN_QUICK_COEF[i];
            aa = ya + c[0];
            ab = yb + c[1];
            tmp = aa * HEX_40000000;
            ya = aa + tmp - tmp;
            yb = aa - ya + ab;
        }

        aa = ya * xa;
        ab = ya * xb + yb * xa + yb * xb;
        tmp = aa * HEX_40000000;
        ya = aa + tmp - tmp;
        yb = aa - ya + ab;

        return ya + yb;
    }

    let idx = ((bits & 0x000ffc0000000000i64) >> 42) as usize;
    let lnm0 = f64::from_bits(LN_MANT_A[idx]);
    let lnm1 = f64::from_bits(LN_MANT_B[idx]);

    let epsilon = (bits & 0x3ffffffffffi64) as f64 / (TWO_POWER_52 + (bits & 0x000ffc0000000000i64) as f64);

    let lnza;
    let lnzb;

    if hi_prec.is_some() {
        let mut tmp = epsilon * HEX_40000000;
        let mut aa = epsilon + tmp - tmp;
        let mut ab = epsilon - aa;
        let xa = aa;
        let mut xb = ab;

        let numer = (bits & 0x3ffffffffffi64) as f64;
        let denom = TWO_POWER_52 + (bits & 0x000ffc0000000000i64) as f64;
        aa = numer - xa * denom - xb * denom;
        xb += aa / denom;

        let last = LN_HI_PREC_COEF[LN_HI_PREC_COEF.len() - 1];
        let mut ya = last[0];
        let mut yb = last[1];

        for i in (0..LN_HI_PREC_COEF.len() - 1).rev() {
            aa = ya * xa;
            ab = ya * xb + yb * xa + yb * xb;
            tmp = aa * HEX_40000000;
            ya = aa + tmp - tmp;
            yb = aa - ya + ab;

            let c = LN_HI_PREC_COEF[i];
            aa = ya + c[0];
            ab = yb + c[1];
            tmp = aa * HEX_40000000;
            ya = aa + tmp - tmp;
            yb = aa - ya + ab;
        }

        aa = ya * xa;
        ab = ya * xb + yb * xa + yb * xb;

        lnza = aa + ab;
        lnzb = -(lnza - aa - ab);
    } else {
        let mut l = -0.16624882440418567;
        l = l * epsilon + 0.19999954120254515;
        l = l * epsilon + -0.2499999997677497;
        l = l * epsilon + 0.3333333333332802;
        l = l * epsilon + -0.5;
        l = l * epsilon + 1.0;
        l *= epsilon;
        lnza = l;
        lnzb = 0.0;
    }

    let expf = exp as f64;
    let mut a = LN_2_A * expf;
    let mut b = 0.0;
    let mut c = a + lnm0;
    let mut d = -(c - a - lnm0);
    a = c;
    b += d;

    c = a + lnza;
    d = -(c - a - lnza);
    a = c;
    b += d;

    c = a + LN_2_B * expf;
    d = -(c - a - LN_2_B * expf);
    a = c;
    b += d;

    c = a + lnm1;
    d = -(c - a - lnm1);
    a = c;
    b += d;

    c = a + lnzb;
    d = -(c - a - lnzb);
    a = c;
    b += d;

    if let Some(h) = hi_prec {
        h[0] = a;
        h[1] = b;
    }

    a + b
}

/// `FastMath.log1p(double)`
pub fn log1p(x: f64) -> f64 {
    if x == -1.0 {
        return f64::NEG_INFINITY;
    }
    if x == f64::INFINITY {
        return f64::INFINITY;
    }
    if x > 1e-6 || x < -1e-6 {
        let xpa = 1.0 + x;
        let xpb = -(xpa - 1.0 - x);
        let mut hi_prec = [0.0f64; 2];
        let lores = log_impl(xpa, Some(&mut hi_prec));
        if lores.is_infinite() {
            return lores;
        }
        let fx1 = xpb / xpa;
        let epsilon = 0.5 * fx1 + 1.0;
        epsilon * fx1 + hi_prec[1] + hi_prec[0]
    } else {
        let y = (x * F_1_3 - F_1_2) * x + 1.0;
        y * x
    }
}
