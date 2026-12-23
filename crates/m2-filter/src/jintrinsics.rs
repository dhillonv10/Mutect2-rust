//! The implementations behind `java.lang.Math.{log, exp, log10, pow, log1p, expm1}` on JDK 21.
//!
//! * `log1p` / `expm1` are `StrictMath` = fdlibm on every platform; they are ported below from Sun's
//!   fdlibm (`s_log1p.c`, `s_expm1.c`) and are bit-exact everywhere.
//! * `log` / `exp` / `log10` / `pow` are HotSpot intrinsics. On x86-64 HotSpot uses stubs derived from
//!   Intel's LIBM; the same Intel routines (BSD-licensed, via Android bionic) are assembled into this crate
//!   (`intel_libm_x86_64.rs`) and used on x86-64 Linux, where they reproduce the JVM bit for bit
//!   (tests/java_math.rs). On other targets the platform libm is used: results can then differ from an
//!   x86-64 JVM in the last bit of a small fraction of calls (as a JVM on that platform would, too).

#[cfg(all(target_arch = "x86_64", target_os = "linux"))]
#[path = "intel_libm_x86_64.rs"]
mod intel;

/// true when `log`/`exp`/`log10`/`pow` use the JVM-identical Intel LIBM code
pub const JVM_EXACT_INTRINSICS: bool = cfg!(all(target_arch = "x86_64", target_os = "linux"));

/// `Math.log`
#[inline]
pub fn log(x: f64) -> f64 {
    #[cfg(all(target_arch = "x86_64", target_os = "linux"))]
    {
        // SAFETY: pure leaf routine following the System V calling convention
        unsafe { intel::m2f_intel_log(x) }
    }
    #[cfg(not(all(target_arch = "x86_64", target_os = "linux")))]
    {
        x.ln()
    }
}

/// `Math.exp`
#[inline]
pub fn exp(x: f64) -> f64 {
    #[cfg(all(target_arch = "x86_64", target_os = "linux"))]
    {
        // SAFETY: as above
        unsafe { intel::m2f_intel_exp(x) }
    }
    #[cfg(not(all(target_arch = "x86_64", target_os = "linux")))]
    {
        x.exp()
    }
}

/// `Math.log10`
#[inline]
pub fn log10(x: f64) -> f64 {
    #[cfg(all(target_arch = "x86_64", target_os = "linux"))]
    {
        // SAFETY: as above
        unsafe { intel::m2f_intel_log10(x) }
    }
    #[cfg(not(all(target_arch = "x86_64", target_os = "linux")))]
    {
        x.log10()
    }
}

/// `Math.pow`
#[inline]
pub fn pow(x: f64, y: f64) -> f64 {
    #[cfg(all(target_arch = "x86_64", target_os = "linux"))]
    {
        // Java semantics where they differ from C99: pow(x, NaN) = NaN, pow(+-1, +-Infinity) = NaN
        if y.is_nan() || (x.abs() == 1.0 && y.is_infinite()) {
            return f64::NAN;
        }
        // the two special cases at the top of HotSpot's `StubGenerator::generate_libmPow`
        if y.to_bits() == 2.0f64.to_bits() {
            return x * x;
        }
        if y.to_bits() == 0.5f64.to_bits() && (x.to_bits() as i64) >= 0 {
            return x.sqrt();
        }
        // SAFETY: as above
        unsafe { intel::m2f_intel_pow(x, y) }
    }
    #[cfg(not(all(target_arch = "x86_64", target_os = "linux")))]
    {
        x.powf(y)
    }
}

#[inline]
fn hi(x: f64) -> i32 {
    (x.to_bits() >> 32) as i32
}

#[inline]
fn lo(x: f64) -> i32 {
    x.to_bits() as i32
}

#[inline]
fn with_hi(x: f64, high: i32) -> f64 {
    f64::from_bits((x.to_bits() & 0x0000_0000_FFFF_FFFF) | ((high as u32 as u64) << 32))
}

const LN2_HI: f64 = f64::from_bits(0x3fe62e42fee00000); // 6.93147180369123816490e-01
const LN2_LO: f64 = f64::from_bits(0x3dea39ef35793c76); // 1.90821492927058770002e-10

/// `Math.log1p` (fdlibm `s_log1p.c`)
pub fn log1p(x: f64) -> f64 {
    const LP1: f64 = f64::from_bits(0x3FE5555555555593);
    const LP2: f64 = f64::from_bits(0x3FD999999997FA04);
    const LP3: f64 = f64::from_bits(0x3FD2492494229359);
    const LP4: f64 = f64::from_bits(0x3FCC71C51D8E78AF);
    const LP5: f64 = f64::from_bits(0x3FC7466496CB03DE);
    const LP6: f64 = f64::from_bits(0x3FC39A09D078C69F);
    const LP7: f64 = f64::from_bits(0x3FC2F112DF3E5244);
    const TWO54: f64 = 18014398509481984.0;

    let hx = hi(x);
    let ax = hx & 0x7fff_ffff;
    let mut f = 0.0f64;
    let mut c = 0.0f64;
    let mut hu = 0i32;
    let mut k = 1i32;
    if hx < 0x3FDA_827A {
        if ax >= 0x3ff0_0000 {
            return if x == -1.0 { f64::NEG_INFINITY } else { f64::NAN };
        }
        if ax < 0x3e20_0000 {
            return if TWO54 + x > 0.0 && ax < 0x3c90_0000 { x } else { x - x * x * 0.5 };
        }
        if hx > 0 || hx <= 0xbfd2_bec3u32 as i32 {
            k = 0;
            f = x;
            hu = 1;
        }
    }
    if hx >= 0x7ff0_0000 {
        return x + x;
    }
    if k != 0 {
        let mut u;
        if hx < 0x4340_0000 {
            u = 1.0 + x;
            hu = hi(u);
            k = (hu >> 20) - 1023;
            c = if k > 0 { 1.0 - (u - x) } else { x - (u - 1.0) };
            c /= u;
        } else {
            u = x;
            hu = hi(u);
            k = (hu >> 20) - 1023;
            c = 0.0;
        }
        hu &= 0x000f_ffff;
        if hu < 0x6_a09e {
            u = with_hi(u, hu | 0x3ff0_0000);
        } else {
            k += 1;
            u = with_hi(u, hu | 0x3fe0_0000);
            hu = (0x0010_0000 - hu) >> 2;
        }
        f = u - 1.0;
    }
    let kf = k as f64;
    let hfsq = 0.5 * f * f;
    if hu == 0 {
        if f == 0.0 {
            if k == 0 {
                return 0.0;
            }
            c += kf * LN2_LO;
            return kf * LN2_HI + c;
        }
        let r = hfsq * (1.0 - 0.66666666666666666 * f);
        return if k == 0 { f - r } else { kf * LN2_HI - ((r - (kf * LN2_LO + c)) - f) };
    }
    let s = f / (2.0 + f);
    let z = s * s;
    let r = z * (LP1 + z * (LP2 + z * (LP3 + z * (LP4 + z * (LP5 + z * (LP6 + z * LP7))))));
    if k == 0 {
        f - (hfsq - s * (hfsq + r))
    } else {
        kf * LN2_HI - ((hfsq - (s * (hfsq + r) + (kf * LN2_LO + c))) - f)
    }
}

/// `Math.expm1` (fdlibm `s_expm1.c`)
pub fn expm1(x_in: f64) -> f64 {
    const HUGE: f64 = 1.0e+300;
    const TINY: f64 = 1.0e-300;
    const O_THRESHOLD: f64 = f64::from_bits(0x40862E42FEFA39EF);
    const INVLN2: f64 = f64::from_bits(0x3FF71547652B82FE);
    const Q1: f64 = f64::from_bits(0xBFA11111111110F4);
    const Q2: f64 = f64::from_bits(0x3F5A01A019FE5585);
    const Q3: f64 = f64::from_bits(0xBF14CE199EAADBB7);
    const Q4: f64 = f64::from_bits(0x3ED0CFCA86E65239);
    const Q5: f64 = f64::from_bits(0xBE8AFDB76E09C32D);

    let mut x = x_in;
    let mut hx = hi(x);
    let xsb = hx & (0x8000_0000u32 as i32);
    let mut y;
    hx &= 0x7fff_ffff;

    if hx >= 0x4043_687A {
        if hx >= 0x4086_2E42 {
            if hx >= 0x7ff0_0000 {
                return if ((hx & 0xf_ffff) | lo(x)) != 0 { x + x } else if xsb == 0 { x } else { -1.0 };
            }
            if x > O_THRESHOLD {
                return HUGE * HUGE;
            }
        }
        if xsb != 0 && x + TINY < 0.0 {
            return TINY - 1.0;
        }
    }

    let k: i32;
    let mut c = 0.0f64;
    if hx > 0x3fd6_2e42 {
        let (hi_, lo_);
        if hx < 0x3FF0_A2B2 {
            if xsb == 0 {
                hi_ = x - LN2_HI;
                lo_ = LN2_LO;
                k = 1;
            } else {
                hi_ = x + LN2_HI;
                lo_ = -LN2_LO;
                k = -1;
            }
        } else {
            // Java (int) cast: saturating, NaN -> 0 (same as Rust `as`)
            k = (INVLN2 * x + if xsb == 0 { 0.5 } else { -0.5 }) as i32;
            let t = k as f64;
            hi_ = x - t * LN2_HI;
            lo_ = t * LN2_LO;
        }
        x = hi_ - lo_;
        c = (hi_ - x) - lo_;
    } else if hx < 0x3c90_0000 {
        let t = HUGE + x;
        return x - (t - (HUGE + x));
    } else {
        k = 0;
    }

    let hfx = 0.5 * x;
    let hxs = x * hfx;
    let r1 = 1.0 + hxs * (Q1 + hxs * (Q2 + hxs * (Q3 + hxs * (Q4 + hxs * Q5))));
    let mut t = 3.0 - r1 * hfx;
    let mut e = hxs * ((r1 - t) / (6.0 - x * t));
    if k == 0 {
        return x - (x * e - hxs);
    }
    e = x * (e - c) - c;
    e -= hxs;
    if k == -1 {
        return 0.5 * (x - e) - 0.5;
    }
    if k == 1 {
        return if x < -0.25 { -2.0 * (e - (x + 0.5)) } else { 1.0 + 2.0 * (x - e) };
    }
    if k <= -2 || k > 56 {
        y = 1.0 - (e - x);
        y = with_hi(y, hi(y).wrapping_add(k.wrapping_shl(20)));
        return y - 1.0;
    }
    t = 1.0;
    if k < 20 {
        t = with_hi(t, 0x3ff0_0000 - (0x20_0000 >> k));
        y = t - (e - x);
        y = with_hi(y, hi(y).wrapping_add(k << 20));
    } else {
        t = with_hi(t, (0x3ff - k) << 20);
        y = x - (e + t);
        y += 1.0;
        y = with_hi(y, hi(y).wrapping_add(k << 20));
    }
    y
}
