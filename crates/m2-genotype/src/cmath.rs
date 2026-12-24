#![allow(dead_code)]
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
pub fn log_binomial_probability(x: i32, n: i32, p: f64, q: f64) -> f64 {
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
