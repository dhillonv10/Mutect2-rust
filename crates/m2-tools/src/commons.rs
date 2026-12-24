//! The pieces of Apache commons-math3 3.5 (the version bundled with GATK 4.6.1.0) that
//! `CalculateContamination` relies on: `Mean`, `Percentile`/`Median` (LEGACY estimation), `FastMath.hypot`
//! and `SingularValueDecomposition`. Same operations in the same order as the Java sources.

/// `new Mean().evaluate(values)`: definitional mean plus a second-pass correction.
pub fn mean(values: &[f64]) -> f64 {
    if values.is_empty() {
        return f64::NAN;
    }
    let n = values.len() as f64;
    let mut sum = 0.0;
    for &v in values {
        sum += v;
    }
    let xbar = sum / n;
    let mut correction = 0.0;
    for &v in values {
        correction += v - xbar;
    }
    xbar + correction / n
}

/// `new Percentile(p).evaluate(values)` with the default `EstimationType.LEGACY` and `NaNStrategy.REMOVED`.
/// (`KthSelector.select` returns the k-th smallest element, which is what indexing the sorted copy gives.)
pub fn percentile(values: &[f64], p: f64) -> f64 {
    let mut work: Vec<f64> = values.iter().copied().filter(|v| !v.is_nan()).collect();
    let length = work.len();
    if length == 0 {
        return f64::NAN;
    }
    if length == 1 {
        return work[0];
    }
    work.sort_by(|a, b| a.total_cmp(b));
    // LEGACY.index(p / 100, length)
    let q = p / 100.0;
    let pos = if q == 0.0 { 0.0 } else if q == 1.0 { length as f64 } else { q * (length as f64 + 1.0) };
    let fpos = pos.floor();
    let int_pos = fpos as usize;
    let dif = pos - fpos;
    if pos < 1.0 {
        return work[0];
    }
    if pos >= length as f64 {
        return work[length - 1];
    }
    let lower = work[int_pos - 1];
    let upper = work[int_pos];
    lower + dif * (upper - lower)
}

/// `new Median().evaluate(values)`
pub fn median(values: &[f64]) -> f64 {
    percentile(values, 50.0)
}

/// `FastMath.getExponent(double)`
fn get_exponent(d: f64) -> i32 {
    (((d.to_bits() >> 52) & 0x7ff) as i32) - 1023
}

/// `FastMath.scalb(d, n)` for `-1023 < n < 1024` (the only range `hypot` reaches for finite arguments whose
/// exponents differ by at most 27, except for subnormals, where we fall back to the exact library scaling).
fn scalb(d: f64, n: i32) -> f64 {
    if n > -1023 && n < 1024 {
        return d * f64::from_bits(((n + 1023) as u64) << 52);
    }
    if d.is_nan() || d.is_infinite() || d == 0.0 {
        return d;
    }
    // |n| >= 1023 only happens when both arguments of hypot are subnormal (or huge); scale in two exact steps
    let half = n / 2;
    d * 2f64.powi(half) * 2f64.powi(n - half)
}

/// `FastMath.hypot(x, y)`
pub fn hypot(x: f64, y: f64) -> f64 {
    if x.is_infinite() || y.is_infinite() {
        f64::INFINITY
    } else if x.is_nan() || y.is_nan() {
        f64::NAN
    } else {
        let exp_x = get_exponent(x);
        let exp_y = get_exponent(y);
        if exp_x > exp_y + 27 {
            x.abs()
        } else if exp_y > exp_x + 27 {
            y.abs()
        } else {
            let middle_exp = (exp_x + exp_y) / 2;
            let scaled_x = scalb(x, -middle_exp);
            let scaled_y = scalb(y, -middle_exp);
            let scaled_h = (scaled_x * scaled_x + scaled_y * scaled_y).sqrt();
            scalb(scaled_h, middle_exp)
        }
    }
}

/// Result of `new SingularValueDecomposition(matrix)` for a matrix with at least as many rows as columns
/// (the kernel segmenter only decomposes square matrices): `getU()` and `getSingularValues()`.
pub struct Svd {
    /// m x n, row-major
    pub u: Vec<Vec<f64>>,
    pub singular_values: Vec<f64>,
}

const EPS: f64 = 2.220446049250313e-16; // 0x1.0p-52
const TINY: f64 = 1.6033346880071782e-291; // 0x1.0p-966

/// `org.apache.commons.math3.linear.SingularValueDecomposition` (the JAMA algorithm), U and the singular values.
/// `a` is m x n with m >= n and is consumed.
pub fn singular_value_decomposition(mut a: Vec<Vec<f64>>) -> Svd {
    let m = a.len();
    let n = if m == 0 { 0 } else { a[0].len() };
    assert!(m >= n, "singular_value_decomposition: needs rows >= columns");
    let mut s = vec![0.0f64; n];
    let mut u = vec![vec![0.0f64; n]; m];
    let mut v = vec![vec![0.0f64; n]; n];
    let mut e = vec![0.0f64; n];
    let mut work = vec![0.0f64; m];
    if n == 0 {
        return Svd { u, singular_values: s };
    }
    let nct = (m - 1).min(n);
    let nrt = if n >= 2 { n - 2 } else { 0 };
    for k in 0..nct.max(nrt) {
        if k < nct {
            s[k] = 0.0;
            for i in k..m {
                s[k] = hypot(s[k], a[i][k]);
            }
            if s[k] != 0.0 {
                if a[k][k] < 0.0 {
                    s[k] = -s[k];
                }
                for i in k..m {
                    a[i][k] /= s[k];
                }
                a[k][k] += 1.0;
            }
            s[k] = -s[k];
        }
        for j in k + 1..n {
            if k < nct && s[k] != 0.0 {
                let mut t = 0.0;
                for i in k..m {
                    t += a[i][k] * a[i][j];
                }
                t = -t / a[k][k];
                for i in k..m {
                    a[i][j] += t * a[i][k];
                }
            }
            e[j] = a[k][j];
        }
        if k < nct {
            for i in k..m {
                u[i][k] = a[i][k];
            }
        }
        if k < nrt {
            e[k] = 0.0;
            for i in k + 1..n {
                e[k] = hypot(e[k], e[i]);
            }
            if e[k] != 0.0 {
                if e[k + 1] < 0.0 {
                    e[k] = -e[k];
                }
                for i in k + 1..n {
                    e[i] /= e[k];
                }
                e[k + 1] += 1.0;
            }
            e[k] = -e[k];
            if k + 1 < m && e[k] != 0.0 {
                for w in work.iter_mut().take(m).skip(k + 1) {
                    *w = 0.0;
                }
                for j in k + 1..n {
                    for i in k + 1..m {
                        work[i] += e[j] * a[i][j];
                    }
                }
                for j in k + 1..n {
                    let t = -e[j] / e[k + 1];
                    for i in k + 1..m {
                        a[i][j] += t * work[i];
                    }
                }
            }
            for i in k + 1..n {
                v[i][k] = e[i];
            }
        }
    }
    let mut p = n;
    if nct < n {
        s[nct] = a[nct][nct];
    }
    if m < p {
        s[p - 1] = 0.0;
    }
    if nrt + 1 < p {
        e[nrt] = a[nrt][p - 1];
    }
    e[p - 1] = 0.0;

    // Generate U.
    for j in nct..n {
        for row in u.iter_mut() {
            row[j] = 0.0;
        }
        u[j][j] = 1.0;
    }
    for k in (0..nct).rev() {
        if s[k] != 0.0 {
            for j in k + 1..n {
                let mut t = 0.0;
                for i in k..m {
                    t += u[i][k] * u[i][j];
                }
                t = -t / u[k][k];
                for i in k..m {
                    u[i][j] += t * u[i][k];
                }
            }
            for i in k..m {
                u[i][k] = -u[i][k];
            }
            u[k][k] = 1.0 + u[k][k];
            // for (int i = 0; i < k - 1; i++)
            for i in 0..k.saturating_sub(1) {
                u[i][k] = 0.0;
            }
        } else {
            for row in u.iter_mut() {
                row[k] = 0.0;
            }
            u[k][k] = 1.0;
        }
    }

    // Generate V.
    for k in (0..n).rev() {
        if k < nrt && e[k] != 0.0 {
            for j in k + 1..n {
                let mut t = 0.0;
                for i in k + 1..n {
                    t += v[i][k] * v[i][j];
                }
                t = -t / v[k + 1][k];
                for i in k + 1..n {
                    v[i][j] += t * v[i][k];
                }
            }
        }
        for row in v.iter_mut() {
            row[k] = 0.0;
        }
        v[k][k] = 1.0;
    }

    // Main iteration loop for the singular values.
    let pp = p - 1;
    while p > 0 {
        // k and ks are signed in Java (they reach -1)
        let mut k: isize = p as isize - 2;
        while k >= 0 {
            let ku = k as usize;
            let threshold = TINY + EPS * (s[ku].abs() + s[ku + 1].abs());
            if !(e[ku].abs() > threshold) {
                e[ku] = 0.0;
                break;
            }
            k -= 1;
        }
        let kase;
        if k == p as isize - 2 {
            kase = 4;
        } else {
            let mut ks: isize = p as isize - 1;
            while ks >= k {
                if ks == k {
                    break;
                }
                let ksu = ks as usize;
                let t = (if ks != p as isize { e[ksu].abs() } else { 0.0 }) + (if ks != k + 1 { e[ksu - 1].abs() } else { 0.0 });
                if s[ksu].abs() <= TINY + EPS * t {
                    s[ksu] = 0.0;
                    break;
                }
                ks -= 1;
            }
            if ks == k {
                kase = 3;
            } else if ks == p as isize - 1 {
                kase = 1;
            } else {
                kase = 2;
                k = ks;
            }
        }
        k += 1;
        let mut k = k as usize;
        match kase {
            1 => {
                let mut f = e[p - 2];
                e[p - 2] = 0.0;
                let mut j = p as isize - 2;
                while j >= k as isize {
                    let ju = j as usize;
                    let mut t = hypot(s[ju], f);
                    let cs = s[ju] / t;
                    let sn = f / t;
                    s[ju] = t;
                    if ju != k {
                        f = -sn * e[ju - 1];
                        e[ju - 1] = cs * e[ju - 1];
                    }
                    for row in v.iter_mut() {
                        t = cs * row[ju] + sn * row[p - 1];
                        row[p - 1] = -sn * row[ju] + cs * row[p - 1];
                        row[ju] = t;
                    }
                    j -= 1;
                }
            }
            2 => {
                let mut f = e[k - 1];
                e[k - 1] = 0.0;
                for j in k..p {
                    let mut t = hypot(s[j], f);
                    let cs = s[j] / t;
                    let sn = f / t;
                    s[j] = t;
                    f = -sn * e[j];
                    e[j] = cs * e[j];
                    for row in u.iter_mut() {
                        t = cs * row[j] + sn * row[k - 1];
                        row[k - 1] = -sn * row[j] + cs * row[k - 1];
                        row[j] = t;
                    }
                }
            }
            3 => {
                let max_pm1_pm2 = s[p - 1].abs().max(s[p - 2].abs());
                let scale = max_pm1_pm2.max(e[p - 2].abs()).max(s[k].abs()).max(e[k].abs());
                let sp = s[p - 1] / scale;
                let spm1 = s[p - 2] / scale;
                let epm1 = e[p - 2] / scale;
                let sk = s[k] / scale;
                let ek = e[k] / scale;
                let b = ((spm1 + sp) * (spm1 - sp) + epm1 * epm1) / 2.0;
                let c = (sp * epm1) * (sp * epm1);
                let mut shift = 0.0;
                if b != 0.0 || c != 0.0 {
                    shift = (b * b + c).sqrt();
                    if b < 0.0 {
                        shift = -shift;
                    }
                    shift = c / (b + shift);
                }
                let mut f = (sk + sp) * (sk - sp) + shift;
                let mut g = sk * ek;
                for j in k..p - 1 {
                    let mut t = hypot(f, g);
                    let mut cs = f / t;
                    let mut sn = g / t;
                    if j != k {
                        e[j - 1] = t;
                    }
                    f = cs * s[j] + sn * e[j];
                    e[j] = cs * e[j] - sn * s[j];
                    g = sn * s[j + 1];
                    s[j + 1] = cs * s[j + 1];
                    for row in v.iter_mut() {
                        t = cs * row[j] + sn * row[j + 1];
                        row[j + 1] = -sn * row[j] + cs * row[j + 1];
                        row[j] = t;
                    }
                    t = hypot(f, g);
                    cs = f / t;
                    sn = g / t;
                    s[j] = t;
                    f = cs * e[j] + sn * s[j + 1];
                    s[j + 1] = -sn * e[j] + cs * s[j + 1];
                    g = sn * e[j + 1];
                    e[j + 1] = cs * e[j + 1];
                    if j < m - 1 {
                        for row in u.iter_mut() {
                            t = cs * row[j] + sn * row[j + 1];
                            row[j + 1] = -sn * row[j] + cs * row[j + 1];
                            row[j] = t;
                        }
                    }
                }
                e[p - 2] = f;
            }
            _ => {
                if s[k] <= 0.0 {
                    s[k] = if s[k] < 0.0 { -s[k] } else { 0.0 };
                    for row in v.iter_mut().take(pp + 1) {
                        row[k] = -row[k];
                    }
                }
                while k < pp {
                    if s[k] >= s[k + 1] {
                        break;
                    }
                    s.swap(k, k + 1);
                    if k < n - 1 {
                        for row in v.iter_mut() {
                            row.swap(k, k + 1);
                        }
                    }
                    if k < m - 1 {
                        for row in u.iter_mut() {
                            row.swap(k, k + 1);
                        }
                    }
                    k += 1;
                }
                p -= 1;
            }
        }
    }
    Svd { u, singular_values: s }
}

/// commons-math3 `Well19937c` (`AbstractWell` seeding from a long), the generator behind GATK's
/// `Utils.getRandomDataGenerator()`.
pub struct Well19937c {
    v: Vec<i32>,
    index: usize,
}

impl Well19937c {
    const R: usize = 624; // (19937 + 31) / 32
    const M1: usize = 70;
    const M2: usize = 179;
    const M3: usize = 449;

    /// `new Well19937c(long seed)`
    pub fn new(seed: i64) -> Self {
        let seed_arr = [((seed as u64) >> 32) as i32, (seed as u64 & 0xffff_ffff) as i32];
        let mut v = vec![0i32; Self::R];
        v[..2].copy_from_slice(&seed_arr);
        for i in 2..Self::R {
            let l = v[i - 2] as i64;
            v[i] = ((1812433253i64.wrapping_mul(l ^ (l >> 30)).wrapping_add(i as i64)) & 0xffff_ffff) as u32 as i32;
        }
        Well19937c { v, index: 0 }
    }

    /// GATK's generator: `new Well19937c(GATK_RANDOM_SEED)`
    pub fn gatk() -> Self {
        Self::new(47382911)
    }

    /// `next(bits)`
    pub fn next(&mut self, bits: u32) -> i32 {
        let r = Self::R;
        let index = self.index;
        let index_rm1 = (index + r - 1) % r;
        let index_rm2 = (index + r - 2) % r;
        let v0 = self.v[index] as u32;
        let vm1 = self.v[(index + Self::M1) % r] as u32;
        let vm2 = self.v[(index + Self::M2) % r] as u32;
        let vm3 = self.v[(index + Self::M3) % r] as u32;
        let z0 = (0x8000_0000 & self.v[index_rm1] as u32) ^ (0x7FFF_FFFF & self.v[index_rm2] as u32);
        let z1 = (v0 ^ (v0 << 25)) ^ (vm1 ^ (vm1 >> 27));
        let z2 = (vm2 >> 9) ^ (vm3 ^ (vm3 >> 1));
        let z3 = z1 ^ z2;
        let mut z4 = z0 ^ (z1 ^ (z1 << 9)) ^ (z2 ^ (z2 << 21)) ^ (z3 ^ (z3 >> 21));
        self.v[index] = z3 as i32;
        self.v[index_rm1] = z4 as i32;
        self.v[index_rm2] = (self.v[index_rm2] as u32 & 0x8000_0000) as i32;
        self.index = index_rm1;
        z4 ^= (z4 << 7) & 0xe46e_1700;
        z4 ^= (z4 << 15) & 0x9b86_8000;
        (z4 >> (32 - bits)) as i32
    }

    /// `BitsStreamGenerator.nextInt(n)`, n > 0
    pub fn next_int(&mut self, n: i32) -> i32 {
        assert!(n > 0);
        if (n & n.wrapping_neg()) == n {
            return ((n as i64 * self.next(31) as i64) >> 31) as i32;
        }
        loop {
            let bits = self.next(31);
            let val = bits % n;
            if bits.wrapping_sub(val).wrapping_add(n - 1) >= 0 {
                return val;
            }
        }
    }

    /// `RandomDataGenerator.nextPermutation(n, k)`: `MathArrays.shuffle(natural(n), rng)` (Fisher-Yates from the
    /// tail, each target drawn with `UniformIntegerDistribution(rng, 0, i).sample()`), first k entries.
    pub fn next_permutation(&mut self, n: usize, k: usize) -> Vec<usize> {
        let mut list: Vec<usize> = (0..n).collect();
        for i in (0..n).rev() {
            let target = if i == 0 { 0 } else { self.next_int(i as i32 + 1) as usize };
            list.swap(target, i);
        }
        list.truncate(k);
        list
    }
}
