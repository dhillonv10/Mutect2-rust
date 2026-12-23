//! Statistics behind the optional annotations: `MannWhitneyU` (rank-sum tests), `FisherExactTest` with the
//! commons-math3 `HypergeometricDistribution`, `Erf.erfInv` and the Java `HashMap` iteration order of alleles.
//! Ported operation by operation from GATK 4.6.1.0 / commons-math3 so that the formatted values are identical.

use crate::allele::VAllele;
use crate::cmath;
use crate::fastmath as fm;
use m2_math::mathutils;

/// commons-math3 `Erf.erfInv` (constants read from the class file of the GATK jar).
pub fn erf_inv(x: f64) -> f64 {
    let mut w = -fm::log((1.0 - x) * (1.0 + x));
    let p;
    if w < 6.25 {
        w -= 3.125;
        const C: [f64; 23] = [-3.64441206401782E-21, -1.6850591381820166E-19, 1.28584807152564E-18, 1.1157877678025181E-17, -1.333171662854621E-16, 2.0972767875968562E-17,
            6.637638134358324E-15, -4.054566272975207E-14, -8.151934197605472E-14, 2.6335093153082323E-12, -1.2975133253453532E-11, -5.415412054294628E-11, 1.0512122733215323E-9,
            -4.112633980346984E-9, -2.9070369957882005E-8, 4.2347877827932404E-7, -1.3654692000834679E-6, -1.3882523362786469E-5, 1.8673420803405714E-4, -7.40702534166267E-4,
            -0.006033670871430149, 0.24015818242558962, 1.6536545626831027];
        let mut q = C[0];
        for c in &C[1..] { q = c + q * w; }
        p = q;
    } else if w < 16.0 {
        w = w.sqrt() - 3.25;
        const C: [f64; 19] = [2.2137376921775787E-9, 9.075656193888539E-8, -2.7517406297064545E-7, 1.8239629214389228E-8, 1.5027403968909828E-6, -4.013867526981546E-6,
            2.9234449089955446E-6, 1.2475304481671779E-5, -4.7318229009055734E-5, 6.828485145957318E-5, 2.4031110387097894E-5, -3.550375203628475E-4, 9.532893797373805E-4,
            -0.0016882755560235047, 0.002491442096107851, -0.003751208507569241, 0.005370914553590064, 1.0052589676941592, 3.0838856104922208];
        let mut q = C[0];
        for c in &C[1..] { q = c + q * w; }
        p = q;
    } else if !w.is_infinite() {
        w = w.sqrt() - 5.0;
        const C: [f64; 17] = [-2.7109920616438573E-11, -2.555641816996525E-10, 1.5076572693500548E-9, -3.789465440126737E-9, 7.61570120807834E-9, -1.496002662714924E-8,
            2.914795345090108E-8, -6.771199775845234E-8, 2.2900482228026655E-7, -9.9298272942317E-7, 4.526062597223154E-6, -1.968177810553167E-5, 7.599527703001776E-5,
            -2.1503011930044477E-4, -1.3871931833623122E-4, 1.0103004648645344, 4.849906401408584];
        let mut q = C[0];
        for c in &C[1..] { q = c + q * w; }
        p = q;
    } else {
        p = f64::INFINITY;
    }
    p * x
}

/// `new NormalDistribution(0, 1).inverseCumulativeProbability(p)`
pub fn standard_normal_inverse_cdf(p: f64) -> f64 { 0.0 + 1.0 * std::f64::consts::SQRT_2 * erf_inv(2.0 * p - 1.0) }

/// `MannWhitneyU.test(series1, series2, FIRST_DOMINATES).getZ()`; NaN when one of the series is empty.
pub fn mann_whitney_z(series1: &[f64], series2: &[f64]) -> f64 {
    const MINIMUM_NORMAL_N: usize = 10;
    let (n1, n2) = (series1.len(), series2.len());
    if n1 == 0 || n2 == 0 { return f64::NAN; }
    let mut s1 = series1.to_vec();
    let mut s2 = series2.to_vec();
    // calculateRank
    s1.sort_by(|a, b| a.total_cmp(b));
    s2.sort_by(|a, b| a.total_cmp(b));
    let n = n1 + n2;
    let mut value = Vec::with_capacity(n);
    let mut rank: Vec<f32> = Vec::with_capacity(n);
    let mut series: Vec<u8> = Vec::with_capacity(n);
    let (mut i, mut j) = (0, 0);
    while value.len() < n {
        // (Java: `new Rank(x, r, s)` is evaluated after `r++`, so ranks start at 1)
        let r = (value.len() + 1) as f32;
        if i >= n1 { value.push(s2[j]); j += 1; series.push(2); }
        else if j >= n2 { value.push(s1[i]); i += 1; series.push(1); }
        else if s1[i] <= s2[j] { value.push(s1[i]); i += 1; series.push(1); }
        else { value.push(s2[j]); j += 1; series.push(2); }
        rank.push(r);
    }
    let mut num_of_ties: Vec<usize> = Vec::new();
    let mut i = 0;
    while i < n {
        let mut r = rank[i];
        let mut count = 1;
        let mut j = i + 1;
        while j < n && value[j] == value[i] { r += rank[j]; count += 1; j += 1; }
        if count > 1 {
            r /= count as f32;
            for x in rank.iter_mut().skip(i).take(count) { *x = r; }
            num_of_ties.push(count);
        }
        i += count;
    }
    // transformTies
    let mut nties = 0.0f64;
    for &c in &num_of_ties { if c != n { nties += (c as f64).powi(3) - c as f64; } }
    // calculateU1andU2 (float sums)
    let mut r1 = 0f32;
    for k in 0..n { if series[k] == 1 { r1 += rank[k]; } }
    let (n1f, n2f) = (n1 as f64, n2 as f64);
    let u = r1 as f64 - (n1f * (n1f + 1.0)) / 2.0;
    if n1 >= MINIMUM_NORMAL_N || n2 >= MINIMUM_NORMAL_N {
        // calculateZ (int arithmetic for n1 * n2 as in Java)
        let n1n2 = (n1 as i32).wrapping_mul(n2 as i32);
        let m = n1n2 as f64 / 2.0;
        let correction = if nties == 0.0 { 0.0 } else { -0.5 };
        let nsum = (n1 + n2) as i32;
        let sigma = ((n1n2 as f64 / 12.0) * ((nsum + 1) as f64 - nties / (nsum.wrapping_mul(nsum - 1)) as f64)).sqrt();
        (u - m - correction) / sigma
    } else {
        standard_normal_inverse_cdf(permutation_test(&rank, n1, n2, u))
    }
}

/// `MannWhitneyU.permutationTest`: the exact one-sided p-value over all assignments of the ranks to the two series.
fn permutation_test(rank: &[f32], n1: usize, n2: usize, test_stat_u: f64) -> f64 {
    let n = n1 + n2;
    // histogram of round(2 * U) over all C(n, n1) subsets; 2U is integral (ranks are multiples of 0.5 up to float rounding)
    let target = fast_math_round(2.0 * test_stat_u);
    let (mut below, mut equal, mut total) = (0u64, 0u64, 0u64);
    let half = (n1 * (n1 + 1)) as f64 / 2.0;
    // enumerate subsets of size n1 in any order: the histogram does not depend on it. The sum of the ranks of a
    // subset is accumulated as in `MathUtils.sum(newSeries1)` (doubles, in index order).
    let mut idx: Vec<usize> = (0..n1).collect();
    loop {
        let mut s = 0.0f64;
        for &k in &idx { s += rank[k] as f64; }
        let b = fast_math_round(2.0 * (s - half));
        total += 1;
        if b < target { below += 1; } else if b == target { equal += 1; }
        // next combination
        let mut k = n1;
        while k > 0 && idx[k - 1] == k - 1 + n - n1 { k -= 1; }
        if k == 0 { break; }
        idx[k - 1] += 1;
        for t in k..n1 { idx[t] = idx[t - 1] + 1; }
    }
    let _ = n2;
    (equal as f64 / 2.0 + below as f64) / total as f64
}

/// `FastMath.round(double)`: `(long) floor(x + 0.5)`
fn fast_math_round(x: f64) -> i64 { (x + 0.5).floor() as i64 }

/// commons-math3 `HypergeometricDistribution(null, populationSize, numberOfSuccesses, sampleSize).logProbability(x)`
pub fn hypergeometric_log_probability(population_size: i32, number_of_successes: i32, sample_size: i32, x: i32) -> f64 {
    let lo = (sample_size + number_of_successes - population_size).max(0);
    let hi = number_of_successes.min(sample_size);
    if x < lo || x > hi { return f64::NEG_INFINITY; }
    let p = sample_size as f64 / population_size as f64;
    let q = (population_size - sample_size) as f64 / population_size as f64;
    let p1 = cmath::log_binomial_probability(x, number_of_successes, p, q);
    let p2 = cmath::log_binomial_probability(sample_size - x, population_size - number_of_successes, p, q);
    let p3 = cmath::log_binomial_probability(sample_size, population_size, p, q);
    p1 + p2 - p3
}

/// `FisherExactTest.twoSidedPValue`
pub fn fisher_two_sided_p_value(x: [[i32; 2]; 2]) -> f64 {
    const REL_ERR: f64 = 1.0 - 10e-7;
    let m = x[0][0] + x[0][1];
    let n = x[1][0] + x[1][1];
    let k = x[0][0] + x[1][0];
    let lo = 0.max(k - n);
    let hi = k.min(m);
    if hi + 1 - lo <= 1 { return 1.0; }
    let logds: Vec<f64> = (lo..=hi).map(|v| hypergeometric_log_probability(m + n, m, k, v)).collect();
    let threshold = logds[(x[0][0] - lo) as usize] * REL_ERR;
    let log10ds: Vec<f64> = logds.iter().filter(|&&d| d <= threshold).map(|&d| mathutils::log_to_log10(d)).collect();
    mathutils::sum_log10(&log10ds).min(1.0)
}

/// `FisherStrand.pValueForContingencyTable` (the table is scaled down to about 200 observations first)
pub fn fisher_strand_p_value(table: [[i32; 2]; 2]) -> f64 {
    const TARGET_TABLE_SIZE: f64 = 200.0;
    let sum = table[0][0] + table[0][1] + table[1][0] + table[1][1];
    if sum as f64 <= TARGET_TABLE_SIZE * 2.0 { return fisher_two_sided_p_value(table); }
    let norm = sum as f64 / TARGET_TABLE_SIZE;
    let f = |v: i32| (v as f64 / norm) as i32;
    fisher_two_sided_p_value([[f(table[0][0]), f(table[0][1])], [f(table[1][0]), f(table[1][1])]])
}

/// `FisherStrand.makeValueObjectForAnnotation(pValue)` before formatting: `phredScaleErrorRate(max(p, 1e-320))`
pub fn fisher_strand_phred(p_value: f64) -> f64 {
    // QualityUtils.phredScaleLog10ErrorRate(Math.log10(x)) = -10 * log10 with the -0.0 fix
    let v = -10.0 * p_value.max(1e-320).log10();
    if v == 0.0 { 0.0 } else { v }
}

/// `StrandOddsRatio.calculateSOR`
pub fn calculate_sor(table: [[i32; 2]; 2]) -> f64 {
    let t00 = table[0][0] as f64 + 1.0;
    let t01 = table[0][1] as f64 + 1.0;
    let t11 = table[1][1] as f64 + 1.0;
    let t10 = table[1][0] as f64 + 1.0;
    let ratio = (t00 / t01) * (t11 / t10) + (t01 / t00) * (t10 / t11);
    let ref_ratio = t00.min(t01) / t00.max(t01);
    let alt_ratio = t10.min(t11) / t10.max(t11);
    ratio.ln() + ref_ratio.ln() - alt_ratio.ln()
}

/// htsjdk `SimpleAllele.hashCode()`: `Arrays.hashCode(bases) * 31 + Boolean.hashCode(isRef)`
pub fn java_allele_hash(a: &VAllele) -> i32 {
    let mut h: i32 = 1;
    for &b in &a.bases { h = h.wrapping_mul(31).wrapping_add(b as i8 as i32); }
    h.wrapping_mul(31).wrapping_add(if a.is_ref { 1231 } else { 1237 })
}

/// Iteration order of a `java.util.HashMap` whose keys were inserted in the given order (`hashes[i]` =
/// `key.hashCode()`): indices sorted by bucket, insertion order within a bucket. (Buckets keep the relative
/// insertion order through resizes; tree bins need 8 colliding keys in a table of 64 and are not modelled.)
pub fn java_hashmap_order(hashes: &[i32]) -> Vec<usize> {
    let mut cap = 16usize;
    while hashes.len() as f64 > cap as f64 * 0.75 { cap *= 2; }
    let mut idx: Vec<usize> = (0..hashes.len()).collect();
    let bucket = |h: i32| { let h = h as u32; ((h ^ (h >> 16)) as usize) & (cap - 1) };
    idx.sort_by_key(|&i| bucket(hashes[i]));
    idx
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hashmap_order_of_alleles() {
        // "G" ref: (31 + 71) * 31 + 1231 = 4393 -> bucket 9; "T" alt: (31 + 84) * 31 + 1237 = 4802 -> bucket 2
        let a = [VAllele::reference(b"G"), VAllele::alt(b"T")];
        let h: Vec<i32> = a.iter().map(java_allele_hash).collect();
        assert_eq!(h, vec![4393, 4802]);
        assert_eq!(java_hashmap_order(&h), vec![1, 0]);
    }
}
