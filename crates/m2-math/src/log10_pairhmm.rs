//! `Log10PairHMM`: `--pair-hmm-implementation EXACT` (exact log10 sums) and `ORIGINAL` (sums through the Jacobian
//! log table, accurate to 1e-4). GATK describes both as slow reference implementations.
//!
//! `PairHMM.computeLog10Likelihoods` always passes `recacheReadValues = true`, so `hapStartIndex` is 0 and nothing
//! is reused between haplotypes. What does persist in Java between calls (the matrices and
//! `previousHaplotypeBases`) never reaches a result: row 0 of the deletion matrix is rewritten whenever the
//! haplotype length changes, the match and insertion rows 0 and all columns 0 keep the minus infinity they get
//! in `initialize`, and every other cell is written before it is read. Each pair is therefore a pure function of
//! its arguments, which is what this module computes.
//!
//! Unlike the logless kernel this one calls `Math.log10` and `Math.pow` for every cell (EXACT) or builds its table
//! from them (ORIGINAL), so the results depend on the JVM's own implementations of these functions. They are
//! injected by the binary ([`set_jvm_math`]); without that the platform's `libm` is used and results can differ
//! from GATK in the last bits.

use crate::mathutils;
use crate::pairhmm::{DELETION_TO_DELETION, INDEL_TO_MATCH, INSERTION_TO_INSERTION, MATCH_TO_DELETION, MATCH_TO_INSERTION, MATCH_TO_MATCH};
use std::sync::OnceLock;

/// `Math.log10`, `Math.pow` and `Math.log1p` as the JVM computes them.
#[derive(Clone, Copy)]
pub struct JvmMath {
    pub log10: fn(f64) -> f64,
    pub pow: fn(f64, f64) -> f64,
    pub log1p: fn(f64) -> f64,
}

static JVM: OnceLock<JvmMath> = OnceLock::new();

/// Installs the JVM-identical functions. Must be called before the first likelihood is computed; later calls
/// are ignored.
pub fn set_jvm_math(m: JvmMath) {
    let _ = JVM.set(m);
}

fn jvm() -> JvmMath {
    *JVM.get_or_init(|| JvmMath { log10: f64::log10, pow: f64::powf, log1p: f64::ln_1p })
}

const MAX_TOLERANCE: f64 = 8.0;
const TABLE_STEP: f64 = 0.0001;
const INV_STEP: f64 = 1.0 / TABLE_STEP;
/// `QualityUtils.MAX_QUAL`
const MAX_QUAL: usize = 254;
/// `1.0 / Math.log(10)`
const INV_LN10: f64 = 1.0 / 2.302585092994046;
/// `Math.log10(3.0)`
const LOG10_3: f64 = 0.47712125471966244;

struct Tables {
    /// `MathUtils.JacobianLogTable.cache`
    jacobian: Vec<f64>,
    /// `PairHMMModel.matchToMatchLog10`
    match_to_match_log10: Vec<f64>,
}

static TABLES: OnceLock<Tables> = OnceLock::new();

fn tables() -> &'static Tables {
    TABLES.get_or_init(|| {
        let m = jvm();
        let n = (MAX_TOLERANCE / TABLE_STEP) as i32 + 1;
        let jacobian: Vec<f64> = (0..n).map(|k| (m.log10)(1.0 + (m.pow)(10.0, -(k as f64) * TABLE_STEP))).collect();
        let mut match_to_match_log10 = vec![0.0; ((MAX_QUAL + 1) * (MAX_QUAL + 2)) >> 1];
        let mut offset = 0usize;
        for i in 0..=MAX_QUAL {
            for j in 0..=i {
                let log10_sum = approximate2(&jacobian, -0.1 * i as f64, -0.1 * j as f64);
                match_to_match_log10[offset + j] = (m.log1p)(-(1.0f64.min((m.pow)(10.0, log10_sum)))) * INV_LN10;
            }
            offset += i + 1;
        }
        Tables { jacobian, match_to_match_log10 }
    })
}

/// `MathUtils.fastRound` + `JacobianLogTable.get`
#[inline]
fn jacobian_get(jacobian: &[f64], difference: f64) -> f64 {
    let d = difference * INV_STEP;
    let index = if d > 0.0 { (d + 0.5) as i32 } else { (d - 0.5) as i32 };
    jacobian[index as usize]
}

/// `MathUtils.approximateLog10SumLog10(double a, double b)`
fn approximate2(jacobian: &[f64], a: f64, b: f64) -> f64 {
    let (a, b) = if a > b { (b, a) } else { (a, b) };
    if a == f64::NEG_INFINITY {
        return b;
    }
    let diff = b - a;
    b + if diff < MAX_TOLERANCE { jacobian_get(jacobian, diff) } else { 0.0 }
}

/// `MathUtils.maxElementIndex`: the first index of the largest element
#[inline]
fn max_element_index(v: &[f64]) -> usize {
    let mut max_i = 0;
    for i in 1..v.len() {
        if v[i] > v[max_i] {
            max_i = i;
        }
    }
    max_i
}

/// `Log10PairHMM.myLog10SumLog10`: `MathUtils.log10SumLog10(double[])` or `approximateLog10SumLog10(double[])`
#[inline]
fn sum(exact: bool, t: &Tables, m: &JvmMath, v: &[f64]) -> f64 {
    let max_i = max_element_index(v);
    if exact {
        let max_value = v[max_i];
        if max_value == f64::NEG_INFINITY {
            return max_value;
        }
        let mut s = 1.0;
        for (i, &cur) in v.iter().enumerate() {
            if i == max_i || cur == f64::NEG_INFINITY {
                continue;
            }
            s += (m.pow)(10.0, cur - max_value);
        }
        assert!(!s.is_nan() && s != f64::INFINITY, "log10 p: Values must be non-infinite and non-NAN");
        max_value + if s != 1.0 { (m.log10)(s) } else { 0.0 }
    } else {
        let mut approx_sum = v[max_i];
        for (i, &cur) in v.iter().enumerate() {
            if i == max_i || cur == f64::NEG_INFINITY {
                continue;
            }
            let diff = approx_sum - cur;
            approx_sum += if diff < MAX_TOLERANCE { jacobian_get(&t.jacobian, diff) } else { 0.0 };
        }
        approx_sum
    }
}

/// `PairHMMModel.matchToMatchProbLog10(insQual, delQual)` for qualities below 128
#[inline]
fn match_to_match_prob_log10(t: &Tables, ins_qual: u8, del_qual: u8) -> f64 {
    let (min_qual, max_qual) = if ins_qual <= del_qual { (ins_qual as usize, del_qual as usize) } else { (del_qual as usize, ins_qual as usize) };
    t.match_to_match_log10[((max_qual * (max_qual + 1)) >> 1) + min_qual]
}

/// Reusable matrices of [`log10_pair_hmm`].
#[derive(Default)]
pub struct Log10Scratch {
    m: Vec<f64>,
    x: Vec<f64>,
    y: Vec<f64>,
}

/// `Log10PairHMM.subComputeReadLikelihoodGivenHaplotypeLog10` for one read and one haplotype. Qualities must be
/// below 128 (Java throws on a negative byte).
pub fn log10_pair_hmm(exact: bool, hap: &[u8], read_bases: &[u8], read_quals: &[u8], ins_gop: &[u8], del_gop: &[u8], gcp: &[u8], scratch: &mut Log10Scratch) -> f64 {
    let (t, m) = (tables(), jvm());
    let (rows, cols) = (read_bases.len() + 1, hap.len() + 1);
    // rolling rows: previous and current of the match (M), insertion (X) and deletion (Y) matrices
    for v in [&mut scratch.m, &mut scratch.x, &mut scratch.y] {
        v.clear();
        v.resize(2 * cols, f64::NEG_INFINITY);
    }
    // initializeMatrixValues: free deletions in the beginning
    let initial_value = (m.log10)(1.0 / hap.len() as f64);
    for j in 0..cols {
        scratch.y[j] = initial_value;
    }
    let (mut prev, mut cur) = (0usize, cols);
    for i in 1..rows {
        let (x, qual) = (read_bases[i - 1], read_quals[i - 1]);
        // qualToTransProbsLog10 of this read position
        let mut tr = [0.0f64; 6];
        tr[MATCH_TO_MATCH] = match_to_match_prob_log10(t, ins_gop[i - 1], del_gop[i - 1]);
        tr[MATCH_TO_INSERTION] = ins_gop[i - 1] as f64 * -0.1;
        tr[MATCH_TO_DELETION] = del_gop[i - 1] as f64 * -0.1;
        tr[INDEL_TO_MATCH] = mathutils::qual_to_prob_log10(gcp[i - 1]);
        tr[INSERTION_TO_INSERTION] = gcp[i - 1] as f64 * -0.1;
        tr[DELETION_TO_DELETION] = gcp[i - 1] as f64 * -0.1;
        // initializeLog10Priors
        let prior_match = mathutils::qual_to_prob_log10(qual);
        let prior_mismatch = qual as f64 * -0.1 - LOG10_3;
        // column 0 is never written: minus infinity in all three matrices
        scratch.m[cur] = f64::NEG_INFINITY;
        scratch.x[cur] = f64::NEG_INFINITY;
        scratch.y[cur] = f64::NEG_INFINITY;
        for j in 1..cols {
            let y = hap[j - 1];
            let prior = if x == y || x == b'N' || y == b'N' { prior_match } else { prior_mismatch };
            // updateCell
            let mm = prior + sum(exact, t, &m, &[scratch.m[prev + j - 1] + tr[MATCH_TO_MATCH], scratch.x[prev + j - 1] + tr[INDEL_TO_MATCH], scratch.y[prev + j - 1] + tr[INDEL_TO_MATCH]]);
            let xx = sum(exact, t, &m, &[scratch.m[prev + j] + tr[MATCH_TO_INSERTION], scratch.x[prev + j] + tr[INSERTION_TO_INSERTION]]);
            scratch.m[cur + j] = mm;
            scratch.x[cur + j] = xx;
            scratch.y[cur + j] = sum(exact, t, &m, &[scratch.m[cur + j - 1] + tr[MATCH_TO_DELETION], scratch.y[cur + j - 1] + tr[DELETION_TO_DELETION]]);
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    // finalLog10LikelihoodCalculation: the log10 sum of the last row of the match and insertion matrices
    let end = prev;
    if cols < 2 {
        return f64::NEG_INFINITY;
    }
    let mut result = sum(exact, t, &m, &[scratch.m[end + 1], scratch.x[end + 1]]);
    for j in 2..cols {
        result = sum(exact, t, &m, &[result, scratch.m[end + j], scratch.x[end + j]]);
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_and_approximate_agree_to_the_table_accuracy() {
        let hap = b"ACGTACGTTTGACCAGTACCGATAGGCATTACGACGTTACG";
        let read = b"GTTTGACCAGTACGATAGGCATTAC";
        let n = read.len();
        let (q, i, d, g) = (vec![30u8; n], vec![45u8; n], vec![45u8; n], vec![10u8; n]);
        let mut s = Log10Scratch::default();
        let exact = log10_pair_hmm(true, hap, read, &q, &i, &d, &g, &mut s);
        let approx = log10_pair_hmm(false, hap, read, &q, &i, &d, &g, &mut s);
        assert!(exact < 0.0 && approx < 0.0);
        assert!((exact - approx).abs() < 1e-2, "{exact} {approx}");
        // a read equal to a stretch of the haplotype is more likely than one with a mismatch
        let perfect = b"GTTTGACCAGTACCGATAGGCATTA";
        assert!(log10_pair_hmm(true, hap, perfect, &q, &i, &d, &g, &mut s) > exact);
    }
}
