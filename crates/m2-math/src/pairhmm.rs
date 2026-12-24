//! PairHMM: ports of `utils/pairhmm/PairHMMModel.java`, `PairHMM.java` (numerics of the per-read /
//! per-haplotype driver), `N2MemoryPairHMM.java` and `LoglessPairHMM.java`, plus an emulation of the
//! Intel GKL native kernel (`VectorLoglessPairHMM`, Mutect2's default `FASTEST_AVAILABLE`).
//!
//! What is here:
//! * [`LoglessPairHMM`] - literal port of the Java double-precision `LoglessPairHMM` (full matrices). Test oracle.
//! * [`reference_log10`] - simple scalar model of each implementation, including what the GKL library
//!   computes: single precision first, double precision only when the float result is below
//!   `MIN_ACCEPTED = 1e-28f`.
//! * [`PairHMM`] - the production engine. It evaluates many (read, haplotype) pairs at once, one pair per
//!   SIMD lane ("inter-task" vectorisation), in any flavour ([`PairHmmImplementation`]). Every lane
//!   performs exactly the scalar sequence of IEEE operations of the flavour it reproduces (fused
//!   multiply-adds only where the GKL AVX-512 binary has them, no re-association), so results are
//!   bit-identical to the scalar oracles above on every instruction set.
//!
//! Model recap (identical in Java and GKL). With `i` indexing read bases (rows) and `j` haplotype bases:
//! ```text
//! M[i][j] = prior[i][j] * (M[i-1][j-1]*tMM[i] + I[i-1][j-1]*tIM[i] + D[i-1][j-1]*tIM[i])
//! I[i][j] = M[i-1][j]*tMI[i] + I[i-1][j]*tII[i]
//! D[i][j] = M[i][j-1]*tMD[i] + D[i][j-1]*tDD[i]
//! D[0][j] = INITIAL_CONDITION / hapLen,   result = log10(sum_j M[R][j] + I[R][j]) - log10(INITIAL_CONDITION)
//! ```

use crate::mathutils::{self, MAX_QUAL, approximate_log10_sum_log10_2, qual_to_error_prob, qual_to_prob};
use std::sync::OnceLock;

// ================================================================================================
// PairHMMModel
// ================================================================================================

/// `PairHMMModel.TRANS_PROB_ARRAY_LENGTH`
pub const TRANS_PROB_ARRAY_LENGTH: usize = 6;
/// Positions in the transition probability array (`PairHMMModel.matchToMatch` ...).
pub const MATCH_TO_MATCH: usize = 0;
pub const INDEL_TO_MATCH: usize = 1;
pub const MATCH_TO_INSERTION: usize = 2;
pub const INSERTION_TO_INSERTION: usize = 3;
pub const MATCH_TO_DELETION: usize = 4;
pub const DELETION_TO_DELETION: usize = 5;

const LN10: f64 = mathutils::LOG_10;
const INV_LN10: f64 = 1.0 / LN10;

struct MatchToMatchTables {
    prob: Vec<f64>,
    log10: Vec<f64>,
}

static MATCH_TO_MATCH_TABLES: OnceLock<MatchToMatchTables> = OnceLock::new();

/// `PairHMMModel.matchToMatchProb[]` / `matchToMatchLog10[]` static tables.
fn match_to_match_tables() -> &'static MatchToMatchTables {
    MATCH_TO_MATCH_TABLES.get_or_init(|| {
        let n = ((MAX_QUAL + 1) * (MAX_QUAL + 2)) >> 1;
        let mut prob = vec![0.0; n];
        let mut log10 = vec![0.0; n];
        let mut offset = 0usize;
        for i in 0..=MAX_QUAL {
            for j in 0..=i {
                let log10_sum = approximate_log10_sum_log10_2(-0.1 * i as f64, -0.1 * j as f64);
                log10[offset + j] = (-(1.0f64.min(10f64.powf(log10_sum)))).ln_1p() * INV_LN10;
                prob[offset + j] = 10f64.powf(log10[offset + j]);
            }
            offset += i + 1;
        }
        MatchToMatchTables { prob, log10 }
    })
}

/// `PairHMMModel.matchToMatchProb(int insQual, int delQual)`: 1 - P(ins) - P(del), table driven for
/// qualities up to 254.
pub fn match_to_match_prob(ins_qual: i32, del_qual: i32) -> f64 {
    let (min_qual, max_qual) = if ins_qual <= del_qual { (ins_qual, del_qual) } else { (del_qual, ins_qual) };
    debug_assert!(min_qual >= 0, "quality cannot be negative: {min_qual} and {max_qual}");
    if (MAX_QUAL as i32) < max_qual {
        1.0 - 10f64.powf(approximate_log10_sum_log10_2(-0.1 * min_qual as f64, -0.1 * max_qual as f64))
    } else {
        match_to_match_tables().prob[(((max_qual * (max_qual + 1)) >> 1) + min_qual) as usize]
    }
}

/// `PairHMMModel.matchToMatchProbLog10(int insQual, int delQual)`
pub fn match_to_match_prob_log10(ins_qual: i32, del_qual: i32) -> f64 {
    let (min_qual, max_qual) = if ins_qual <= del_qual { (ins_qual, del_qual) } else { (del_qual, ins_qual) };
    if (MAX_QUAL as i32) < max_qual {
        (-(1.0f64.min(10f64.powf(approximate_log10_sum_log10_2(-0.1 * min_qual as f64, -0.1 * max_qual as f64))))).ln_1p() * INV_LN10
    } else {
        match_to_match_tables().log10[(((max_qual * (max_qual + 1)) >> 1) + min_qual) as usize]
    }
}

/// `PairHMMModel.qualToTransProbs(dest, insQual, delQual, gcp)`: linear-space transition probabilities
/// in the order [`MATCH_TO_MATCH`] .. [`DELETION_TO_DELETION`]. Qualities must be < 128 (Java bytes >= 0).
pub fn qual_to_trans_probs(ins_qual: u8, del_qual: u8, gcp: u8) -> [f64; TRANS_PROB_ARRAY_LENGTH] {
    let mut dest = [0.0; TRANS_PROB_ARRAY_LENGTH];
    dest[MATCH_TO_MATCH] = match_to_match_prob(ins_qual as i32, del_qual as i32);
    dest[MATCH_TO_INSERTION] = qual_to_error_prob(ins_qual);
    dest[MATCH_TO_DELETION] = qual_to_error_prob(del_qual);
    dest[INDEL_TO_MATCH] = qual_to_prob(gcp);
    dest[INSERTION_TO_INSERTION] = qual_to_error_prob(gcp);
    dest[DELETION_TO_DELETION] = dest[INSERTION_TO_INSERTION];
    dest
}

/// `PairHMMModel.qualToTransProbsLog10(dest, insQual, delQual, gcp)`
pub fn qual_to_trans_probs_log10(ins_qual: u8, del_qual: u8, gcp: u8) -> [f64; TRANS_PROB_ARRAY_LENGTH] {
    let mut dest = [0.0; TRANS_PROB_ARRAY_LENGTH];
    dest[MATCH_TO_MATCH] = match_to_match_prob_log10(ins_qual as i32, del_qual as i32);
    dest[MATCH_TO_INSERTION] = mathutils::qual_to_error_prob_log10(ins_qual as f64);
    dest[MATCH_TO_DELETION] = mathutils::qual_to_error_prob_log10(del_qual as f64);
    dest[INDEL_TO_MATCH] = mathutils::qual_to_prob_log10(gcp);
    dest[INSERTION_TO_INSERTION] = mathutils::qual_to_error_prob_log10(gcp as f64);
    dest[DELETION_TO_DELETION] = mathutils::qual_to_error_prob_log10(gcp as f64);
    dest
}

/// `PairHMM.findFirstPositionWhereHaplotypesDiffer`
pub fn find_first_position_where_haplotypes_differ(haplotype1: &[u8], haplotype2: &[u8]) -> usize {
    let n = haplotype1.len().min(haplotype2.len());
    for i in 0..n {
        if haplotype1[i] != haplotype2[i] {
            return i;
        }
    }
    n
}

/// `PairHMM.BASE_QUALITY_SCORE_THRESHOLD`: base quals less than this are squashed down to the minimum
/// usable quality by `PairHMMLikelihoodCalculationEngine` before the HMM is run.
pub const BASE_QUALITY_SCORE_THRESHOLD: u8 = 18;

/// `LoglessPairHMM.INITIAL_CONDITION = 2^1020`
pub const INITIAL_CONDITION: f64 = f64::from_bits(0x7FB0_0000_0000_0000);
/// `LoglessPairHMM.TRISTATE_CORRECTION`
pub const TRISTATE_CORRECTION: f64 = 3.0;

/// `LoglessPairHMM.INITIAL_CONDITION_LOG10 = Math.log10(2^1020)`
#[inline]
pub fn initial_condition_log10() -> f64 {
    INITIAL_CONDITION.log10()
}

// ================================================================================================
// Literal port of the Java LoglessPairHMM (oracle)
// ================================================================================================

/// Literal port of `LoglessPairHMM` (+ `N2MemoryPairHMM` storage and the `PairHMM` per-pair driver).
///
/// `PairHMM.computeLog10Likelihoods` always passes `recacheReadValues = true`, so `hapStartIndex` is always
/// 0 and the "previous haplotype" caching never changes a result; that optimisation is therefore not ported
/// and every call is a pure function of its arguments.
pub struct LoglessPairHMM {
    max_read_length: usize,
    max_haplotype_length: usize,
    transition: Vec<[f64; TRANS_PROB_ARRAY_LENGTH]>,
    prior: Vec<f64>,
    match_matrix: Vec<f64>,
    insertion_matrix: Vec<f64>,
    deletion_matrix: Vec<f64>,
    stride: usize,
    /// `PairHMM.doNotUseTristateCorrection` (false in Mutect2)
    pub do_not_use_tristate_correction: bool,
}

impl Default for LoglessPairHMM {
    fn default() -> Self {
        Self::new()
    }
}

impl LoglessPairHMM {
    pub fn new() -> Self {
        LoglessPairHMM {
            max_read_length: 0,
            max_haplotype_length: 0,
            transition: Vec::new(),
            prior: Vec::new(),
            match_matrix: Vec::new(),
            insertion_matrix: Vec::new(),
            deletion_matrix: Vec::new(),
            stride: 0,
            do_not_use_tristate_correction: false,
        }
    }

    /// `N2MemoryPairHMM.initialize(readMaxLength, haplotypeMaxLength)`
    pub fn initialize(&mut self, read_max_length: usize, haplotype_max_length: usize) {
        self.max_read_length = read_max_length;
        self.max_haplotype_length = haplotype_max_length;
        let rows = read_max_length + 1;
        self.stride = haplotype_max_length + 1;
        let n = rows * self.stride;
        self.match_matrix = vec![0.0; n];
        self.insertion_matrix = vec![0.0; n];
        self.deletion_matrix = vec![0.0; n];
        self.prior = vec![0.0; n];
        self.transition = vec![[0.0; TRANS_PROB_ARRAY_LENGTH]; rows];
    }

    /// `PairHMM.computeReadLikelihoodGivenHaplotypeLog10` + `LoglessPairHMM.subComputeReadLikelihoodGivenHaplotypeLog10`
    /// with `recacheReadValues = true`. Re-initialises itself if the inputs exceed the current capacity
    /// (as `PairHMM.computeLog10Likelihoods` does).
    pub fn compute_read_likelihood_given_haplotype_log10(
        &mut self,
        haplotype_bases: &[u8],
        read_bases: &[u8],
        read_quals: &[u8],
        insertion_gop: &[u8],
        deletion_gop: &[u8],
        overall_gcp: &[u8],
    ) -> f64 {
        debug_assert_eq!(read_quals.len(), read_bases.len());
        debug_assert_eq!(insertion_gop.len(), read_bases.len());
        debug_assert_eq!(deletion_gop.len(), read_bases.len());
        debug_assert_eq!(overall_gcp.len(), read_bases.len());
        if read_bases.len() > self.max_read_length || haplotype_bases.len() > self.max_haplotype_length || self.stride == 0 {
            self.initialize(read_bases.len().max(self.max_read_length), haplotype_bases.len().max(self.max_haplotype_length));
        }
        let padded_read_length = read_bases.len() + 1;
        let padded_haplotype_length = haplotype_bases.len() + 1;
        let s = self.stride;

        // row 0 of the deletion matrix (Java only rewrites it when the haplotype length changes; the value
        // written is the same)
        let initial_value = INITIAL_CONDITION / haplotype_bases.len() as f64;
        for j in 0..padded_haplotype_length {
            self.deletion_matrix[j] = initial_value;
        }
        // initializeProbabilities
        for i in 0..read_bases.len() {
            self.transition[i + 1] = qual_to_trans_probs(insertion_gop[i], deletion_gop[i], overall_gcp[i]);
        }
        // initializePriors
        for i in 0..read_bases.len() {
            let x = read_bases[i];
            let qual = read_quals[i];
            for j in 0..haplotype_bases.len() {
                let y = haplotype_bases[j];
                self.prior[(i + 1) * s + j + 1] = if x == y || x == b'N' || y == b'N' {
                    qual_to_prob(qual)
                } else {
                    qual_to_error_prob(qual) / if self.do_not_use_tristate_correction { 1.0 } else { TRISTATE_CORRECTION }
                };
            }
        }
        for i in 1..padded_read_length {
            let t = self.transition[i];
            for j in 1..padded_haplotype_length {
                let c = i * s + j;
                let up = c - s;
                let diag = up - 1;
                self.match_matrix[c] = self.prior[c]
                    * (self.match_matrix[diag] * t[MATCH_TO_MATCH]
                        + self.insertion_matrix[diag] * t[INDEL_TO_MATCH]
                        + self.deletion_matrix[diag] * t[INDEL_TO_MATCH]);
                self.insertion_matrix[c] = self.match_matrix[up] * t[MATCH_TO_INSERTION] + self.insertion_matrix[up] * t[INSERTION_TO_INSERTION];
                self.deletion_matrix[c] = self.match_matrix[c - 1] * t[MATCH_TO_DELETION] + self.deletion_matrix[c - 1] * t[DELETION_TO_DELETION];
            }
        }
        let end_i = padded_read_length - 1;
        let mut final_sum_probabilities = 0.0;
        for j in 1..padded_haplotype_length {
            final_sum_probabilities += self.match_matrix[end_i * s + j] + self.insertion_matrix[end_i * s + j];
        }
        final_sum_probabilities.log10() - initial_condition_log10()
    }
}

// ================================================================================================
// Floating point abstraction and probability tables
// ================================================================================================

/// The two precisions the kernels are instantiated for.
pub trait Real:
    Copy
    + Default
    + PartialOrd
    + std::fmt::Debug
    + std::ops::Add<Output = Self>
    + std::ops::Sub<Output = Self>
    + std::ops::Mul<Output = Self>
    + std::ops::Div<Output = Self>
    + Send
    + Sync
    + 'static
{
    /// Unsigned integer of the same width (keeps SIMD lanes uniform).
    type Int: Copy + Default + PartialEq + PartialOrd + Send + Sync + std::fmt::Debug + 'static;
    const ZERO: Self;
    const ONE: Self;
    const THREE: Self;
    const MIN_POSITIVE: Self;
    fn int(v: usize) -> Self::Int;
    /// Fused multiply-add `a * b + c`.
    fn fma(a: Self, b: Self, c: Self) -> Self;
}

impl Real for f32 {
    type Int = u32;
    const ZERO: Self = 0.0;
    const ONE: Self = 1.0;
    const THREE: Self = 3.0;
    const MIN_POSITIVE: Self = f32::MIN_POSITIVE;
    #[inline(always)]
    fn int(v: usize) -> u32 {
        v as u32
    }
    #[inline(always)]
    fn fma(a: Self, b: Self, c: Self) -> Self {
        a.mul_add(b, c)
    }
}

impl Real for f64 {
    type Int = u64;
    const ZERO: Self = 0.0;
    const ONE: Self = 1.0;
    const THREE: Self = 3.0;
    const MIN_POSITIVE: Self = f64::MIN_POSITIVE;
    #[inline(always)]
    fn int(v: usize) -> u64 {
        v as u64
    }
    #[inline(always)]
    fn fma(a: Self, b: Self, c: Self) -> Self {
        a.mul_add(b, c)
    }
}

/// Probability tables of one HMM flavour: phred -> error probability for qualities 0..=127 and the
/// match-to-match transition table (triangular, indexed `max*(max+1)/2 + min`).
pub struct ProbTables<T> {
    pub ph2pr: Vec<T>,
    pub mm: Vec<T>,
}

/// Tables of the Java implementation: `QualityUtils.qualToErrorProbCache` (JVM values) and
/// `PairHMMModel.matchToMatchProb`.
fn java_tables() -> &'static ProbTables<f64> {
    static T: OnceLock<ProbTables<f64>> = OnceLock::new();
    T.get_or_init(|| {
        let ph2pr: Vec<f64> = (0..128u8).map(qual_to_error_prob).collect();
        let n = (128 * 129) >> 1;
        let mm = match_to_match_tables().prob[..n].to_vec();
        ProbTables { ph2pr, mm }
    })
}

/// `INV_LN10` as hard-coded in GKL's `pairhmm_common.h`-era sources: a 6-digit literal, not `1/ln(10)`.
/// (Recovered from the library's results: `matchToMatchProb` is `(1 - Pi - Pd)^(0.434294 * ln 10)`.)
const GKL_INV_LN10: f64 = 0.434294;

/// GKL `Context<double>` tables: `ph2pr[x] = pow(10.0, -((double)x) / 10.0)` and
/// `ContextBase<double>::initializeMatchToMatchProb()`.
fn gkl_tables_f64() -> &'static ProbTables<f64> {
    static T: OnceLock<ProbTables<f64>> = OnceLock::new();
    T.get_or_init(|| {
        let ph2pr: Vec<f64> = (0..128).map(|x| 10f64.powf(-(x as f64) / 10.0)).collect();
        let jac = mathutils::jacobian_log_table();
        let mut mm = vec![0.0; (128 * 129) >> 1];
        let mut offset = 0usize;
        for i in 0..128usize {
            for j in 0..=i {
                // approximateLog10SumLog10(-0.1*i, -0.1*j) in double precision
                let (small, big) = (-0.1 * i as f64, -0.1 * j as f64);
                let diff = big - small;
                let log10_sum = if diff >= 8.0 { big } else { big + jac[mathutils::fast_round(diff * (1.0 / 0.0001)) as usize] };
                let match_to_match_log10 = (-(1.0f64.min(10f64.powf(log10_sum)))).ln_1p() * GKL_INV_LN10;
                mm[offset + j] = 10f64.powf(match_to_match_log10);
            }
            offset += i + 1;
        }
        ProbTables { ph2pr, mm }
    })
}

/// GKL `Context<float>` tables: `ph2pr[x] = powf(10.f, -((float)x) / 10.f)`; the Jacobian table and the
/// log10-sum are evaluated in single precision (`-0.1f * q`), the rest of `initializeMatchToMatchProb()`
/// in double, and the result is narrowed to float.
fn gkl_tables_f32() -> &'static ProbTables<f32> {
    static T: OnceLock<ProbTables<f32>> = OnceLock::new();
    T.get_or_init(|| {
        let ph2pr: Vec<f32> = (0..128).map(|x| 10f32.powf(-(x as f32) / 10.0f32)).collect();
        let jac = mathutils::jacobian_log_table();
        let mut mm = vec![0.0f32; (128 * 129) >> 1];
        let mut offset = 0usize;
        for i in 0..128usize {
            for j in 0..=i {
                let (small, big) = (-0.1f32 * i as f32, -0.1f32 * j as f32);
                let diff = big - small;
                let log10_sum: f32 = if diff >= 8.0 {
                    big
                } else {
                    let d = (diff as f64 * (1.0 / 0.0001)) as f32;
                    let ind = if d > 0.0 { (d + 0.5f32) as i32 } else { (d - 0.5f32) as i32 };
                    big + jac[ind as usize] as f32
                };
                let match_to_match_log10 = (-(1.0f64.min(10f64.powf(log10_sum as f64)))).ln_1p() * GKL_INV_LN10;
                mm[offset + j] = 10f64.powf(match_to_match_log10) as f32;
            }
            offset += i + 1;
        }
        ProbTables { ph2pr, mm }
    })
}

/// Per-row probabilities of one read: `[tMM, tGapM, tMX, tXX, tMY, tYY, priorMatch, priorMismatch]`.
type RowProbs<T> = [T; 8];
const P_MM: usize = 0;
const P_GAPM: usize = 1;
const P_MX: usize = 2;
const P_XX: usize = 3;
const P_MY: usize = 4;
const P_YY: usize = 5;
const P_MATCH: usize = 6;
const P_MISMATCH: usize = 7;

#[inline]
fn row_probs<T: Real>(t: &ProbTables<T>, qual: u8, ins: u8, del: u8, gcp: u8) -> RowProbs<T> {
    // GKL masks every quality with 127; Java indexes its tables with the (non-negative) byte.
    let q = (qual & 127) as usize;
    let i = (ins & 127) as usize;
    let d = (del & 127) as usize;
    let c = (gcp & 127) as usize;
    let (lo, hi) = if i <= d { (i, d) } else { (d, i) };
    let distm = t.ph2pr[q];
    [
        t.mm[((hi * (hi + 1)) >> 1) + lo], // matchToMatch
        T::ONE - t.ph2pr[c],               // indelToMatch
        t.ph2pr[i],                        // matchToInsertion
        t.ph2pr[c],                        // insertionToInsertion
        t.ph2pr[d],                        // matchToDeletion
        t.ph2pr[c],                        // deletionToDeletion
        T::ONE - distm,                    // prior, bases match (or either is N)
        distm / T::THREE,                  // prior, mismatch (tristate correction)
    ]
}

fn read_row_probs<T: Real>(t: &ProbTables<T>, quals: &[u8], ins: &[u8], del: &[u8], gcp: &[u8], out: &mut Vec<RowProbs<T>>) {
    out.extend((0..quals.len()).map(|i| row_probs(t, quals[i], ins[i], del[i], gcp[i])));
}

/// Numerical recipe of one kernel flavour.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
struct Recipe {
    /// `a*b + c*d` evaluated as `fma(c, d, a*b)` (GKL AVX-512 build) instead of two rounded products.
    fma: bool,
    /// Final reduction `(sum_j M) + (sum_j I)` (GKL) instead of `sum_j (M + I)` (Java).
    separate_sums: bool,
    /// Flush-to-zero of subnormal results of every operation (GKL sets MXCSR.FTZ around its kernels).
    flush: bool,
}

const JAVA_RECIPE: Recipe = Recipe { fma: false, separate_sums: false, flush: false };

#[inline(always)]
fn flush_to_zero<T: Real>(on: bool, v: T) -> T {
    // what the hardware does for a tiny result when MXCSR.FTZ is set (all values here are >= 0)
    if on && v < T::MIN_POSITIVE { T::ZERO } else { v }
}

/// `a * b + c`: one fused operation, or a rounded product followed by a rounded sum.
#[inline(always)]
fn mul_add<T: Real>(recipe: Recipe, a: T, b: T, c: T) -> T {
    if recipe.fma { flush_to_zero(recipe.flush, T::fma(a, b, c)) } else { flush_to_zero(recipe.flush, flush_to_zero(recipe.flush, a * b) + c) }
}

/// Scalar forward algorithm on rolling rows; the oracle for the SIMD kernel.
fn scalar_full_prob<T: Real>(hap: &[u8], read: &[u8], probs: &[RowProbs<T>], initial: T, recipe: Recipe) -> T {
    let cols = hap.len();
    let mut m = vec![T::ZERO; cols + 1];
    let mut x = vec![T::ZERO; cols + 1];
    let mut y = vec![initial; cols + 1];
    let fl = |v: T| flush_to_zero(recipe.flush, v);
    for (r, p) in probs.iter().enumerate() {
        let rb = read[r];
        let mut m_diag = m[0];
        let mut x_diag = x[0];
        let mut y_diag = y[0];
        m[0] = T::ZERO;
        x[0] = T::ZERO;
        y[0] = T::ZERO;
        for j in 1..=cols {
            let hb = hap[j - 1];
            let prior = if rb == hb || rb == b'N' || hb == b'N' { p[P_MATCH] } else { p[P_MISMATCH] };
            let (mu, xu, yu) = (m[j], x[j], y[j]);
            // M = prior * ((Mdiag*tMM + Xdiag*tGapM) + Ydiag*tGapM)
            let t1 = mul_add(recipe, x_diag, p[P_GAPM], fl(m_diag * p[P_MM]));
            let t2 = mul_add(recipe, y_diag, p[P_GAPM], t1);
            let mn = fl(prior * t2);
            // X = Mup*tMX + Xup*tXX ; Y = Mleft*tMY + Yleft*tYY
            let xn = mul_add(recipe, xu, p[P_XX], fl(mu * p[P_MX]));
            let yn = mul_add(recipe, y[j - 1], p[P_YY], fl(m[j - 1] * p[P_MY]));
            m[j] = mn;
            x[j] = xn;
            y[j] = yn;
            m_diag = mu;
            x_diag = xu;
            y_diag = yu;
        }
    }
    if recipe.separate_sums {
        let mut sm = T::ZERO;
        let mut sx = T::ZERO;
        for j in 1..=cols {
            sm = sm + m[j];
            sx = sx + x[j];
        }
        sm + sx
    } else {
        let mut s = T::ZERO;
        for j in 1..=cols {
            s = s + (m[j] + x[j]);
        }
        s
    }
}

/// GKL `Context<float>::INITIAL_CONSTANT = ldexpf(1.f, 120.f)`
pub const GKL_INITIAL_CONSTANT_F32: f32 = f32::from_bits(0x7B80_0000);
/// GKL `MIN_ACCEPTED`: float results below this are recomputed in double precision.
pub const GKL_MIN_ACCEPTED: f32 = 1e-28;

#[inline]
fn gkl_finish_f32(result: f32) -> f64 {
    // (double)(log10f(result) - log10f(INITIAL_CONSTANT)), a single precision subtraction
    (result.log10() - GKL_INITIAL_CONSTANT_F32.log10()) as f64
}

#[inline]
fn finish_f64(result: f64) -> f64 {
    result.log10() - initial_condition_log10()
}

/// Which PairHMM implementation of GATK to reproduce.
#[derive(Clone, Copy, PartialEq, Eq, Debug, Hash)]
pub enum PairHmmImplementation {
    /// Java `LoglessPairHMM` (`--pair-hmm-implementation LOGLESS_CACHING`): double precision throughout.
    Logless,
    /// Intel GKL native library as it runs on AVX-512 hardware (`AVX_LOGLESS_CACHING[_OMP]`, what
    /// `FASTEST_AVAILABLE` selects there): single precision with fused multiply-adds, double precision
    /// re-computation when the float result is below 1e-28, GKL's own probability tables.
    GklAvx512,
    /// Intel GKL native library as it runs on AVX/AVX2-only hardware: same as [`Self::GklAvx512`] but the
    /// AVX kernel is compiled without FMA, so products and sums are rounded separately.
    GklAvx,
}

impl PairHmmImplementation {
    /// The implementation GATK's default `FASTEST_AVAILABLE` would end up running on this machine.
    pub fn fastest_available_on_host() -> Self {
        #[cfg(target_arch = "x86_64")]
        {
            if std::is_x86_feature_detected!("avx512f") && std::is_x86_feature_detected!("avx512dq") && std::is_x86_feature_detected!("avx512vl") {
                return PairHmmImplementation::GklAvx512;
            }
            if std::is_x86_feature_detected!("avx") {
                return PairHmmImplementation::GklAvx;
            }
        }
        PairHmmImplementation::Logless
    }

    fn gkl_recipe(self) -> Recipe {
        Recipe { fma: self == PairHmmImplementation::GklAvx512, separate_sums: true, flush: true }
    }
}

/// Scalar model of one pair for the given implementation (simple rolling-row loops; the oracle the SIMD
/// engine is tested against). For [`PairHmmImplementation::Logless`] this equals [`LoglessPairHMM`] bit
/// for bit; for the GKL flavours it reproduces `IntelPairHmm.computeLikelihoods` (float first, double when
/// the float result is `< 1e-28f`).
pub fn reference_log10(imp: PairHmmImplementation, hap: &[u8], read_bases: &[u8], read_quals: &[u8], ins_gop: &[u8], del_gop: &[u8], gcp: &[u8]) -> f64 {
    if hap.is_empty() || read_bases.is_empty() {
        return f64::NEG_INFINITY;
    }
    let initial_f64 = INITIAL_CONDITION / hap.len() as f64;
    match imp {
        PairHmmImplementation::Logless => {
            let mut pd = Vec::new();
            read_row_probs(java_tables(), read_quals, ins_gop, del_gop, gcp, &mut pd);
            finish_f64(scalar_full_prob(hap, read_bases, &pd, initial_f64, JAVA_RECIPE))
        }
        _ => {
            let recipe = imp.gkl_recipe();
            let mut pf = Vec::new();
            read_row_probs(gkl_tables_f32(), read_quals, ins_gop, del_gop, gcp, &mut pf);
            let rf = scalar_full_prob(hap, read_bases, &pf, GKL_INITIAL_CONSTANT_F32 / hap.len() as f32, recipe);
            if rf < GKL_MIN_ACCEPTED { gkl_reference_double_log10(imp, hap, read_bases, read_quals, ins_gop, del_gop, gcp) } else { gkl_finish_f32(rf) }
        }
    }
}

/// Scalar model of the GKL library run with `useDoublePrecision = true` (double precision only; this is
/// also what the default mode falls back to for tiny likelihoods).
pub fn gkl_reference_double_log10(imp: PairHmmImplementation, hap: &[u8], read_bases: &[u8], read_quals: &[u8], ins_gop: &[u8], del_gop: &[u8], gcp: &[u8]) -> f64 {
    debug_assert!(imp != PairHmmImplementation::Logless);
    if hap.is_empty() || read_bases.is_empty() {
        return f64::NEG_INFINITY;
    }
    let mut pd = Vec::new();
    read_row_probs(gkl_tables_f64(), read_quals, ins_gop, del_gop, gcp, &mut pd);
    let recipe = imp.gkl_recipe();
    finish_f64(scalar_full_prob(hap, read_bases, &pd, INITIAL_CONDITION / hap.len() as f64, recipe))
}

// ================================================================================================
// SIMD engine: one (read, haplotype) pair per lane
// ================================================================================================

/// One read for the batch API. All slices must have the same length; qualities must be < 128.
#[derive(Clone, Copy, Debug)]
pub struct PairHmmRead<'a> {
    pub bases: &'a [u8],
    /// base qualities as fed to the HMM (GATK squashes quals < 18 to 6 beforehand)
    pub quals: &'a [u8],
    /// insertion gap-open penalties
    pub ins_gop: &'a [u8],
    /// deletion gap-open penalties
    pub del_gop: &'a [u8],
    /// gap continuation penalties
    pub gcp: &'a [u8],
}

/// Per-row data of all lanes (structure of arrays).
#[derive(Clone, Copy)]
#[repr(C, align(64))]
struct RowLanes<T: Real, const W: usize> {
    p: [[T; W]; 8],
    rb: [T::Int; W],
}

/// DP state of one haplotype column for all lanes, plus that column's haplotype bases.
#[derive(Clone, Copy)]
#[repr(C, align(64))]
struct ColLanes<T: Real, const W: usize> {
    m: [T; W],
    x: [T; W],
    y: [T; W],
    hb: [T::Int; W],
}

struct LaneBuf<T: Real, const W: usize> {
    rows: Vec<RowLanes<T, W>>,
    cols: Vec<ColLanes<T, W>>,
}

impl<T: Real, const W: usize> LaneBuf<T, W> {
    fn new() -> Self {
        LaneBuf { rows: Vec::new(), cols: Vec::new() }
    }
}

/// Geometry of one group of lanes.
struct LaneGeom<T: Real, const W: usize> {
    n_rows: usize,
    n_cols: usize,
    read_len: [usize; W],
    hap_len: [T::Int; W],
    initial: [T; W],
}

/// The lane kernel: runs the forward recurrences for up to `W` independent pairs and returns, per lane,
/// the final sum over the lane's last row. Every lane performs exactly the operations of
/// [`scalar_full_prob`] in the same order; the lane loops are written so that LLVM turns them into
/// straight SIMD code (the per-ISA wrappers below only change the enabled target features).
#[inline(always)]
fn lane_kernel<T: Real, const W: usize, const FMA: bool, const FLUSH: bool>(
    buf: &mut LaneBuf<T, W>,
    geom: &LaneGeom<T, W>,
    separate_sums: bool,
    out: &mut [T; W],
) {
    let n_cols = geom.n_cols;
    let n_rows = geom.n_rows;
    let rows = &buf.rows[..n_rows];
    let cols = &mut buf.cols[..n_cols];
    let base_n = T::int(b'N' as usize);
    // FLUSH = software flush-to-zero; the x86 SIMD wrappers run with MXCSR.FTZ set instead
    let recipe = Recipe { fma: FMA, separate_sums, flush: FLUSH };
    for c in cols.iter_mut() {
        c.m = [T::ZERO; W];
        c.x = [T::ZERO; W];
        c.y = geom.initial;
    }
    for (r, row) in rows.iter().enumerate() {
        let p_mm = row.p[P_MM];
        let p_gapm = row.p[P_GAPM];
        let p_mx = row.p[P_MX];
        let p_xx = row.p[P_XX];
        let p_my = row.p[P_MY];
        let p_yy = row.p[P_YY];
        let p_match = row.p[P_MATCH];
        let p_mismatch = row.p[P_MISMATCH];
        let rb = row.rb;

        let mut m_diag = [T::ZERO; W];
        let mut x_diag = [T::ZERO; W];
        let mut y_diag = if r == 0 { geom.initial } else { [T::ZERO; W] };
        let mut m_left = [T::ZERO; W];
        let mut y_left = [T::ZERO; W];
        for c in cols.iter_mut() {
            let mu = c.m;
            let xu = c.x;
            let yu = c.y;
            let hb = c.hb;
            let mut mn = [T::ZERO; W];
            let mut xn = [T::ZERO; W];
            let mut yn = [T::ZERO; W];
            for l in 0..W {
                let is_match = (rb[l] == hb[l]) | (rb[l] == base_n) | (hb[l] == base_n);
                let prior = if is_match { p_match[l] } else { p_mismatch[l] };
                let t0 = flush_to_zero(FLUSH, m_diag[l] * p_mm[l]);
                let t1 = mul_add(recipe, x_diag[l], p_gapm[l], t0);
                let t2 = mul_add(recipe, y_diag[l], p_gapm[l], t1);
                mn[l] = flush_to_zero(FLUSH, prior * t2);
                xn[l] = mul_add(recipe, xu[l], p_xx[l], flush_to_zero(FLUSH, mu[l] * p_mx[l]));
                yn[l] = mul_add(recipe, y_left[l], p_yy[l], flush_to_zero(FLUSH, m_left[l] * p_my[l]));
            }
            c.m = mn;
            c.x = xn;
            c.y = yn;
            m_diag = mu;
            x_diag = xu;
            y_diag = yu;
            m_left = mn;
            y_left = yn;
        }

        // lanes whose read ends on this row: reduce their last row now
        let mut any_end = false;
        for l in 0..W {
            any_end |= geom.read_len[l] == r + 1;
        }
        if any_end {
            let mut sm = [T::ZERO; W];
            let mut sx = [T::ZERO; W];
            for (j, c) in cols.iter().enumerate() {
                let jj = T::int(j);
                for l in 0..W {
                    let inside = jj < geom.hap_len[l];
                    if separate_sums {
                        sm[l] = sm[l] + if inside { c.m[l] } else { T::ZERO };
                        sx[l] = sx[l] + if inside { c.x[l] } else { T::ZERO };
                    } else {
                        sm[l] = sm[l] + if inside { c.m[l] + c.x[l] } else { T::ZERO };
                    }
                }
            }
            for l in 0..W {
                if geom.read_len[l] == r + 1 {
                    out[l] = if separate_sums { sm[l] + sx[l] } else { sm[l] };
                }
            }
        }
    }
}

type Kernel<T, const W: usize> = unsafe fn(&mut LaneBuf<T, W>, &LaneGeom<T, W>, bool, &mut [T; W]);

/// A single precision kernel together with its lane count.
#[derive(Clone, Copy)]
enum Kern32 {
    W8(Kernel<f32, 8>),
    W16(Kernel<f32, 16>),
}

/// A double precision kernel together with its lane count.
#[derive(Clone, Copy)]
enum Kern64 {
    W8(Kernel<f64, 8>),
}

macro_rules! kernels {
    ($modname:ident, $soft_flush:literal, $w32:literal, $w64:literal, $($feat:literal)?) => {
        #[allow(dead_code)]
        mod $modname {
            use super::*;
            $(#[target_feature(enable = $feat)])?
            pub(super) unsafe fn f32_fma(b: &mut LaneBuf<f32, $w32>, g: &LaneGeom<f32, $w32>, s: bool, o: &mut [f32; $w32]) {
                lane_kernel::<f32, $w32, true, $soft_flush>(b, g, s, o)
            }
            $(#[target_feature(enable = $feat)])?
            pub(super) unsafe fn f32_plain(b: &mut LaneBuf<f32, $w32>, g: &LaneGeom<f32, $w32>, s: bool, o: &mut [f32; $w32]) {
                lane_kernel::<f32, $w32, false, $soft_flush>(b, g, s, o)
            }
            $(#[target_feature(enable = $feat)])?
            pub(super) unsafe fn f64_fma(b: &mut LaneBuf<f64, $w64>, g: &LaneGeom<f64, $w64>, s: bool, o: &mut [f64; $w64]) {
                lane_kernel::<f64, $w64, true, $soft_flush>(b, g, s, o)
            }
            $(#[target_feature(enable = $feat)])?
            pub(super) unsafe fn f64_plain(b: &mut LaneBuf<f64, $w64>, g: &LaneGeom<f64, $w64>, s: bool, o: &mut [f64; $w64]) {
                lane_kernel::<f64, $w64, false, $soft_flush>(b, g, s, o)
            }
            /// Java flavour: no FMA, gradual underflow.
            $(#[target_feature(enable = $feat)])?
            pub(super) unsafe fn f64_java(b: &mut LaneBuf<f64, $w64>, g: &LaneGeom<f64, $w64>, s: bool, o: &mut [f64; $w64]) {
                lane_kernel::<f64, $w64, false, false>(b, g, s, o)
            }
        }
    };
}

// The portable kernels flush in software; the AVX kernels rely on MXCSR.FTZ (see `FtzGuard`), which is
// both exact and much faster (no denormal assists, no compare/blend per operation).
kernels!(k_base, true, 16, 8,);
#[cfg(target_arch = "x86_64")]
kernels!(k_avx2_n, false, 8, 4, "avx2,fma");
#[cfg(target_arch = "x86_64")]
kernels!(k_avx2_w, false, 16, 8, "avx2,fma");
#[cfg(target_arch = "x86_64")]
kernels!(k_avx512, false, 16, 8, "avx512f,avx512vl,avx512dq,avx512bw,avx2,fma");

/// Sets MXCSR.FTZ (flush-to-zero) for its lifetime, as GKL does around its kernels, and restores the
/// previous control word on drop. No-op when `on` is false or off x86_64.
struct FtzGuard {
    #[cfg(target_arch = "x86_64")]
    saved: Option<u32>,
}

impl FtzGuard {
    #[inline]
    fn new(on: bool) -> Self {
        #[cfg(target_arch = "x86_64")]
        {
            if !on {
                return FtzGuard { saved: None };
            }
            let mut csr: u32 = 0;
            // SAFETY: stmxcsr/ldmxcsr only read/write the 4 bytes pointed to; SSE is baseline on x86_64.
            // Only the FTZ bit is changed, and only while the guard lives; the code run under it is the
            // lane kernel, whose results are defined for that mode (verified against the software flush).
            unsafe {
                std::arch::asm!("stmxcsr [{p}]", p = in(reg) &mut csr, options(nostack, preserves_flags));
                let new = csr | 0x8000;
                std::arch::asm!("ldmxcsr [{p}]", p = in(reg) &new, options(nostack, readonly, preserves_flags));
            }
            FtzGuard { saved: Some(csr) }
        }
        #[cfg(not(target_arch = "x86_64"))]
        {
            let _ = on;
            FtzGuard {}
        }
    }
}

impl Drop for FtzGuard {
    #[inline]
    fn drop(&mut self) {
        #[cfg(target_arch = "x86_64")]
        if let Some(csr) = self.saved {
            // SAFETY: restores the control word saved in `new`.
            unsafe {
                std::arch::asm!("ldmxcsr [{p}]", p = in(reg) &csr, options(nostack, readonly, preserves_flags));
            }
        }
    }
}

/// Instruction set the engine's kernels were compiled for.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum SimdLevel {
    /// Portable build (SSE2 on x86_64). Fused multiply-adds go through libm and are slow.
    Baseline,
    Avx2Fma,
    Avx512,
}

impl SimdLevel {
    /// Best level supported by the running CPU.
    pub fn detect() -> Self {
        #[cfg(target_arch = "x86_64")]
        {
            if std::is_x86_feature_detected!("avx512f")
                && std::is_x86_feature_detected!("avx512vl")
                && std::is_x86_feature_detected!("avx512dq")
                && std::is_x86_feature_detected!("avx512bw")
                && std::is_x86_feature_detected!("avx2")
                && std::is_x86_feature_detected!("fma")
            {
                return SimdLevel::Avx512;
            }
            if std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("fma") {
                return SimdLevel::Avx2Fma;
            }
        }
        SimdLevel::Baseline
    }

    fn supported(self) -> bool {
        match self {
            SimdLevel::Baseline => true,
            SimdLevel::Avx2Fma => SimdLevel::detect() != SimdLevel::Baseline,
            SimdLevel::Avx512 => SimdLevel::detect() == SimdLevel::Avx512,
        }
    }
}

/// Kernels for an implementation at a SIMD level, and whether they need MXCSR.FTZ set while running.
fn pick_kernels(level: SimdLevel, imp: PairHmmImplementation) -> (Kern32, Kern64, bool) {
    let fma = imp == PairHmmImplementation::GklAvx512;
    let java = imp == PairHmmImplementation::Logless;
    macro_rules! pick {
        ($m32:ident, $v32:ident, $m64:ident, $v64:ident, $ftz:expr) => {
            (
                Kern32::$v32(if fma { $m32::f32_fma } else { $m32::f32_plain }),
                Kern64::$v64(if java { $m64::f64_java } else if fma { $m64::f64_fma } else { $m64::f64_plain }),
                $ftz && !java,
            )
        };
    }
    #[cfg(target_arch = "x86_64")]
    {
        // Kernels and lane counts were chosen by benchmark (rustc 1.97). LLVM keeps 256-bit vectors for these
        // loops even with AVX-512 enabled, so for single precision the AVX2+FMA kernel with eight lanes (one
        // register per variable) is the fastest on AVX-512 machines too; sixteen lanes are several times
        // slower under AVX2. Double precision gains from the AVX-512 encoding with eight lanes.
        match level {
            SimdLevel::Avx512 => return pick!(k_avx2_n, W8, k_avx512, W8, true),
            SimdLevel::Avx2Fma => return pick!(k_avx2_n, W8, k_avx2_w, W8, true),
            SimdLevel::Baseline => {}
        }
    }
    let _ = level;
    pick!(k_base, W16, k_base, W8, false)
}

/// Lane buffers for every lane count a kernel may use (unused ones stay empty).
struct Buffers {
    f32_8: LaneBuf<f32, 8>,
    f32_16: LaneBuf<f32, 16>,
    f64_8: LaneBuf<f64, 8>,
}

impl Default for Buffers {
    fn default() -> Self {
        Buffers { f32_8: LaneBuf::new(), f32_16: LaneBuf::new(), f64_8: LaneBuf::new() }
    }
}

/// Runs `run_groups` with the buffer matching the kernel's lane count.
macro_rules! dispatch64 {
    ($kern:expr, $bufs:expr, $($args:expr),+ ; $sink:expr) => {
        match $kern {
            Kern64::W8(k) => run_groups::<f64, 8>(k, &mut $bufs.f64_8, $($args),+, $sink),
        }
    };
}
macro_rules! dispatch32 {
    ($kern:expr, $bufs:expr, $($args:expr),+ ; $sink:expr) => {
        match $kern {
            Kern32::W8(k) => run_groups::<f32, 8>(k, &mut $bufs.f32_8, $($args),+, $sink),
            Kern32::W16(k) => run_groups::<f32, 16>(k, &mut $bufs.f32_16, $($args),+, $sink),
        }
    };
}

/// Production PairHMM engine. Evaluates (read, haplotype) pairs in SIMD lanes; results are bit-identical
/// to [`reference_log10`] for the chosen [`PairHmmImplementation`] on every [`SimdLevel`].
///
/// The engine owns all scratch memory, so repeated calls do not allocate once the buffers have grown.
/// It is `Send` but not shared between threads: use one engine per worker thread.
pub struct PairHMM {
    implementation: PairHmmImplementation,
    level: SimdLevel,
    /// run the kernels with MXCSR.FTZ set (GKL flavours on the AVX levels)
    ftz: bool,
    kern32: Kern32,
    kern64: Kern64,
    bufs: Buffers,
    probs32: Vec<RowProbs<f32>>,
    probs64: Vec<RowProbs<f64>>,
    /// start of each read's rows in `probs32` / `probs64`
    read_off: Vec<usize>,
    /// (read index, haplotype index) work list
    pairs: Vec<(u32, u32)>,
    redo: Vec<(u32, u32)>,
    /// `--native-pair-hmm-use-double-precision`: the GKL flavours skip the single precision pass
    force_double: bool,
}

impl PairHMM {
    /// `--native-pair-hmm-use-double-precision` (GKL `use_double`): every pair is computed by the double
    /// precision kernel (what the default mode only does for pairs that underflow in single precision).
    /// No effect on [`PairHmmImplementation::Logless`].
    pub fn set_double_precision(&mut self, on: bool) { self.force_double = on; }

    /// Engine for `implementation` using the best SIMD level of the running CPU.
    pub fn new(implementation: PairHmmImplementation) -> Self {
        Self::with_simd_level(implementation, SimdLevel::detect())
    }

    /// Engine restricted to a given SIMD level (falls back to the best supported level below it).
    /// Results do not depend on the level; this exists for testing and benchmarking.
    pub fn with_simd_level(implementation: PairHmmImplementation, level: SimdLevel) -> Self {
        let level = if level.supported() { level } else { SimdLevel::detect() };
        let (kern32, kern64, ftz) = pick_kernels(level, implementation);
        PairHMM {
            implementation,
            level,
            ftz,
            kern32,
            kern64,
            bufs: Buffers::default(),
            probs32: Vec::new(),
            probs64: Vec::new(),
            read_off: Vec::new(),
            pairs: Vec::new(),
            redo: Vec::new(),
            force_double: false,
        }
    }

    pub fn implementation(&self) -> PairHmmImplementation {
        self.implementation
    }

    pub fn simd_level(&self) -> SimdLevel {
        self.level
    }

    /// `PairHMM.computeReadLikelihoodGivenHaplotypeLog10(haplotypeBases, readBases, readQuals,
    /// insertionGOP, deletionGOP, overallGCP, ...)`: log10 P(read | haplotype) for a single pair.
    /// Prefer [`Self::compute_log10_likelihoods`] for many pairs: lanes are only filled by batches.
    pub fn compute_read_likelihood_given_haplotype_log10(
        &mut self,
        hap: &[u8],
        read_bases: &[u8],
        read_quals: &[u8],
        ins_gop: &[u8],
        del_gop: &[u8],
        gcp: &[u8],
    ) -> f64 {
        let mut out = [0.0f64];
        let read = PairHmmRead { bases: read_bases, quals: read_quals, ins_gop, del_gop, gcp };
        self.compute_log10_likelihoods_into(&[read], &[hap], &mut out);
        out[0]
    }

    /// `PairHMM.computeLog10Likelihoods`: all reads against all haplotypes. Returns
    /// `reads.len() * haps.len()` values, row-major by read: `out[r * haps.len() + h]`
    /// (the layout of `PairHMM.getLogLikelihoodArray()`).
    pub fn compute_log10_likelihoods(&mut self, reads: &[PairHmmRead<'_>], haps: &[&[u8]]) -> Vec<f64> {
        let mut out = vec![0.0; reads.len() * haps.len()];
        self.compute_log10_likelihoods_into(reads, haps, &mut out);
        out
    }

    /// As [`Self::compute_log10_likelihoods`], writing into a caller-provided slice.
    pub fn compute_log10_likelihoods_into(&mut self, reads: &[PairHmmRead<'_>], haps: &[&[u8]], out: &mut [f64]) {
        let n_haps = haps.len();
        assert_eq!(out.len(), reads.len() * n_haps, "output slice has the wrong length");
        if out.is_empty() {
            return;
        }
        for r in reads {
            debug_assert!(r.quals.len() == r.bases.len() && r.ins_gop.len() == r.bases.len() && r.del_gop.len() == r.bases.len() && r.gcp.len() == r.bases.len());
        }
        // work list: every pair with a non-empty read and haplotype (the others are log10(0) = -inf, which is
        // what the Java recurrences yield for them)
        self.pairs.clear();
        for (ri, r) in reads.iter().enumerate() {
            for (hi, h) in haps.iter().enumerate() {
                if r.bases.is_empty() || h.is_empty() {
                    out[ri * n_haps + hi] = f64::NEG_INFINITY;
                } else {
                    self.pairs.push((ri as u32, hi as u32));
                }
            }
        }
        // similar shapes share a lane group: longest reads first, then longest haplotypes
        self.pairs.sort_unstable_by_key(|&(r, h)| (std::cmp::Reverse(reads[r as usize].bases.len()), std::cmp::Reverse(haps[h as usize].len()), r, h));

        self.read_off.clear();
        let mut off = 0;
        for r in reads {
            self.read_off.push(off);
            off += r.bases.len();
        }

        if self.implementation != PairHmmImplementation::Logless {
            // build the lazily initialised tables in the default floating point mode
            let _ = (gkl_tables_f32(), gkl_tables_f64());
        }
        let _ftz = FtzGuard::new(self.ftz);
        match self.implementation {
            PairHmmImplementation::Logless => {
                self.probs64.clear();
                for r in reads {
                    read_row_probs(java_tables(), r.quals, r.ins_gop, r.del_gop, r.gcp, &mut self.probs64);
                }
                dispatch64!(self.kern64, self.bufs, &self.probs64, &self.read_off, &self.pairs, reads, haps, INITIAL_CONDITION, false; |ri, hi, v| {
                    out[ri * n_haps + hi] = finish_f64(v)
                });
            }
            PairHmmImplementation::GklAvx512 | PairHmmImplementation::GklAvx => {
                self.probs32.clear();
                if !self.force_double {
                for r in reads {
                    read_row_probs(gkl_tables_f32(), r.quals, r.ins_gop, r.del_gop, r.gcp, &mut self.probs32);
                }
                }
                let redo = &mut self.redo;
                redo.clear();
                if self.force_double {
                    redo.extend_from_slice(&self.pairs);
                } else {
                dispatch32!(self.kern32, self.bufs, &self.probs32, &self.read_off, &self.pairs, reads, haps, GKL_INITIAL_CONSTANT_F32, true; |ri, hi, v| {
                    if v < GKL_MIN_ACCEPTED {
                        redo.push((ri as u32, hi as u32));
                    } else {
                        out[ri * n_haps + hi] = gkl_finish_f32(v);
                    }
                });
                }
                if !redo.is_empty() {
                    // double precision rows are only needed for the reads that fell through
                    self.probs64.clear();
                    self.probs64.resize(off, [0.0; 8]);
                    let mut done = vec![false; reads.len()];
                    let mut tmp = Vec::new();
                    for &(ri, _) in redo.iter() {
                        let ri = ri as usize;
                        if !done[ri] {
                            done[ri] = true;
                            let r = &reads[ri];
                            tmp.clear();
                            read_row_probs(gkl_tables_f64(), r.quals, r.ins_gop, r.del_gop, r.gcp, &mut tmp);
                            self.probs64[self.read_off[ri]..self.read_off[ri] + tmp.len()].copy_from_slice(&tmp);
                        }
                    }
                    dispatch64!(self.kern64, self.bufs, &self.probs64, &self.read_off, redo, reads, haps, INITIAL_CONDITION, true; |ri, hi, v| {
                        out[ri * n_haps + hi] = finish_f64(v)
                    });
                }
            }
        }
    }
}

/// Packs `pairs` (already sorted by shape) into lane groups, runs the kernel and reports each pair's
/// final sum through `sink(read index, hap index, sum)`.
#[allow(clippy::too_many_arguments)]
fn run_groups<T: Real, const W: usize>(
    kern: Kernel<T, W>,
    buf: &mut LaneBuf<T, W>,
    probs: &[RowProbs<T>],
    read_off: &[usize],
    pairs: &[(u32, u32)],
    reads: &[PairHmmRead<'_>],
    haps: &[&[u8]],
    initial_constant: T,
    separate_sums: bool,
    mut sink: impl FnMut(usize, usize, T),
) where
    T: FromUsize,
{
    for group in pairs.chunks(W) {
        let mut geom = LaneGeom::<T, W> { n_rows: 0, n_cols: 0, read_len: [0; W], hap_len: [T::int(0); W], initial: [T::ZERO; W] };
        for (l, &(ri, hi)) in group.iter().enumerate() {
            let rl = reads[ri as usize].bases.len();
            let hl = haps[hi as usize].len();
            geom.read_len[l] = rl;
            geom.hap_len[l] = T::int(hl);
            geom.initial[l] = initial_constant / T::from_usize(hl);
            geom.n_rows = geom.n_rows.max(rl);
            geom.n_cols = geom.n_cols.max(hl);
        }
        let zero_row = RowLanes::<T, W> { p: [[T::ZERO; W]; 8], rb: [T::int(0); W] };
        if buf.rows.len() < geom.n_rows {
            buf.rows.resize(geom.n_rows, zero_row);
        }
        if buf.cols.len() < geom.n_cols {
            buf.cols.resize(geom.n_cols, ColLanes { m: [T::ZERO; W], x: [T::ZERO; W], y: [T::ZERO; W], hb: [T::int(0); W] });
        }
        // structure-of-arrays tables: row-wise transition/prior probabilities and read bases ...
        for (i, row) in buf.rows[..geom.n_rows].iter_mut().enumerate() {
            *row = zero_row;
            for (l, &(ri, _)) in group.iter().enumerate() {
                if i < geom.read_len[l] {
                    let p = &probs[read_off[ri as usize] + i];
                    for k in 0..8 {
                        row.p[k][l] = p[k];
                    }
                    row.rb[l] = T::int(reads[ri as usize].bases[i] as usize);
                }
            }
        }
        // ... and column-wise haplotype bases
        for (j, col) in buf.cols[..geom.n_cols].iter_mut().enumerate() {
            col.hb = [T::int(0); W];
            for (l, &(_, hi)) in group.iter().enumerate() {
                let h = haps[hi as usize];
                if j < h.len() {
                    col.hb[l] = T::int(h[j] as usize);
                }
            }
        }
        let mut res = [T::ZERO; W];
        // SAFETY: `kern` was selected by `pick_kernels` for a SIMD level the running CPU supports.
        unsafe { kern(buf, &geom, separate_sums, &mut res) };
        for (l, &(ri, hi)) in group.iter().enumerate() {
            sink(ri as usize, hi as usize, res[l]);
        }
    }
}

/// `usize -> float` conversion used for `INITIAL_CONSTANT / haplotype length`.
pub trait FromUsize {
    fn from_usize(v: usize) -> Self;
}
impl FromUsize for f32 {
    #[inline(always)]
    fn from_usize(v: usize) -> f32 {
        v as f32
    }
}
impl FromUsize for f64 {
    #[inline(always)]
    fn from_usize(v: usize) -> f64 {
        v as f64
    }
}
