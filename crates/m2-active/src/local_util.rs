//! Small local helpers. EVERYTHING in this file is a candidate for later de-duplication with
//! `m2-core` / `m2-math` (they were being written concurrently, so this crate keeps private copies):
//! java.util.Random, java.util.PriorityQueue ordering, ReadUtils bits, QualityUtils / MathUtils bits.

use m2_core::types::*;

// ------------------------------------------------------------------------------------------------
// java.util.Random
// ------------------------------------------------------------------------------------------------

/// Bit-exact port of `java.util.Random` (LCG, 48 bit state).
#[derive(Clone, Debug)]
pub struct JavaRandom { seed: u64 }

const JR_MULT: u64 = 0x5DEECE66D;
const JR_MASK: u64 = (1u64 << 48) - 1;

impl JavaRandom {
    /// GATK `Utils.GATK_RANDOM_SEED`
    pub const GATK_RANDOM_SEED: i64 = 47382911;
    pub fn new(seed: i64) -> Self { JavaRandom { seed: (seed as u64 ^ JR_MULT) & JR_MASK } }
    /// The generator returned by GATK `Utils.getRandomGenerator()` at JVM start.
    pub fn gatk() -> Self { Self::new(Self::GATK_RANDOM_SEED) }
    #[inline]
    fn next(&mut self, bits: u32) -> i32 {
        self.seed = self.seed.wrapping_mul(JR_MULT).wrapping_add(0xB) & JR_MASK;
        (self.seed >> (48 - bits)) as i64 as i32
    }
    /// `Random.nextInt(int bound)`
    pub fn next_int(&mut self, bound: i32) -> i32 {
        debug_assert!(bound > 0);
        let mut r = self.next(31);
        let m = bound - 1;
        if bound & m == 0 {
            r = ((bound as i64 * r as i64) >> 31) as i32;
        } else {
            let mut u = r;
            loop {
                r = u % bound;
                if u.wrapping_sub(r).wrapping_add(m) >= 0 { break; }
                u = self.next(31);
            }
        }
        r
    }
    /// `Random.nextInt()`
    pub fn next_int_unbounded(&mut self) -> i32 { self.next(32) }
}

// ------------------------------------------------------------------------------------------------
// java.util.PriorityQueue (binary heap with exactly the JDK sift rules, so ties resolve identically)
// ------------------------------------------------------------------------------------------------

/// Port of the array heap in `java.util.PriorityQueue`; `less_eq`-style comparator is supplied per call
/// because the keys (the head records of BAM iterators) live outside the queue.
#[derive(Clone, Debug, Default)]
pub struct JavaPriorityQueue { heap: Vec<usize> }

impl JavaPriorityQueue {
    pub fn new() -> Self { JavaPriorityQueue { heap: Vec::new() } }
    pub fn is_empty(&self) -> bool { self.heap.is_empty() }
    pub fn len(&self) -> usize { self.heap.len() }
    /// `PriorityQueue.offer` -> siftUp
    pub fn offer(&mut self, x: usize, cmp: &mut dyn FnMut(usize, usize) -> std::cmp::Ordering) {
        let mut k = self.heap.len();
        self.heap.push(x);
        while k > 0 {
            let parent = (k - 1) >> 1;
            let e = self.heap[parent];
            if cmp(x, e) != std::cmp::Ordering::Less { break; }
            self.heap[k] = e;
            k = parent;
        }
        self.heap[k] = x;
    }
    /// `PriorityQueue.poll` -> siftDown of the last element from the root
    pub fn poll(&mut self, cmp: &mut dyn FnMut(usize, usize) -> std::cmp::Ordering) -> Option<usize> {
        if self.heap.is_empty() { return None; }
        let result = self.heap[0];
        let x = self.heap.pop().unwrap();
        let n = self.heap.len();
        if n > 0 {
            let mut k = 0usize;
            let half = n >> 1;
            while k < half {
                let mut child = (k << 1) + 1;
                let mut c = self.heap[child];
                let right = child + 1;
                if right < n && cmp(c, self.heap[right]) == std::cmp::Ordering::Greater {
                    child = right;
                    c = self.heap[child];
                }
                if cmp(x, c) != std::cmp::Ordering::Greater { break; }
                self.heap[k] = c;
                k = child;
            }
            self.heap[k] = x;
        }
        Some(result)
    }
}

// ------------------------------------------------------------------------------------------------
// ReadUtils / GATKRead adapter semantics
// ------------------------------------------------------------------------------------------------

/// `SAMRecordToGATKReadAdapter.isUnmapped()`: flag, or no contig, or no start.
#[inline] pub fn is_unmapped(r: &Read) -> bool { r.flags & flag::UNMAPPED != 0 || r.tid < 0 || r.start == 0 }
/// `SAMRecordToGATKReadAdapter.mateIsUnmapped()` (caller must have checked `is_paired`, Java throws otherwise).
#[inline] pub fn mate_is_unmapped(r: &Read) -> bool { r.flags & flag::MATE_UNMAPPED != 0 || r.mate_tid < 0 || r.mate_start == 0 }
/// `GATKRead.getMateStart()`: UNSET_POSITION (0) when the mate is unmapped.
#[inline] pub fn get_mate_start(r: &Read) -> i64 { if mate_is_unmapped(r) { 0 } else { r.mate_start } }

pub const CANNOT_COMPUTE_ADAPTOR_BOUNDARY: i64 = i32::MIN as i64;
const DEFAULT_ADAPTOR_SIZE: i32 = 100;

/// `ReadUtils.hasWellDefinedFragmentSize`
pub fn has_well_defined_fragment_size(r: &Read) -> bool {
    if r.tlen == 0 { return false; }
    if !r.is_paired() { return false; }
    if is_unmapped(r) || mate_is_unmapped(r) { return false; }
    if r.is_reverse() == r.mate_is_reverse() { return false; }
    if r.is_reverse() {
        r.end() > get_mate_start(r)
    } else {
        r.start <= get_mate_start(r) + r.tlen as i64
    }
}

/// `ReadUtils.getAdaptorBoundary`; returns [`CANNOT_COMPUTE_ADAPTOR_BOUNDARY`] if undefined.
pub fn get_adaptor_boundary(r: &Read) -> i64 {
    if !has_well_defined_fragment_size(r) {
        CANNOT_COMPUTE_ADAPTOR_BOUNDARY
    } else if r.is_reverse() {
        get_mate_start(r) - 1
    } else {
        r.start + (r.tlen as i64).abs()
    }
}

/// `ReadUtils.isBaseInsideAdaptor` given the (cached) adaptor boundary.
#[inline]
pub fn is_base_inside_adaptor(r: &Read, adaptor_boundary: i64, base_pos: i64) -> bool {
    if adaptor_boundary == CANNOT_COMPUTE_ADAPTOR_BOUNDARY || r.tlen > DEFAULT_ADAPTOR_SIZE { return false; }
    if r.is_reverse() { base_pos <= adaptor_boundary } else { base_pos >= adaptor_boundary }
}

/// `ReadUtils.getSoftStart`
pub fn get_soft_start(r: &Read) -> i64 {
    let mut s = r.start;
    for e in &r.cigar {
        if e.op == CigarOp::S { s -= e.len as i64; } else if e.op != CigarOp::H { break; }
    }
    s
}

/// `ReadUtils.getReadIndexForReferenceCoordinate(alignmentStart(soft), cigar, refCoord)`;
/// `None` is READ_INDEX_NOT_FOUND.
pub fn get_read_index_for_reference_coordinate(soft_start: i64, cigar: &[CigarElement], ref_coord: i64) -> Option<(usize, CigarOp)> {
    if ref_coord < soft_start { return None; }
    let mut last_read_pos: i64 = 0;
    let mut last_ref_pos: i64 = soft_start;
    for e in cigar {
        let first_read_pos = last_read_pos;
        let first_ref_pos = last_ref_pos;
        if e.op.consumes_read() { last_read_pos += e.len as i64; }
        if e.op.consumes_ref() || e.op == CigarOp::S { last_ref_pos += e.len as i64; }
        if first_ref_pos <= ref_coord && ref_coord < last_ref_pos {
            let idx = first_read_pos + if e.op.consumes_read() { ref_coord - first_ref_pos } else { 0 };
            return Some((idx as usize, e.op));
        }
    }
    None
}

/// `ReadUtils.DEFAULT_INSERTION_DELETION_QUAL`
pub const DEFAULT_INSERTION_DELETION_QUAL: u8 = 45;

// ------------------------------------------------------------------------------------------------
// BaseUtils
// ------------------------------------------------------------------------------------------------

/// `BaseUtils.simpleBaseToBaseIndex`: A/a/* -> 0, C -> 1, G -> 2, T -> 3, anything else -1.
#[inline]
pub fn simple_base_to_base_index(b: u8) -> i32 {
    match b { b'A' | b'a' | b'*' => 0, b'C' | b'c' => 1, b'G' | b'g' => 2, b'T' | b't' => 3, _ => -1 }
}

/// `BaseUtils.getComplement` (Java throws on non-ACGTN; we return 0 which never matches a read base).
#[inline]
pub fn get_complement(b: u8) -> u8 {
    match b { b'A' | b'a' => b'T', b'C' | b'c' => b'G', b'G' | b'g' => b'C', b'T' | b't' => b'A', b'N' | b'n' => b'N', _ => 0 }
}

/// What `CachingIndexedFastaSequenceFile` does to reference bases by default: upper-case, IUPAC codes -> N.
#[inline]
pub fn normalize_reference_base(b: u8) -> u8 {
    let u = b.to_ascii_uppercase();
    match u { b'R' | b'Y' | b'M' | b'K' | b'W' | b'S' | b'B' | b'D' | b'H' | b'V' => b'N', _ => u }
}

// ------------------------------------------------------------------------------------------------
// Math: QualityUtils / NaturalLogUtils / MathUtils / commons-math pieces used by
// Mutect2Engine.logLikelihoodRatio
// ------------------------------------------------------------------------------------------------

/// commons-math3 `Gamma.digamma`
pub fn gamma_digamma(x: f64) -> f64 {
    const GAMMA: f64 = 0.577215664901532860606512090082;
    const C_LIMIT: f64 = 49.0;
    const S_LIMIT: f64 = 1e-5;
    if x.is_nan() || x.is_infinite() { return x; }
    if x > 0.0 && x <= S_LIMIT { return -GAMMA - 1.0 / x; }
    if x >= C_LIMIT {
        let inv = 1.0 / (x * x);
        return x.ln() - 0.5 / x - inv * ((1.0 / 12.0) + inv * (1.0 / 120.0 - inv / 252.0));
    }
    gamma_digamma(x + 1.0) - 1.0 / x
}

/// `NaturalLogUtils.log1mexp`
pub fn log1mexp(a: f64) -> f64 {
    if a > 0.0 { return f64::NAN; }
    if a == 0.0 { return f64::NEG_INFINITY; }
    if a < (0.5f64).ln() { (-a.exp()).ln_1p() } else { (-a.exp_m1()).ln() }
}

/// `MathUtils.fastBernoulliEntropy`
#[inline]
pub fn fast_bernoulli_entropy(p: f64) -> f64 {
    let product = p * (1.0 - p);
    product * (11.0 + 33.0 * product) / (2.0 + 20.0 * product)
}

/// commons-math3 `CombinatoricsUtils.binomialCoefficientLog`
pub fn binomial_coefficient_log(n: i64, k: i64) -> f64 {
    if n == k || k == 0 { return 0.0; }
    if k == 1 || k == n - 1 { return (n as f64).ln(); }
    if n < 67 {
        // exact long arithmetic in Java; exact in u128 here
        let kk = if k > n / 2 { n - k } else { k };
        let mut result: u128 = 1;
        let mut i = (n - kk + 1) as u128;
        for j in 1..=kk as u128 { result = result * i / j; i += 1; }
        return (result as f64).ln();
    }
    if n < 1030 {
        let kk = if k > n / 2 { n - k } else { k };
        let mut result = 1.0f64;
        for i in 1..=kk { result *= (n - kk + i) as f64 / i as f64; }
        return (result + 0.5).floor().ln();
    }
    if k > n / 2 { return binomial_coefficient_log(n, n - k); }
    let mut log_sum = 0.0;
    for i in (n - k + 1)..=n { log_sum += (i as f64).ln(); }
    for i in 2..=k { log_sum -= (i as f64).ln(); }
    log_sum
}

/// Tables + digamma cache needed by `Mutect2Engine.logLikelihoodRatio`.
#[derive(Clone, Debug)]
pub struct LlrMath {
    qual_to_error_prob: [f64; 256],
    qual_to_log_error_prob: [f64; 256],
    qual_to_log_prob: [f64; 256],
    digamma_cache: Vec<f64>,
}

impl Default for LlrMath { fn default() -> Self { Self::new() } }

impl LlrMath {
    pub fn new() -> Self {
        let mut e = [0.0; 256]; let mut le = [0.0; 256]; let mut lp = [0.0; 256];
        let factor = -(10.0f64.ln()) / 10.0; // NaturalLogUtils.PHRED_TO_LOG_ERROR_PROB_FACTOR
        for q in 0..256usize {
            e[q] = 10.0f64.powf(q as f64 / -10.0); // QualityUtils.qualToErrorProb
            le[q] = q as f64 * factor;              // NaturalLogUtils.qualToLogErrorProb
            lp[q] = log1mexp(le[q]);                // NaturalLogUtils.qualToLogProb
        }
        LlrMath { qual_to_error_prob: e, qual_to_log_error_prob: le, qual_to_log_prob: lp, digamma_cache: Vec::new() }
    }
    /// `MathUtils.digamma(int)` (DigammaCache)
    pub fn digamma(&mut self, i: usize) -> f64 {
        if i >= 100_000 { return gamma_digamma(i as f64); }
        while self.digamma_cache.len() <= i {
            let n = self.digamma_cache.len();
            self.digamma_cache.push(gamma_digamma(n as f64));
        }
        self.digamma_cache[i]
    }
    /// `Mutect2Engine.logLikelihoodRatio(refCount, altQuals)` (repeatFactor 1, flat AF prior).
    pub fn log_likelihood_ratio(&mut self, n_ref: usize, alt_quals: &[u8]) -> f64 {
        let n_alt = alt_quals.len();
        let n = n_ref + n_alt;
        let f_tilde_ratio = (self.digamma(n_ref + 1) - self.digamma(n_alt + 1)).exp();
        let mut read_sum = 0.0;
        for &q in alt_quals {
            let epsilon = self.qual_to_error_prob[q as usize];
            let z_bar_alt = (1.0 - epsilon) / (1.0 - epsilon + epsilon * f_tilde_ratio);
            let log_epsilon = self.qual_to_log_error_prob[q as usize];
            let log_one_minus_epsilon = self.qual_to_log_prob[q as usize];
            read_sum += z_bar_alt * (log_one_minus_epsilon - log_epsilon) + fast_bernoulli_entropy(z_bar_alt);
        }
        let beta_entropy = -((n + 1) as f64).ln() - binomial_coefficient_log(n as i64, n_alt as i64);
        beta_entropy + read_sum * 1.0
    }
}

/// `IOUtils.urlDecode` (java.net.URLDecoder, UTF-8): '+' -> ' ', %XX -> byte.
pub fn url_decode(s: &str) -> String {
    let b = s.as_bytes();
    let mut out = Vec::with_capacity(b.len());
    let mut i = 0;
    while i < b.len() {
        match b[i] {
            b'+' => { out.push(b' '); i += 1; }
            b'%' if i + 2 < b.len() => {
                let h = std::str::from_utf8(&b[i + 1..i + 3]).ok().and_then(|h| u8::from_str_radix(h, 16).ok());
                match h { Some(v) => { out.push(v); i += 3; } None => { out.push(b'%'); i += 1; } }
            }
            c => { out.push(c); i += 1; }
        }
    }
    String::from_utf8_lossy(&out).into_owned()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn java_random_matches_java() {
        // jshell: Random r = new Random(47382911L); r.nextInt(i*7+1) for i in 1..=40; 5 x nextInt(64); 5 x nextInt(1<<30|5)
        let expected = [1, 5, 1, 12, 35, 14, 47, 52, 2, 1, 46, 34, 24, 96, 51, 20, 14, 44, 44, 62, 62, 69, 91, 94, 95, 82, 138, 143, 13, 159, 128, 89, 131, 177, 137, 69, 79, 136, 195, 114,
                        11, 29, 32, 52, 47, 1039491622, 438941481, 220177808, 675919756, 212877849];
        let mut r = JavaRandom::gatk();
        let mut got = Vec::new();
        for i in 1..=40 { got.push(r.next_int(i * 7 + 1)); }
        for _ in 0..5 { got.push(r.next_int(64)); }
        for _ in 0..5 { got.push(r.next_int(1 << 30 | 5)); }
        assert_eq!(got, expected);
    }

    #[test]
    fn digamma_matches_commons_math() {
        // tests/data/digamma_truth.txt: Double.doubleToLongBits(MathUtils.digamma(i)) for i in 1..300 (GATK 4.6.1.0)
        let truth = include_str!("../tests/data/digamma_truth.txt");
        let mut m = LlrMath::new();
        for (k, line) in truth.lines().enumerate() {
            let want = f64::from_bits(line.trim().parse::<i64>().unwrap() as u64);
            let got = m.digamma(k + 1);
            assert!((got - want).abs() <= 4.0 * f64::EPSILON * want.abs().max(1.0), "digamma({}) {} vs {}", k + 1, got, want);
        }
    }

    #[test]
    fn llr_matches_mutect2_engine() {
        // tests/data/llr_truth.txt: "<nRef> <q1,q2,...> <bits of Mutect2Engine.logLikelihoodRatio(nRef, quals)>", 3000 random cases
        let truth = include_str!("../tests/data/llr_truth.txt");
        let mut m = LlrMath::new();
        let (mut n, mut exact, mut max_rel) = (0, 0, 0.0f64);
        for line in truth.lines() {
            let f: Vec<&str> = line.split(' ').collect();
            let n_ref: usize = f[0].parse().unwrap();
            let quals: Vec<u8> = f[1].split(',').filter(|s| !s.is_empty()).map(|s| s.parse().unwrap()).collect();
            let want = f64::from_bits(f[2].parse::<i64>().unwrap() as u64);
            let got = m.log_likelihood_ratio(n_ref, &quals);
            n += 1;
            if got.to_bits() == want.to_bits() { exact += 1; }
            let rel = (got - want).abs() / want.abs().max(1e-300);
            if want != 0.0 { max_rel = max_rel.max(rel); } else { assert_eq!(got, 0.0); }
            assert!(rel < 1e-12 || want == 0.0, "llr({}, {:?}) = {} but Java gives {}", n_ref, quals, got, want);
        }
        eprintln!("llr: {} cases, {} bit-exact, max relative error {:e}", n, exact, max_rel);
        assert_eq!(n, 3000);
    }

    #[test]
    fn url_decoding() {
        assert_eq!(url_decode("tumor+sample%20x%2B"), "tumor sample x+");
        assert_eq!(url_decode("plain"), "plain");
    }

    #[test]
    fn priority_queue_like_java() {
        // jshell: java.util.PriorityQueue<Integer> ordered by keys [5,1,9,1,5,9]: offer 0..5, poll all -> 1,3,4,0,2,5
        let keys = [5, 1, 9, 1, 5, 9];
        let mut pq = JavaPriorityQueue::new();
        let mut cmp = |a: usize, b: usize| keys[a].cmp(&keys[b]);
        for i in 0..6 { pq.offer(i, &mut cmp); }
        let mut out = Vec::new();
        while let Some(x) = pq.poll(&mut cmp) { out.push(x); }
        assert_eq!(out, vec![1, 3, 4, 0, 2, 5]);
    }
}
