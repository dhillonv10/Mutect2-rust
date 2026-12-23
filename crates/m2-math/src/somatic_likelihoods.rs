//! Port of `tools/walkers/mutect/SomaticLikelihoodsEngine.java` and of the static active-region math in
//! `Mutect2Engine.java` (`logLikelihoodRatio` overloads).

use crate::mathutils::{
    self, BetaDistributionShape, binomial_coefficient_log, digamma_int, effective_log_multinomial_weights_into,
    fast_bernoulli_entropy, java_double_stream_sum, log_gamma, log_sum_exp, qual_to_error_prob, qual_to_log_error_prob,
    qual_to_log_prob,
};

/// Row-major matrix of natural-log likelihoods: rows are alleles, columns are reads (the layout of the
/// commons-math `RealMatrix` that `SomaticLikelihoodsEngine` receives).
#[derive(Clone, Debug, PartialEq)]
pub struct LogLikelihoodMatrix {
    pub n_alleles: usize,
    pub n_reads: usize,
    /// `data[allele * n_reads + read]`
    pub data: Vec<f64>,
}

impl LogLikelihoodMatrix {
    pub fn new(n_alleles: usize, n_reads: usize) -> Self {
        LogLikelihoodMatrix { n_alleles, n_reads, data: vec![0.0; n_alleles * n_reads] }
    }
    pub fn from_rows(rows: &[Vec<f64>]) -> Self {
        let n_alleles = rows.len();
        let n_reads = rows.first().map_or(0, |r| r.len());
        let mut data = Vec::with_capacity(n_alleles * n_reads);
        for r in rows {
            debug_assert_eq!(r.len(), n_reads);
            data.extend_from_slice(r);
        }
        LogLikelihoodMatrix { n_alleles, n_reads, data }
    }
    #[inline]
    pub fn get(&self, allele: usize, read: usize) -> f64 {
        self.data[allele * self.n_reads + read]
    }
    #[inline]
    pub fn set(&mut self, allele: usize, read: usize, value: f64) {
        self.data[allele * self.n_reads + read] = value;
    }
    /// `RealMatrix.getRowDimension()`
    #[inline]
    pub fn row_dimension(&self) -> usize {
        self.n_alleles
    }
    /// `RealMatrix.getColumnDimension()`
    #[inline]
    pub fn column_dimension(&self) -> usize {
        self.n_reads
    }
    /// `RealMatrix.getRow(allele)`
    #[inline]
    pub fn row(&self, allele: usize) -> &[f64] {
        &self.data[allele * self.n_reads..(allele + 1) * self.n_reads]
    }
}

/// `SomaticLikelihoodsEngine.CONVERGENCE_THRESHOLD`
pub const CONVERGENCE_THRESHOLD: f64 = 0.001;
const NEGLIGIBLE_RESPONSIBILITY: f64 = 1.0e-10;

/// `NaturalLogUtils.posteriors(effectiveLogWeights, logLikelihoods.getColumn(read))` written into `out`
/// (same operations in the same order, without allocating).
#[inline]
fn read_posteriors(log_likelihoods: &LogLikelihoodMatrix, read: usize, log_weights: &[f64], out: &mut [f64]) {
    for (a, o) in out.iter_mut().enumerate() {
        *o = log_weights[a] + log_likelihoods.get(a, read);
    }
    let log_sum = log_sum_exp(out);
    for o in out.iter_mut() {
        *o = (*o - log_sum).exp();
    }
}

/// `SomaticLikelihoodsEngine.alleleFractionsPosterior(logLikelihoods, priorPseudocounts, weights)`:
/// variational-Bayes Dirichlet posterior over allele fractions. `weights` (one per read) may be `None`.
///
/// Java throws (ArrayIndexOutOfBounds via `getColumn(0)`) for a matrix with zero reads; here zero reads
/// yields the prior pseudocounts, which is what the iteration converges to with no data.
pub fn allele_fractions_posterior(
    log_likelihoods: &LogLikelihoodMatrix,
    prior_pseudocounts: &[f64],
    weights: Option<&[f64]>,
) -> Vec<f64> {
    let number_of_alleles = log_likelihoods.row_dimension();
    debug_assert_eq!(number_of_alleles, prior_pseudocounts.len(), "Must have one pseudocount per allele.");
    let mut dirichlet_posterior = vec![1.0; number_of_alleles];
    let mut allele_counts = vec![0.0; number_of_alleles];
    let mut scratch = vec![0.0; 2 * number_of_alleles];
    let mut new_dirichlet_posterior = vec![0.0; number_of_alleles];
    loop {
        get_effective_counts_into(log_likelihoods, &dirichlet_posterior, weights, &mut allele_counts, &mut scratch);
        // MathArrays.ebeAdd(alleleCounts, priorPseudocounts)
        for a in 0..number_of_alleles {
            new_dirichlet_posterior[a] = allele_counts[a] + prior_pseudocounts[a];
        }
        // MathArrays.distance1(dirichletPosterior, newDirichletPosterior)
        let mut distance1 = 0.0;
        for a in 0..number_of_alleles {
            distance1 += (dirichlet_posterior[a] - new_dirichlet_posterior[a]).abs();
        }
        let converged = distance1 / mathutils::sum(&new_dirichlet_posterior) < CONVERGENCE_THRESHOLD;
        std::mem::swap(&mut dirichlet_posterior, &mut new_dirichlet_posterior);
        // NaN anywhere makes the Java loop spin forever; bail out instead.
        if converged || distance1.is_nan() {
            break;
        }
    }
    dirichlet_posterior
}

fn get_effective_counts_into(
    log_likelihoods: &LogLikelihoodMatrix,
    dirichlet_prior: &[f64],
    weights: Option<&[f64]>,
    out: &mut [f64],
    scratch: &mut [f64],
) {
    let n = log_likelihoods.row_dimension();
    let (effective_log_weights, post) = scratch.split_at_mut(n);
    effective_log_multinomial_weights_into(dirichlet_prior, effective_log_weights);
    if log_likelihoods.column_dimension() == 0 {
        out.fill(0.0);
        return;
    }
    for read in 0..log_likelihoods.column_dimension() {
        read_posteriors(log_likelihoods, read, effective_log_weights, post);
        if let Some(w) = weights {
            let wr = w[read];
            for p in post.iter_mut() {
                *p *= wr;
            }
        }
        if read == 0 {
            out.copy_from_slice(post);
        } else {
            for (o, &p) in out.iter_mut().zip(post.iter()) {
                *o += p;
            }
        }
    }
}

/// `SomaticLikelihoodsEngine.getEffectiveCounts(logLikelihoods, dirichletPrior, weights)`:
/// expected allele counts (sum over reads of the read's allele responsibilities).
pub fn get_effective_counts(
    log_likelihoods: &LogLikelihoodMatrix,
    dirichlet_prior: &[f64],
    weights: Option<&[f64]>,
) -> Vec<f64> {
    let n = log_likelihoods.row_dimension();
    let mut out = vec![0.0; n];
    let mut scratch = vec![0.0; 2 * n];
    get_effective_counts_into(log_likelihoods, dirichlet_prior, weights, &mut out, &mut scratch);
    out
}

/// `SomaticLikelihoodsEngine.logEvidence(logLikelihoods, priorPseudocounts)`: variational lower bound on
/// the log evidence of the reads under a Dirichlet prior on allele fractions.
pub fn log_evidence(log_likelihoods: &LogLikelihoodMatrix, prior_pseudocounts: &[f64]) -> f64 {
    let number_of_alleles = log_likelihoods.row_dimension();
    debug_assert_eq!(number_of_alleles, prior_pseudocounts.len(), "Must have one pseudocount per allele.");
    let allele_fractions_posterior = allele_fractions_posterior(log_likelihoods, prior_pseudocounts, None);
    let prior_contribution = log_dirichlet_normalization(prior_pseudocounts);
    let posterior_contribution = -log_dirichlet_normalization(&allele_fractions_posterior);

    let mut log_allele_fractions = vec![0.0; number_of_alleles];
    effective_log_multinomial_weights_into(&allele_fractions_posterior, &mut log_allele_fractions);

    let mut responsibilities = vec![0.0; number_of_alleles];
    let mut likelihoods_and_entropy_contribution = 0.0;
    for r in 0..log_likelihoods.column_dimension() {
        read_posteriors(log_likelihoods, r, &log_allele_fractions, &mut responsibilities);
        // Arrays.stream(responsibilities).map(xLogx).sum(): a compensated DoubleStream sum
        let entropy_contribution = java_double_stream_sum(responsibilities.iter().map(|&x| x_log_x(x)));
        // likelihoodsContribution(logLikelihoodsForRead, responsibilities)
        let mut likelihoods_contribution = 0.0;
        for n in 0..number_of_alleles {
            likelihoods_contribution += if responsibilities[n] < NEGLIGIBLE_RESPONSIBILITY {
                0.0
            } else {
                log_likelihoods.get(n, r) * responsibilities[n]
            };
        }
        likelihoods_and_entropy_contribution += likelihoods_contribution - entropy_contribution;
    }
    prior_contribution + posterior_contribution + likelihoods_and_entropy_contribution
}

#[inline]
fn x_log_x(x: f64) -> f64 {
    if x < 1e-8 { 0.0 } else { x * x.ln() }
}

/// `SomaticLikelihoodsEngine.logDirichletNormalization(dirichletParams...)`:
/// log Γ(Σα) - Σ log Γ(α).
pub fn log_dirichlet_normalization(dirichlet_params: &[f64]) -> f64 {
    let log_numerator = log_gamma(mathutils::sum(dirichlet_params));
    let mut log_denominator = 0.0;
    for &a in dirichlet_params {
        log_denominator += log_gamma(a);
    }
    log_numerator - log_denominator
}

/// `Dirichlet(alpha).effectiveLogMultinomialWeights()`: E[log f] under a Dirichlet ("dirichlet
/// expectation of log"), as used throughout the somatic engines.
pub fn dirichlet_expectation_of_log(alpha: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0; alpha.len()];
    effective_log_multinomial_weights_into(alpha, &mut out);
    out
}

/// `Mutect2Engine.logLikelihoodRatio(int nRef, List<Byte> altQuals, int repeatFactor,
/// Optional<BetaDistributionShape> afPrior)`: the active-region log odds described in
/// docs/mutect/mutect.pdf. `repeat_factor` duplicates every alt qual that many times.
pub fn log_likelihood_ratio_with_prior(
    n_ref: i32,
    alt_quals: &[u8],
    repeat_factor: i32,
    af_prior: Option<BetaDistributionShape>,
) -> f64 {
    let n_alt = repeat_factor * alt_quals.len() as i32;
    let n = n_ref + n_alt;

    // Java: FastMath.exp(...)
    let f_tilde_ratio = (digamma_int(n_ref + 1) - digamma_int(n_alt + 1)).exp();

    let mut read_sum = 0.0;
    for &qual in alt_quals {
        let epsilon = qual_to_error_prob(qual);
        let z_bar_alt = (1.0 - epsilon) / (1.0 - epsilon + epsilon * f_tilde_ratio);
        let log_epsilon = qual_to_log_error_prob(qual as f64);
        let log_one_minus_epsilon = qual_to_log_prob(qual);
        read_sum += z_bar_alt * (log_one_minus_epsilon - log_epsilon) + fast_bernoulli_entropy(z_bar_alt);
    }

    let beta_entropy = match af_prior {
        Some(shape) => {
            let alpha = shape.alpha;
            let beta = shape.beta;
            log_gamma(alpha + beta) - log_gamma(alpha) - log_gamma(beta) - log_gamma(alpha + beta + n as f64)
                + log_gamma(alpha + n_alt as f64)
                + log_gamma(beta + n_ref as f64)
        }
        None => -((n + 1) as f64).ln() - binomial_coefficient_log(n, n_alt),
    };
    beta_entropy + read_sum * repeat_factor as f64
}

/// `Mutect2Engine.logLikelihoodRatio(int nRef, List<Byte> altQuals, int repeatFactor)`
/// (flat Beta(1,1) prior on the allele fraction).
pub fn log_likelihood_ratio_repeat(n_ref: i32, alt_quals: &[u8], repeat_factor: i32) -> f64 {
    log_likelihood_ratio_with_prior(n_ref, alt_quals, repeat_factor, None)
}

/// `Mutect2Engine.logLikelihoodRatio(int refCount, List<Byte> altQuals)`
pub fn log_likelihood_ratio(ref_count: i32, alt_quals: &[u8]) -> f64 {
    log_likelihood_ratio_repeat(ref_count, alt_quals, 1)
}

/// `Mutect2Engine.logLikelihoodRatio(int refCount, int altCount, double errorProbability)`:
/// constant error probability for `alt_count` alt reads.
pub fn log_likelihood_ratio_constant_error(ref_count: i32, alt_count: i32, error_probability: f64) -> f64 {
    let qual = mathutils::error_prob_to_qual(error_probability);
    log_likelihood_ratio_repeat(ref_count, &[qual], alt_count)
}
