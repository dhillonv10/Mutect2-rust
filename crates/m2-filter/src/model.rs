//! `tools/walkers/mutect/clustering`: `SomaticClusteringModel`, `BetaBinomialCluster`, `BinomialCluster`,
//! `Datum`. Operation order follows the Java code statement by statement, including where Java sums with
//! `DoubleStream.sum()` (compensated) versus a plain loop, and the iteration order of the
//! `HashMap<Integer, MutableDouble>` in `performEMIteration`.

use crate::cmath::{beta_binomial_log_probability, binomial_probability, digamma, log_gamma};
use crate::jmath::{self, stream_sum};
use crate::vcf::{is_symbolic, Record, Res};
use m2_genotype::javafmt::format_fixed;

/// `clustering.Datum`
#[derive(Clone, Copy, Debug)]
pub struct Datum {
    pub tumor_log_odds: f64,
    pub artifact_prob: f64,
    pub non_sequencing_error_prob: f64,
    pub alt_count: i32,
    pub total_count: i32,
    pub indel_length: i32,
}

impl Datum {
    pub fn new(tumor_log_odds: f64, artifact_prob: f64, non_somatic_prob: f64, alt_count: i32, total_count: i32, indel_length: i32) -> Self {
        Datum { tumor_log_odds, artifact_prob, alt_count, total_count, indel_length, non_sequencing_error_prob: 1.0 - (1.0 - artifact_prob) * (1.0 - non_somatic_prob) }
    }
}

/// `SomaticLikelihoodsEngine.logDirichletNormalization` with the bit-exact commons-math `logGamma`
fn log_dirichlet_normalization(a: f64, b: f64) -> f64 {
    let log_numerator = log_gamma(jmath::sum(&[a, b]));
    let log_denominator = jmath::sum(&[log_gamma(a), log_gamma(b)]);
    log_numerator - log_denominator
}

/// `BetaBinomialCluster.correctedLogLikelihood(datum, betaDistributionShape)`
fn corrected_log_likelihood(datum: &Datum, alpha: f64, beta: f64) -> f64 {
    let alt = datum.alt_count as f64;
    let rf = (datum.total_count - datum.alt_count) as f64;
    let g = log_dirichlet_normalization;
    // logOddsCorrection(FLAT_BETA, shape, altCount, refCount)
    datum.tumor_log_odds + (g(alpha, beta) - g(alpha + alt, beta + rf) - g(1.0, 1.0) + g(1.0 + alt, 1.0 + rf))
}

/// `AlleleFractionCluster` implementations
#[derive(Clone, Debug)]
pub enum Cluster {
    /// `BetaBinomialCluster`
    BetaBinomial { alpha: f64, beta: f64 },
    /// `BinomialCluster` (stores the fuzzy-binomial beta shape)
    Binomial { alpha: f64, beta: f64 },
}

const STD_DEV_OVER_MEAN: f64 = 0.01;

/// `BinomialCluster.getFuzzyBinomial`
fn fuzzy_binomial(unbounded_mean: f64) -> (f64, f64) {
    let mean = jmath::jmin(unbounded_mean, 1.0 - STD_DEV_OVER_MEAN);
    let alpha_plus_beta = ((1.0 - mean) / (mean * (STD_DEV_OVER_MEAN * STD_DEV_OVER_MEAN))) - 1.0;
    let alpha = mean * alpha_plus_beta;
    let beta = alpha_plus_beta - alpha;
    (alpha, beta)
}

impl Cluster {
    pub fn binomial(mean: f64) -> Cluster {
        let (alpha, beta) = fuzzy_binomial(mean);
        Cluster::Binomial { alpha, beta }
    }

    fn shape(&self) -> (f64, f64) {
        match *self {
            Cluster::BetaBinomial { alpha, beta } | Cluster::Binomial { alpha, beta } => (alpha, beta),
        }
    }

    pub fn corrected_log_likelihood(&self, datum: &Datum) -> f64 {
        let (a, b) = self.shape();
        corrected_log_likelihood(datum, a, b)
    }

    pub fn log_likelihood(&self, total_count: i32, alt_count: i32) -> f64 {
        let (a, b) = self.shape();
        beta_binomial_log_probability(a, b, total_count, alt_count)
    }

    pub fn learn(&mut self, data: &[Datum], responsibilities: &[f64]) {
        match self {
            Cluster::BetaBinomial { alpha, beta } => {
                const RATE: f64 = 0.01;
                const NUM_EPOCHS: usize = 10;
                let mut a = *alpha;
                let mut b = *beta;
                for _ in 0..NUM_EPOCHS {
                    for (n, datum) in data.iter().enumerate() {
                        let alt = datum.alt_count;
                        let rf = datum.total_count - alt;
                        let digamma_of_total_plus_alpha_plus_beta = digamma(datum.total_count as f64 + a + b);
                        let digamma_of_alpha_plus_beta = digamma(a + b);
                        let alpha_gradient = digamma(a + alt as f64) - digamma_of_total_plus_alpha_plus_beta - digamma(a) + digamma_of_alpha_plus_beta;
                        let beta_gradient = digamma(b + rf as f64) - digamma_of_total_plus_alpha_plus_beta - digamma(b) + digamma_of_alpha_plus_beta;
                        a = jmath::jmax(a + RATE * alpha_gradient * responsibilities[n], 1.0);
                        b = jmath::jmax(b + RATE * beta_gradient * responsibilities[n], 0.5);
                    }
                }
                *alpha = a;
                *beta = b;
            }
            Cluster::Binomial { alpha, beta } => {
                let alt_count = stream_sum(data.iter().enumerate().map(|(n, d)| d.alt_count as f64 * responsibilities[n])) + 0.0001;
                let total_count = stream_sum(data.iter().enumerate().map(|(n, d)| d.total_count as f64 * responsibilities[n])) + 0.0001;
                let (a, b) = fuzzy_binomial(alt_count / total_count);
                *alpha = a;
                *beta = b;
            }
        }
    }

    /// `toString()`
    pub fn describe(&self) -> String {
        match *self {
            Cluster::BetaBinomial { alpha, beta } => format!("alpha = {}, beta = {}", format_fixed(alpha, 2), format_fixed(beta, 2)),
            Cluster::Binomial { alpha, beta } => format!("mean = {}", format_fixed(alpha / (alpha + beta), 3)),
        }
    }
}

/// The parameters of `M2FiltersArgumentCollection` the model reads.
#[derive(Clone, Copy, Debug)]
pub struct ModelParams {
    pub log_snv_prior: f64,
    pub log_indel_prior: f64,
    pub initial_log_prior_of_variant_versus_artifact: f64,
}

const MAX_INDEL_SIZE_IN_PRIOR_MAP: i32 = 10;
const NUM_INITIALIZATION_QUANTILES: usize = 50;
const MIN_QUANTILE_INDEX_FOR_MAKING_CLUSTER: usize = 5; // (int) (0.1 * 50)
const INITIAL_HIGH_AF_WEIGHT: f64 = 0.01;
const MAX_FRACTION_OF_BACKGROUND_TO_SPLIT_OFF: f64 = 0.9;
const REGULARIZING_PSEUDOCOUNT: f64 = 1.0;
const NUM_ITERATIONS: usize = 5;
const MAX_BINOMIAL_CLUSTERS: usize = 5;
const OBVIOUS_ARTIFACT_PROBABILITY_THRESHOLD: f64 = 0.9;

/// Iteration order of a `java.util.HashMap<Integer, V>` built by inserting `keys` in the given order
/// (distinct keys; no tree bins, which would need 8 colliding keys).
fn java_int_hashmap_order(keys: &[i32]) -> Vec<usize> {
    let mut cap = 16usize;
    while keys.len() as f64 > 0.75 * cap as f64 {
        cap *= 2;
    }
    // resize() preserves the relative order of the entries of a bin, so the final order is by bucket
    // index and, within a bucket, by insertion order
    let mut idx: Vec<usize> = (0..keys.len()).collect();
    let bucket = |k: i32| {
        let h = k as u32;
        ((h ^ (h >> 16)) as usize) & (cap - 1)
    };
    idx.sort_by_key(|&i| bucket(keys[i]));
    idx
}

/// `SomaticClusteringModel`
#[derive(Clone, Debug)]
pub struct SomaticClusteringModel {
    clusters_have_been_initialized: bool,
    /// `Int2DoubleArrayMap logVariantPriors` (insertion ordered)
    log_variant_priors: std::cell::RefCell<Vec<(i32, f64)>>,
    log_variant_vs_artifact_prior: f64,
    callable_sites: Option<f64>,
    log_cluster_weights: Vec<f64>,
    data: Vec<Datum>,
    clusters: Vec<Cluster>,
    obvious_artifact_count: i32,
    /// set when the stats file reports fewer than one callable site (GATK logs a warning)
    pub no_callable_sites_warning: bool,
}

impl SomaticClusteringModel {
    /// `callable_sites_from_stats`: the `callable` statistic of the Mutect2 `.stats` file, if present.
    pub fn new(p: &ModelParams, callable_sites_from_stats: Option<f64>) -> Self {
        let mut log_variant_priors: Vec<(i32, f64)> = (-MAX_INDEL_SIZE_IN_PRIOR_MAP..=MAX_INDEL_SIZE_IN_PRIOR_MAP).map(|n| (n, p.log_indel_prior)).collect();
        log_variant_priors.iter_mut().find(|(k, _)| *k == 0).unwrap().1 = p.log_snv_prior;
        let no_callable_sites = callable_sites_from_stats.is_some_and(|c| c < 1.0);
        SomaticClusteringModel {
            clusters_have_been_initialized: false,
            log_variant_priors: std::cell::RefCell::new(log_variant_priors),
            log_variant_vs_artifact_prior: p.initial_log_prior_of_variant_versus_artifact,
            callable_sites: if no_callable_sites { None } else { callable_sites_from_stats },
            log_cluster_weights: vec![jmath::log1p(INITIAL_HIGH_AF_WEIGHT), jmath::log(INITIAL_HIGH_AF_WEIGHT)],
            data: Vec::new(),
            clusters: vec![Cluster::BetaBinomial { alpha: 1.0, beta: 1.0 }, Cluster::BetaBinomial { alpha: 10.0, beta: 1.0 }],
            obvious_artifact_count: 0,
            no_callable_sites_warning: no_callable_sites,
        }
    }

    /// `indelLength(vc, altIndex)`
    pub fn indel_length(vc: &Record, alt_index: usize) -> i32 {
        vc.alleles[alt_index + 1].len() as i32 - vc.alleles[0].len() as i32
    }

    /// `record(tumorADs, tumorLogOdds, artifactProbabilities, nonSomaticProbabilities, vc)`
    pub fn record(&mut self, tumor_ads: &mut [i32], tumor_log_odds: &[f64], artifact_probabilities: Option<&[f64]>, non_somatic_probabilities: Option<&[f64]>, vc: &Record) -> Res<()> {
        if tumor_ads.len() != vc.n_alleles() {
            return Err("tumorADs must have one entry per allele including the ref allele".into());
        }
        for i in vc.symbolic_alt_indices() {
            tumor_ads[i + 1] = 0;
        }
        let total_ad: i32 = tumor_ads.iter().map(|&x| x as i64).sum::<i64>() as i32;
        let at = |name: &str, l: Option<&[f64]>, i: usize| -> Res<f64> {
            l.and_then(|l| l.get(i).copied()).ok_or_else(|| format!("no {name} probability for alt allele {i} at {}:{} (GATK fails here too)", vc.contig, vc.pos).into())
        };
        for i in 0..tumor_log_odds.len() {
            let Some(allele) = vc.alleles.get(i + 1) else { return Err(format!("TLOD has more values than alt alleles at {}:{}", vc.contig, vc.pos).into()) };
            if !is_symbolic(allele) {
                let artifact = at("artifact", artifact_probabilities, i)?;
                if artifact > OBVIOUS_ARTIFACT_PROBABILITY_THRESHOLD {
                    self.obvious_artifact_count += 1;
                    continue;
                }
                let non_somatic = at("non-somatic", non_somatic_probabilities, i)?;
                if non_somatic > OBVIOUS_ARTIFACT_PROBABILITY_THRESHOLD {
                    continue;
                }
                self.data.push(Datum::new(tumor_log_odds[i], artifact, non_somatic, tumor_ads[i + 1], total_ad, Self::indel_length(vc, i)));
            }
        }
        Ok(())
    }

    pub fn log_prior_of_variant_versus_artifact(&self) -> f64 {
        self.log_variant_vs_artifact_prior
    }

    /// `getLogPriorOfSomaticVariant(vc, altIndex)`
    pub fn log_prior_of_somatic_variant_at(&self, vc: &Record, alt_index: usize) -> f64 {
        self.log_prior_of_somatic_variant(Self::indel_length(vc, alt_index))
    }

    /// `getLogPriorOfSomaticVariant(indelLength)`. As in Java, a length missing from the map is inserted
    /// with the minimum of the current values and is never updated by later EM iterations.
    pub fn log_prior_of_somatic_variant(&self, indel_length: i32) -> f64 {
        let mut priors = self.log_variant_priors.borrow_mut();
        let v = match priors.iter().find(|(k, _)| *k == indel_length) {
            Some((_, v)) => *v,
            None => {
                let mut m = priors[0].1;
                for (_, v) in priors.iter() {
                    m = jmath::jmin(m, *v);
                }
                priors.push((indel_length, m));
                m
            }
        };
        v + if indel_length == 0 { jmath::LOG_ONE_THIRD } else { 0.0 }
    }

    /// `probabilityOfSequencingError(datum)`
    pub fn probability_of_sequencing_error(&self, datum: &Datum) -> f64 {
        let log_cluster_likelihoods: Vec<f64> = (0..self.clusters.len()).map(|c| self.log_cluster_weights[c] + self.clusters[c].corrected_log_likelihood(datum)).collect();
        let variant_log_likelihood = jmath::log_sum_exp(&log_cluster_likelihoods);
        posterior_probability_of_error(variant_log_likelihood, self.log_prior_of_somatic_variant(datum.indel_length))
    }

    fn probability_of_somatic_variant(&self, datum: &Datum) -> f64 {
        let artifact_prob = datum.artifact_prob;
        let non_somatic_prob = datum.non_sequencing_error_prob;
        let sequencing_error_prob = self.probability_of_sequencing_error(datum);
        (1.0 - artifact_prob) * (1.0 - non_somatic_prob) * (1.0 - sequencing_error_prob)
    }

    fn initialize_clusters(&mut self) {
        let somatic_probs: Vec<f64> = self.data.iter().map(|d| self.probability_of_somatic_variant(d)).collect();
        let mut previous_bic = f64::NEG_INFINITY;
        for _cluster in 0..MAX_BINOMIAL_CLUSTERS {
            let old_log_cluster_weights = self.log_cluster_weights.clone();
            let background_probs_given_somatic: Vec<f64> = self.data.iter().map(|d| self.background_prob_given_somatic(d.total_count, d.alt_count)).collect();
            let background_probs: Vec<f64> = somatic_probs.iter().zip(&background_probs_given_somatic).map(|(a, b)| a * b).collect();
            let allele_fraction_quantiles = self.calculate_allele_fraction_quantiles();

            let total_quantile_background_responsibilities = self.calculate_quantile_background_responsibilities(&allele_fraction_quantiles, &background_probs);
            let peaks_and_masses = calculate_peaks_and_masses(&allele_fraction_quantiles, &total_quantile_background_responsibilities);
            if peaks_and_masses.is_empty() {
                break;
            }
            // sorted(comparingDouble(right).reversed()).findFirst(): stable, so the first of equal maxima
            let mut biggest = peaks_and_masses[0];
            for pm in &peaks_and_masses[1..] {
                if pm.1.total_cmp(&biggest.1) == std::cmp::Ordering::Greater {
                    biggest = *pm;
                }
            }
            if biggest.0 < allele_fraction_quantiles[MIN_QUANTILE_INDEX_FOR_MAKING_CLUSTER.min(allele_fraction_quantiles.len() - 1)] {
                break;
            }
            let total_mass = stream_sum(peaks_and_masses.iter().map(|p| p.1));
            let fraction_of_background_to_split = jmath::jmin(MAX_FRACTION_OF_BACKGROUND_TO_SPLIT_OFF, biggest.1 / total_mass);
            let new_cluster_log_weight = jmath::log(fraction_of_background_to_split) + self.log_cluster_weights[0];
            let new_background_weight = jmath::log1p(fraction_of_background_to_split) + self.log_cluster_weights[0];
            self.clusters.push(Cluster::binomial(biggest.0));
            self.log_cluster_weights.push(new_cluster_log_weight);
            self.log_cluster_weights[0] = new_background_weight;

            for _ in 0..NUM_ITERATIONS {
                self.perform_em_iteration(false);
            }

            let log_likelihoods_given_somatic: Vec<f64> = self.data.iter().map(|d| self.log_likelihood_given_somatic(d.total_count, d.alt_count)).collect();
            let weighted: Vec<f64> = somatic_probs.iter().zip(&log_likelihoods_given_somatic).map(|(a, b)| a * b).collect();
            let weighted_log_likelihood = jmath::sum(&weighted);
            let effective_somatic_count = jmath::sum(&somatic_probs);
            let num_parameters = 2.0 * self.clusters.len() as f64;

            let current_bic = weighted_log_likelihood - num_parameters * jmath::log(effective_somatic_count);
            if current_bic < previous_bic {
                self.clusters.pop();
                self.log_cluster_weights = old_log_cluster_weights;
                break;
            }
            previous_bic = current_bic;
        }
        self.clusters_have_been_initialized = true;
    }

    fn calculate_allele_fraction_quantiles(&self) -> Vec<f64> {
        let mut afs: Vec<(f64, f64)> = self.data.iter().map(|d| (d.alt_count as f64 / d.total_count as f64, self.probability_of_somatic_variant(d))).collect();
        afs.sort_by(|a, b| a.0.total_cmp(&b.0));
        let total_somatic_prob = stream_sum(afs.iter().map(|p| p.1));
        let mut cumulative_prob = 0.0;
        let quantile_step = total_somatic_prob / NUM_INITIALIZATION_QUANTILES as f64;
        let mut quantile_prob = quantile_step;
        let mut list: Vec<f64> = Vec::with_capacity(NUM_INITIALIZATION_QUANTILES);
        for p in &afs {
            cumulative_prob += p.1;
            if cumulative_prob > quantile_prob {
                list.push(p.0);
                while cumulative_prob > quantile_prob {
                    quantile_prob += quantile_step;
                }
            }
        }
        // distinct() (Double.equals: bit pattern, all NaNs equal)
        let mut out: Vec<f64> = Vec::new();
        for v in list {
            let key = if v.is_nan() { f64::NAN.to_bits() } else { v.to_bits() };
            if !out.iter().any(|o: &f64| (if o.is_nan() { f64::NAN.to_bits() } else { o.to_bits() }) == key) {
                out.push(v);
            }
        }
        out
    }

    fn calculate_quantile_background_responsibilities(&self, allele_fraction_quantiles: &[f64], background_probs: &[f64]) -> Vec<f64> {
        let mut total = vec![0.0; allele_fraction_quantiles.len()];
        for (n, datum) in self.data.iter().enumerate() {
            let background_prob = background_probs[n];
            for (q, &f) in allele_fraction_quantiles.iter().enumerate() {
                let r = binomial_probability(datum.total_count, datum.alt_count, f);
                total[q] += r * background_prob * (datum.total_count + 1) as f64;
            }
        }
        total
    }

    /// `learnAndClearAccumulatedData()`
    pub fn learn_and_clear_accumulated_data(&mut self) {
        if !self.clusters_have_been_initialized {
            self.initialize_clusters();
        }
        for _ in 0..NUM_ITERATIONS {
            self.perform_em_iteration(true);
        }
        self.data.clear();
        self.obvious_artifact_count = 0;
    }

    fn perform_em_iteration(&mut self, update_somatic_priors: bool) {
        // HashMap<Integer, MutableDouble>: keys -10..10 inserted in order, then putIfAbsent of new lengths
        let mut count_keys: Vec<i32> = (-MAX_INDEL_SIZE_IN_PRIOR_MAP..=MAX_INDEL_SIZE_IN_PRIOR_MAP).collect();
        let mut count_values: Vec<f64> = vec![0.0; count_keys.len()];
        let n_clusters = self.clusters.len();
        let mut responsibilities: Vec<Vec<f64>> = Vec::with_capacity(self.data.len());
        let mut total_cluster_responsibilities = vec![0.0; n_clusters];
        for datum in &self.data {
            let somatic_prob = self.probability_of_somatic_variant(datum);
            let indel_length = datum.indel_length;
            let ki = match count_keys.iter().position(|&k| k == indel_length) {
                Some(i) => i,
                None => {
                    count_keys.push(indel_length);
                    count_values.push(0.0);
                    count_keys.len() - 1
                }
            };
            count_values[ki] += somatic_prob;

            let cluster_log_likelihoods: Vec<f64> = (0..n_clusters).map(|c| self.log_cluster_weights[c] + self.clusters[c].log_likelihood(datum.total_count, datum.alt_count)).collect();
            let cluster_responsibilities_if_somatic = jmath::normalize_from_log_to_linear_space(&cluster_log_likelihoods);
            let cluster_responsibilities: Vec<f64> = cluster_responsibilities_if_somatic.iter().map(|&x| x * somatic_prob).collect();
            for c in 0..n_clusters {
                total_cluster_responsibilities[c] += cluster_responsibilities[c];
            }
            responsibilities.push(cluster_responsibilities);
        }
        for x in total_cluster_responsibilities.iter_mut() {
            *x += REGULARIZING_PSEUDOCOUNT;
        }
        self.log_cluster_weights = jmath::normalize_sum_to_one(&total_cluster_responsibilities).into_iter().map(jmath::log).collect();

        let technical_artifact_count = self.obvious_artifact_count as f64 + stream_sum(self.data.iter().map(|d| d.artifact_prob));
        let order = java_int_hashmap_order(&count_keys);
        let variant_count = stream_sum(order.iter().map(|&i| count_values[i]));

        if update_somatic_priors {
            self.log_variant_vs_artifact_prior = jmath::log((variant_count + REGULARIZING_PSEUDOCOUNT) / (variant_count + technical_artifact_count + REGULARIZING_PSEUDOCOUNT * 2.0));

            if let Some(callable) = self.callable_sites {
                for n in -MAX_INDEL_SIZE_IN_PRIOR_MAP..=MAX_INDEL_SIZE_IN_PRIOR_MAP {
                    let count = count_values[count_keys.iter().position(|&k| k == n).unwrap()];
                    let empirical_ratio = count / callable;
                    let v = jmath::log(jmath::jmax(empirical_ratio, if n == 0 { 1.0e-8 } else { 1.0e-9 }));
                    self.log_variant_priors.borrow_mut().iter_mut().find(|(k, _)| *k == n).unwrap().1 = v;
                }
            }
        }

        for n in 0..n_clusters {
            let responsibilities_for_this_cluster: Vec<f64> = responsibilities.iter().map(|a| a[n]).collect();
            let data = std::mem::take(&mut self.data);
            self.clusters[n].learn(&data, &responsibilities_for_this_cluster);
            self.data = data;
        }
    }

    /// `logLikelihoodGivenSomatic(totalCount, altCount)`
    pub fn log_likelihood_given_somatic(&self, total_count: i32, alt_count: i32) -> f64 {
        let l: Vec<f64> = (0..self.clusters.len()).map(|c| self.log_cluster_weights[c] + self.clusters[c].log_likelihood(total_count, alt_count)).collect();
        jmath::log_sum_exp(&l)
    }

    fn background_prob_given_somatic(&self, total_count: i32, alt_count: i32) -> f64 {
        let l: Vec<f64> = (0..self.clusters.len()).map(|c| self.log_cluster_weights[c] + self.clusters[c].log_likelihood(total_count, alt_count)).collect();
        jmath::normalize_from_log_to_linear_space(&l)[0]
    }

    /// `clusteringMetadata()`: (key, value) pairs written as `#<METADATA>key=value`
    pub fn clustering_metadata(&self) -> Vec<(String, String)> {
        let mut result = Vec::new();
        for n in -MAX_INDEL_SIZE_IN_PRIOR_MAP..=MAX_INDEL_SIZE_IN_PRIOR_MAP {
            let log_prior = self.log_variant_priors.borrow().iter().find(|(k, _)| *k == n).unwrap().1;
            let typ = if n == 0 { "SNV".to_string() } else { format!("{} of length {}", if n < 0 { "deletion" } else { "insertion" }, n.abs()) };
            result.push((format!("Ln prior of {typ}"), jmath::double_to_string(log_prior)));
        }
        let w = |c: usize| format!("weight = {}, {}", format_fixed(jmath::exp(self.log_cluster_weights[c]), 4), self.clusters[c].describe());
        result.push(("Background beta-binomial cluster".to_string(), w(0)));
        result.push(("High-AF beta-binomial cluster".to_string(), w(1)));
        let mut rest: Vec<usize> = (2..self.clusters.len()).collect();
        rest.sort_by(|&a, &b| (-self.log_cluster_weights[a]).total_cmp(&(-self.log_cluster_weights[b])));
        for c in rest {
            result.push(("Binomial cluster".to_string(), w(c)));
        }
        result
    }
}

/// `Mutect2FilteringEngine.posteriorProbabilityOfError(logOddsOfRealVersusError, logPriorOfReal)`
pub fn posterior_probability_of_error(log_odds_of_real_versus_error: f64, log_prior_of_real: f64) -> f64 {
    let unweighted = [log_odds_of_real_versus_error + log_prior_of_real, jmath::log1mexp(log_prior_of_real)];
    jmath::normalize_from_log_to_linear_space(&unweighted)[1]
}

/// `calculatePeaksAndMasses`
fn calculate_peaks_and_masses(allele_fraction_quantiles: &[f64], total_quantile_responsibilities: &[f64]) -> Vec<(f64, f64)> {
    let mut peaks_and_masses = Vec::new();
    let mut current_peak_mass = 0.0;
    let mut current_peak = 0.0;
    let mut current_peak_responsibility = 0.0;
    let n = allele_fraction_quantiles.len();
    for q in 0..n {
        let left_responsibility = if q == 0 { 0.0 } else { total_quantile_responsibilities[q - 1] };
        let responsibility = total_quantile_responsibilities[q];
        let right_responsibility = if q == n - 1 { 0.0 } else { total_quantile_responsibilities[q + 1] };

        let left_allele_fraction = if q == 0 { 0.0 } else { allele_fraction_quantiles[q - 1] };
        let allele_fraction = allele_fraction_quantiles[q];

        current_peak_mass += (allele_fraction - left_allele_fraction) * (left_responsibility + responsibility) / 2.0;

        if responsibility > current_peak_responsibility {
            current_peak = allele_fraction;
            current_peak_responsibility = responsibility;
        }

        use std::cmp::Ordering::*;
        let left_compare = responsibility.total_cmp(&left_responsibility);
        let right_compare = responsibility.total_cmp(&right_responsibility);
        let local_min = (left_compare == Less && right_compare != Greater) || (left_compare != Greater && right_compare == Less);

        if (local_min && q > 0) || q == n - 1 {
            peaks_and_masses.push((current_peak, current_peak_mass));
            current_peak_mass = 0.0;
            current_peak = allele_fraction;
            current_peak_responsibility = responsibility;
        }
    }
    peaks_and_masses
}
