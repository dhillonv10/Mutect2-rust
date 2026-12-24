//! `Mutect2FilteringEngine`, `ErrorProbabilities`, `ThresholdCalculator`, `FilteringOutputStats`,
//! `FilterStats` and the four-pass driver of `FilterMutectCalls`.

use crate::filters::{remove_data_for_symbolic_alleles, tumor_log_odds, ErrorType, Filter, FilterCtx, RefWindow};
use crate::jmath;
use crate::model::{ModelParams, SomaticClusteringModel};
use crate::orientation::ArtifactPriorCollection;
use crate::tables;
use crate::vcf::{self, is_symbolic, Record, Res, VcfFile};
use std::collections::{HashMap, HashSet};
use std::io::Write;
use std::path::{Path, PathBuf};

pub const EPSILON: f64 = 1.0e-10;
pub const MIN_REPORTABLE_ERROR_PROBABILITY: f64 = 0.1;

/// `ThresholdCalculator.Strategy`
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Strategy {
    Constant,
    FalseDiscoveryRate,
    OptimalFScore,
}

/// `M2FiltersArgumentCollection` (same defaults as GATK 4.6.1.0)
#[derive(Clone, Debug)]
pub struct FilterArgs {
    pub threshold_strategy: Strategy,
    pub f_score_beta: f64,
    pub max_false_discovery_rate: f64,
    pub initial_posterior_threshold: f64,
    pub mitochondria: bool,
    pub microbial: bool,
    pub max_events_in_region: i32,
    pub max_events_in_haplotype: i32,
    pub num_alt_alleles_threshold: i32,
    pub unique_alt_read_count: i32,
    /// -1 = not set: 30, or 20 in microbial mode
    pub min_median_mapping_quality: i32,
    pub min_median_base_quality: i32,
    pub max_median_fragment_length_difference: i32,
    pub min_median_read_position: i32,
    pub n_ratio: f64,
    pub min_reads_on_each_strand: i32,
    pub min_af: f64,
    pub contamination_tables: Vec<PathBuf>,
    pub contamination_estimate: f64,
    pub tumor_segmentation_tables: Vec<PathBuf>,
    pub read_orientation_prior_tar_gzs: Vec<PathBuf>,
    /// natural log; `None` = mode default
    pub log_snv_prior: Option<f64>,
    pub log_indel_prior: Option<f64>,
    pub initial_log_prior_of_variant_versus_artifact: f64,
    pub normal_pileup_p_value_threshold: f64,
    pub min_slippage_length: i32,
    pub slippage_rate: f64,
    pub max_distance_to_filtered_call_on_same_haplotype: i32,
    pub long_indel_length: i32,
}

impl Default for FilterArgs {
    fn default() -> Self {
        FilterArgs {
            threshold_strategy: Strategy::OptimalFScore,
            f_score_beta: 1.0,
            max_false_discovery_rate: 0.05,
            initial_posterior_threshold: 0.1,
            mitochondria: false,
            microbial: false,
            max_events_in_region: 3,
            max_events_in_haplotype: 2,
            num_alt_alleles_threshold: 1,
            unique_alt_read_count: 0,
            min_median_mapping_quality: -1,
            min_median_base_quality: 20,
            max_median_fragment_length_difference: 10000,
            min_median_read_position: 1,
            n_ratio: f64::INFINITY,
            min_reads_on_each_strand: 0,
            min_af: 0.0,
            contamination_tables: Vec::new(),
            contamination_estimate: 0.0,
            tumor_segmentation_tables: Vec::new(),
            read_orientation_prior_tar_gzs: Vec::new(),
            log_snv_prior: None,
            log_indel_prior: None,
            initial_log_prior_of_variant_versus_artifact: jmath::log10_to_log(-1.0),
            normal_pileup_p_value_threshold: 0.001,
            min_slippage_length: 8,
            slippage_rate: 0.1,
            max_distance_to_filtered_call_on_same_haplotype: 100,
            long_indel_length: 5,
        }
    }
}

impl FilterArgs {
    /// `getLogSnvPrior()`
    pub fn get_log_snv_prior(&self) -> f64 {
        self.log_snv_prior.unwrap_or_else(|| jmath::log10_to_log(if self.mitochondria { -2.5 } else { -6.0 }))
    }

    /// `getLogIndelPrior()`
    pub fn get_log_indel_prior(&self) -> f64 {
        self.log_indel_prior.unwrap_or_else(|| jmath::log10_to_log(if self.mitochondria { -3.75 } else { -7.0 }))
    }

    /// `getMinMedianMappingQuality()`
    pub fn get_min_median_mapping_quality(&self) -> i32 {
        if self.min_median_mapping_quality >= 0 { self.min_median_mapping_quality } else if self.microbial { 20 } else { 30 }
    }
}

/// `ErrorProbabilities`
pub struct ErrorProbabilities {
    /// (filter index, per-allele probabilities) for every filter that was evaluated, in filter order
    pub by_filter: Vec<(usize, Vec<f64>)>,
    by_type: [Option<Vec<f64>>; 3],
    pub combined: Vec<f64>,
}

/// `ErrorProbabilities.transpose` followed by a per-allele reduction
fn transpose<T: Clone>(lists: &[Vec<T>]) -> Res<Vec<Vec<T>>> {
    if lists.is_empty() {
        return Ok(Vec::new());
    }
    if lists.iter().any(|l| l.len() != lists[0].len()) {
        return Err("lists are not the same size".into());
    }
    Ok((0..lists[0].len()).map(|n| lists.iter().map(|l| l[n].clone()).collect()).collect())
}

impl ErrorProbabilities {
    pub fn new(filters: &[Filter], vc: &Record, ctx: &FilterCtx, ref_window: Option<&RefWindow>) -> Res<Self> {
        let at = |e: Box<dyn std::error::Error + Send + Sync>| -> Box<dyn std::error::Error + Send + Sync> { format!("{}:{}: {e}", vc.contig, vc.pos).into() };
        let mut by_filter = Vec::new();
        for (i, f) in filters.iter().enumerate() {
            let p = f.error_probabilities(vc, ctx, ref_window)?;
            if !p.is_empty() {
                by_filter.push((i, remove_data_for_symbolic_alleles(vc, &p, false)));
            }
        }
        let mut by_type: [Option<Vec<f64>>; 3] = [None, None, None];
        for t in [ErrorType::Artifact, ErrorType::NonSomatic, ErrorType::Sequencing] {
            let lists: Vec<Vec<f64>> = by_filter.iter().filter(|(i, _)| filters[*i].error_type() == t).map(|(_, v)| v.clone()).collect();
            if lists.is_empty() {
                continue;
            }
            let per_allele = transpose(&lists).map_err(at)?;
            by_type[t as usize] = Some(
                per_allele
                    .into_iter()
                    .map(|l| {
                        let mut m: Option<f64> = None;
                        for x in l {
                            m = Some(match m {
                                None => x,
                                Some(m) => {
                                    if x.total_cmp(&m) == std::cmp::Ordering::Greater { x } else { m }
                                }
                            });
                        }
                        m.unwrap_or(0.0)
                    })
                    .collect(),
            );
        }
        // Java iterates a HashMap<ErrorType, ..> here (identity hash codes: no defined order). The order
        // only affects the association of a product of at most three factors; we use declaration order.
        let present: Vec<Vec<f64>> = by_type.iter().flatten().cloned().collect();
        let combined = transpose(&present)
            .map_err(at)?
            .into_iter()
            .map(|allele_probabilities| {
                let mut true_prob = 1.0;
                for p in allele_probabilities {
                    true_prob *= 1.0 - p;
                }
                jmath::jmax(jmath::jmin(1.0 - true_prob, 1.0), 0.0)
            })
            .collect();
        Ok(ErrorProbabilities { by_filter, by_type, combined })
    }

    pub fn technical_artifact_probabilities(&self) -> Option<&[f64]> {
        self.by_type[ErrorType::Artifact as usize].as_deref()
    }

    pub fn non_somatic_probabilities(&self) -> Option<&[f64]> {
        self.by_type[ErrorType::NonSomatic as usize].as_deref()
    }
}

/// `ThresholdCalculator`
pub struct ThresholdCalculator {
    strategy: Strategy,
    max_false_discovery_rate: f64,
    f_score_beta: f64,
    threshold: f64,
    error_probabilities: Vec<f64>,
}

impl ThresholdCalculator {
    pub fn new(strategy: Strategy, initial_threshold: f64, max_false_discovery_rate: f64, f_score_beta: f64) -> Self {
        ThresholdCalculator { strategy, max_false_discovery_rate, f_score_beta, threshold: initial_threshold, error_probabilities: Vec::new() }
    }

    pub fn threshold(&self) -> f64 {
        self.threshold
    }

    pub fn relearn_threshold_and_clear_accumulated_probabilities(&mut self) {
        match self.strategy {
            Strategy::Constant => {}
            Strategy::FalseDiscoveryRate => self.threshold = calculate_threshold_based_on_false_discovery_rate(&mut self.error_probabilities, self.max_false_discovery_rate),
            Strategy::OptimalFScore => self.threshold = calculate_threshold_based_on_optimal_f_score(&mut self.error_probabilities, self.f_score_beta),
        }
        self.error_probabilities.clear();
    }
}

/// `ThresholdCalculator.calculateThresholdBasedOnOptimalFScore`
pub fn calculate_threshold_based_on_optimal_f_score(posteriors: &mut [f64], beta: f64) -> f64 {
    posteriors.sort_by(|a, b| a.total_cmp(b));
    let expected_true_positives = jmath::stream_sum(posteriors.iter().map(|p| 1.0 - p));
    let mut true_positives = 0.0f64;
    let mut false_positives = 0.0f64;
    let mut false_negatives = expected_true_positives;
    let mut optimal_index_inclusive: i64 = -1;
    let mut optimal_f_score = 0.0;
    let n_total = posteriors.len();
    for n in 0..n_total {
        true_positives += 1.0 - posteriors[n];
        false_positives += posteriors[n];
        false_negatives -= 1.0 - posteriors[n];
        let f = (1.0 + beta * beta) * true_positives / ((1.0 + beta * beta) * true_positives + beta * beta * false_negatives + false_positives);
        if f >= optimal_f_score {
            optimal_index_inclusive = n as i64;
            optimal_f_score = f;
        }
    }
    if optimal_index_inclusive == -1 {
        0.0
    } else if optimal_index_inclusive == n_total as i64 - 1 {
        1.0
    } else {
        posteriors[optimal_index_inclusive as usize]
    }
}

/// `ThresholdCalculator.calculateThresholdBasedOnFalseDiscoveryRate`
pub fn calculate_threshold_based_on_false_discovery_rate(posteriors: &mut [f64], requested_fpr: f64) -> f64 {
    posteriors.sort_by(|a, b| a.total_cmp(b));
    let mut cumulative_expected_fps = 0.0;
    for i in 0..posteriors.len() {
        let posterior = posteriors[i];
        let expected_fpr = (cumulative_expected_fps + posterior) / (i + 1) as f64;
        if expected_fpr > requested_fpr {
            return if i > 0 { posteriors[i - 1] } else { 0.0 };
        }
        cumulative_expected_fps += posterior;
    }
    1.0
}

/// `FilteringOutputStats`
#[derive(Default)]
struct FilteringOutputStats {
    pass: i32,
    tps: f64,
    fps: f64,
    fns: f64,
    filter_fps: Vec<f64>,
    filter_fns: Vec<f64>,
}

impl FilteringOutputStats {
    fn clear(&mut self, n_filters: usize) {
        *self = FilteringOutputStats { filter_fps: vec![0.0; n_filters], filter_fns: vec![0.0; n_filters], ..Default::default() };
    }

    fn record_call(&mut self, ep: &ErrorProbabilities, threshold: f64) -> Res<()> {
        let per_allele = &ep.combined;
        for &p in per_allele {
            if p > threshold {
                self.fns += 1.0 - p;
            } else {
                self.pass += 1;
                self.fps += p;
                self.tps += 1.0 - p;
            }
        }
        for i in 0..per_allele.len() {
            for (f, probs) in &ep.by_filter {
                let allele_prob = *probs.get(i).ok_or("lists are not the same size")?;
                if allele_prob > EPSILON && allele_prob > threshold - EPSILON {
                    self.filter_fns[*f] += 1.0 - per_allele[i];
                } else if !(per_allele[i] > threshold) {
                    self.filter_fps[*f] += allele_prob;
                }
            }
        }
        Ok(())
    }
}

/// The `##FILTER` lines of `GATKVCFConstants.MUTECT_FILTER_NAMES` plus PASS, as GATK writes them.
const FILTER_HEADER_LINES: [&str; 22] = [
    "##FILTER=<ID=FAIL,Description=\"Fail the site if all alleles fail but for different reasons.\">",
    "##FILTER=<ID=PASS,Description=\"Site contains at least one allele that passes filters\">",
    "##FILTER=<ID=base_qual,Description=\"alt median base quality\">",
    "##FILTER=<ID=clustered_events,Description=\"Clustered events observed in the tumor\">",
    "##FILTER=<ID=contamination,Description=\"contamination\">",
    "##FILTER=<ID=duplicate,Description=\"evidence for alt allele is overrepresented by apparent duplicates\">",
    "##FILTER=<ID=fragment,Description=\"abs(ref - alt) median fragment length\">",
    "##FILTER=<ID=germline,Description=\"Evidence indicates this site is germline, not somatic\">",
    "##FILTER=<ID=haplotype,Description=\"Variant near filtered variant on same haplotype.\">",
    "##FILTER=<ID=low_allele_frac,Description=\"Allele fraction is below specified threshold\">",
    "##FILTER=<ID=map_qual,Description=\"ref - alt median mapping quality\">",
    "##FILTER=<ID=multiallelic,Description=\"Site filtered because too many alt alleles pass tumor LOD\">",
    "##FILTER=<ID=n_ratio,Description=\"Ratio of N to alt exceeds specified ratio\">",
    "##FILTER=<ID=normal_artifact,Description=\"artifact_in_normal\">",
    "##FILTER=<ID=orientation,Description=\"orientation bias detected by the orientation bias mixture model\">",
    "##FILTER=<ID=panel_of_normals,Description=\"Blacklisted site in panel of normals\">",
    "##FILTER=<ID=position,Description=\"median distance of alt variants from end of reads\">",
    "##FILTER=<ID=possible_numt,Description=\"Allele depth is below expected coverage of NuMT in autosome\">",
    "##FILTER=<ID=slippage,Description=\"Site filtered due to contraction of short tandem repeat region\">",
    "##FILTER=<ID=strand_bias,Description=\"Evidence for alt allele comes from one read direction only\">",
    "##FILTER=<ID=strict_strand,Description=\"Evidence for alt allele is not represented in both directions\">",
    "##FILTER=<ID=weak_evidence,Description=\"Mutation does not meet likelihood threshold\">",
];
const AS_FILTER_STATUS_LINE: &str = "##INFO=<ID=AS_FilterStatus,Number=A,Type=String,Description=\"Filter status for each allele, as assessed by ApplyVQSR. Note that the VCF filter field will reflect the most lenient/sensitive status across all alleles.\">";
const STRQ_LINE: &str = "##INFO=<ID=STRQ,Number=1,Type=Integer,Description=\"Phred-scaled quality that alt alleles in STRs are not polymerase slippage errors\">";
const FILTERING_STATUS_LINE: &str = "##filtering_status=These calls have been filtered by FilterMutectCalls to label false positives with a list of failed filters and true positives with PASS.";

/// Access to reference bases for the read-orientation filter.
pub trait RefSource {
    /// Upper-case bases of the closed 1-based interval, and the contig length; `None` for an unknown contig.
    fn fetch(&mut self, contig: &str, start: i64, end: i64) -> Option<Vec<u8>>;
    fn contig_len(&self, contig: &str) -> Option<i64>;
}

impl RefSource for m2_core::reference::Reference {
    fn fetch(&mut self, contig: &str, start: i64, end: i64) -> Option<Vec<u8>> {
        self.get_by_name(contig, start, end)
    }

    fn contig_len(&self, contig: &str) -> Option<i64> {
        let d = self.dict();
        d.names.iter().position(|n| n == contig).map(|i| d.lengths[i])
    }
}

/// Summary returned by [`run_filter_mutect_calls`].
#[derive(Clone, Debug, Default)]
pub struct FilterSummary {
    pub records: usize,
    pub passing: usize,
    pub threshold: f64,
    pub warnings: Vec<String>,
}

/// `Mutect2FilteringEngine`
pub struct Mutect2FilteringEngine {
    filters: Vec<Filter>,
    ctx: FilterCtx,
    threshold_calculator: ThresholdCalculator,
    stats: FilteringOutputStats,
    pub warnings: Vec<String>,
}

impl Mutect2FilteringEngine {
    /// `callable_sites`: value of the `callable` line of the Mutect2 stats file (None if the table lacks it).
    pub fn new(args: &FilterArgs, normal_samples: HashSet<String>, callable_sites: Option<f64>) -> Res<Self> {
        let model = SomaticClusteringModel::new(
            &ModelParams { log_snv_prior: args.get_log_snv_prior(), log_indel_prior: args.get_log_indel_prior(), initial_log_prior_of_variant_versus_artifact: args.initial_log_prior_of_variant_versus_artifact },
            callable_sites,
        );
        let mut warnings = Vec::new();
        if model.no_callable_sites_warning {
            warnings.push("Mutect stats table shows fewer than one callable site; priors will not be learned from the callable count".to_string());
        }
        let filters = build_filters_list(args)?;
        let n = filters.len();
        let mut stats = FilteringOutputStats::default();
        stats.clear(n);
        Ok(Mutect2FilteringEngine {
            filters,
            ctx: FilterCtx { normal_samples, model },
            threshold_calculator: ThresholdCalculator::new(args.threshold_strategy, args.initial_posterior_threshold, args.max_false_discovery_rate, args.f_score_beta),
            stats,
            warnings,
        })
    }

    pub fn needs_reference(&self) -> bool {
        self.filters.iter().any(|f| matches!(f, Filter::ReadOrientation { .. }))
    }

    pub fn threshold(&self) -> f64 {
        self.threshold_calculator.threshold()
    }

    /// `accumulateData(vc, referenceContext)`
    pub fn accumulate_data(&mut self, vc: &Record, ref_window: Option<&RefWindow>) -> Res<()> {
        if !vc.alt_alleles().iter().any(|a| a != "<NON_REF>") {
            return Ok(());
        }
        let ep = ErrorProbabilities::new(&self.filters, vc, &self.ctx, ref_window)?;
        let meta: Vec<(ErrorType, &'static str)> = self.filters.iter().map(|f| (f.error_type(), f.filter_name())).collect();
        for f in self.filters.iter_mut() {
            f.accumulate_data_for_learning(vc, &ep.by_filter, &meta, &self.ctx)?;
        }
        let mut tumor_ads = self.ctx.sum_ads_over_samples(vc, true, false)?;
        let tlod = tumor_log_odds(vc)?.ok_or_else(|| format!("no TLOD at {}:{}; is this a Mutect2 VCF?", vc.contig, vc.pos))?;
        self.ctx.model.record(&mut tumor_ads, &tlod, ep.technical_artifact_probabilities(), ep.non_somatic_probabilities(), vc)?;
        self.threshold_calculator.error_probabilities.extend_from_slice(&ep.combined);
        Ok(())
    }

    /// `learnParameters()`
    pub fn learn_parameters(&mut self) {
        for f in self.filters.iter_mut() {
            f.learn_parameters_and_clear_accumulated_data();
        }
        self.ctx.model.learn_and_clear_accumulated_data();
        self.threshold_calculator.relearn_threshold_and_clear_accumulated_probabilities();
        self.stats.clear(self.filters.len());
    }

    /// `learnThreshold()`
    pub fn learn_threshold(&mut self) {
        self.threshold_calculator.relearn_threshold_and_clear_accumulated_probabilities();
        self.stats.clear(self.filters.len());
    }

    /// `applyFiltersAndAccumulateOutputStats(vc, referenceContext)`: returns the FILTER names (sorted;
    /// empty = PASS) and the INFO attributes to add.
    pub fn apply_filters_and_accumulate_output_stats(&mut self, vc: &Record, ref_window: Option<&RefWindow>) -> Res<(Vec<String>, Vec<(String, String)>)> {
        const SITE: &str = "SITE";
        let ep = ErrorProbabilities::new(&self.filters, vc, &self.ctx, ref_window)?;
        self.stats.record_call(&ep, self.threshold() - EPSILON)?;
        let error_threshold = jmath::jmin(1.0 - EPSILON, jmath::jmax(EPSILON, self.threshold()));
        let mut site_filters_with_error_prob: Vec<(String, f64)> = Vec::new();
        let put = |m: &mut Vec<(String, f64)>, k: &str, v: f64| match m.iter_mut().find(|(n, _)| n == k) {
            Some(e) => e.1 = v,
            None => m.push((k.to_string(), v)),
        };
        let mut attributes: Vec<(String, String)> = Vec::new();

        let allele_status_by_filter: Vec<Vec<&str>> = ep
            .by_filter
            .iter()
            .filter(|(f, v)| !self.filters[*f].is_variant_filter() && !v.is_empty())
            .map(|(f, v)| v.iter().map(|&value| if value > error_threshold { self.filters[*f].filter_name() } else { SITE }).collect())
            .collect();
        let filters_by_allele = transpose(&allele_status_by_filter).map_err(|e| format!("{}:{}: {e}", vc.contig, vc.pos))?;
        let distinct_filters_by_allele: Vec<Vec<&str>> = filters_by_allele
            .iter()
            .map(|l| {
                let mut results: Vec<&str> = Vec::new();
                for s in l {
                    if !results.contains(s) {
                        results.push(s);
                    }
                }
                if results.len() > 1 && results.contains(&SITE) {
                    let i = results.iter().position(|s| *s == SITE).unwrap();
                    results.remove(i);
                }
                if results.is_empty() {
                    results.push(SITE);
                }
                results
            })
            .collect();
        let mut merged = distinct_filters_by_allele.iter().map(|l| l.join(","));
        let mut ordered_as_filter_strings: Vec<String> = Vec::new();
        for allele in vc.alt_alleles() {
            if is_symbolic(allele) {
                ordered_as_filter_strings.push(SITE.to_string());
            } else {
                ordered_as_filter_strings.push(merged.next().ok_or_else(|| format!("{}:{}: no allele-specific filter status for allele {allele} (GATK fails here too)", vc.contig, vc.pos))?);
            }
        }
        attributes.push(("AS_FilterStatus".to_string(), ordered_as_filter_strings.join("|")));

        for status in &allele_status_by_filter {
            if !status.is_empty() && status.iter().all(|s| *s == status[0]) && !status.contains(&SITE) {
                put(&mut site_filters_with_error_prob, status[0], 1.0);
            }
        }

        for (f, v) in ep.by_filter.iter().filter(|(f, v)| self.filters[*f].is_variant_filter() && !v.is_empty()) {
            let filter = &self.filters[*f];
            let value = v[0];
            if let Some(annotation) = filter.phred_scaled_posterior_annotation_name() {
                if filter.required_info_annotations().iter().all(|k| vc.has_attribute(k)) {
                    attributes.push((annotation.to_string(), jmath::error_prob_to_qual(value).to_string()));
                }
            }
            if value > error_threshold {
                put(&mut site_filters_with_error_prob, filter.filter_name(), value);
            }
        }

        if site_filters_with_error_prob.is_empty() && !distinct_filters_by_allele.iter().all(|l| l.is_empty()) {
            let filters_non_symbolic = remove_data_for_symbolic_alleles(vc, &distinct_filters_by_allele, false);
            if !filters_non_symbolic.iter().any(|l| l.contains(&SITE)) {
                put(&mut site_filters_with_error_prob, "FAIL", 1.0);
            }
        }

        // DoubleStream.max(): NaN if any element is NaN
        let mut max_error_prob: Option<f64> = None;
        for (_, p) in &site_filters_with_error_prob {
            max_error_prob = Some(match max_error_prob {
                None => *p,
                Some(m) => jmath::jmax(m, *p),
            });
        }
        let max_error_prob = max_error_prob.unwrap_or(1.0);
        let mut filters: Vec<String> = site_filters_with_error_prob.iter().filter(|(_, p)| *p >= jmath::jmin(max_error_prob, MIN_REPORTABLE_ERROR_PROBABILITY)).map(|(n, _)| n.clone()).collect();
        filters.sort();
        Ok((filters, attributes))
    }

    /// `writeFilteringStats` -> `FilterStats.writeM2FilterSummary`: the text of the stats table
    pub fn filtering_stats_text(&self) -> String {
        let s = &self.stats;
        let total_true_variants = s.tps + s.fns;
        let mut out = String::new();
        for (k, v) in self.ctx.model.clustering_metadata() {
            out.push_str(&format!("#<METADATA>{k}={v}\n"));
        }
        let round = |x: f64| jmath::double_to_string(jmath::round_to_n_decimal_places(x, 3));
        out.push_str(&format!("#<METADATA>threshold={}\n", round(self.threshold())));
        out.push_str(&format!("#<METADATA>fdr={}\n", round(s.fps / s.pass as f64)));
        out.push_str(&format!("#<METADATA>sensitivity={}\n", round(s.tps / (s.tps + s.fns))));
        out.push_str("filter\tFP\tFDR\tFN\tFNR\n");
        let r2 = |x: f64| jmath::double_to_string(jmath::round_to_n_decimal_places(x, 2));
        for (i, f) in self.filters.iter().enumerate() {
            let (fp, fnn) = (s.filter_fps[i], s.filter_fns[i]);
            if fp > 0.0 || fnn > 0.0 {
                out.push_str(&format!("{}\t{}\t{}\t{}\t{}\n", f.filter_name(), r2(fp), r2(fp / s.pass as f64), r2(fnn), r2(fnn / total_true_variants)));
            }
        }
        out
    }
}

/// `Mutect2FilteringEngine.buildFiltersList`
fn build_filters_list(args: &FilterArgs) -> Res<Vec<Filter>> {
    let mut contamination_by_sample = HashMap::new();
    for t in &args.contamination_tables {
        let (sample, c) = tables::read_contamination(t)?;
        if contamination_by_sample.insert(sample.clone(), c).is_some() {
            return Err(format!("Duplicate key {sample} (two contamination tables for the same sample)").into());
        }
    }
    let mut filters = vec![
        Filter::TumorEvidence,
        Filter::BaseQuality { min_median_base_quality: args.min_median_base_quality as f64 },
        Filter::MappingQuality { min_median_mapping_quality: args.get_min_median_mapping_quality() as f64, long_indel_size: args.long_indel_length },
        Filter::DuplicatedAltRead { unique_alt_read_count: args.unique_alt_read_count },
        Filter::StrandArtifact(Default::default()),
        Filter::Contamination { contamination_by_sample, default_contamination: args.contamination_estimate },
        Filter::StrictStrandBias { min_reads_on_each_strand: args.min_reads_on_each_strand },
        Filter::ReadPosition { min_median_read_position: args.min_median_read_position as f64 },
        Filter::MinAlleleFraction { min_af: args.min_af },
        Filter::NormalArtifact { normal_pileup_p_value_threshold: args.normal_pileup_p_value_threshold },
        Filter::NRatio { max_n_ratio: args.n_ratio },
        Filter::PanelOfNormals,
    ];
    if !args.read_orientation_prior_tar_gzs.is_empty() {
        let mut priors: HashMap<String, ArtifactPriorCollection> = HashMap::new();
        for tgz in &args.read_orientation_prior_tar_gzs {
            for (name, content) in crate::tar::read_tar_gz(tgz)? {
                let c = ArtifactPriorCollection::parse(&String::from_utf8_lossy(&content), &format!("{}:{name}", tgz.display()))?;
                priors.insert(c.sample.clone(), c);
            }
        }
        filters.push(Filter::ReadOrientation { priors });
    }
    let slippage = || Filter::PolymeraseSlippage { min_slippage_length: args.min_slippage_length, slippage_rate: args.slippage_rate };
    if !args.mitochondria && !args.microbial {
        let mut tumor_segments = HashMap::new();
        for t in &args.tumor_segmentation_tables {
            let (sample, segs) = tables::read_segments(t)?;
            if tumor_segments.insert(sample.clone(), segs).is_some() {
                return Err(format!("Duplicate key {sample} (two segmentation tables for the same sample)").into());
            }
        }
        filters.push(Filter::ClusteredEvents { max_events_in_region: args.max_events_in_region, max_events_in_haplotype: args.max_events_in_haplotype });
        filters.push(Filter::Multiallelic { num_alt_alleles_threshold: args.num_alt_alleles_threshold as i64 });
        filters.push(Filter::FragmentLength { max_median_fragment_length_difference: args.max_median_fragment_length_difference as f64 });
        filters.push(slippage());
        filters.push(Filter::FilteredHaplotype { max_intra_haplotype_distance: args.max_distance_to_filtered_call_on_same_haplotype as f64, state: Default::default() });
        filters.push(Filter::Germline { tumor_segments });
    }
    if args.microbial {
        filters.push(slippage());
    }
    Ok(filters)
}

/// `--add-output-vcf-command-line false`: GATK then writes neither the command-line line nor `##source`.
pub static OMIT_SOURCE_LINE: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

/// Everything `FilterMutectCalls` does between reading the input and closing the outputs.
/// `extra_header_lines`: additional `##` lines (e.g. the command line) merged into the sorted header.
pub fn run_filter_mutect_calls(input: &VcfFile, args: &FilterArgs, callable_sites: Option<f64>, mut reference: Option<&mut dyn RefSource>, extra_header_lines: &[String], out_vcf: &Path, out_stats: &Path) -> Res<FilterSummary> {
    let normal_samples: HashSet<String> = input.header.values_of("normal_sample").into_iter().collect();
    let mut engine = Mutect2FilteringEngine::new(args, normal_samples, callable_sites)?;

    // reference windows (only the read-orientation filter looks at the reference)
    let mut windows: Vec<Option<RefWindow>> = vec![None; input.records.len()];
    if engine.needs_reference() {
        let reference = reference.as_mut().ok_or("a reference (-R) is required when --orientation-bias-artifact-priors is given")?;
        for (i, vc) in input.records.iter().enumerate() {
            if !vc.is_snp() && !vc.is_mnp() {
                continue;
            }
            let len = reference.contig_len(&vc.contig).ok_or_else(|| format!("contig {} of the VCF is not in the reference", vc.contig))?;
            let max_alt = vc.alt_alleles().iter().map(|a| a.len()).max().unwrap_or(1) as i64;
            let start = (vc.pos - 1).max(1);
            let end = (vc.pos + max_alt).min(len);
            if start > end {
                return Err(format!("{}:{} is beyond the end of the reference contig", vc.contig, vc.pos).into());
            }
            let bases = reference.fetch(&vc.contig, start, end).ok_or_else(|| format!("cannot read reference at {}:{start}-{end}", vc.contig))?;
            windows[i] = Some(RefWindow { start, bases, contig_len: len });
        }
    }

    // MultiplePassVariantWalker: passes 0 and 1 learn the model, pass 2 learns the threshold, pass 3 filters
    const NUMBER_OF_LEARNING_PASSES: usize = 2;
    for n in 0..=NUMBER_OF_LEARNING_PASSES {
        for (vc, w) in input.records.iter().zip(&windows) {
            engine.accumulate_data(vc, w.as_ref())?;
        }
        if n < NUMBER_OF_LEARNING_PASSES {
            engine.learn_parameters();
        } else {
            engine.learn_threshold();
        }
    }

    let mut add: Vec<String> = FILTER_HEADER_LINES.iter().map(|s| s.to_string()).collect();
    add.push(AS_FILTER_STATUS_LINE.to_string());
    add.push(STRQ_LINE.to_string());
    add.push(FILTERING_STATUS_LINE.to_string());
    if !OMIT_SOURCE_LINE.load(std::sync::atomic::Ordering::Relaxed) { add.push("##source=FilterMutectCalls".to_string()); }
    add.extend(extra_header_lines.iter().cloned());
    let header_lines = vcf::merged_sorted_header(&input.header.meta_lines, &["filtering_status"], &add);
    // INFO keys this tool may add are Number=A / Integer, never flags
    let header_info = &input.header.info;

    let mut w = vcf::create_text(out_vcf).map_err(|e| format!("{}: {e}", out_vcf.display()))?;
    for l in &header_lines {
        writeln!(w, "{l}")?;
    }
    writeln!(w, "{}", input.header.chrom_line)?;
    let mut passing = 0usize;
    for (vc, win) in input.records.iter().zip(&windows) {
        let (filters, attributes) = engine.apply_filters_and_accumulate_output_stats(vc, win.as_ref())?;
        let mut info = vc.info.clone();
        for (k, v) in attributes {
            match info.iter_mut().find(|(key, _)| *key == k) {
                Some(e) => e.1 = Some(v),
                None => info.push((k, Some(v))),
            }
        }
        let mut cols: Vec<&str> = vc.cols.iter().map(|s| s.as_str()).collect();
        let filter_str = if filters.is_empty() {
            passing += 1;
            "PASS".to_string()
        } else {
            filters.join(";")
        };
        let info_str = vcf::encode_info(&info, header_info);
        if cols.len() < 8 {
            return Err(format!("{}:{}: fewer than 8 columns", vc.contig, vc.pos).into());
        }
        cols[6] = &filter_str;
        cols[7] = &info_str;
        writeln!(w, "{}", cols.join("\t"))?;
    }
    w.flush()?;
    drop(w);

    let mut s = std::io::BufWriter::new(std::fs::File::create(out_stats).map_err(|e| format!("{}: {e}", out_stats.display()))?);
    s.write_all(engine.filtering_stats_text().as_bytes())?;
    s.flush()?;

    Ok(FilterSummary { records: input.records.len(), passing, threshold: engine.threshold(), warnings: engine.warnings.clone() })
}
