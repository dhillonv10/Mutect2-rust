//! GATK `CalculateContamination`: `ContaminationModel`, `ContaminationSegmenter`, and the two output tables
//! (`ContaminationRecord`, `MinorAlleleFractionRecord`).

use crate::commons::{mean, median, percentile};
use crate::pileup_summary::{self, PileupSummary};
use crate::segmenter::find_changepoints;
use crate::Res;
use m2_filter::cmath::{binomial_probability, brent_argmax};
use m2_filter::jmath::{self, double_to_string};
use m2_filter::fastmath;
use m2_likelihood::java_hash::java_grouping_by_order;
use std::collections::HashSet;
use std::path::{Path, PathBuf};

pub const INITIAL_MAF_THRESHOLD: f64 = 0.40;
pub const MAF_TO_SWITCH_TO_HOM_REF: f64 = 0.25;
pub const MAF_TO_SWITCH_TO_UNSCRUPULOUS_HOM_REF: f64 = 0.20;
pub const UNSCRUPULOUS_HOM_REF_ALLELE_FRACTION: f64 = 0.15;
pub const UNSCRUPULOUS_HOM_REF_FRACTION_TO_REMOVE_FOR_POSSIBLE_LOH: f64 = 0.1;
pub const MINIMUM_UNSCRUPULOUS_HOM_REF_ALT_FRACTION_THRESHOLD: f64 = 0.1;
pub const MAF_STEP_SIZE: f64 = 0.04;
const PRECISION_FOR_STANDARD_ERROR: f64 = 0.000001;
pub const HOM_REF: usize = 0;
pub const HOM_ALT: usize = 3;
const NUM_ITERATIONS: usize = 3;
const MIN_FRACTION_OF_SITES_TO_USE: f64 = 0.25;
const MIN_RELATIVE_ERROR: f64 = 0.2;
const MIN_ABSOLUTE_ERROR: f64 = 0.001;
const CONTAMINATION_INITIAL_GUESSES: [f64; 4] = [0.02, 0.05, 0.1, 0.2];

// ContaminationSegmenter
const KERNEL_SEGMENTER_LINEAR_COST: f64 = 1.0;
const KERNEL_SEGMENTER_LOG_LINEAR_COST: f64 = 1.0;
const KERNEL_SEGMENTER_DIMENSION: usize = 100;
const POINTS_PER_SEGMENTATION_WINDOW: usize = 50;
const MAX_CHANGEPOINTS_PER_CHROMOSOME: usize = 10;
const SEGMENTATION_KERNEL_VARIANCE: f64 = 0.025;

/// `OptimizationUtils.max(objective, min, max, guess, rel, abs, maxEvaluations).getPoint()`; an error where Java
/// throws `TooManyEvaluationsException`.
fn optimization_max(f: &dyn Fn(f64) -> f64, min: f64, max: f64, guess: f64, rel: f64, abs: f64, max_evaluations: usize) -> Res<f64> {
    let evals = std::cell::Cell::new(0usize);
    let x = brent_argmax(
        |x| {
            evals.set(evals.get() + 1);
            f(x)
        },
        min,
        max,
        guess,
        rel,
        abs,
        max_evaluations + 1,
    );
    if evals.get() > max_evaluations {
        return Err(format!("org.apache.commons.math3.exception.TooManyEvaluationsException: illegal state: maximal count ({max_evaluations}) exceeded: evaluations").into());
    }
    Ok(x)
}

/// `ContaminationSegmenter.SEGMENTATION_KERNEL`
fn segmentation_kernel(a: &PileupSummary, b: &PileupSummary) -> f64 {
    let maf1 = a.alt_fraction().min(1.0 - a.alt_fraction());
    let maf2 = b.alt_fraction().min(1.0 - b.alt_fraction());
    let d = maf1 - maf2;
    fastmath::exp(-(d * d) / (2.0 * SEGMENTATION_KERNEL_VARIANCE))
}

/// `ContaminationSegmenter.findContigSegments`: (start, end) position intervals on the contig of `sites`.
fn find_contig_segments(sites: &[&PileupSummary]) -> Vec<(i32, i32)> {
    let het_sites: Vec<&PileupSummary> = sites.iter().copied().filter(|ps| (0.1..=0.9).contains(&ps.alt_fraction())).collect();
    if het_sites.is_empty() {
        return Vec::new();
    }
    let kernel = |i: usize, j: usize| segmentation_kernel(het_sites[i], het_sites[j]);
    let found = find_changepoints(het_sites.len(), &kernel, MAX_CHANGEPOINTS_PER_CHROMOSOME, KERNEL_SEGMENTER_DIMENSION, &[POINTS_PER_SEGMENTATION_WINDOW], KERNEL_SEGMENTER_LINEAR_COST, KERNEL_SEGMENTER_LOG_LINEAR_COST);
    // changepoints: -1, found..., n-1; segment n runs from changepoint[n] + 1 to changepoint[n + 1]
    let mut bounds: Vec<i64> = vec![-1];
    bounds.extend(found.iter().map(|&c| c as i64));
    bounds.push(het_sites.len() as i64 - 1);
    (0..bounds.len() - 1).map(|n| (het_sites[(bounds[n] + 1) as usize].position, het_sites[bounds[n + 1] as usize].position)).collect()
}

/// `ContaminationSegmenter.findSegments`: segments in the order GATK produces them (contigs in the iteration
/// order of the `HashMap` built by `Collectors.groupingBy(PileupSummary::getContig)`).
pub fn find_segments(sites: &[PileupSummary]) -> Vec<Vec<PileupSummary>> {
    let contigs: Vec<&str> = sites.iter().map(|s| s.contig.as_str()).collect();
    let order = java_grouping_by_order(&contigs);
    let mut out = Vec::new();
    for first in order {
        let contig = contigs[first];
        let contig_sites: Vec<&PileupSummary> = sites.iter().filter(|s| s.contig == contig).collect();
        for (start, end) in find_contig_segments(&contig_sites) {
            // od.getOverlaps(segment) sorted by start (stable)
            let mut seg: Vec<PileupSummary> = contig_sites.iter().filter(|s| s.position >= start && s.position <= end).map(|s| (*s).clone()).collect();
            seg.sort_by_key(|s| s.position);
            out.push(seg);
        }
    }
    out
}

/// `ContaminationModel.calculateErrorRate`
fn calculate_error_rate(sites: &[PileupSummary]) -> f64 {
    // mapToInt(...).sum(): int arithmetic
    let total: i32 = sites.iter().fold(0i32, |a, s| a.wrapping_add(s.total_count));
    let other: i32 = sites.iter().fold(0i32, |a, s| a.wrapping_add(s.other_alts_count));
    1.5 * (other as f64 / total as f64)
}

/// `ContaminationModel.genotypeLikelihoods`
fn genotype_likelihoods(site: &PileupSummary, c: f64, error_rate: f64, maf: f64) -> [f64; 4] {
    let f = site.allele_frequency;
    let k = site.alt_count;
    let n = k + site.ref_count;
    let priors = [(1.0 - f) * (1.0 - f), f * (1.0 - f), f * (1.0 - f), f * f];
    let afs = [error_rate / 3.0, maf, 1.0 - maf, 1.0 - error_rate];
    let mut out = [0.0; 4];
    for sg in 0..4 {
        out[sg] = priors[sg] * binomial_probability(n, k, (1.0 - c) * afs[sg] + c * f);
    }
    out
}

fn probability(site: &PileupSummary, contamination: f64, error_rate: f64, maf: f64, genotype: usize) -> f64 {
    let l = genotype_likelihoods(site, contamination, error_rate, maf);
    l[genotype] / jmath::sum(&l)
}

fn segment_log_likelihood(segment: &[PileupSummary], contamination: f64, error_rate: f64, maf: f64) -> f64 {
    jmath::stream_sum(segment.iter().map(|site| jmath::log(jmath::sum(&genotype_likelihoods(site, contamination, error_rate, maf)))))
}

fn model_log_likelihood(segments: &[&Vec<PileupSummary>], contamination: f64, error_rate: f64, mafs: &[f64]) -> f64 {
    // IndexRange.sum: plain loop
    let mut sum = 0.0;
    for (n, s) in segments.iter().enumerate() {
        sum += segment_log_likelihood(s, contamination, error_rate, mafs[n]);
    }
    sum
}

#[derive(Clone, Copy, PartialEq)]
enum Strategy {
    HomAlt,
    HomRef,
    UnscrupulousHomRef,
}

/// `ContaminationModel`
pub struct ContaminationModel {
    pub contamination: f64,
    pub error_rate: f64,
    pub minor_allele_fractions: Vec<f64>,
    pub segments: Vec<Vec<PileupSummary>>,
}

impl ContaminationModel {
    pub fn new(sites: &[PileupSummary]) -> Res<ContaminationModel> {
        let error_rate = calculate_error_rate(sites);
        let segments = find_segments(sites);
        let mut mafs = vec![0.5; segments.len()];
        let mut contamination = 0.0;
        for _ in 0..NUM_ITERATIONS {
            for (s, seg) in segments.iter().enumerate() {
                // calculateMinorAlleleFraction
                mafs[s] = optimization_max(&|maf| segment_log_likelihood(seg, contamination, error_rate, maf), 0.1, 0.5, 0.4, 0.01, 0.01, 20)?;
            }
            let (non_loh, non_loh_mafs) = get_non_loh_segments(&segments, &mafs);
            // calculateContamination(errorRate, segments, mafs)
            let objective = |c: f64| model_log_likelihood(&non_loh, c, error_rate, &non_loh_mafs);
            let mut best: Option<(f64, f64)> = None;
            for initial in CONTAMINATION_INITIAL_GUESSES {
                let point = optimization_max(&objective, 0.0, 0.5, initial, 1.0e-4, 1.0e-4, 30)?;
                let value = objective(point);
                // Collections.max keeps the first of equal maxima; Double.compare ordering
                if best.map_or(true, |b| value.total_cmp(&b.1) == std::cmp::Ordering::Greater) {
                    best = Some((point, value));
                }
            }
            contamination = best.unwrap().0;
        }
        Ok(ContaminationModel { contamination, error_rate, minor_allele_fractions: mafs, segments })
    }

    fn get_type(&self, genotype: usize, min_maf: f64) -> Vec<&PileupSummary> {
        let mut out = Vec::new();
        for (s, seg) in self.segments.iter().enumerate() {
            let maf = self.minor_allele_fractions[s];
            if maf > min_maf {
                out.extend(seg.iter().filter(|site| probability(site, self.contamination, self.error_rate, maf, genotype) > 0.5));
            }
        }
        out
    }

    fn calculate_contamination(&self, strategy: Strategy, tumor_sites: &[PileupSummary], min_maf: f64) -> (f64, f64) {
        let use_hom_alt = strategy == Strategy::HomAlt;
        let genotyping_homs: Vec<&PileupSummary> = match strategy {
            Strategy::HomAlt => self.get_type(HOM_ALT, min_maf),
            Strategy::HomRef => self.get_type(HOM_REF, min_maf),
            Strategy::UnscrupulousHomRef => {
                let candidates: Vec<&PileupSummary> = tumor_sites.iter().filter(|s| s.alt_fraction() < UNSCRUPULOUS_HOM_REF_ALLELE_FRACTION).collect();
                let fractions: Vec<f64> = candidates.iter().map(|s| s.alt_fraction()).collect();
                let pct = 100.0 * (1.0 - UNSCRUPULOUS_HOM_REF_FRACTION_TO_REMOVE_FOR_POSSIBLE_LOH);
                let threshold = jmath::jmax(MINIMUM_UNSCRUPULOUS_HOM_REF_ALT_FRACTION_THRESHOLD, percentile(&fractions, pct));
                candidates.into_iter().filter(|s| s.alt_fraction() <= threshold).collect()
            }
        };
        // subsetSites: tumor sites overlapping any of the genotyping homs
        let loci: HashSet<(&str, i32)> = genotyping_homs.iter().map(|s| (s.contig.as_str(), s.position)).collect();
        let homs: Vec<&PileupSummary> = tumor_sites.iter().filter(|s| loci.contains(&(s.contig.as_str(), s.position))).collect();
        let tumor_error_rate = calculate_error_rate(tumor_sites);
        let opposite_count = |ps: &PileupSummary| if use_hom_alt { ps.ref_count } else { ps.alt_count };
        let opposite_af = |ps: &PileupSummary| if use_hom_alt { ps.ref_frequency() } else { ps.allele_frequency };

        let total_depth: i64 = homs.iter().map(|s| s.total_count as i64).sum();
        let opposite_depth: i64 = homs.iter().map(|s| opposite_count(s) as i64).sum();
        let error_depth: i64 = jmath::round(total_depth as f64 * tumor_error_rate / 3.0);
        let contamination_opposite_depth = (opposite_depth - error_depth).max(0);
        let total_depth_weighted = jmath::stream_sum(homs.iter().map(|ps| ps.total_count as f64 * opposite_af(ps)));
        let contamination_estimate = contamination_opposite_depth as f64 / total_depth_weighted;
        let coeff1 = jmath::stream_sum(homs.iter().map(|ps| opposite_af(ps) * ps.total_count as f64));
        let coeff2 = jmath::stream_sum(homs.iter().map(|ps| opposite_af(ps) * (1.0 - opposite_af(ps)) * (ps.total_count as f64 * ps.total_count as f64)));
        let error_func = |c: f64| if homs.is_empty() { 1.0 } else { (coeff1 * c * (1.0 - c) + coeff2 * c * c).sqrt() / total_depth_weighted };
        let upper = binary_search_find_zero(&|c| c - error_func(c) - contamination_estimate, contamination_estimate, 1.0, PRECISION_FOR_STANDARD_ERROR);
        let lower = binary_search_find_zero(&|c| c + error_func(c) - contamination_estimate, 0.0, contamination_estimate, PRECISION_FOR_STANDARD_ERROR);
        let std_error = match (upper, lower) {
            (Some(u), Some(l)) => jmath::jmax(u - contamination_estimate, contamination_estimate - l),
            _ => error_func(contamination_estimate),
        };
        (jmath::jmin(contamination_estimate, 1.0), std_error)
    }

    /// `calculateContaminationFromHoms`: (contamination, standard error)
    pub fn calculate_contamination_from_homs(&self, tumor_sites: &[PileupSummary]) -> (f64, f64) {
        let mut min_maf = INITIAL_MAF_THRESHOLD;
        while min_maf >= 0.0 {
            let result = if min_maf > MAF_TO_SWITCH_TO_HOM_REF {
                self.calculate_contamination(Strategy::HomAlt, tumor_sites, min_maf)
            } else if min_maf > MAF_TO_SWITCH_TO_UNSCRUPULOUS_HOM_REF {
                self.calculate_contamination(Strategy::HomRef, tumor_sites, min_maf)
            } else {
                self.calculate_contamination(Strategy::UnscrupulousHomRef, tumor_sites, min_maf)
            };
            if !result.0.is_nan() && result.1 < (result.0 * MIN_RELATIVE_ERROR + MIN_ABSOLUTE_ERROR) {
                return result;
            }
            min_maf -= MAF_STEP_SIZE;
        }
        let result = self.calculate_contamination(Strategy::UnscrupulousHomRef, tumor_sites, 0.0);
        if result.0.is_nan() { (0.0, 1.0) } else { result }
    }

    /// `segmentationRecords()`: (contig, start, end, minor allele fraction)
    pub fn segmentation_records(&self) -> Vec<(String, i32, i32, f64)> {
        self.segments.iter().enumerate().map(|(n, seg)| (seg[0].contig.clone(), seg[0].position, seg[seg.len() - 1].position, self.minor_allele_fractions[n])).collect()
    }
}

/// `ContaminationModel.getNonLOHSegments`
fn get_non_loh_segments<'a>(segments: &'a [Vec<PileupSummary>], mafs: &[f64]) -> (Vec<&'a Vec<PileupSummary>>, Vec<f64>) {
    let num_sites: usize = segments.iter().map(Vec::len).sum();
    let mut min_maf = INITIAL_MAF_THRESHOLD;
    while min_maf > 0.0 {
        let idx: Vec<usize> = (0..segments.len()).filter(|&s| mafs[s] > min_maf).collect();
        let num_non_loh: usize = idx.iter().map(|&s| segments[s].len()).sum();
        if num_non_loh as f64 / num_sites as f64 > MIN_FRACTION_OF_SITES_TO_USE {
            return (idx.iter().map(|&s| &segments[s]).collect(), idx.iter().map(|&s| mafs[s]).collect());
        }
        min_maf -= MAF_STEP_SIZE;
    }
    (segments.iter().collect(), mafs.to_vec())
}

/// `FastMath.signum`
fn signum(x: f64) -> f64 {
    if x.is_nan() { f64::NAN } else if x > 0.0 { 1.0 } else if x < 0.0 { -1.0 } else { x }
}

/// `MathUtils.binarySearchFindZero`
fn binary_search_find_zero(func: &dyn Fn(f64) -> f64, lower: f64, upper: f64, precision: f64) -> Option<f64> {
    let mut bottom = lower;
    let mut top = upper;
    while top - bottom > precision {
        let mid = (bottom + top) / 2.0;
        let bottom_val = func(bottom);
        let top_val = func(top);
        let mid_val = func(mid);
        if signum(bottom_val) == signum(top_val) {
            return None;
        }
        if signum(bottom_val) == signum(mid_val) {
            bottom = mid;
        } else {
            top = mid;
        }
    }
    Some((bottom + top) / 2.0)
}

/// Arguments of `CalculateContamination`
#[derive(Clone, Debug)]
pub struct ContaminationArgs {
    /// `-I`
    pub input: PathBuf,
    /// `-matched` / `--matched-normal`
    pub matched: Option<PathBuf>,
    /// `-O`
    pub output: PathBuf,
    /// `-segments` / `--tumor-segmentation`
    pub tumor_segmentation: Option<PathBuf>,
    /// `--low-coverage-ratio-threshold` (0.5)
    pub low_coverage_ratio_threshold: f64,
    /// `--high-coverage-ratio-threshold` (3.0)
    pub high_coverage_ratio_threshold: f64,
}

const MIN_COVERAGE: i32 = 10;

/// `CalculateContamination.filterSitesByCoverage`
pub fn filter_sites_by_coverage(all_sites: Vec<PileupSummary>, low_ratio: f64, high_ratio: f64) -> Vec<PileupSummary> {
    let covered: Vec<PileupSummary> = all_sites.into_iter().filter(|s| s.total_count > MIN_COVERAGE).collect();
    let coverage: Vec<f64> = covered.iter().map(|s| s.total_count as f64).collect();
    let low = median(&coverage) * low_ratio;
    let high = mean(&coverage) * high_ratio;
    covered.into_iter().filter(|ps| (ps.total_count as f64) > low && (ps.total_count as f64) < high).collect()
}

/// Result of [`calculate_contamination`]: the texts of the two tables.
pub struct ContaminationOutput {
    pub sample: String,
    pub contamination: f64,
    pub error: f64,
    pub contamination_table: String,
    pub segmentation_table: String,
}

/// `CalculateContamination.doWork` on already loaded tables.
pub fn calculate_contamination(sample: Option<String>, tumor: Vec<PileupSummary>, matched: Option<Vec<PileupSummary>>, low_ratio: f64, high_ratio: f64) -> Res<ContaminationOutput> {
    // a table without the SAMPLE metadata line gives a null sample, which the table writer prints as "null"
    let sample = sample.unwrap_or_else(|| "null".to_string());
    let sites = filter_sites_by_coverage(tumor, low_ratio, high_ratio);
    let has_matched = matched.is_some();
    let genotyping_sites = match matched {
        None => sites.clone(),
        Some(m) => filter_sites_by_coverage(m, low_ratio, high_ratio),
    };
    let genotyping_model = ContaminationModel::new(&genotyping_sites)?;
    let seg_records = if has_matched { ContaminationModel::new(&sites)?.segmentation_records() } else { genotyping_model.segmentation_records() };
    let mut segmentation_table = format!("#<METADATA>SAMPLE={sample}\ncontig\tstart\tend\tminor_allele_fraction\n");
    for (contig, start, end, maf) in seg_records {
        segmentation_table.push_str(&format!("{contig}\t{start}\t{end}\t{}\n", double_to_string(maf)));
    }
    let (contamination, error) = genotyping_model.calculate_contamination_from_homs(&sites);
    let contamination_table = format!("sample\tcontamination\terror\n{sample}\t{}\t{}\n", double_to_string(contamination), double_to_string(error));
    Ok(ContaminationOutput { sample, contamination, error, contamination_table, segmentation_table })
}

/// `CalculateContamination`
pub fn run_calculate_contamination(a: &ContaminationArgs) -> Res<ContaminationOutput> {
    let (sample, tumor) = pileup_summary::read_from_file(&a.input)?;
    let matched = match &a.matched {
        Some(p) => Some(pileup_summary::read_from_file(p)?.1),
        None => None,
    };
    let out = calculate_contamination(sample, tumor, matched, a.low_coverage_ratio_threshold, a.high_coverage_ratio_threshold)?;
    let write = |p: &Path, text: &str| std::fs::write(p, text).map_err(|e| format!("{}: {e}", p.display()));
    if let Some(p) = &a.tumor_segmentation {
        write(p, &out.segmentation_table)?;
    }
    write(&a.output, &out.contamination_table)?;
    Ok(out)
}
