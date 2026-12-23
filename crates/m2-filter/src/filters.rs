//! The Mutect2 filters (`tools/walkers/mutect/filtering/*Filter.java`) and the per-variant
//! `ErrorProbabilities`. Java's class hierarchy (`Mutect2Filter` -> `Mutect2AlleleFilter` /
//! `Mutect2VariantFilter` -> `HardAlleleFilter` / `HardFilter`) is flattened into one enum; the
//! wrapper logic of the abstract classes lives in [`Filter::error_probabilities`].

use crate::cmath::{self, BinomialDistribution};
use crate::jmath::{self, stream_sum};
use crate::model::{posterior_probability_of_error, Datum, SomaticClusteringModel};
use crate::orientation::{self, ArtifactPriorCollection};
use crate::tables::MafSegment;
use crate::vcf::{is_symbolic, Genotype, Record, Res};
use std::collections::{HashMap, HashSet};

/// `ErrorType`
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ErrorType {
    Artifact = 0,
    NonSomatic = 1,
    Sequencing = 2,
}

/// The state filters read from `Mutect2FilteringEngine`.
pub struct FilterCtx {
    pub normal_samples: HashSet<String>,
    pub model: SomaticClusteringModel,
}

impl FilterCtx {
    pub fn is_normal(&self, g: &Genotype) -> bool {
        self.normal_samples.contains(&g.sample)
    }

    pub fn is_tumor(&self, g: &Genotype) -> bool {
        !self.is_normal(g)
    }

    /// `posteriorProbabilityOfError(vc, logOddsOfRealVersusError, altIndex)`
    pub fn posterior_probability_of_error(&self, vc: &Record, log_odds: f64, alt_index: usize) -> f64 {
        posterior_probability_of_error(log_odds, self.model.log_prior_of_somatic_variant_at(vc, alt_index))
    }

    /// `posteriorProbabilityOfNormalArtifact`
    pub fn posterior_probability_of_normal_artifact(&self, negative_log_odds_of_normal_artifact: f64) -> f64 {
        posterior_probability_of_error(negative_log_odds_of_normal_artifact, self.model.log_prior_of_variant_versus_artifact())
    }

    /// `sumADsOverSamples(vc, includeTumor, includeNormal)`
    pub fn sum_ads_over_samples(&self, vc: &Record, include_tumor: bool, include_normal: bool) -> Res<Vec<i32>> {
        let mut ads = vec![0i32; vc.n_alleles()];
        for g in &vc.genotypes {
            if (include_tumor && self.is_tumor(g)) || (include_normal && self.is_normal(g)) {
                let ad = genotype_ad(vc, g)?;
                if ad.len() < ads.len() {
                    return Err(format!("AD of sample {} has fewer values than alleles at {}:{}", g.sample, vc.contig, vc.pos).into());
                }
                for n in 0..ads.len() {
                    ads[n] = ads[n].wrapping_add(ad[n]);
                }
            }
        }
        Ok(ads)
    }

    /// `weightedAverageOfTumorAFs(vc)`
    pub fn weighted_average_of_tumor_afs(&self, vc: &Record) -> Res<Vec<f64>> {
        let mut total_weight = 0.0f64;
        let mut afs = vec![0.0f64; vc.n_alleles() - 1];
        for g in vc.genotypes.iter().filter(|g| self.is_tumor(g)) {
            let weight = sum_int(genotype_ad(vc, g)?) as f64;
            total_weight += weight;
            let mut sample_afs = g.attr_as_double_array("AF", Some(&[0.0]), 0.0)?.unwrap();
            for x in sample_afs.iter_mut() {
                *x *= weight;
            }
            if sample_afs.len() != afs.len() {
                return Err(format!("AF of sample {} does not have one value per alt allele at {}:{}", g.sample, vc.contig, vc.pos).into());
            }
            for (a, s) in afs.iter_mut().zip(&sample_afs) {
                *a += s;
            }
        }
        let scale = 1.0 / total_weight;
        for a in afs.iter_mut() {
            *a *= scale;
        }
        Ok(afs)
    }
}

fn genotype_ad<'a>(vc: &Record, g: &'a Genotype) -> Res<&'a [i32]> {
    g.ad.as_deref().ok_or_else(|| format!("sample {} has no AD at {}:{} (FilterMutectCalls requires AD)", g.sample, vc.contig, vc.pos).into())
}

/// `MathUtils.sum(int[])` (a long in Java)
fn sum_int(a: &[i32]) -> i64 {
    a.iter().map(|&x| x as i64).sum()
}

/// `Mutect2FilteringEngine.getTumorLogOdds(vc)`: TLOD converted to natural log; `None` if absent.
pub fn tumor_log_odds(vc: &Record) -> Res<Option<Vec<f64>>> {
    Ok(vc.attribute_as_double_array("TLOD", -1.0)?.map(|v| v.into_iter().map(jmath::log10_to_log).collect()))
}

fn required_tumor_log_odds(vc: &Record) -> Res<Vec<f64>> {
    tumor_log_odds(vc)?.ok_or_else(|| format!("no TLOD at {}:{}", vc.contig, vc.pos).into())
}

/// `StrandBiasUtils.getSBsForAlleles(vc)`: per allele (ref first) the [forward, reverse] counts
fn sbs_for_alleles(vc: &Record) -> Res<Vec<Vec<i32>>> {
    let Some(s) = vc.attribute("AS_SB_TABLE") else { return Ok(Vec::new()) };
    if s.is_empty() {
        return Ok(Vec::new());
    }
    s.split('|')
        .map(|fwdrev| fwdrev.split(',').map(|x| x.trim().parse::<i32>().map_err(|_| format!("bad AS_SB_TABLE '{s}' at {}:{}", vc.contig, vc.pos).into())).collect::<Res<Vec<i32>>>())
        .collect()
}

/// `GATKVariantContextUtils.removeDataForSymbolicAlleles(vc, data, dataContainsReference)`
pub fn remove_data_for_symbolic_alleles<T: Clone>(vc: &Record, data: &[T], data_contains_reference: bool) -> Vec<T> {
    if !vc.has_symbolic_alleles() {
        return data.to_vec();
    }
    // allele index (ref = 0) of each symbolic alt, shifted to an index into `data`
    let offset: i64 = if data_contains_reference { 0 } else { 1 };
    let sym: Vec<i64> = vc.symbolic_alt_indices().into_iter().map(|i| (i as i64 + 1) - offset).collect();
    data.iter().enumerate().filter(|(i, _)| !sym.contains(&(*i as i64))).map(|(_, v)| v.clone()).collect()
}

/// `Mutect2FilteringEngine.roundFinitePrecisionErrors`
fn round_finite_precision_errors(p: f64) -> f64 {
    jmath::jmax(jmath::jmin(p, 1.0), 0.0)
}

/// `Mutect2Filter.weightedMedianPosteriorProbability`
fn weighted_median_posterior_probability(depths_and_posteriors: &mut [(i32, f64)]) -> f64 {
    let total_alt_depth: i32 = depths_and_posteriors.iter().map(|p| p.0).fold(0i32, |a, b| a.wrapping_add(b));
    depths_and_posteriors.sort_by(|a, b| a.1.total_cmp(&b.1));
    let mut cumulative: i32 = 0;
    for p in depths_and_posteriors.iter() {
        cumulative = cumulative.wrapping_add(p.0);
        if cumulative.wrapping_mul(2) >= total_alt_depth {
            return p.1;
        }
    }
    0.0
}

/// `StrandArtifactFilter.EStep`
#[derive(Clone, Copy, Debug)]
pub struct EStep {
    pub forward_artifact_responsibility: f64,
    pub reverse_artifact_responsibility: f64,
    pub forward_count: i32,
    pub reverse_count: i32,
    pub forward_alt_count: i32,
    pub reverse_alt_count: i32,
}

impl EStep {
    fn artifact_probability(&self) -> f64 {
        self.forward_artifact_responsibility + self.reverse_artifact_responsibility
    }
}

/// Learned state of `StrandArtifactFilter`
#[derive(Clone, Debug)]
pub struct StrandArtifactState {
    pub alpha_strand: f64,
    pub beta_strand: f64,
    pub strand_artifact_prior: f64,
    e_steps: Vec<EStep>,
}

impl Default for StrandArtifactState {
    fn default() -> Self {
        StrandArtifactState { alpha_strand: 1.0, beta_strand: 20.0, strand_artifact_prior: 0.001, e_steps: Vec::new() }
    }
}

fn artifact_strand_log_likelihood(strand_count: i32, strand_alt_count: i32, alpha: f64, beta: f64) -> f64 {
    cmath::beta_binomial_log_probability(alpha, beta, strand_count, strand_alt_count)
}

fn non_artifact_strand_log_likelihood(strand_count: i32, strand_alt_count: i32, indel_size: i32) -> f64 {
    const ALPHA_SEQ: f64 = 1.0;
    let beta_seq = if indel_size == 0 { 1000.0 } else if indel_size < 3 { 5000.0 } else { 50000.0 };
    cmath::beta_binomial_log_probability(ALPHA_SEQ, beta_seq, strand_count, strand_alt_count)
}

impl StrandArtifactState {
    /// `strandArtifactProbability(prior, forwardCount, reverseCount, forwardAltCount, reverseAltCount, indelSize)`
    pub fn strand_artifact_probability(&self, strand_artifact_prior: f64, forward_count: i32, reverse_count: i32, forward_alt_count: i32, reverse_alt_count: i32, indel_size: i32) -> EStep {
        let forward_log_likelihood = artifact_strand_log_likelihood(forward_count, forward_alt_count, self.alpha_strand, self.beta_strand) + non_artifact_strand_log_likelihood(reverse_count, reverse_alt_count, indel_size);
        let reverse_log_likelihood = artifact_strand_log_likelihood(reverse_count, reverse_alt_count, self.alpha_strand, self.beta_strand) + non_artifact_strand_log_likelihood(forward_count, forward_alt_count, indel_size);
        let none_log_likelihood = cmath::binomial_coefficient_log(forward_count, forward_alt_count) + cmath::binomial_coefficient_log(reverse_count, reverse_alt_count)
            - cmath::binomial_coefficient_log(forward_count + reverse_count, forward_alt_count + reverse_alt_count)
            + cmath::beta_binomial_log_probability(1.0, 1.0, forward_count + reverse_count, forward_alt_count + reverse_alt_count);

        let forward_log_prior = jmath::log(strand_artifact_prior / 2.0);
        let reverse_log_prior = jmath::log(strand_artifact_prior / 2.0);
        let none_log_prior = jmath::log(1.0 - strand_artifact_prior);

        let probs = jmath::normalize_from_log10_to_linear_space(&[
            (forward_log_likelihood + forward_log_prior) * jmath::LOG10_E,
            (reverse_log_likelihood + reverse_log_prior) * jmath::LOG10_E,
            (none_log_likelihood + none_log_prior) * jmath::LOG10_E,
        ]);
        EStep { forward_artifact_responsibility: probs[0], reverse_artifact_responsibility: probs[1], forward_count, reverse_count, forward_alt_count, reverse_alt_count }
    }

    /// `calculateArtifactProbabilities(vc, filteringEngine)`
    fn calculate_artifact_probabilities(&self, vc: &Record) -> Res<Vec<EStep>> {
        let mut sbs = sbs_for_alleles(vc)?;
        if sbs.len() <= 1 {
            return Ok(Vec::new());
        }
        if vc.has_symbolic_alleles() {
            sbs = remove_data_for_symbolic_alleles(vc, &sbs, true);
        }
        let bad = || -> Box<dyn std::error::Error + Send + Sync> { format!("malformed AS_SB_TABLE at {}:{}", vc.contig, vc.pos).into() };
        if sbs.iter().any(|sb| sb.len() < 2) {
            return Err(bad());
        }
        let indel_sizes: Vec<i32> = vc.alt_alleles().iter().map(|alt| (vc.reference().len() as i32 - alt.len() as i32).abs()).collect();
        let total_fwd: i32 = sbs.iter().map(|sb| sb[0]).sum();
        let total_rev: i32 = sbs.iter().map(|sb| sb[1]).sum();
        let alt_sbs = &sbs[1..];
        let mut out = Vec::with_capacity(alt_sbs.len());
        for (i, alt_sb) in alt_sbs.iter().enumerate() {
            let alt_indel_size = *indel_sizes.get(i).ok_or_else(bad)?;
            const LONGEST_STRAND_ARTIFACT_INDEL_SIZE: i32 = 4;
            if alt_sb.iter().sum::<i32>() == 0 || alt_indel_size > LONGEST_STRAND_ARTIFACT_INDEL_SIZE {
                out.push(EStep { forward_artifact_responsibility: 0.0, reverse_artifact_responsibility: 0.0, forward_count: total_fwd, reverse_count: total_rev, forward_alt_count: alt_sb[0], reverse_alt_count: alt_sb[1] });
            } else {
                out.push(self.strand_artifact_probability(self.strand_artifact_prior, total_fwd, total_rev, alt_sb[0], alt_sb[1], alt_indel_size));
            }
        }
        Ok(out)
    }

    /// `learnParameters()`
    fn learn_parameters(&mut self) {
        const INITIAL_ALPHA_STRAND: f64 = 1.0;
        const INITIAL_BETA_STRAND: f64 = 20.0;
        const ARTIFACT_PSEUDOCOUNT: f64 = 1.0;
        const NON_ARTIFACT_PSEUDOCOUNT: f64 = 1000.0;
        let potential_artifacts: Vec<EStep> = self.e_steps.iter().filter(|e| e.artifact_probability() > 0.1).copied().collect();
        let total_artifacts = stream_sum(potential_artifacts.iter().map(|e| e.artifact_probability()));
        let total_non_artifacts = stream_sum(self.e_steps.iter().map(|e| 1.0 - e.artifact_probability()));
        self.strand_artifact_prior = (total_artifacts + ARTIFACT_PSEUDOCOUNT) / (total_artifacts + ARTIFACT_PSEUDOCOUNT + total_non_artifacts + NON_ARTIFACT_PSEUDOCOUNT);

        let artifact_alt_count = stream_sum(potential_artifacts.iter().map(|e| e.forward_artifact_responsibility * e.forward_alt_count as f64 + e.reverse_artifact_responsibility * e.reverse_alt_count as f64));
        let artifact_depth = stream_sum(potential_artifacts.iter().map(|e| e.forward_artifact_responsibility * e.forward_count as f64 + e.reverse_artifact_responsibility * e.reverse_count as f64));
        let artifact_beta_mean = (artifact_alt_count + INITIAL_ALPHA_STRAND) / (artifact_depth + INITIAL_ALPHA_STRAND + INITIAL_BETA_STRAND);

        let objective = |alpha: f64| -> f64 {
            let beta = (1.0 / artifact_beta_mean - 1.0) * alpha;
            stream_sum(potential_artifacts.iter().map(|e| {
                e.forward_artifact_responsibility * artifact_strand_log_likelihood(e.forward_count, e.forward_alt_count, alpha, beta)
                    + e.reverse_artifact_responsibility * artifact_strand_log_likelihood(e.reverse_count, e.reverse_alt_count, alpha, beta)
            }))
        };
        self.alpha_strand = cmath::brent_argmax(objective, 0.01, 100.0, INITIAL_ALPHA_STRAND, 0.01, 0.01, 100);
        self.beta_strand = (1.0 / artifact_beta_mean - 1.0) * self.alpha_strand;
        self.e_steps.clear();
    }
}

/// State of `FilteredHaplotypeFilter`
#[derive(Clone, Debug, Default)]
pub struct HaplotypeState {
    accumulating: HashMap<String, Vec<(i64, f64)>>,
    phased: HashMap<String, Vec<(i64, f64)>>,
}

/// One filter of `Mutect2FilteringEngine.buildFiltersList`.
pub enum Filter {
    TumorEvidence,
    BaseQuality { min_median_base_quality: f64 },
    MappingQuality { min_median_mapping_quality: f64, long_indel_size: i32 },
    DuplicatedAltRead { unique_alt_read_count: i32 },
    StrandArtifact(StrandArtifactState),
    Contamination { contamination_by_sample: HashMap<String, f64>, default_contamination: f64 },
    StrictStrandBias { min_reads_on_each_strand: i32 },
    ReadPosition { min_median_read_position: f64 },
    MinAlleleFraction { min_af: f64 },
    NormalArtifact { normal_pileup_p_value_threshold: f64 },
    NRatio { max_n_ratio: f64 },
    PanelOfNormals,
    ReadOrientation { priors: HashMap<String, ArtifactPriorCollection> },
    ClusteredEvents { max_events_in_region: i32, max_events_in_haplotype: i32 },
    Multiallelic { num_alt_alleles_threshold: i64 },
    FragmentLength { max_median_fragment_length_difference: f64 },
    PolymeraseSlippage { min_slippage_length: i32, slippage_rate: f64 },
    FilteredHaplotype { max_intra_haplotype_distance: f64, state: HaplotypeState },
    Germline { tumor_segments: HashMap<String, Vec<MafSegment>> },
}

/// Reference bases around a record, for the read-orientation filter (`ReferenceContext.getKmerAround`).
#[derive(Clone, Debug, Default)]
pub struct RefWindow {
    /// 1-based position of `bases[0]`
    pub start: i64,
    pub bases: Vec<u8>,
    pub contig_len: i64,
}

impl RefWindow {
    /// `getKmerAround(center, 1)`: `None` if the 3-mer would run off the contig
    fn kmer_around(&self, center: i64) -> Option<String> {
        if center - 1 < 1 || center + 1 > self.contig_len {
            return None;
        }
        let i = center - 1 - self.start;
        if i < 0 || (i + 3) as usize > self.bases.len() {
            return None;
        }
        Some(String::from_utf8_lossy(&self.bases[i as usize..i as usize + 3]).to_ascii_uppercase())
    }
}

impl Filter {
    pub fn error_type(&self) -> ErrorType {
        match self {
            Filter::TumorEvidence => ErrorType::Sequencing,
            Filter::Contamination { .. } | Filter::Germline { .. } => ErrorType::NonSomatic,
            _ => ErrorType::Artifact,
        }
    }

    pub fn filter_name(&self) -> &'static str {
        match self {
            Filter::TumorEvidence => "weak_evidence",
            Filter::BaseQuality { .. } => "base_qual",
            Filter::MappingQuality { .. } => "map_qual",
            Filter::DuplicatedAltRead { .. } => "duplicate",
            Filter::StrandArtifact(_) => "strand_bias",
            Filter::Contamination { .. } => "contamination",
            Filter::StrictStrandBias { .. } => "strict_strand",
            Filter::ReadPosition { .. } => "position",
            Filter::MinAlleleFraction { .. } => "low_allele_frac",
            Filter::NormalArtifact { .. } => "normal_artifact",
            Filter::NRatio { .. } => "n_ratio",
            Filter::PanelOfNormals => "panel_of_normals",
            Filter::ReadOrientation { .. } => "orientation",
            Filter::ClusteredEvents { .. } => "clustered_events",
            Filter::Multiallelic { .. } => "multiallelic",
            Filter::FragmentLength { .. } => "fragment",
            Filter::PolymeraseSlippage { .. } => "slippage",
            Filter::FilteredHaplotype { .. } => "haplotype",
            Filter::Germline { .. } => "germline",
        }
    }

    /// `phredScaledPosteriorAnnotationName()`
    pub fn phred_scaled_posterior_annotation_name(&self) -> Option<&'static str> {
        match self {
            Filter::TumorEvidence => Some("SEQQ"),
            Filter::StrandArtifact(_) => Some("STRANDQ"),
            Filter::Contamination { .. } => Some("CONTQ"),
            Filter::ReadOrientation { .. } => Some("ROQ"),
            Filter::PolymeraseSlippage { .. } => Some("STRQ"),
            Filter::Germline { .. } => Some("GERMQ"),
            _ => None,
        }
    }

    /// `requiredInfoAnnotations()`
    pub fn required_info_annotations(&self) -> &'static [&'static str] {
        match self {
            Filter::TumorEvidence => &["TLOD"],
            Filter::BaseQuality { .. } => &["MBQ"],
            Filter::MappingQuality { .. } => &["MMQ"],
            Filter::DuplicatedAltRead { .. } => &["AS_UNIQ_ALT_READ_COUNT"],
            Filter::StrandArtifact(_) => &["AS_SB_TABLE"],
            Filter::Contamination { .. } => &["POPAF"],
            Filter::StrictStrandBias { .. } => &["AS_SB_TABLE"],
            Filter::ReadPosition { .. } => &["MPOS"],
            Filter::MinAlleleFraction { .. } => &[],
            Filter::NormalArtifact { .. } => &["NALOD", "TLOD"],
            Filter::NRatio { .. } => &["NCount"],
            Filter::PanelOfNormals => &[],
            Filter::ReadOrientation { .. } => &[],
            Filter::ClusteredEvents { .. } => &["ECNT", "ECNTH"],
            Filter::Multiallelic { .. } => &["TLOD"],
            Filter::FragmentLength { .. } => &["MFRL"],
            Filter::PolymeraseSlippage { .. } => &["RPA", "RU"],
            Filter::FilteredHaplotype { .. } => &[],
            Filter::Germline { .. } => &["TLOD", "POPAF"],
        }
    }

    /// true for subclasses of `Mutect2VariantFilter`, false for `Mutect2AlleleFilter`
    pub fn is_variant_filter(&self) -> bool {
        matches!(
            self,
            Filter::NormalArtifact { .. }
                | Filter::NRatio { .. }
                | Filter::PanelOfNormals
                | Filter::ReadOrientation { .. }
                | Filter::ClusteredEvents { .. }
                | Filter::Multiallelic { .. }
                | Filter::FragmentLength { .. }
                | Filter::PolymeraseSlippage { .. }
                | Filter::FilteredHaplotype { .. }
                | Filter::Germline { .. }
        )
    }

    /// `errorProbabilities(vc, filteringEngine, referenceContext)` of `Mutect2AlleleFilter` /
    /// `Mutect2VariantFilter`: one value per alt allele, or an empty list if the filter is not evaluated.
    pub fn error_probabilities(&self, vc: &Record, ctx: &FilterCtx, ref_window: Option<&RefWindow>) -> Res<Vec<f64>> {
        let has_required = self.required_info_annotations().iter().all(|k| vc.has_attribute(k));
        if self.is_variant_filter() {
            let num_alt_alleles = vc.n_alleles() - 1;
            let p = if has_required { self.calculate_error_probability(vc, ctx, ref_window)? } else { 0.0 };
            Ok(vec![round_finite_precision_errors(p); num_alt_alleles])
        } else if has_required {
            Ok(self.calculate_error_probability_for_alleles(vc, ctx)?.into_iter().map(round_finite_precision_errors).collect())
        } else {
            Ok(Vec::new())
        }
    }

    fn hard(flags: Vec<bool>) -> Vec<f64> {
        flags.into_iter().map(|b| if b { 1.0 } else { 0.0 }).collect()
    }

    /// `calculateErrorProbabilityForAlleles` (allele filters)
    fn calculate_error_probability_for_alleles(&self, vc: &Record, ctx: &FilterCtx) -> Res<Vec<f64>> {
        match self {
            Filter::TumorEvidence => {
                let tumor_lods = required_tumor_log_odds(vc)?;
                let ads = ctx.sum_ads_over_samples(vc, true, false)?;
                let total_count = sum_int(&ads) as i32;
                let mut out = Vec::with_capacity(tumor_lods.len());
                for (i, &lod) in tumor_lods.iter().enumerate() {
                    if i + 1 >= ads.len() {
                        return Err(format!("TLOD has more values than alt alleles at {}:{}", vc.contig, vc.pos).into());
                    }
                    let datum = Datum::new(lod, 0.0, 0.0, ads[i + 1], total_count, SomaticClusteringModel::indel_length(vc, i));
                    out.push(ctx.model.probability_of_sequencing_error(&datum));
                }
                Ok(out)
            }
            Filter::BaseQuality { min_median_base_quality } => Ok(Self::hard(vc.attribute_as_int_list("MBQ", 0)?.into_iter().skip(1).map(|q| (q as f64) < *min_median_base_quality).collect())),
            Filter::MappingQuality { min_median_mapping_quality, long_indel_size } => {
                let indel_lengths = vc.indel_lengths();
                let mut mq = vc.attribute_as_int_list("MMQ", 0)?;
                if mq.is_empty() {
                    return Err(format!("empty MMQ at {}:{}", vc.contig, vc.pos).into());
                }
                let ref_qual = mq.remove(0);
                for i in 0..mq.len() {
                    if let Some(l) = &indel_lengths {
                        let len = *l.get(i).ok_or_else(|| format!("MMQ has more values than alleles at {}:{}", vc.contig, vc.pos))?;
                        if len >= *long_indel_size {
                            mq[i] = ref_qual;
                        }
                    }
                }
                Ok(Self::hard(mq.into_iter().map(|q| (q as f64) < *min_median_mapping_quality).collect()))
            }
            Filter::DuplicatedAltRead { unique_alt_read_count } => Ok(Self::hard(vc.attribute_as_int_list("AS_UNIQ_ALT_READ_COUNT", 1)?.into_iter().map(|c| c <= *unique_alt_read_count).collect())),
            Filter::StrandArtifact(state) => Ok(state.calculate_artifact_probabilities(vc)?.iter().map(|e| e.forward_artifact_responsibility + e.reverse_artifact_responsibility).collect()),
            Filter::Contamination { contamination_by_sample, default_contamination } => {
                const EPSILON: f64 = 1.0e-10;
                let n_alt = vc.n_alleles() - 1;
                let mut depths_and_posteriors_per_allele: Vec<Vec<(i32, f64)>> = vec![Vec::new(); n_alt];
                for g in &vc.genotypes {
                    if ctx.is_normal(g) {
                        continue;
                    }
                    let contamination_from_file = contamination_by_sample.get(&g.sample).copied().unwrap_or(*default_contamination);
                    let contamination = jmath::jmax(0.0, jmath::jmin(contamination_from_file, 1.0 - EPSILON));
                    let ads = genotype_ad(vc, g)?;
                    let total_ad = sum_int(ads) as i32;
                    let alt_ads = &ads[1.min(ads.len())..];
                    let neg_log10_afs = vc.attribute_as_double_array("POPAF", f64::INFINITY)?.unwrap_or_else(|| vec![f64::INFINITY, f64::INFINITY]);
                    let allele_frequencies: Vec<f64> = neg_log10_afs.iter().map(|&x| jmath::pow(10.0, -x)).collect();
                    if allele_frequencies.len() > alt_ads.len() || allele_frequencies.len() > n_alt {
                        return Err(format!("POPAF has more values than alt alleles at {}:{}", vc.contig, vc.pos).into());
                    }
                    let log_somatic: Vec<f64> = alt_ads.iter().map(|&alt| ctx.model.log_likelihood_given_somatic(total_ad, alt)).collect();
                    let mut log_odds = vec![0.0; allele_frequencies.len()];
                    for i in 0..allele_frequencies.len() {
                        let af = allele_frequencies[i];
                        let single = 2.0 * af * (1.0 - af) * cmath::binomial_probability(total_ad, alt_ads[i], contamination / 2.0) + (af * af) * cmath::binomial_probability(total_ad, alt_ads[i], contamination);
                        let many = cmath::binomial_probability(total_ad, alt_ads[i], contamination * af);
                        let log_contaminant = jmath::log(jmath::jmax(single, many));
                        log_odds[i] = log_somatic[i] - log_contaminant;
                    }
                    for i in 0..allele_frequencies.len() {
                        let posterior = ctx.posterior_probability_of_error(vc, log_odds[i], i);
                        depths_and_posteriors_per_allele[i].push((alt_ads[i], posterior));
                    }
                }
                Ok(depths_and_posteriors_per_allele.into_iter().map(|mut d| if d.is_empty() { f64::NAN } else { weighted_median_posterior_probability(&mut d) }).collect())
            }
            Filter::StrictStrandBias { min_reads_on_each_strand } => {
                let mut sbs = sbs_for_alleles(vc)?;
                if *min_reads_on_each_strand == 0 || sbs.len() <= 1 {
                    return Ok(Vec::new());
                }
                if vc.has_symbolic_alleles() {
                    sbs = remove_data_for_symbolic_alleles(vc, &sbs, true);
                }
                Ok(Self::hard(sbs[1.min(sbs.len())..].iter().map(|alt| alt.iter().any(|&x| x == 0)).collect()))
            }
            Filter::ReadPosition { min_median_read_position } => Ok(Self::hard(vc.attribute_as_int_list("MPOS", 0)?.into_iter().map(|rp| rp > -1 && (rp as f64) < *min_median_read_position).collect())),
            Filter::MinAlleleFraction { min_af } => {
                // getAltDataByAllele: per alt allele the AF of every tumor genotype that has one
                let n_alt = vc.n_alleles() - 1;
                let mut data: Vec<Vec<f64>> = vec![Vec::new(); n_alt];
                for g in vc.genotypes.iter().filter(|g| g.attr("AF").is_some() && ctx.is_tumor(g)) {
                    let afs = g.attr_as_double_array("AF", None, 1.0)?.unwrap();
                    for (d, af) in data.iter_mut().zip(afs) {
                        d.push(af);
                    }
                }
                Ok(Self::hard(
                    data.iter()
                        .map(|vals| {
                            let mx = vals.iter().copied().fold(None, |m: Option<f64>, x| match m {
                                None => Some(x),
                                Some(m) => Some(if x.total_cmp(&m) == std::cmp::Ordering::Greater { x } else { m }),
                            });
                            mx.unwrap_or(1.0) < *min_af
                        })
                        .collect(),
                ))
            }
            _ => unreachable!("not an allele filter"),
        }
    }

    /// `calculateErrorProbability` (variant filters; hard filters give 1.0 / 0.0)
    fn calculate_error_probability(&self, vc: &Record, ctx: &FilterCtx, ref_window: Option<&RefWindow>) -> Res<f64> {
        let b = |x: bool| if x { 1.0 } else { 0.0 };
        match self {
            Filter::NormalArtifact { normal_pileup_p_value_threshold } => {
                const MIN_NORMAL_ARTIFACT_RATIO: f64 = 0.1;
                const IMPUTED_NORMAL_BASE_QUALITY: i32 = 30;
                let tumor_lods = required_tumor_log_odds(vc)?;
                let index_of_max_tumor_lod = jmath::max_element_index(&tumor_lods);
                let tumor_allele_depths = ctx.sum_ads_over_samples(vc, true, false)?;
                let tumor_depth = sum_int(&tumor_allele_depths) as i32;
                let oob = || -> Box<dyn std::error::Error + Send + Sync> { format!("TLOD/NALOD/AD have inconsistent lengths at {}:{}", vc.contig, vc.pos).into() };
                let tumor_alt_depth = *tumor_allele_depths.get(index_of_max_tumor_lod + 1).ok_or_else(oob)?;
                let normal_allele_depths = ctx.sum_ads_over_samples(vc, false, true)?;
                let normal_depth = sum_int(&normal_allele_depths) as i32;
                let normal_alt_depth = normal_allele_depths[index_of_max_tumor_lod + 1];

                let tumor_allele_fraction = tumor_alt_depth as f64 / tumor_depth as f64;
                let normal_allele_fraction = if normal_depth == 0 { 0.0 } else { normal_alt_depth as f64 / normal_depth as f64 };
                if normal_allele_fraction < MIN_NORMAL_ARTIFACT_RATIO * tumor_allele_fraction {
                    return Ok(0.0);
                }
                let nalod = vc.attribute_as_double_array("NALOD", -1.0)?.unwrap();
                let normal_artifact_negative_log_odds: Vec<f64> = nalod.into_iter().map(|x| -jmath::log10_to_log(x)).collect();
                let normal_artifact_probability = ctx.posterior_probability_of_normal_artifact(*normal_artifact_negative_log_odds.get(index_of_max_tumor_lod).ok_or_else(oob)?);

                let mbq = vc.attribute_as_int_list("MBQ", IMPUTED_NORMAL_BASE_QUALITY)?;
                let median_ref_base_quality = *mbq.first().ok_or_else(|| format!("normal artifact filter needs MBQ at {}:{} (GATK fails here too)", vc.contig, vc.pos))?;
                // QualityUtils.qualToErrorProb(double) = Math.pow(10, q / -10); the JVM-computed table holds the same values
                let err = if (0..=254).contains(&median_ref_base_quality) { m2_math::mathutils::qual_to_error_prob_table()[median_ref_base_quality as usize] } else { jmath::pow(10.0, median_ref_base_quality as f64 / -10.0) };
                let normal_p_value = 1.0 - BinomialDistribution::new(normal_depth, err).cumulative_probability(normal_alt_depth - 1);
                Ok(if normal_p_value < *normal_pileup_p_value_threshold { 1.0 } else { normal_artifact_probability })
            }
            Filter::NRatio { max_n_ratio } => {
                let ads = ctx.sum_ads_over_samples(vc, true, true)?;
                let alt_count = sum_int(&ads) as i32 - ads[0];
                if alt_count == 0 {
                    return Ok(0.0);
                }
                let n_count = vc.attribute_as_int("NCount", 0)?;
                Ok(b(n_count as f64 / alt_count as f64 >= *max_n_ratio))
            }
            Filter::PanelOfNormals => Ok(b(vc.has_attribute("PON"))),
            Filter::ReadOrientation { priors } => {
                if !vc.is_snp() && !vc.is_mnp() {
                    return Ok(0.0);
                }
                let mut depths_and_posteriors: Vec<(i32, f64)> = Vec::new();
                for g in vc.genotypes.iter().filter(|g| ctx.is_tumor(g)) {
                    let artifact_posterior = orientation_artifact_probability(priors, ref_window, vc, g)?;
                    let ads = genotype_ad(vc, g)?;
                    let alt_count = sum_int(ads) as i32 - ads[0];
                    depths_and_posteriors.push((alt_count, artifact_posterior));
                }
                Ok(weighted_median_posterior_probability(&mut depths_and_posteriors))
            }
            Filter::ClusteredEvents { max_events_in_region, max_events_in_haplotype } => {
                let haplotype_event_counts = vc.attribute_as_int_list("ECNTH", 0)?;
                let region_event_counts = vc.attribute_as_int("ECNT", 0)?;
                let mx = haplotype_event_counts.iter().copied().max().ok_or_else(|| format!("empty ECNTH at {}:{}", vc.contig, vc.pos))?;
                Ok(b(mx > *max_events_in_haplotype || region_event_counts > *max_events_in_region))
            }
            Filter::Multiallelic { num_alt_alleles_threshold } => {
                const MULTIALLELIC_LOD_THRESHOLD: f64 = 5.0;
                let tumor_lods = required_tumor_log_odds(vc)?;
                let num_passing = tumor_lods.iter().filter(|&&lod| lod > MULTIALLELIC_LOD_THRESHOLD).count() as i64;
                Ok(b(num_passing > *num_alt_alleles_threshold))
            }
            Filter::FragmentLength { max_median_fragment_length_difference } => {
                let l = vc.attribute_as_int_list("MFRL", 0)?;
                if l.len() < 2 {
                    return Err(format!("MFRL needs at least two values at {}:{}", vc.contig, vc.pos).into());
                }
                Ok(b((l[1].wrapping_sub(l[0])).wrapping_abs() as f64 > *max_median_fragment_length_difference))
            }
            Filter::PolymeraseSlippage { min_slippage_length, slippage_rate } => {
                let rpa = vc.attribute_as_int_list("RPA", 0)?;
                if rpa.len() < 2 {
                    return Ok(0.0);
                }
                let ru = vc.attribute("RU").unwrap_or("");
                let reference_str_base_count = ru.len() as i32 * rpa[0];
                let num_pcr_slips = rpa[0] - rpa[1];
                if reference_str_base_count >= *min_slippage_length && num_pcr_slips.abs() == 1 {
                    let ads = ctx.sum_ads_over_samples(vc, true, false)?;
                    if ads.len() < 2 {
                        return Ok(0.0);
                    }
                    let depth = sum_int(&ads) as i32;
                    let alt_count = sum_int(&ads) as i32 - ads[0];
                    let log_somatic_likelihood = ctx.model.log_likelihood_given_somatic(depth, alt_count);
                    let likelihood_given_slippage_artifact = cmath::regularized_beta(*slippage_rate, ads[1] as f64 + 1.0, ads[0] as f64 + 1.0);
                    let log_odds = log_somatic_likelihood - jmath::log(likelihood_given_slippage_artifact);
                    Ok(ctx.posterior_probability_of_error(vc, log_odds, 0))
                } else {
                    Ok(0.0)
                }
            }
            Filter::FilteredHaplotype { max_intra_haplotype_distance, state } => {
                // phasing of the tumor genotype with the greatest allele fraction (first of equal maxima)
                let mut best: Option<(&Genotype, f64)> = None;
                for g in vc.genotypes.iter().filter(|g| ctx.is_tumor(g)) {
                    let afs = g.attr_as_double_array("AF", Some(&[0.0]), 0.0)?.unwrap();
                    let mx = afs[jmath::max_element_index(&afs)];
                    match best {
                        None => best = Some((g, mx)),
                        Some((_, bm)) => {
                            if bm.total_cmp(&mx) == std::cmp::Ordering::Less {
                                best = Some((g, mx));
                            }
                        }
                    }
                }
                let (tumor_genotype, _) = best.ok_or_else(|| format!("no tumor genotype at {}:{}", vc.contig, vc.pos))?;
                let Some(phasing) = make_phasing_string(tumor_genotype) else { return Ok(0.0) };
                let Some(phased_probs) = state.phased.get(&phasing) else { return Ok(0.0) };
                let mut mx: Option<f64> = None;
                for (pos, p) in phased_probs {
                    if ((pos - vc.pos).abs() as f64) <= *max_intra_haplotype_distance {
                        mx = Some(match mx {
                            None => *p,
                            Some(m) => jmath::jmax(m, *p),
                        });
                    }
                }
                Ok(mx.unwrap_or(0.0))
            }
            Filter::Germline { tumor_segments } => {
                const MIN_ALLELE_FRACTION_FOR_GERMLINE_HOM_ALT: f64 = 0.9;
                const EPSILON: f64 = 1.0e-10;
                let somatic_log_odds = required_tumor_log_odds(vc)?;
                let max_lod_index = jmath::max_element_index(&somatic_log_odds);
                let oob = || -> Box<dyn std::error::Error + Send + Sync> { format!("TLOD/NLOD/POPAF/AD have inconsistent lengths at {}:{}", vc.contig, vc.pos).into() };
                let normal_log_odds: Option<Vec<f64>> = if vc.has_attribute("NLOD") { Some(vc.attribute_as_double_array("NLOD", -1.0)?.unwrap().into_iter().map(jmath::log10_to_log).collect()) } else { None };
                let neg_log10_afs = vc.attribute_as_double_array("POPAF", -1.0)?.unwrap();
                let population_af = jmath::pow(10.0, -*neg_log10_afs.get(max_lod_index).ok_or_else(oob)?);
                if population_af < EPSILON {
                    return Ok(0.0);
                } else if population_af > 1.0 - EPSILON {
                    return Ok(1.0);
                }
                let allele_counts = ctx.sum_ads_over_samples(vc, true, false)?;
                let total_count = sum_int(&allele_counts) as i32;
                if total_count == 0 {
                    return Ok(0.0);
                }
                let alt_count = *allele_counts.get(max_lod_index + 1).ok_or_else(oob)?;
                let alt_allele_fraction = *ctx.weighted_average_of_tumor_afs(vc)?.get(max_lod_index).ok_or_else(oob)?;

                // computeMinorAlleleFraction
                let mut weighted_sum_of_mafs = 0.0f64;
                let vc_end = vc.pos + vc.reference().len() as i64 - 1;
                for g in vc.genotypes.iter().filter(|g| ctx.is_tumor(g)) {
                    let seg = tumor_segments.get(&g.sample).and_then(|segs| segs.iter().find(|s| s.contig == vc.contig && s.start <= vc_end && s.end >= vc.pos));
                    let maf = seg.map(|s| s.minor_allele_fraction).unwrap_or(0.5);
                    weighted_sum_of_mafs += maf * sum_int(genotype_ad(vc, g)?) as f64;
                }
                let maf = weighted_sum_of_mafs / sum_int(&allele_counts) as f64;

                let log_germline_likelihood = jmath::LOG_ONE_HALF + jmath::log_sum_exp(&[BinomialDistribution::new(total_count, maf).log_probability(alt_count), BinomialDistribution::new(total_count, 1.0 - maf).log_probability(alt_count)]);
                let log_somatic_likelihood = ctx.model.log_likelihood_given_somatic(total_count, alt_count);
                let log_odds_of_germline_het_vs_somatic = log_germline_likelihood - log_somatic_likelihood;
                let log_odds_of_germline_hom_alt_vs_somatic = if alt_allele_fraction < MIN_ALLELE_FRACTION_FOR_GERMLINE_HOM_ALT { f64::NEG_INFINITY } else { 0.0 };
                let normal_lod = match &normal_log_odds {
                    Some(v) => *v.get(max_lod_index).ok_or_else(oob)?,
                    None => 0.0,
                };
                Ok(germline_probability(-normal_lod, log_odds_of_germline_het_vs_somatic, log_odds_of_germline_hom_alt_vs_somatic, population_af, ctx.model.log_prior_of_somatic_variant_at(vc, max_lod_index)))
            }
            _ => unreachable!("not a variant filter"),
        }
    }

    /// `accumulateDataForLearning(vc, errorProbabilities, filteringEngine)`
    pub fn accumulate_data_for_learning(&mut self, vc: &Record, by_filter: &[(usize, Vec<f64>)], filter_meta: &[(ErrorType, &'static str)], ctx: &FilterCtx) -> Res<()> {
        match self {
            Filter::StrandArtifact(state) => {
                if vc.has_attribute("AS_SB_TABLE") {
                    let e = state.calculate_artifact_probabilities(vc)?;
                    state.e_steps.extend(e);
                }
            }
            Filter::FilteredHaplotype { state, .. } => {
                const GERMLINE_PROBABILITY_TO_IGNORE_NORMAL_ARTIFACT: f64 = 0.25;
                let max_of = |it: &mut dyn Iterator<Item = f64>| -> f64 {
                    let mut m: Option<f64> = None;
                    for x in it {
                        m = Some(match m {
                            None => x,
                            Some(m) => {
                                if x.total_cmp(&m) == std::cmp::Ordering::Greater { x } else { m }
                            }
                        });
                    }
                    m.unwrap_or(0.0)
                };
                let germline_probability = max_of(&mut by_filter.iter().filter(|(f, _)| filter_meta[*f].1 == "germline").flat_map(|(_, v)| v.iter().copied()));
                let ignore_normal_artifact = germline_probability > GERMLINE_PROBABILITY_TO_IGNORE_NORMAL_ARTIFACT;
                let artifact_probability = max_of(
                    &mut by_filter
                        .iter()
                        .filter(|(f, _)| filter_meta[*f].0 != ErrorType::NonSomatic)
                        .filter(|(f, _)| !(ignore_normal_artifact && filter_meta[*f].1 == "normal_artifact"))
                        .filter(|(f, _)| filter_meta[*f].1 != "haplotype")
                        .flat_map(|(_, v)| v.iter().copied()),
                );
                for g in &vc.genotypes {
                    if !ctx.is_tumor(g) {
                        continue;
                    }
                    let Some(phasing) = make_phasing_string(g) else { continue };
                    state.accumulating.entry(phasing).or_default().push((vc.pos, artifact_probability));
                }
            }
            _ => {}
        }
        Ok(())
    }

    /// `learnParametersAndClearAccumulatedData()`
    pub fn learn_parameters_and_clear_accumulated_data(&mut self) {
        match self {
            Filter::StrandArtifact(state) => {
                state.learn_parameters();
                state.e_steps.clear();
            }
            Filter::FilteredHaplotype { state, .. } => {
                state.phased = std::mem::take(&mut state.accumulating);
            }
            _ => {}
        }
    }
}

/// `FilteredHaplotypeFilter.makePhasingString`
fn make_phasing_string(g: &Genotype) -> Option<String> {
    match (g.attr("PGT"), g.attr("PID")) {
        (Some(pgt), Some(pid)) => Some(format!("{pgt}{pid}")),
        _ => None,
    }
}

/// `GermlineFilter.germlineProbability`
pub fn germline_probability(normal_log_odds: f64, log_odds_of_germline_het_vs_somatic: f64, log_odds_of_germline_hom_alt_vs_somatic: f64, population_af: f64, log_prior_somatic: f64) -> f64 {
    let log_prior_not_somatic = jmath::log1mexp(log_prior_somatic);
    let log_prior_germline_het = jmath::log(2.0 * population_af * (1.0 - population_af));
    let log_prior_germline_hom_alt = jmath::log(population_af * population_af);
    let log_prior_not_germline = jmath::log((1.0 - population_af) * (1.0 - population_af));

    let log_prob_germline_het = log_prior_germline_het + log_odds_of_germline_het_vs_somatic + normal_log_odds + log_prior_not_somatic;
    let log_prob_germline_hom_alt = log_prior_germline_hom_alt + log_odds_of_germline_hom_alt_vs_somatic + normal_log_odds + log_prior_not_somatic;
    let log_prob_germline = jmath::log_sum_exp(&[log_prob_germline_het, log_prob_germline_hom_alt]);
    let log_prob_somatic = log_prior_not_germline + log_prior_somatic;
    jmath::normalize_from_log_to_linear_space(&[log_prob_germline, log_prob_somatic])[0]
}

/// `ReadOrientationFilter.artifactProbability(referenceContext, vc, g)`
fn orientation_artifact_probability(priors: &HashMap<String, ArtifactPriorCollection>, ref_window: Option<&RefWindow>, vc: &Record, g: &Genotype) -> Res<f64> {
    if g.is_hom_ref() || (!vc.is_snp() && !vc.is_mnp()) {
        return Ok(0.0);
    }
    let Some(collection) = priors.get(&g.sample) else { return Ok(0.0) };
    let tumor_lods = vc.attribute_as_double_array("TLOD", -1.0)?.ok_or_else(|| format!("no TLOD at {}:{}", vc.contig, vc.pos))?;
    let index_of_max_tumor_lod = jmath::max_element_index(&tumor_lods);
    let alt_allele = vc.alt_alleles().get(index_of_max_tumor_lod).ok_or_else(|| format!("TLOD has more values than alt alleles at {}:{}", vc.contig, vc.pos))?;
    if is_symbolic(alt_allele) {
        return Err(format!("symbolic alt allele in read orientation filter at {}:{}", vc.contig, vc.pos).into());
    }
    let ref_window = ref_window.ok_or("reference bases are required by the read orientation filter")?;
    let mut mx: Option<f64> = None;
    for (n, &alt_base) in alt_allele.as_bytes().iter().enumerate() {
        let alt_index = orientation::base_index(alt_base).ok_or_else(|| format!("Alt allele must be in {{A, C, G, T}} but got {} at {}:{}", alt_base as char, vc.contig, vc.pos))?;
        let p = orientation_artifact_probability_at(collection, ref_window, vc.pos + n as i64, g, index_of_max_tumor_lod, alt_index)?;
        mx = Some(match mx {
            None => p,
            Some(m) => jmath::jmax(m, p),
        });
    }
    Ok(mx.unwrap_or(0.0))
}

fn orientation_artifact_probability_at(collection: &ArtifactPriorCollection, ref_window: &RefWindow, ref_position: i64, g: &Genotype, index_of_max_tumor_lod: usize, alt_base: usize) -> Res<f64> {
    let Some(ref_context) = ref_window.kmer_around(ref_position) else { return Ok(0.0) };
    if ref_context.contains('N') {
        return Ok(0.0);
    }
    let Some(ref_allele) = orientation::base_index(ref_context.as_bytes()[1]) else { return Ok(0.0) };
    let (Some(f1r2), Some(f2r1)) = (g.attr_as_int_array("F1R2", 0)?, g.attr_as_int_array("F2R1", 0)?) else { return Ok(0.0) };
    if f1r2.len() <= index_of_max_tumor_lod + 1 || f2r1.len() <= index_of_max_tumor_lod + 1 {
        return Err(format!("F1R2/F2R1 of sample {} have too few values", g.sample).into());
    }
    let ref_count = f1r2[0] + f2r1[0];
    let alt_f1r2 = f1r2[index_of_max_tumor_lod + 1];
    let alt_f2r1 = f2r1[index_of_max_tumor_lod + 1];
    let alt_count = alt_f1r2 + alt_f2r1;
    let Some(prior) = collection.get(&ref_context) else { return Ok(0.0) };
    let depth = ref_count + alt_count;
    let posterior = orientation::compute_responsibilities(ref_allele, alt_base, alt_count, alt_f1r2, depth, &prior.pi, true);
    Ok(jmath::jmax(posterior[alt_base], posterior[4 + alt_base]))
}
