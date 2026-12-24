//! `SomaticGenotypingEngine.callMutations` (GATK 4.6.1.0, default Mutect2 path) with `SubsettedLikelihoodMatrix`
//! and `PerAlleleCollection` folded into index arithmetic.

use crate::allele::VAllele;
use crate::annotations::{AnnotationData, annotate_context};
use crate::params::{GenotypingContext, GermlineVariant};
use crate::phasing::phase_calls;
use crate::record::{Genotype, Value, VariantRecord};
use crate::vcutils::{self, MergedVc};
use m2_core::haplotype::{Event, EventMap, Haplotype};
use m2_core::read_utils;
use m2_core::types::{Loc, Read};
use m2_likelihood::{Allele, AlleleLikelihoods, Fragment, SampleMatrix};
use m2_math::mathutils::{self, LOG_ONE_HALF, log10_to_log, log_sum_exp, log_to_log10};
use m2_math::somatic_likelihoods::{LogLikelihoodMatrix, allele_fractions_posterior, log_evidence};
use std::collections::{BTreeMap, BTreeSet, HashSet};

/// Lightweight evidence handle used while marginalizing: index into the per-sample read / fragment list plus
/// the evidence's interval (`Locatable`; `tid < 0` when Java's `getContig()` would be null).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Ev {
    pub idx: u32,
    pub loc: Loc,
}

/// Lightweight haplotype allele (only the reference flag is needed once haplotypes are addressed by index).
#[derive(Clone, Copy, Debug)]
struct HapA(bool);
impl Allele for HapA {
    fn is_reference(&self) -> bool { self.0 }
}

/// The region-level inputs of `callMutations` besides the likelihoods.
#[derive(Clone, Copy, Debug)]
pub struct RegionInput<'a> {
    /// `assemblyResultSet.getPaddedReferenceLoc()`
    pub padded_reference_loc: Loc,
    /// `assemblyResultSet.getFullReferenceWithPadding()` (reference bases over `padded_reference_loc`)
    pub full_reference_with_padding: &'a [u8],
    /// `regionForGenotyping.getSpan()` (`activeRegionWindow`)
    pub genotyping_span: Loc,
    /// window of the `ReferenceContext` given to `callRegion`: the padded span of the ORIGINAL assembly
    /// region (`AssemblyRegion::padded_loc` of `m2-active`); bounds the reference context of STR annotations
    pub reference_context_window: Loc,
    /// the whole contig (index = position - 1), upper case
    pub contig_reference: &'a [u8],
}

/// `CalledHaplotypes`: the calls in output order and the indices of the haplotypes that support them.
#[derive(Clone, Debug)]
pub struct CalledHaplotypes {
    pub calls: Vec<VariantRecord>,
    pub called_haplotypes: BTreeSet<usize>,
}

/// `SomaticGenotypingEngine.callMutations(...)`: genotype one assembled region.
///
/// `likelihoods`: natural-log read x haplotype likelihoods exactly as returned by
/// `m2_likelihood::compute_read_likelihoods` (reads realigned, `Read::sample` = sample index). Returns the
/// annotated calls in Java's order (ascending event start).
pub fn call_mutations(
    likelihoods: AlleleLikelihoods<Read, Haplotype>,
    padded_reference_loc: Loc,
    full_reference_with_padding: &[u8],
    genotyping_span: Loc,
    reference_context_window: Loc,
    contig_reference: &[u8],
    ctx: &GenotypingContext,
) -> Vec<VariantRecord> {
    let region = RegionInput { padded_reference_loc, full_reference_with_padding, genotyping_span, reference_context_window, contig_reference };
    call_mutations_with_haplotypes(likelihoods, &region, ctx).calls
}

fn read_loc(r: &Read) -> Loc {
    if read_utils::is_unmapped(r) { Loc::new(-1, 0, 0) } else { Loc::new(r.tid, r.start, r.end()) }
}

fn lighten<E>(lk: &AlleleLikelihoods<E, Haplotype>, loc_of: impl Fn(&E) -> Loc) -> AlleleLikelihoods<Ev, HapA> {
    let alleles: Vec<HapA> = lk.alleles().iter().map(|h| HapA(h.is_ref)).collect();
    let n = lk.number_of_samples();
    let evidence: Vec<Vec<Ev>> = (0..n).map(|s| lk.sample_evidence(s).iter().enumerate().map(|(i, e)| Ev { idx: i as u32, loc: loc_of(e) }).collect()).collect();
    let values: Vec<Vec<f64>> = (0..n).map(|s| lk.sample_values(s).to_vec()).collect();
    AlleleLikelihoods::from_parts(alleles, evidence, None, values, lk.is_natural_log())
}

/// `SomaticGenotypingEngine.combinedLikelihoodMatrix` for the given samples and allele rows
/// (alleles x concatenated evidence), as the `RealMatrix` of `getAsRealMatrix`.
fn combined_matrix(lk: &AlleleLikelihoods<Ev, VAllele>, samples: &[usize], allele_rows: &[usize]) -> LogLikelihoodMatrix {
    let total: usize = samples.iter().map(|&s| lk.sample_evidence_count(s)).sum();
    let mut m = LogLikelihoodMatrix::new(allele_rows.len(), total);
    let mut offset = 0;
    for &s in samples {
        let sm: SampleMatrix<Ev, VAllele> = lk.sample_matrix(s);
        let n = sm.evidence_count();
        for (row, &a) in allele_rows.iter().enumerate() {
            m.data[row * total + offset..row * total + offset + n].copy_from_slice(sm.allele_likelihoods(a));
        }
        offset += n;
    }
    m
}

fn without_row(m: &LogLikelihoodMatrix, row: usize) -> LogLikelihoodMatrix {
    let mut out = LogLikelihoodMatrix::new(m.n_alleles - 1, m.n_reads);
    let mut k = 0;
    for a in 0..m.n_alleles {
        if a == row {
            continue;
        }
        out.data[k * m.n_reads..(k + 1) * m.n_reads].copy_from_slice(m.row(a));
        k += 1;
    }
    out
}

/// The engine state that depends only on the arguments.
struct Engine<'a> {
    ctx: &'a GenotypingContext,
    ref_pseudocount: f64,
    alt_pseudocount: f64,
}

impl Engine<'_> {
    /// `makePriorPseudocounts`
    fn make_prior_pseudocounts(&self, num_alleles: usize) -> Vec<f64> {
        (0..num_alleles).map(|n| if n == 0 { self.ref_pseudocount } else { self.alt_pseudocount }).collect()
    }

    /// `somaticLogOdds(logMatrix)`: per allele row the log odds of the allele being present at some fraction
    /// (`None` for the reference row).
    fn somatic_log_odds(&self, log_matrix: &LogLikelihoodMatrix, ref_index: usize) -> Vec<Option<f64>> {
        let log_evidence_with_all_alleles =
            if log_matrix.n_reads == 0 { 0.0 } else { log_evidence(log_matrix, &self.make_prior_pseudocounts(log_matrix.n_alleles)) };
        (0..log_matrix.n_alleles)
            .map(|a| {
                if a == ref_index {
                    return None;
                }
                let without = without_row(log_matrix, a);
                let log_evidence_without_this_allele =
                    if without.n_reads == 0 { 0.0 } else { log_evidence(&without, &self.make_prior_pseudocounts(without.n_alleles)) };
                Some(log_evidence_with_all_alleles - log_evidence_without_this_allele)
            })
            .collect()
    }
}

/// `diploidAltLogOdds(matrix)`: hom-ref log likelihood minus ref/alt het log likelihood per alt allele row.
fn diploid_alt_log_odds(matrix: &LogLikelihoodMatrix, ref_index: usize) -> Vec<Option<f64>> {
    let num_reads = matrix.n_reads;
    let mut hom_ref_log_likelihood = 0.0;
    for r in 0..num_reads {
        hom_ref_log_likelihood += matrix.get(ref_index, r);
    }
    (0..matrix.n_alleles)
        .map(|a| {
            if a == ref_index {
                return None;
            }
            let mut het_log_likelihood = 0.0;
            for r in 0..num_reads {
                het_log_likelihood += log_sum_exp(&[matrix.get(ref_index, r), matrix.get(a, r)]) + LOG_ONE_HALF;
            }
            Some(hom_ref_log_likelihood - het_log_likelihood)
        })
        .collect()
}

/// `SomaticGenotypingEngine.getGermlineAltAlleleFrequencies(allAlleles, germlineVCs, default)`
pub fn get_germline_alt_allele_frequencies(all_alleles: &[VAllele], germline_vcs: &[GermlineVariant], af_of_alleles_not_in_germline_resource: f64) -> Vec<f64> {
    assert!(!all_alleles.is_empty(), "allAlleles are empty -- there is not even a reference allele.");
    let mut allele_frequencies = vec![af_of_alleles_not_in_germline_resource; all_alleles.len()];
    for germline_vc in germline_vcs {
        let mut germline_alleles = vec![VAllele::reference(&germline_vc.ref_allele)];
        germline_alleles.extend(germline_vc.alt_alleles.iter().map(|a| VAllele::alt(a)));
        let germline_indices = vcutils::allele_indices(all_alleles, &germline_alleles);
        let germline_alt_afs: Vec<f64> = germline_vc.af.iter().map(|x| x.unwrap_or(af_of_alleles_not_in_germline_resource)).collect();
        // skip VCs with a bad AF field that got parsed as a wrong-length list
        if germline_alt_afs.len() == germline_alleles.len() - 1 {
            for allele_index in 1..all_alleles.len() {
                if let Some(germline_index) = germline_indices[allele_index] {
                    // Java: germlineAltAFs.get(germlineIndex - 1) throws for index 0 (an alt equal to the germline ref)
                    if germline_index >= 1 {
                        allele_frequencies[allele_index] = germline_alt_afs[germline_index - 1];
                    }
                }
            }
        }
    }
    allele_frequencies[1..].to_vec()
}

/// `callMutations` returning also the called haplotypes (`CalledHaplotypes`).
pub fn call_mutations_with_haplotypes(log_read_likelihoods: AlleleLikelihoods<Read, Haplotype>, region: &RegionInput, ctx: &GenotypingContext) -> CalledHaplotypes {
    call_mutations_ext(log_read_likelihoods, region, ctx, None)
}

/// Side outputs of `callMutations` needed by `--bam-output` (`withBamOut`); see [`call_mutations_ext`].
#[derive(Clone, Debug, Default)]
pub struct CallExtras {
    /// the called haplotypes in the order of their first insertion into Java's `calledHaplotypes` HashSet
    /// (needed to reproduce the iteration order of that set)
    pub called_haplotypes_in_order: Vec<usize>,
    /// `annotateReadLikelihoodsWithSupportedAlleles`: `(Read::id, "contig-less" entry)` in the order Java appends
    /// to the read's `XA` tag: `(read id, call start, allele index)`
    pub supported_alleles: Vec<(u64, i64, usize)>,
}

/// [`call_mutations_with_haplotypes`] with the optional bamout side outputs. With `ctx.params.emit_ref_conf`
/// the `<NON_REF>` allele is added to every site (`emitRefConf`).
pub fn call_mutations_ext(log_read_likelihoods: AlleleLikelihoods<Read, Haplotype>, region: &RegionInput, ctx: &GenotypingContext, extras: Option<&mut CallExtras>) -> CalledHaplotypes {
    call_mutations_full(log_read_likelihoods, region, ctx, extras, &[])
}

/// `callMutations` with force-calling alleles (`givenAlleles`, see [`crate::given_alleles`]): alternate alleles
/// consistent with a given allele are emitted and genotyped whatever their tumor / normal log odds.
pub fn call_mutations_given(log_read_likelihoods: AlleleLikelihoods<Read, Haplotype>, region: &RegionInput, ctx: &GenotypingContext, given_alleles: &[Event]) -> CalledHaplotypes {
    call_mutations_full(log_read_likelihoods, region, ctx, None, given_alleles)
}

/// `SomaticGenotypingEngine.callMutations` with every option: bamout side outputs ([`call_mutations_ext`]) and
/// force-calling alleles ([`call_mutations_given`]).
pub fn call_mutations_full(mut log_read_likelihoods: AlleleLikelihoods<Read, Haplotype>, region: &RegionInput, ctx: &GenotypingContext, mut extras: Option<&mut CallExtras>, given_alleles: &[Event]) -> CalledHaplotypes {
    assert!(log_read_likelihoods.number_of_samples() > 0, "likelihoods have no samples");
    let params = &ctx.params;
    let n_samples = log_read_likelihoods.number_of_samples();
    assert!(n_samples == ctx.is_normal.len(), "sample count of the likelihoods and the context differ");
    let has_normal = ctx.has_normal();
    let tid = region.padded_reference_loc.tid;
    let engine = Engine {
        ctx,
        ref_pseudocount: 1.0,
        alt_pseudocount: if params.min_af == 0.0 { 1.0 } else { 1.0 - 2f64.ln() / params.min_af.ln() },
    };
    let _ = engine.ctx;

    // EventMap.buildEventMapsForHaplotypes(haplotypes, fullReferenceWithPadding, paddedReferenceLoc, debug, maxMnpDistance)
    let event_maps: Vec<EventMap> = log_read_likelihoods
        .alleles()
        .iter()
        .map(|h| EventMap::from_haplotype(h, region.full_reference_with_padding, region.padded_reference_loc, params.max_mnp_distance))
        .collect();

    let mut event_starts: BTreeSet<i64> = BTreeSet::new();
    for em in &event_maps {
        event_starts.extend(em.get_start_positions());
    }
    let event_starts: Vec<i64> = event_starts.into_iter().filter(|&loc| region.genotyping_span.start <= loc && loc <= region.genotyping_span.end).collect();

    if params.phred_scaled_global_read_mismapping_rate > 0 {
        log_read_likelihoods.normalize_likelihoods(mathutils::qual_to_log_error_prob(params.phred_scaled_global_read_mismapping_rate as f64), true);
    }
    // groupEvidence(MTAC.independentMates ? read -> read : GATKRead::getName, Fragment::createAndAvoidFailure)
    let log_fragment_likelihoods: AlleleLikelihoods<Fragment, Haplotype> =
        if params.independent_mates { log_read_likelihoods.group_reads_independently() } else { log_read_likelihoods.group_reads_into_fragments() };

    let light_reads = lighten(&log_read_likelihoods, read_loc);
    let light_fragments = lighten(&log_fragment_likelihoods, |f: &Fragment| f.interval);
    // [annotations] per-haplotype fragment support for AssemblyComplexity (only with a non-default annotation set)
    let ext_annotations = params.annotations.as_deref();
    let hap_support_counts: Vec<i32> = if ext_annotations.is_some_and(|c| c.has(crate::ann_config::Ann::AssemblyComplexity)) {
        let mut c = vec![0i32; light_fragments.number_of_alleles()];
        for b in light_fragments.best_alleles_breaking_ties() { if let Some(a) = b.allele_index { c[a] += 1; } }
        c
    } else { Vec::new() };
    let (haplotypes, reads_by_sample, _, _, _) = log_read_likelihoods.into_parts();
    let (_, fragments_by_sample, _, _, _) = log_fragment_likelihoods.into_parts();

    let tumor_samples: Vec<usize> = (0..n_samples).filter(|&s| !ctx.is_normal[s]).collect();
    let normal_samples: Vec<usize> = (0..n_samples).filter(|&s| ctx.is_normal[s]).collect();
    assert!(!tumor_samples.is_empty(), "no tumor sample");
    let contig_len = ctx.seq_dict.len(tid);
    let emission_log_odds = params.get_emission_log_odds();
    let normal_log_odds_threshold = log10_to_log(params.normal_log10_odds);

    let mut called_haplotypes: BTreeSet<usize> = BTreeSet::new();
    let mut return_calls: Vec<VariantRecord> = Vec::new();
    let mut potential_somatic_events_in_region: HashSet<Event> = HashSet::new();

    for &loc in &event_starts {
        let events_at_this_loc = vcutils::get_variants_from_active_haplotypes(loc, &event_maps, false);
        let Some(merged_vc): Option<MergedVc> = vcutils::make_merged_variant_context(&events_at_this_loc) else { continue };
        // [gvcf] mergedVC = emitRefConf ? ReferenceConfidenceUtils.addNonRefSymbolicAllele(merged) : merged
        let merged_vc = if params.emit_ref_conf { let mut m = merged_vc; m.alleles.push(VAllele::non_ref()); m } else { merged_vc };

        // converting haplotype likelihoods to allele likelihoods
        let allele_mapper = vcutils::create_allele_mapper(&merged_vc, loc, &event_maps, true);
        let mut log_likelihoods: AlleleLikelihoods<Ev, VAllele> = light_fragments.marginalize(allele_mapper.clone());
        let overlap = Loc::new(tid, merged_vc.start, merged_vc.end()).expand_within_contig(params.informative_read_overlap_margin, contig_len);
        log_likelihoods.retain_evidence(|e| overlap.overlaps(&e.loc));
        // [gvcf] logLikelihoods.addNonReferenceAllele(Allele.NON_REF_ALLELE)
        if params.emit_ref_conf { log_likelihoods.add_non_reference_allele(VAllele::non_ref()); }

        let n_alleles = log_likelihoods.number_of_alleles();
        let all_rows: Vec<usize> = (0..n_alleles).collect();
        let ref_index = log_likelihoods.alleles().iter().position(|a| a.is_ref).expect("No ref allele found in likelihoods");

        let log_tumor_matrix = combined_matrix(&log_likelihoods, &tumor_samples, &all_rows);
        let tumor_log_odds = engine.somatic_log_odds(&log_tumor_matrix, ref_index);

        let log_normal_matrix = combined_matrix(&log_likelihoods, &normal_samples, &all_rows);
        let normal_log_odds = diploid_alt_log_odds(&log_normal_matrix, ref_index);
        let normal_artifact_log_odds = engine.somatic_log_odds(&log_normal_matrix, ref_index);

        // indices (into the allele mapper / likelihood alleles) of mergedVC's alternate alleles: 1..=n_alts
        let merged_alt_indices: Vec<usize> = merged_vc.alleles[1..]
            .iter()
            .map(|a| log_likelihoods.alleles().iter().position(|x| x == a).expect("merged allele missing from the allele mapper"))
            .collect();

        // forcedAlleles = AssemblyBasedCallerUtils.allelesConsistentWithGivenAlleles(givenAlleles, mergedVC)
        let forced: Vec<bool> = if given_alleles.is_empty() { Vec::new() } else {
            let alts: Vec<&VAllele> = merged_alt_indices.iter().map(|&a| log_likelihoods.get_allele(a)).collect();
            let consistent = crate::given_alleles::alleles_consistent_with_given_alleles(given_alleles, &merged_vc.alleles[0].bases, &alts);
            let mut by_index = vec![false; n_alleles];
            for (&a, c) in merged_alt_indices.iter().zip(consistent) { by_index[a] = c; }
            by_index
        };
        let is_forced = |a: usize| forced.get(a).copied().unwrap_or(false);
        let tumor_alt_alleles: Vec<usize> = merged_alt_indices.iter().copied().filter(|&a| is_forced(a) || tumor_log_odds[a].unwrap() > emission_log_odds).collect();
        let alleles_to_genotype: Vec<usize> = tumor_alt_alleles
            .iter()
            .copied()
            .filter(|&a| is_forced(a) || !has_normal || params.genotype_germline_sites || normal_log_odds[a].unwrap() > normal_log_odds_threshold)
            .collect();

        // record somatic alleles for later use in the Event Count annotation
        for &a in &merged_alt_indices {
            if tumor_log_odds[a].unwrap() > emission_log_odds && (!has_normal || normal_log_odds[a].unwrap() > normal_log_odds_threshold) {
                potential_somatic_events_in_region.insert(Event::new(tid, merged_vc.start, &merged_vc.alleles[0].bases, &log_likelihoods.get_allele(a).bases));
            }
        }

        // if every alt allele is germline, skip this variant
        if alleles_to_genotype.is_empty() {
            continue;
        }

        let mut all_alleles_to_emit_idx: Vec<usize> = vec![ref_index];
        all_alleles_to_emit_idx.extend(tumor_alt_alleles.iter().copied());
        let all_alleles_to_emit: Vec<VAllele> = all_alleles_to_emit_idx.iter().map(|&a| log_likelihoods.get_allele(a).clone()).collect();

        let mut info: BTreeMap<String, Value> = BTreeMap::new();
        // getNegativeLogPopulationAFAnnotation(featureContext.getValues(MTAC.germlineResource, loc), ...)
        let germline_vcs = ctx.germline_resource.as_ref().map(|r| r.variants_starting_at(tid, loc)).unwrap_or_default();
        let population_afs = get_germline_alt_allele_frequencies(&all_alleles_to_emit, &germline_vcs, ctx.default_allele_frequency());
        info.insert("POPAF".to_string(), Value::Doubles(population_afs.iter().map(|&x| -x.log10()).collect()));
        info.insert("TLOD".to_string(), Value::Doubles(tumor_alt_alleles.iter().map(|&a| log_to_log10(tumor_log_odds[a].unwrap())).collect()));
        if has_normal {
            info.insert("NALOD".to_string(), Value::Doubles(tumor_alt_alleles.iter().map(|&a| log_to_log10(normal_artifact_log_odds[a].unwrap())).collect()));
            info.insert("NLOD".to_string(), Value::Doubles(tumor_alt_alleles.iter().map(|&a| log_to_log10(normal_log_odds[a].unwrap())).collect()));
        }
        if ctx.panel_of_normals.as_ref().is_some_and(|p| p.has_site(tid, merged_vc.start)) {
            info.insert("PON".to_string(), Value::Flag);
        }

        // addGenotypes(logLikelihoods, allAllelesToEmit, callVcb)
        let genotypes: Vec<Genotype> = (0..n_samples)
            .map(|s| {
                let log_matrix = combined_matrix(&log_likelihoods, &[s], &all_alleles_to_emit_idx);
                let flat_prior_pseudocounts = vec![1.0; log_matrix.n_alleles];
                let allele_fractions_posterior =
                    if log_matrix.n_reads == 0 { flat_prior_pseudocounts.clone() } else { allele_fractions_posterior(&log_matrix, &flat_prior_pseudocounts, None) };
                let tumor_allele_fractions_mean = mathutils::normalize_sum_to_one(&allele_fractions_posterior);
                let mut attributes = BTreeMap::new();
                attributes.insert("AF".to_string(), Value::Doubles(tumor_allele_fractions_mean[1..].to_vec()));
                Genotype {
                    // TODO (GATK): the genotype in the normal is always assumed hom ref
                    alleles: if ctx.is_normal[s] { vec![0, 0] } else { (0..all_alleles_to_emit.len()).collect() },
                    phased: false,
                    // AD from getEffectiveCounts is always overwritten by the DepthPerAlleleBySample annotation
                    ad: None,
                    dp: None,
                    attributes,
                }
            })
            .collect();

        // GATKVariantContextUtils.trimAlleles(call, true, true)
        let (trimmed_alleles, trimmed_start) = vcutils::trim_alleles(&all_alleles_to_emit, merged_vc.start, true, true);
        let trimmed_to_untrimmed: Vec<(VAllele, Vec<usize>)> = trimmed_alleles.iter().cloned().zip(all_alleles_to_emit_idx.iter().map(|&a| vec![a])).collect();
        // (Java iterates a HashMap here, so its allele order is arbitrary; nothing downstream depends on it)
        let trimmed_likelihoods = log_likelihoods.marginalize(trimmed_to_untrimmed.clone());

        // AlleleLikelihoods for annotation only
        let mut log_read_allele_likelihoods: AlleleLikelihoods<Ev, VAllele> = light_reads.marginalize(allele_mapper.clone());
        log_read_allele_likelihoods.retain_evidence(|e| overlap.overlaps(&e.loc));
        // [gvcf] logReadAlleleLikelihoods.addNonReferenceAllele(Allele.NON_REF_ALLELE)
        if params.emit_ref_conf { log_read_allele_likelihoods.add_non_reference_allele(VAllele::non_ref()); }
        let trimmed_likelihoods_for_annotation = log_read_allele_likelihoods.marginalize(trimmed_to_untrimmed);

        let mut call = VariantRecord {
            tid,
            start: trimmed_start,
            end: trimmed_start + trimmed_alleles[0].bases.len() as i64 - 1,
            alleles: trimmed_alleles,
            info,
            genotypes,
        };
        let annotation_data = AnnotationData {
            read_likelihoods: &trimmed_likelihoods_for_annotation,
            fragment_likelihoods: &trimmed_likelihoods,
            reads: &reads_by_sample,
            fragments: &fragments_by_sample,
            contig_reference: region.contig_reference,
            reference_context_window: region.reference_context_window,
        };
        if let Some(cfg) = ext_annotations {
            // [annotations] a non-default annotation set
            // AD of addGenotypes: round(getEffectiveCounts(logMatrix)), kept when DepthPerAlleleBySample is off
            let effective_ad: Vec<Vec<i32>> = (0..n_samples).map(|s| {
                let m = combined_matrix(&log_likelihoods, &[s], &all_alleles_to_emit_idx);
                if m.n_reads == 0 { return vec![0; m.n_alleles]; }
                let counts = mathutils::sum_array_function(0, m.n_reads, |read| mathutils::normalize_from_log_to_linear_space(&(0..m.n_alleles).map(|a| m.data[a * m.n_reads + read]).collect::<Vec<_>>()));
                counts.iter().map(|&x| mathutils::java_math_round(x) as i32).collect()
            }).collect();
            let lods: Vec<f64> = tumor_alt_alleles.iter().map(|&a| log_to_log10(tumor_log_odds[a].unwrap())).collect();
            let hap_bases: Vec<Vec<u8>> = if hap_support_counts.is_empty() { Vec::new() } else { haplotypes.iter().map(|h| h.bases.clone()).collect() };
            crate::ann_ext::annotate_context_ext(&mut call, &annotation_data, &crate::ann_ext::ExtInput {
                cfg, tumor_lods: &lods, effective_ad: &effective_ad, hap_support_counts: &hap_support_counts, hap_bases: &hap_bases, event_maps: &event_maps,
                ref_hap_index: haplotypes.iter().position(|h| h.is_ref), sample_names: &ctx.samples,
            });
        } else {
            annotate_context(&mut call, &annotation_data);
        }

        if params.original_alignment_annotation && ext_annotations.is_none() {
            // OriginalAlignment (--annotation OriginalAlignment, on by default in --mitochondria-mode)
            let lods: Vec<f64> = tumor_alt_alleles.iter().map(|&a| log_to_log10(tumor_log_odds[a].unwrap())).collect();
            let ocm = crate::annotations::original_alignment(&lods, &trimmed_likelihoods_for_annotation, &reads_by_sample);
            call.info.insert("OCM".to_string(), Value::Int(ocm));
        }

        // [engine-b] mutect3DatasetEngine.ifPresent(engine -> engine.addData(...))
        if crate::mutect3::enabled() { crate::mutect3::add_data(&call, merged_vc.start, &trimmed_likelihoods_for_annotation, &light_fragments, &reads_by_sample, &fragments_by_sample, &haplotypes, &event_maps, region, ctx); }

        // [bamout] AssemblyBasedCallerUtils.annotateReadLikelihoodsWithSupportedAlleles(trimmedCall, trimmedLikelihoods, Fragment::getReads)
        if let Some(x) = extras.as_deref_mut() {
            for s in 0..n_samples {
                let fevidence = trimmed_likelihoods.sample_evidence(s);
                for ba in trimmed_likelihoods.best_alleles_breaking_ties_for_sample(s) {
                    if !ba.is_informative() { continue; }
                    let Some(a) = ba.allele_index else { continue };
                    for read in &fragments_by_sample[s][fevidence[ba.evidence_index].idx as usize].reads {
                        x.supported_alleles.push((read.id, call.start, a));
                    }
                }
            }
        }
        for &a in &all_alleles_to_emit_idx {
            // (<NON_REF> is not in the allele mapper: `alleleMapper.get(allele)` is null and skipped)
            let Some(entry) = allele_mapper.get(a) else { continue };
            if let Some(x) = extras.as_deref_mut() {
                for &h in &entry.1 { if !called_haplotypes.contains(&h) && !x.called_haplotypes_in_order.contains(&h) { x.called_haplotypes_in_order.push(h); } }
            }
            called_haplotypes.extend(entry.1.iter().copied());
        }
        return_calls.push(call);
    }

    // AssemblyBasedCallerUtils.phaseCalls(returnCalls, calledHaplotypes)
    phase_calls(&mut return_calls, &called_haplotypes, &event_maps);

    // number of somatic events in the best haplotype of each called variant
    let n_haps = light_reads.number_of_alleles();
    let mut haplotype_support_counts = vec![0i32; n_haps];
    for best in light_reads.best_alleles_breaking_ties() {
        if let Some(a) = best.allele_index {
            haplotype_support_counts[a] += 1;
        }
    }
    for call in &mut return_calls {
        let mut event_count_annotation: Option<Vec<i32>> = None;
        for allele in &call.alleles[1..] {
            // note: this creates the minimal representation behind the scenes
            let event = Event::new(tid, call.start, &call.alleles[0].bases, &allele.bases);
            // haplotypes containing the event, in haplotype order
            let mut best_haplotype: Option<usize> = None;
            for h in 0..n_haps {
                if event_maps[h].get_events().any(|e| *e == event) {
                    // stable sort by descending support, first element
                    if best_haplotype.is_none_or(|b| haplotype_support_counts[h] > haplotype_support_counts[b]) {
                        best_haplotype = Some(h);
                    }
                }
            }
            if let Some(b) = best_haplotype {
                let count = event_maps[b].get_events().filter(|e| potential_somatic_events_in_region.contains(e)).count() as i32;
                event_count_annotation.get_or_insert_with(Vec::new).push(count);
            }
        }
        call.info.insert("ECNTH".to_string(), event_count_annotation.map_or(Value::Missing, Value::Ints));
        call.info.insert("ECNT".to_string(), Value::Int(potential_somatic_events_in_region.len() as i64));
    }
    CalledHaplotypes { calls: return_calls, called_haplotypes }
}
