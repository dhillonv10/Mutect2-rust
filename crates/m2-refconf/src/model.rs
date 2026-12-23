//! `SomaticReferenceConfidenceModel` and its callers in `Mutect2Engine.callRegion` (GATK 4.6.1.0).
//!
//! The somatic model overrides `calcGenotypeLikelihoodsOfRefVsAny` (pileup based ref vs. non-ref log odds with
//! `Mutect2Engine.logLikelihoodRatio`), `addGenotypeData` (FORMAT TLOD) and turns `doIndelRefConfCalc` into a
//! no-op, so `refModelDelQual`, the soft-clip fragment check (`useSoftClippedBases`) and the
//! indel-informative-depth machinery of the germline `ReferenceConfidenceModel` are never consulted by Mutect2.

use m2_active::local_util::{fast_bernoulli_entropy, log1mexp, LlrMath};
use m2_assembly::prep::{read_coordinate_compare, read_overlaps};
use m2_assembly::trimmer::trim_region;
use m2_core::clipping::{hard_clip_adaptor_sequence, hard_clip_low_qual_ends, hard_clip_soft_clipped_bases, hard_clip_to_region};
use m2_core::read_utils::{get_adaptor_boundary, get_end, get_start, is_base_inside_adaptor, is_unmapped};
use m2_core::types::{cigar_read_len, CigarOp, Loc, Read};
use m2_genotype::VariantRecord;
use m2_math::mathutils::{log_gamma, log_to_log10};

/// `ReferenceConfidenceModel.BASE_QUAL_THRESHOLD`
pub const BASE_QUAL_THRESHOLD: u8 = 6;
/// `PileupElement.DELETION_QUAL`
pub const DELETION_QUAL: u8 = 16;
/// `Mutect2Engine.MIN_TAIL_QUALITY` (the `minTailQuality` of `referenceModelForNoVariation`'s `finalizeRegion`)
pub const MIN_TAIL_QUALITY: u8 = 9;

/// One reference-confidence site (`makeReferenceConfidenceVariantContext`): `REF <NON_REF>`, GT `0/0`,
/// AD = `[ref_depth, non_ref_depth]`, DP = their sum, FORMAT TLOD.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RefSite {
    pub pos: i64,
    pub ref_base: u8,
    pub ref_depth: i32,
    pub non_ref_depth: i32,
    /// `MathUtils.logToLog10(lods.get(NON_REF))`
    pub tlod: f64,
}

impl RefSite {
    pub fn dp(&self) -> i32 { self.ref_depth + self.non_ref_depth }
}

/// What `callRegion` returns for one region in reference-confidence mode, in output order.
#[derive(Clone, Debug)]
pub enum RefConfItem {
    Site(RefSite),
    /// a variant call (carries `<NON_REF>`)
    Call(Box<VariantRecord>),
    /// `start..=end` are sites with an empty pileup (AD 0,0, DP 0, TLOD 0.0); the reference base is looked up
    /// by the writer; `tlod` is the TLOD of an empty pileup. Produced for regions without reads so that whole
    /// chromosomes stay cheap.
    EmptyRun { start: i64, end: i64, tlod: f64 },
}

/// `SomaticReferenceConfidenceModel`
#[derive(Clone, Debug)]
pub struct SomaticReferenceConfidenceModel {
    math: LlrMath,
    /// `afPrior` = Beta(alpha, 1) with `alpha = 1 - ln 2 / ln minAF`; `None` for `minAF == 0`
    af_prior_alpha: Option<f64>,
    alt_quals: Vec<Vec<u8>>,
    ref_depth: Vec<i32>,
}

impl SomaticReferenceConfidenceModel {
    /// `new SomaticReferenceConfidenceModel(samples, header, 0, minAF, refModelDelQual, useSoftClippedBases, false)`
    pub fn new(min_af: f64) -> Self {
        assert!((0.0..1.0).contains(&min_af), "minAF must be < 1 and >= 0");
        let af_prior_alpha = if min_af == 0.0 { None } else { Some(1.0 - 2f64.ln() / min_af.ln()) };
        SomaticReferenceConfidenceModel { math: LlrMath::new(), af_prior_alpha, alt_quals: Vec::new(), ref_depth: Vec::new() }
    }

    /// `Mutect2Engine.logLikelihoodRatio(refDepth, altQuals, 1, afPrior)`
    pub fn log_likelihood_ratio(&mut self, n_ref: usize, alt_quals: &[u8]) -> f64 {
        let Some(alpha) = self.af_prior_alpha else { return self.math.log_likelihood_ratio(n_ref, alt_quals) };
        let beta = 1.0;
        let n_alt = alt_quals.len();
        let n = n_ref + n_alt;
        let f_tilde_ratio = (self.math.digamma(n_ref + 1) - self.math.digamma(n_alt + 1)).exp();
        let factor = -(10.0f64.ln()) / 10.0;
        let mut read_sum = 0.0;
        for &q in alt_quals {
            let epsilon = 10.0f64.powf(q as f64 / -10.0);
            let z_bar_alt = (1.0 - epsilon) / (1.0 - epsilon + epsilon * f_tilde_ratio);
            let log_epsilon = q as f64 * factor;
            let log_one_minus_epsilon = log1mexp(log_epsilon);
            read_sum += z_bar_alt * (log_one_minus_epsilon - log_epsilon) + fast_bernoulli_entropy(z_bar_alt);
        }
        let beta_entropy = log_gamma(alpha + beta) - log_gamma(alpha) - log_gamma(beta) - log_gamma(alpha + beta + n as f64)
            + log_gamma(alpha + n_alt as f64)
            + log_gamma(beta + n_ref as f64);
        beta_entropy + read_sum * 1.0
    }

    /// `AssemblyBasedCallerUtils.getPileupsOverReference` + `calcGenotypeLikelihoodsOfRefVsAny(.., readsWereRealigned = true)`
    /// for every position of `span`: the reads are sorted with `ReadCoordinateComparator`, piled up like
    /// `LocusIteratorByState` (deletions included, `N` skipped, bases inside the adaptor dropped), and each
    /// pileup is reduced to (ref depth, alt qualities in pileup order).
    ///
    /// `ref_bases[i]` is the reference base at `span.start + i`. Returns one [`RefSite`] per position.
    pub fn sites_over_span(&mut self, reads: &[Read], span: Loc, ref_bases: &[u8]) -> Vec<RefSite> {
        let len = span.size().max(0) as usize;
        debug_assert!(ref_bases.len() >= len);
        if self.alt_quals.len() < len { self.alt_quals.resize_with(len, Vec::new); }
        self.ref_depth.clear();
        self.ref_depth.resize(len, 0);
        for v in &mut self.alt_quals[..len] { v.clear(); }

        let mut order: Vec<&Read> = reads.iter().collect();
        // reads.sort(new ReadCoordinateComparator(readsHeader)) (stable)
        order.sort_by(|a, b| read_coordinate_compare(a, b));
        for read in order {
            if is_unmapped(read) || read.tid != span.tid { continue; }
            if read.start > span.end || read.end() < span.start { continue; }
            // LocusIteratorByState.dontIncludeReadInPileup = ReadUtils.isBaseInsideAdaptor(read, pos)
            let adaptor_boundary = get_adaptor_boundary(read) as i64;
            let adaptor_mode = if !is_base_inside_adaptor(read, adaptor_boundary) { 0u8 } else if read.is_reverse() { 1 } else { 2 };
            let inside_adaptor = |pos: i64| match adaptor_mode { 0 => false, 1 => pos <= adaptor_boundary, _ => pos >= adaptor_boundary };
            let mut pos = read.start;
            let mut off = 0usize;
            for e in &read.cigar {
                let l = e.len as usize;
                match e.op {
                    CigarOp::M | CigarOp::Eq | CigarOp::X => {
                        let from = (span.start - pos).max(0) as usize;
                        let to = ((span.end - pos + 1).max(0) as usize).min(l);
                        for i in from..to {
                            let p = pos + i as i64;
                            if adaptor_mode != 0 && inside_adaptor(p) { continue; }
                            let (Some(&base), Some(&qual)) = (read.bases.get(off + i), read.quals.get(off + i)) else { continue };
                            // if (!element.isDeletion() && element.getQual() <= minBaseQual) continue;   (signed byte compare)
                            if (qual as i8) <= BASE_QUAL_THRESHOLD as i8 { continue; }
                            let idx = (p - span.start) as usize;
                            // isAltAfterAssembly: element.getBase() != refBase || element.isDeletion()
                            if base != ref_bases[idx] { self.alt_quals[idx].push(qual); } else { self.ref_depth[idx] += 1; }
                        }
                        pos += l as i64;
                        off += l;
                    }
                    CigarOp::D => {
                        let from = (span.start - pos).max(0) as usize;
                        let to = ((span.end - pos + 1).max(0) as usize).min(l);
                        for i in from..to {
                            let p = pos + i as i64;
                            if adaptor_mode != 0 && inside_adaptor(p) { continue; }
                            self.alt_quals[(p - span.start) as usize].push(DELETION_QUAL);
                        }
                        pos += l as i64;
                    }
                    CigarOp::N => pos += l as i64,
                    CigarOp::I | CigarOp::S => off += l,
                    CigarOp::H | CigarOp::P => {}
                }
            }
        }

        let mut out = Vec::with_capacity(len);
        for i in 0..len {
            let alt = std::mem::take(&mut self.alt_quals[i]);
            let ref_depth = self.ref_depth[i];
            let log_odds = self.log_likelihood_ratio(ref_depth as usize, &alt);
            out.push(RefSite { pos: span.start + i as i64, ref_base: ref_bases[i], ref_depth, non_ref_depth: alt.len() as i32, tlod: log_to_log10(log_odds) });
            self.alt_quals[i] = alt;
        }
        out
    }
}

/// `AssemblyBasedCallerUtils.finalizeRegion(region, false, dontUseSoftClippedBases = true, MIN_TAIL_QUALITY, .., false,
/// false, false, false)` as called by `referenceModelForNoVariation` on a region that is not finalized yet
/// (inactive regions and the non-variant flanks): soft clips are hard-clipped (never reverted), low quality
/// ends, adaptor sequence and everything outside the padded span are hard-clipped; sorted by coordinate.
pub fn finalize_region_for_ref_model(reads: &[Read], padded_span: Loc) -> Vec<Read> {
    let mut reads_to_use: Vec<Read> = Vec::with_capacity(reads.len());
    for original_read in reads {
        let read_temp = hard_clip_soft_clipped_bases(original_read);
        let read = hard_clip_low_qual_ends(&read_temp, MIN_TAIL_QUALITY);
        // HardClipAndPossiblyAddToCollection
        if get_start(&read) <= get_end(&read) && !is_unmapped(&read) {
            let adaptor_clipped_read = hard_clip_adaptor_sequence(&read);
            if !adaptor_clipped_read.is_empty() && cigar_read_len(&adaptor_clipped_read.cigar) > 0 {
                let clipped = hard_clip_to_region(&adaptor_clipped_read, padded_span.start, padded_span.end);
                if get_start(&clipped) <= get_end(&clipped) && !clipped.is_empty() && read_overlaps(&adaptor_clipped_read, &padded_span) {
                    reads_to_use.push(clipped);
                }
            }
        }
    }
    reads_to_use.sort_by(read_coordinate_compare);
    reads_to_use
}

/// `Mutect2Engine.referenceModelForNoVariation(region)` once the region's reads are final (`finalized_reads` =
/// `region.getReads()` after `finalizeRegion`): one hom-ref site per position of `span`.
///
/// `contig` is the whole contig (index = position - 1). A region without reads yields a single
/// [`RefConfItem::EmptyRun`].
pub fn reference_model_for_no_variation(model: &mut SomaticReferenceConfidenceModel, finalized_reads: &[Read], span: Loc, contig: &[u8], out: &mut Vec<RefConfItem>) {
    if span.size() <= 0 { return; }
    if finalized_reads.is_empty() {
        let tlod = log_to_log10(model.log_likelihood_ratio(0, &[]));
        out.push(RefConfItem::EmptyRun { start: span.start, end: span.end, tlod });
        return;
    }
    // refHaplotype = reference over the padded span; ref[offset + globalRefOffset] = reference base at the position
    let ref_bases = &contig[(span.start - 1) as usize..span.end as usize];
    out.extend(model.sites_over_span(finalized_reads, span, ref_bases).into_iter().map(RefConfItem::Site));
}

/// `ReferenceConfidenceModel.calculateRefConfidence(refHaplotype, calledHaplotypes, paddedReferenceLoc, regionForGenotyping,
/// readLikelihoods, ploidyModel, variantCalls)`: for every position of the genotyping span either the call that
/// starts there (`GATKVariantContextUtils.getOverlappingVariantContext`) or a reference-confidence site.
///
/// * `ref_haplotype_bases`: bases of the (trimmed) reference haplotype = reference over `genotyping_padded_span`;
/// * `reads`: `readLikelihoods.sampleEvidence(0)` (the realigned reads of the only sample).
pub fn calculate_ref_confidence(model: &mut SomaticReferenceConfidenceModel, ref_haplotype_bases: &[u8], genotyping_span: Loc, genotyping_padded_span: Loc,
                                reads: &[Read], variant_calls: Vec<VariantRecord>, out: &mut Vec<RefConfItem>) {
    assert!(ref_haplotype_bases.len() as i64 == genotyping_padded_span.size(), "refHaplotype {} and activeRegion location size {} are different", ref_haplotype_bases.len(), genotyping_padded_span.size());
    let global_ref_offset = (genotyping_span.start - genotyping_padded_span.start) as usize;
    let ref_bases = &ref_haplotype_bases[global_ref_offset..global_ref_offset + genotyping_span.size() as usize];
    let sites = model.sites_over_span(reads, genotyping_span, ref_bases);
    let mut calls: Vec<Option<VariantRecord>> = variant_calls.into_iter().map(Some).collect();
    let starts: Vec<(i64, i64)> = calls.iter().map(|c| { let c = c.as_ref().unwrap(); (c.start, c.end) }).collect();
    for site in sites {
        // getOverlappingVariantContext(curPos, variantCalls): the overlapping call with the largest start (first of equals)
        let mut overlapping: Option<usize> = None;
        for (i, &(s, e)) in starts.iter().enumerate() {
            if s <= site.pos && site.pos <= e && overlapping.is_none_or(|o| s > starts[o].0) { overlapping = Some(i); }
        }
        match overlapping {
            Some(i) if starts[i].0 == site.pos => {
                // (a VariantContext can only be added once here: one position, one start)
                if let Some(c) = calls[i].take() { out.push(RefConfItem::Call(Box::new(c))); }
            }
            _ => out.push(RefConfItem::Site(site)),
        }
    }
}

/// The reference-confidence branch at the end of `Mutect2Engine.callRegion` for a region with calls: left
/// non-variant flank, `calculateRefConfidence` over the genotyping span, right non-variant flank.
///
/// * `original_span` / `original_padded_span` / `original_reads`: the untrimmed assembly region and its reads
///   after `finalizeRegion` (`m2_assembly::AssembledRegion::{original_loc, original_padded_loc, original_reads}`);
/// * `genotyping_span` (= the trimmer's `variantSpan`), `genotyping_padded_span`, `ref_haplotype_bases`: see
///   [`calculate_ref_confidence`];
/// * `assembly_region_padding`: `--assembly-region-padding` (100), `contig_len`: contig length.
#[allow(clippy::too_many_arguments)]
pub fn region_with_calls(model: &mut SomaticReferenceConfidenceModel, original_span: Loc, original_padded_span: Loc, original_reads: &[Read],
                         genotyping_span: Loc, genotyping_padded_span: Loc, ref_haplotype_bases: &[u8], likelihood_reads: &[Read],
                         variant_calls: Vec<VariantRecord>, assembly_region_padding: i64, contig_len: i64, contig: &[u8]) -> Vec<RefConfItem> {
    let mut out = Vec::with_capacity(original_span.size().max(0) as usize);
    let flank = |model: &mut SomaticReferenceConfidenceModel, flank: Loc, out: &mut Vec<RefConfItem>| {
        // originalRegion.trim(flank, assemblyRegionPadding) -> referenceModelForNoVariation(flankRegion)
        let padded = flank.expand_within_contig(assembly_region_padding, contig_len);
        let (span, padded_span, trimmed) = trim_region(original_span, original_padded_span, original_reads, flank, padded);
        let finalized = finalize_region_for_ref_model(&trimmed, padded_span);
        reference_model_for_no_variation(model, &finalized, span, contig, out);
    };
    // trimmingResult.nonVariantLeftFlankRegion()
    if original_span.start < genotyping_span.start {
        flank(model, Loc::new(original_span.tid, original_span.start, genotyping_span.start - 1), &mut out);
    }
    calculate_ref_confidence(model, ref_haplotype_bases, genotyping_span, genotyping_padded_span, likelihood_reads, variant_calls, &mut out);
    // trimmingResult.nonVariantRightFlankRegion()
    if genotyping_span.end < original_span.end {
        flank(model, Loc::new(original_span.tid, genotyping_span.end + 1, original_span.end), &mut out);
    }
    out
}
