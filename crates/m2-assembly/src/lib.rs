//! Local assembly for the Mutect2 port: from an active assembly region and its reads to the trimmed haplotypes
//! and reads that go into PairHMM (GATK 4.6.1.0 `Mutect2Engine.callRegion` up to `computeReadLikelihoods`).
//! See `NOTES.md` for what is ported, how exactly, and the iteration-order decisions.

pub mod assembler;
pub mod cigar_calc;
pub mod dot;
pub mod dump;
pub mod error_correct;
pub mod given;
pub mod graph;
pub mod javamath;
pub mod kbest;
pub mod linked;
pub mod params;
pub mod pileup;
pub mod prep;
pub mod pruner;
pub mod rt_graph;
pub mod seq_graph;
pub mod trimmer;

pub use assembler::AssemblyWorkspace;
pub use params::AssemblyParams;

use m2_core::haplotype::{haplotype_event_comparator, Event, EventMap, Haplotype};
use m2_core::types::{CigarElement, CigarOp, Loc, Read};

/// An active assembly region as produced by the traversal (`AssemblyRegion`).
#[derive(Clone, Debug)]
pub struct RegionInput {
    /// the active span (`AssemblyRegion.getSpan()`)
    pub loc: Loc,
    /// the span padded by the assembly region padding and clipped to the contig (`getPaddedSpan()`)
    pub padded_loc: Loc,
    /// the reads overlapping the padded span, in the order GATK holds them (coordinate order of the traversal)
    pub reads: Vec<Read>,
    /// number of samples (`Read.sample` is an index below this)
    pub sample_count: usize,
}

/// Everything `callRegion` has in hand when it calls `computeReadLikelihoods`.
#[derive(Clone, Debug)]
pub struct AssembledRegion {
    /// `assemblyResult.getHaplotypeList()` after trimming: sorted by length then bases, exactly one flagged
    /// `is_ref`. Each has bases, cigar, `genome_location` (= `genotyping_padded_span`),
    /// `alignment_start_hap_wrt_ref` (offset into `full_reference_with_padding`), score (NaN for the reference)
    /// and kmer size. Event maps are not set (Java builds them later, in the genotyping engine).
    pub haplotypes: Vec<Haplotype>,
    /// index of the reference haplotype in `haplotypes`
    pub ref_haplotype: usize,
    /// `assemblyResult.getPaddedReferenceLoc()`: original padded span +- 500 clipped to the contig
    pub padded_reference_loc: Loc,
    /// `assemblyResult.getFullReferenceWithPadding()`: reference bases over `padded_reference_loc`
    pub full_reference_with_padding: Vec<u8>,
    /// `regionForGenotyping.getSpan()`
    pub genotyping_span: Loc,
    /// `regionForGenotyping.getPaddedSpan()`
    pub genotyping_padded_span: Loc,
    /// `regionForGenotyping.getReads()` after `removeReadStubs`, in Java order
    pub reads: Vec<Read>,
    /// the original (untrimmed) region
    pub original_loc: Loc,
    pub original_padded_loc: Loc,
    /// the reads of the original region after `cleanOverlappingReadPairs`, `removeUnmarkedDuplicates` and
    /// `finalizeRegion` (`originalAssemblyRegion.getReads()` at genotyping time)
    pub original_reads: Vec<Read>,
    /// `untrimmedAssemblyResult.getVariationEvents(maxMnpDistance)` (sorted, de-duplicated)
    pub variation_events: Vec<Event>,
    /// the untrimmed haplotypes (`untrimmedAssemblyResult.getHaplotypeList()`), event maps set
    pub untrimmed_haplotypes: Vec<Haplotype>,
}

/// Why a region produced no call before the likelihood stage.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NoCall {
    /// `!region.isActive() || region.size() == 0` (only the empty-read case can be seen here)
    Empty,
    /// `!trimmingResult.isVariationPresent()`: no assembled event overlaps the active span
    NoVariationAfterTrimming,
    /// `!assemblyResult.isVariationPresent()`: only the reference haplotype survived trimming
    NoVariationInHaplotypes,
}

/// Hooks used by the debugging binary and tests to look at intermediate states.
pub trait AssemblyObserver {
    /// reads after `cleanOverlappingReadPairs`
    fn input_reads(&mut self, _reads: &[Read]) {}
    /// reads after `removeUnmarkedDuplicates`
    fn deduplicated_reads(&mut self, _reads: &[Read]) {}
    /// reads after `finalizeRegion`, the padded reference loc, the untrimmed haplotypes and the variation events
    fn assembled(&mut self, _finalized_reads: &[Read], _padded_reference_loc: Loc, _haplotypes: &[Haplotype], _events: &[Event]) {}
}
/// The no-op observer.
pub struct NoObserver;
impl AssemblyObserver for NoObserver {}

/// `AssemblyBasedCallerUtils.getPaddedReferenceLoc(region, REFERENCE_PADDING_FOR_ASSEMBLY, referenceReader)`
pub fn get_padded_reference_loc(padded_span: Loc, reference_padding: i64, contig_len: i64) -> Loc {
    Loc::new(padded_span.tid, (padded_span.start - reference_padding).max(1), (padded_span.end + reference_padding).min(contig_len))
}

/// `AssemblyBasedCallerUtils.createReferenceHaplotype(region, paddedReferenceLoc, referenceReader)`
pub fn create_reference_haplotype(padded_span: Loc, padded_reference_loc: Loc, reference: &[u8]) -> Haplotype {
    let alignment_start = padded_span.start - padded_reference_loc.start;
    assert!(alignment_start >= 0, "Bad alignment start in createReferenceHaplotype {alignment_start}");
    let ref_bases = &reference[(padded_span.start - 1) as usize..padded_span.end as usize];
    let mut h = Haplotype::new(ref_bases, true);
    h.genome_location = Some(padded_span);
    h.alignment_start_hap_wrt_ref = alignment_start as i32;
    h.set_cigar(&[CigarElement::new(ref_bases.len() as u32, CigarOp::M)]);
    h
}

/// Local assembly and trimming of one active region: `Mutect2Engine.callRegion` from its first line up to (not
/// including) `likelihoodCalculationEngine.computeReadLikelihoods`.
///
/// * `region`: an ACTIVE region (inactive regions are `NO_CALLS` in Java and must not be passed);
/// * `reference`: the bases of the whole contig, upper case (index 0 = position 1);
/// * `contig_len`: length of the contig.
///
/// Returns `None` exactly when Java returns `NO_CALLS` before computing likelihoods. Pure function of its
/// arguments; safe to call from many threads.
pub fn assemble_and_trim(region: RegionInput, reference: &[u8], contig_len: i64, params: &AssemblyParams) -> Option<AssembledRegion> {
    let mut ws = AssemblyWorkspace::new();
    assemble_and_trim_with(region, reference, contig_len, params, &mut ws, &mut NoObserver).ok()
}

/// [`assemble_and_trim`] with a reusable per-thread workspace, an observer, and the reason for a no-call.
pub fn assemble_and_trim_with(region: RegionInput, reference: &[u8], contig_len: i64, params: &AssemblyParams, ws: &mut AssemblyWorkspace,
                              observer: &mut dyn AssemblyObserver) -> Result<AssembledRegion, NoCall> {
    assemble_and_trim_given(region, reference, contig_len, params, ws, observer, &[])
}

/// [`assemble_and_trim_with`] with force-calling alleles (`--alleles`): `given_alleles` are the `givenAlleles` of
/// `Mutect2Engine.callRegion` (events of the alleles-VCF records overlapping the region's padded span). They are
/// added to the variation events before trimming and injected into the trimmed haplotypes
/// (`AssemblyResultSet.addGivenAlleles`). With an empty slice this is exactly [`assemble_and_trim_with`].
pub fn assemble_and_trim_given(region: RegionInput, reference: &[u8], contig_len: i64, params: &AssemblyParams, ws: &mut AssemblyWorkspace,
                               observer: &mut dyn AssemblyObserver, given_alleles: &[Event]) -> Result<AssembledRegion, NoCall> {
    let RegionInput { loc, padded_loc, mut reads, sample_count: _ } = region;
    // AssemblyBasedCallerUtils.cleanOverlappingReadPairs(originalAssemblyRegion.getReads(), samplesList, header, false,
    //     OptionalInt.of(MTAC.pcrSnvQual / 2), OptionalInt.of(MTAC.pcrIndelQual / 2))
    prep::clean_overlapping_read_pairs(&mut reads, params.pcr_snv_qual, params.pcr_indel_qual);
    observer.input_reads(&reads);
    // PileupBasedAlleles.goodAndBadPileupEvents(originalAssemblyRegion.getAlignmentData(), ...): the pileups hold the
    // reads as they are at this point (Java evaluates them after assembly, but nothing changes the reads in between;
    // removeUnmarkedDuplicates only drops reads from the region, not from its pileups)
    let good_pileup_events = if params.pileup.use_pileup_detection { pileup::good_pileup_events(&reads, loc, reference, &params.pileup, params.min_base_quality_score) } else { Vec::new() };
    // (Java has no such test: a region without reads assembles to the reference alone and ends as "no variation"
    // unless there are given alleles to force-call)
    if reads.is_empty() { return Err(NoCall::Empty); }
    prep::remove_unmarked_duplicates(&mut reads);
    observer.deduplicated_reads(&reads);

    // ---- AssemblyBasedCallerUtils.assembleReads ----
    let (finalized, hard_clipped_pileup_reads) = prep::finalize_region_full(&reads, padded_loc, if params.error_correct_reads { error_correct::MIN_TAIL_QUALITY_WITH_ERROR_CORRECTION } else { params.min_base_quality_score.checked_sub(1).unwrap_or(prep::NO_TAIL_CLIP) }, params.dont_use_soft_clipped_bases,
        params.soft_clip_low_quality_ends, params.override_soft_clip_fragment_check, !good_pileup_events.is_empty());
    drop(reads);
    let padded_reference_loc = get_padded_reference_loc(padded_loc, params::REFERENCE_PADDING_FOR_ASSEMBLY, contig_len);
    let full_reference_with_padding = reference[(padded_reference_loc.start - 1) as usize..padded_reference_loc.end as usize].to_vec();
    let ref_haplotype = create_reference_haplotype(padded_loc, padded_reference_loc, reference);
    let mut untrimmed = assembler::run_local_assembly(&finalized, &ref_haplotype, padded_loc, params, ws);

    // ---- untrimmedAssemblyResult.getVariationEvents(MTAC.maxMnpDistance) ----
    EventMap::build_event_maps_for_haplotypes(untrimmed.iter_mut(), &full_reference_with_padding, padded_reference_loc, params.max_mnp_distance);
    let mut events: Vec<Event> = untrimmed.iter().flat_map(|h| h.event_map.as_ref().expect("event map").get_events().cloned()).collect();
    // TreeSet<Event>(HAPLOTYPE_EVENT_COMPARATOR): first inserted of comparator-equal events wins (stable sort + dedup)
    events.sort_by(haplotype_event_comparator);
    events.dedup_by(|b, a| haplotype_event_comparator(a, b) == std::cmp::Ordering::Equal);
    observer.assembled(&finalized, padded_reference_loc, &untrimmed, &events);
    // ReadThreadingAssembler.addAssembledVariantsToEventMapOutput(untrimmedAssemblyResult, ...)
    if params.debug_assembly_variants_out { ws.debug_events = Some(events.clone()); }
    // givenAlleles.forEach(allVariationEvents::add)  (TreeSet: an event comparing equal to a present one is not added)
    // goodPileupEvents.forEach(allVariationEvents::add) comes first
    for given in good_pileup_events.iter().chain(given_alleles) {
        if let Err(at) = events.binary_search_by(|e| haplotype_event_comparator(e, given)) { events.insert(at, given.clone()); }
    }

    // ---- trimmer.trim(originalAssemblyRegion, allVariationEvents, referenceContext) ----
    let Some((variant_span, padded_variant_span)) = trimmer::trim(loc, padded_loc, &events, reference, params) else { return Err(NoCall::NoVariationAfterTrimming) };
    // trimmingResult.getVariantRegion() = originalRegion.trim(variantSpan, paddedSpan)
    let (genotyping_span, genotyping_padded_span, mut genotyping_reads) = trimmer::trim_region(loc, padded_loc, &finalized, variant_span, padded_variant_span);
    // ---- untrimmedAssemblyResult.trimTo(variantRegion) ----
    let mut haplotypes = trimmer::trim_haplotypes(&untrimmed, genotyping_padded_span);
    // assemblyResult.addGivenAlleles(givenAlleles, MTAC.maxMnpDistance, aligner, MTAC.getHaplotypeToReferenceSWParameters())
    given::add_given_alleles(&mut haplotypes, given_alleles, &full_reference_with_padding, padded_reference_loc, params, ws);
    // isVariationPresent(): variationPresent (= any non-reference haplotype in the untrimmed set) && haplotypes.size() > 1;
    // addGivenAlleles (non-empty list only) recomputes variationPresent from the trimmed + injected haplotypes
    // assemblyResult.injectPileupEvents(originalAssemblyRegion, MTAC, aligner, goodPileupEvents)
    let injected = pileup::inject_pileup_events(&mut haplotypes, &good_pileup_events, &hard_clipped_pileup_reads, &full_reference_with_padding, padded_reference_loc, params, ws);
    let variation_present = if given_alleles.is_empty() && !injected { untrimmed.iter().any(|h| !h.is_ref) } else { haplotypes.iter().any(|h| !h.is_ref) } && haplotypes.len() > 1;
    if !variation_present { return Err(NoCall::NoVariationInHaplotypes); }
    trimmer::remove_read_stubs(&mut genotyping_reads);

    let ref_index = haplotypes.iter().position(|h| h.is_ref).expect("reference haplotype");
    Ok(AssembledRegion {
        haplotypes,
        ref_haplotype: ref_index,
        padded_reference_loc,
        full_reference_with_padding,
        genotyping_span,
        genotyping_padded_span,
        reads: genotyping_reads,
        original_loc: loc,
        original_padded_loc: padded_loc,
        original_reads: finalized,
        variation_events: events,
        untrimmed_haplotypes: untrimmed,
    })
}
