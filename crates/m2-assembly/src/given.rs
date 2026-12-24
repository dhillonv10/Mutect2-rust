//! Force-calling (`--alleles`): `AssemblyResultSet.addGivenAlleles` and its helpers (GATK 4.6.1.0).

use crate::assembler::AssemblyWorkspace;
use crate::cigar_calc::calculate_cigar;
use crate::javamath::java_double_compare as double_compare;
use crate::params::AssemblyParams;
use m2_core::haplotype::{would_be_symbolic_allele, Event, EventMap, Haplotype};
use m2_core::types::Loc;
use m2_math::sw::SWOverhangStrategy;

/// `AssemblyBasedCallerUtils.NUM_HAPLOTYPES_TO_INJECT_FORCE_CALLING_ALLELES_INTO`
pub const NUM_HAPLOTYPES_TO_INJECT_FORCE_CALLING_ALLELES_INTO: usize = 5;

/// `AssemblyResultSet.isSymbolic(allele)`: no-call, `.`, `*` or symbolic
fn is_symbolic(alt: &[u8]) -> bool {
    alt == b"." || alt == b"*" || would_be_symbolic_allele(alt)
}

/// `AssemblyResultSet.addGivenAlleles(givenAlleles, maxMnpDistance, aligner, haplotypeToReferenceSWParameters)` on
/// the TRIMMED result set: for every given event that no trimmed haplotype carries, new haplotypes are built by
/// inserting the event into the reference haplotype and the (up to four) best-scoring other haplotypes, and
/// appended to the haplotype list (a `LinkedHashSet`: insertion order, duplicates by bases are dropped).
///
/// `haplotypes` is the trimmed list (sorted by `SIZE_AND_BASE_ORDER`); event maps are (re)built here like
/// `getVariationEvents` / `regenerateVariationEvents` do. No-op for an empty `given_alleles`.
pub fn add_given_alleles(haplotypes: &mut Vec<Haplotype>, given_alleles: &[Event], full_reference_with_padding: &[u8], padded_reference_loc: Loc,
                         params: &AssemblyParams, ws: &mut AssemblyWorkspace) {
    if given_alleles.is_empty() { return; }
    let ref_index = haplotypes.iter().position(|h| h.is_ref).expect("reference haplotype");
    // getVariationEvents(maxMnpDistance) -> regenerateVariationEvents: event maps of the trimmed haplotypes
    EventMap::build_event_maps_for_haplotypes(haplotypes.iter_mut(), full_reference_with_padding, padded_reference_loc, params.max_mnp_distance);
    let assembled_events: Vec<Event> = haplotypes.iter().flat_map(|h| h.event_map.as_ref().expect("event map").get_events().cloned()).collect();

    // choose the highest-scoring haplotypes along with the reference for building force-calling haplotypes:
    // sorted(Comparator.comparing(Haplotype::isReference).thenComparingDouble(Haplotype::getScore).reversed()).limit(5)
    // (stable sort; Double.compare puts NaN above everything)
    let mut order: Vec<usize> = (0..haplotypes.len()).collect();
    order.sort_by(|&a, &b| {
        let (ha, hb) = (&haplotypes[a], &haplotypes[b]);
        ha.is_ref.cmp(&hb.is_ref).then_with(|| double_compare(ha.score, hb.score)).reverse()
    });
    order.truncate(NUM_HAPLOTYPES_TO_INJECT_FORCE_CALLING_ALLELES_INTO);
    let base_haplotypes: Vec<Haplotype> = order.iter().map(|&i| haplotypes[i].clone()).collect();
    let ref_haplotype = haplotypes[ref_index].clone();

    for given in given_alleles {
        // isEventPresentInAssembly(given, assembledEventsByStart.get(given.getStart())) || isSymbolic(given.altAllele())
        if assembled_events.iter().any(|e| e == given) || is_symbolic(&given.alt_allele) { continue; }
        for base in &base_haplotypes {
            if let Some(inserted) = make_haplotype_with_inserted_event(base, &ref_haplotype, given, params, ws) {
                // AssemblyResultSet.add(h): skipped if an equal haplotype (bases + reference flag) is present
                if !haplotypes.iter().any(|h| *h == inserted) { haplotypes.push(inserted); }
            }
        }
    }
    // regenerateVariationEvents(maxMnpDistance): Java rebuilds the event maps of all haplotypes here; the callers
    // of this port rebuild them where they are needed (the genotyping engine), so only drop the stale ones.
    for h in haplotypes.iter_mut() { h.event_map = None; }
}

/// `AssemblyResultSet.makeHaplotypeWithInsertedEvent`: a new haplotype with the event inserted, or `None` if
/// that is not possible.
pub(crate) fn make_haplotype_with_inserted_event(base: &Haplotype, ref_haplotype: &Haplotype, event: &Event, params: &AssemblyParams, ws: &mut AssemblyWorkspace) -> Option<Haplotype> {
    // can't insert because the base haplotype already has an event there (Locatable.overlaps)
    if let Some(em) = &base.event_map {
        if em.get_events().any(|e| e.start <= event.stop && event.start <= e.stop) { return None; }
    }
    let mut inserted = base.insert_allele(&event.ref_allele, &event.alt_allele, event.start)?;
    // Java would fail on a null cigar (Haplotype.setCigar); such a haplotype is dropped here
    let cigar = calculate_cigar(&ref_haplotype.bases, &inserted.bases, &mut ws.aligner, &params.haplotype_to_reference_sw_parameters, SWOverhangStrategy::Indel, &mut ws.cigar)?;
    inserted.set_cigar(&cigar);
    inserted.genome_location = ref_haplotype.genome_location;
    inserted.alignment_start_hap_wrt_ref = ref_haplotype.alignment_start_hap_wrt_ref;
    Some(inserted)
}
