//! `AssemblyRegionTrimmer` (default, non-legacy, non-DRAGEN trimming), `TandemRepeat.getNumTandemRepeatUnits`,
//! `AssemblyRegion.trim`, `AssemblyResultSet.trimTo`, `Mutect2Engine.removeReadStubs`.

use crate::params::{AssemblyParams, MINIMUM_READ_LENGTH_AFTER_TRIMMING};
use crate::prep::{read_coordinate_compare, read_overlaps, remove_all};
use m2_core::clipping::hard_clip_to_region;
use m2_core::haplotype::{Event, Haplotype};
use m2_core::types::{Loc, Read};
use std::collections::HashMap;

/// `GATKVariantContextUtils.findRepeatedSubstring(bases)`
pub fn find_repeated_substring(bases: &[u8]) -> usize {
    let mut rep_length = 1;
    while rep_length <= bases.len() {
        let candidate = &bases[..rep_length];
        let mut all_bases_match = true;
        let mut start = rep_length;
        while start < bases.len() {
            // Arrays.copyOfRange pads with zeros past the end, which never equals a base
            if start + rep_length > bases.len() || &bases[start..start + rep_length] != candidate { all_bases_match = false; break; }
            start += rep_length;
        }
        if all_bases_match { return rep_length; }
        rep_length += 1;
    }
    rep_length
}

/// `GATKVariantContextUtils.findNumberOfRepetitions(repeatUnit, testString, leadingRepeats = true)` where the test
/// string is the concatenation `a + b`
fn find_number_of_leading_repetitions(repeat_unit: &[u8], a: &[u8], b: &[u8]) -> i32 {
    let total = a.len() + b.len();
    let unit = repeat_unit.len();
    if total == 0 { return 0; }
    let at = |i: usize| if i < a.len() { a[i] } else { b[i - a.len()] };
    let mut num_repeats = 0;
    let mut start = 0usize;
    while start + unit <= total {
        if (0..unit).all(|j| at(start + j) == repeat_unit[j]) { num_repeats += 1; } else { return num_repeats; }
        start += unit;
    }
    num_repeats
}

/// `TandemRepeat.getNumTandemRepeatUnits(ref, event)` -> (repeat counts [ref, alt], repeat unit), `None` if the
/// event is not an indel that expands/contracts a tandem repeat. `ref_bases`/`window_start` are the bases and the
/// start of the `ReferenceContext` window (the padded span of the assembly region).
pub fn get_num_tandem_repeat_units(ref_bases: &[u8], window_start: i64, event: &Event) -> Option<(Vec<i32>, Vec<u8>)> {
    // +1 to exclude leading match base common to VC's ref and alt alleles
    let start_index = event.start + 1 - window_start;
    // Arrays.copyOfRange(refBases, startIndex, refBases.length) (throws if startIndex is out of range)
    let remaining_ref_context: &[u8] = if start_index >= 0 && (start_index as usize) <= ref_bases.len() { &ref_bases[start_index as usize..] } else { return None };
    // only indels are tandem repeats
    if event.alt_allele.len() == event.ref_allele.len() { return None; }
    let ref_allele_bases = &event.ref_allele[1..];
    let alt_allele_bases = &event.alt_allele[1..];
    let long_b = if alt_allele_bases.len() > ref_allele_bases.len() { alt_allele_bases } else { ref_allele_bases };
    let repeat_unit_length = find_repeated_substring(long_b);
    let repeat_unit = &long_b[..repeat_unit_length.min(long_b.len())];
    if repeat_unit.is_empty() { return None; }
    let repetitions_in_ref = find_number_of_leading_repetitions(repeat_unit, ref_allele_bases, &[]);
    let rep_ref = find_number_of_leading_repetitions(repeat_unit, ref_allele_bases, remaining_ref_context) - repetitions_in_ref;
    let rep_alt = find_number_of_leading_repetitions(repeat_unit, alt_allele_bases, remaining_ref_context) - repetitions_in_ref;
    // repetition count = 0 means allele is not a tandem expansion of context
    if rep_ref == 0 || rep_alt == 0 { return None; }
    Some((vec![rep_ref, rep_alt], repeat_unit.to_vec()))
}

/// `AssemblyRegionTrimmer.trim(region, events, referenceContext)`: `None` when there is no variation in the
/// region (`!Result.isVariationPresent()`), else `(variantSpan, paddedVariantSpan)`.
///
/// `events` are all variation events sorted by `HAPLOTYPE_EVENT_COMPARATOR`; `reference`/`contig` semantics as in
/// [`crate::assemble_and_trim`].
pub fn trim(region: Loc, padded_span: Loc, events: &[Event], reference: &[u8], params: &AssemblyParams) -> Option<(Loc, Loc)> {
    if params.enable_legacy_assembly_region_trimming { return trim_legacy(region, events, reference.len() as i64, params); }
    let events_in_region: Vec<&Event> = events.iter().filter(|e| e.start <= region.end && region.start <= e.stop).collect();
    if events_in_region.is_empty() { return None; }
    let mut min_start = events_in_region.iter().map(|e| e.start).min().unwrap();
    let mut max_end = events_in_region.iter().map(|e| e.stop).max().unwrap();
    let variant_span = Loc::new(region.tid, min_start, max_end).intersect(&region);
    // the ReferenceContext of an AssemblyRegionWalker spans the region's padded span
    let window = &reference[(padded_span.start - 1) as usize..(padded_span.end as usize).min(reference.len())];
    for event in &events_in_region {
        let mut padding = params.snp_padding_for_genotyping;
        if event.is_indel() {
            padding = params.indel_padding_for_genotyping;
            if let Some((num_repeats, unit)) = get_num_tandem_repeat_units(window, padded_span.start, event) {
                let repeat_length = unit.len() as i64;
                let most_repeats = num_repeats.iter().copied().max().unwrap_or(0) as i64;
                let longest_str = most_repeats * repeat_length;
                padding = params.str_padding_for_genotyping + longest_str;
            }
        }
        min_start = min_start.min((event.start - padding).max(1));
        max_end = max_end.max(event.stop + padding);
    }
    let padded_variant_span = Loc::new(region.tid, min_start, max_end).intersect(&padded_span);
    Some((variant_span, padded_variant_span))
}

/// `AssemblyRegionTrimmer.trimLegacy(originalRegion, allEventsInExtendedRegion)` (`--enable-legacy-assembly-region-trimming`).
/// NOTE: the variant span is the span of the events overlapping the region and may extend beyond the region.
pub fn trim_legacy(region: Loc, events: &[Event], contig_len: i64, params: &AssemblyParams) -> Option<(Loc, Loc)> {
    let mut found_non_snp = false;
    let mut variant_span: Option<Loc> = None;
    for event in events {
        if event.start <= region.end && region.start <= event.stop {
            found_non_snp = found_non_snp || !event.is_snp();
            variant_span = Some(match variant_span { None => Loc::new(region.tid, event.start, event.stop), Some(s) => Loc::new(region.tid, s.start.min(event.start), s.end.max(event.stop)) });
        }
    }
    let padding = if found_non_snp { params.indel_padding_for_genotyping } else { params.snp_padding_for_genotyping };
    // we don't actually have anything in the region after skipping out variants that don't overlap the region
    let variant_span = variant_span?;
    // SimpleInterval.expandWithinContig(padding, dictionary)
    let expand = |l: Loc, p: i64| Loc::new(l.tid, (l.start - p).max(1), (l.end + p).min(contig_len));
    let maximum_span = expand(region, params.max_extension_into_region_padding);
    let ideal_span = expand(variant_span, padding);
    let both = maximum_span.intersect(&ideal_span);
    // mergeWithContiguous(variantSpan)
    let final_span = Loc::new(region.tid, both.start.min(variant_span.start), both.end.max(variant_span.end));
    Some((variant_span, final_span))
}

/// `AssemblyRegion.trim(span, paddedSpan)`: (new span, new padded span, reads hard-clipped to the new padded span,
/// emptied / non-overlapping reads dropped, sorted with `ReadCoordinateComparator`).
pub fn trim_region(region: Loc, region_padded: Loc, reads: &[Read], span: Loc, padded_span: Loc) -> (Loc, Loc, Vec<Read>) {
    assert!(padded_span.contains(&span), "The requested padded span must fully contain the requested span");
    let new_active_span = region.intersect(&span);
    let new_padded_span = region_padded.intersect(&padded_span);
    let mut trimmed: Vec<Read> = Vec::with_capacity(reads.len());
    for read in reads {
        let clipped = hard_clip_to_region(read, new_padded_span.start, new_padded_span.end);
        if !clipped.is_empty() && read_overlaps(&clipped, &new_padded_span) { trimmed.push(clipped); }
    }
    // Stream.sorted is stable
    trimmed.sort_by(read_coordinate_compare);
    (new_active_span, new_padded_span, trimmed)
}

/// `AssemblyResultSet.trimTo(trimmedAssemblyRegion)`: the haplotype list of the trimmed result set, sorted by
/// `Haplotype.SIZE_AND_BASE_ORDER`.
///
/// Java trims every haplotype ignoring its reference state, keys a `HashMap` by the trimmed haplotype (so equal
/// trimmed base strings collapse, the first one seen wins unless a later one comes from the reference haplotype),
/// then rebuilds the entry coming from the reference as a reference haplotype. Haplotypes whose trimmed span
/// starts or ends inside a deletion, or that become empty, are dropped.
pub fn trim_haplotypes(haplotypes: &[Haplotype], span: Loc) -> Vec<Haplotype> {
    // trimmed bases -> index into `entries`
    let mut index: HashMap<Vec<u8>, usize> = HashMap::new();
    let mut entries: Vec<(Haplotype, bool)> = Vec::new(); // (trimmed, original is reference)
    for h in haplotypes {
        match h.trim_ignore_ref_state(span, true) {
            Some(trimmed) => {
                match index.get(&trimmed.bases) {
                    Some(&i) => { if h.is_ref { entries[i] = (trimmed, true); } }
                    None => { index.insert(trimmed.bases.clone(), entries.len()); entries.push((trimmed, h.is_ref)); }
                }
            }
            None => { if h.is_ref { panic!("trimming eliminates the reference haplotype"); } }
        }
    }
    let mut out: Vec<Haplotype> = entries.into_iter().map(|(h, from_ref)| {
        if from_ref {
            let mut fixed = Haplotype::new(&h.bases, true);
            fixed.set_cigar(h.cigar.as_ref().expect("trimmed cigar"));
            fixed.genome_location = h.genome_location;
            fixed.score = h.score;
            fixed.alignment_start_hap_wrt_ref = h.alignment_start_hap_wrt_ref;
            fixed
        } else { h }
    }).collect();
    // unique base strings, so the order is total and independent of the HashMap iteration order in Java
    out.sort_by(Haplotype::size_and_base_order);
    assert!(out.iter().any(|h| h.is_ref), "missing reference haplotype in the trimmed set");
    out
}

/// `Mutect2Engine.removeReadStubs(assemblyRegion)`
pub fn remove_read_stubs(reads: &mut Vec<Read>) {
    let stubs: Vec<usize> = reads.iter().enumerate().filter(|(_, r)| r.len() < MINIMUM_READ_LENGTH_AFTER_TRIMMING).map(|(i, _)| i).collect();
    remove_all(reads, &stubs);
}
