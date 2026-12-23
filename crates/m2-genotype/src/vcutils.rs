//! Ports of the `GATKVariantContextUtils` / `AssemblyBasedCallerUtils` helpers used by
//! `SomaticGenotypingEngine.callMutations`.

use crate::allele::VAllele;
use m2_core::alignment::{IndexRange, normalize_alleles};
use m2_core::haplotype::{Event, EventMap};

/// The merged site produced by `AssemblyBasedCallerUtils.makeMergedVariantContext`.
#[derive(Clone, Debug, PartialEq)]
pub struct MergedVc {
    pub start: i64,
    /// reference allele first, then the alternate alleles in first-seen order
    pub alleles: Vec<VAllele>,
}

impl MergedVc {
    pub fn end(&self) -> i64 { self.start + self.alleles[0].bases.len() as i64 - 1 }
}

/// `AssemblyBasedCallerUtils.getVariantsFromActiveHaplotypes(loc, haplotypes, includeSpanningEvents)`:
/// the distinct events active at `loc`, in haplotype order (first occurrence).
pub fn get_variants_from_active_haplotypes<'a>(loc: i64, event_maps: &'a [EventMap], include_spanning_events: bool) -> Vec<&'a Event> {
    let mut result: Vec<&Event> = Vec::new();
    for em in event_maps {
        for event in em.get_overlapping_events(loc) {
            if !include_spanning_events && event.start != loc {
                continue;
            }
            if !result.iter().any(|e| *e == event) {
                result.push(event);
            }
        }
    }
    result
}

/// `GATKVariantContextUtils.createAlleleMapping(refAllele, inputRef, inputAlts)` for one alternate allele:
/// the allele padded with the bases by which `ref_allele` is longer than `input_ref`
/// (`*` is kept; `None` for alleles Java leaves out of the map).
pub fn remap_allele(ref_allele: &[u8], input_ref: &[u8], alt: &VAllele) -> Option<VAllele> {
    assert!(ref_allele.len() >= input_ref.len(), "BUG: inputRef is longer than refAllele");
    if ref_allele.len() == input_ref.len() {
        return Some(alt.clone());
    }
    let extra = &ref_allele[input_ref.len()..];
    if !(alt.is_ref || alt.is_symbolic() || alt.is_span_del()) {
        Some(alt.extend(extra))
    } else if alt.is_span_del() {
        Some(alt.clone())
    } else {
        None
    }
}

/// `AssemblyBasedCallerUtils.makeMergedVariantContext(eventsAtThisLoc)` (= `GATKVariantContextUtils.simpleMerge`
/// with priorities in list order): the longest reference allele and every alt padded to it. `None` for no events.
///
/// The site-level attributes / genotypes that `simpleMerge` handles are empty for event-derived contexts.
pub fn make_merged_variant_context(events: &[&Event]) -> Option<MergedVc> {
    let first = events.first()?;
    // determineReferenceAllele: the longest reference (the first one among equals)
    let mut ref_allele: &[u8] = &first.ref_allele;
    for e in events {
        if ref_allele.len() < e.ref_allele.len() {
            ref_allele = &e.ref_allele;
        } else {
            assert!(e.ref_allele.len() < ref_allele.len() || e.ref_allele == ref_allele,
                "The provided reference alleles do not appear to represent the same position");
        }
    }
    let mut alleles = vec![VAllele::reference(ref_allele)];
    for e in events {
        assert!(e.start == first.start, "BUG: attempting to merge VariantContexts with different start sites");
        let alt = remap_allele(ref_allele, &e.ref_allele, &VAllele::alt(&e.alt_allele)).expect("event alleles are always extendable");
        // LinkedHashSet + VariantContext.makeAlleles (which rejects alleles equal ignoring the ref flag)
        if !alleles.contains(&alt) {
            assert!(alt.bases != alleles[0].bases, "Duplicate allele added to VariantContext");
            alleles.push(alt);
        }
    }
    Some(MergedVc { start: first.start, alleles })
}

/// `AssemblyBasedCallerUtils.createAlleleMapper(mergedVC, loc, haplotypes, emitSpanningDels)`:
/// allele -> indices of the haplotypes supporting it, in `LinkedHashMap` insertion order
/// (reference, the merged alternate alleles, then `*` if a spanning event was met).
pub fn create_allele_mapper(merged: &MergedVc, loc: i64, event_maps: &[EventMap], emit_spanning_dels: bool) -> Vec<(VAllele, Vec<usize>)> {
    let ref_allele = &merged.alleles[0];
    let mut result: Vec<(VAllele, Vec<usize>)> = vec![(ref_allele.clone(), Vec::new())];
    for a in &merged.alleles[1..] {
        if !a.is_symbolic() {
            result.push((a.clone(), Vec::new()));
        }
    }
    fn find(result: &[(VAllele, Vec<usize>)], a: &VAllele) -> Option<usize> { result.iter().position(|(x, _)| x == a) }

    for (h, em) in event_maps.iter().enumerate() {
        let overlapping = em.get_overlapping_events(loc);
        if overlapping.is_empty() {
            result[0].1.push(h);
            continue;
        }
        for ev in overlapping {
            if ev.start == loc {
                if ev.ref_allele.len() == ref_allele.bases.len() {
                    if let Some(i) = find(&result, &VAllele::alt(&ev.alt_allele)) {
                        result[i].1.push(h);
                    }
                } else if ev.ref_allele.len() < ref_allele.bases.len() {
                    if let Some(remapped) = remap_allele(&ref_allele.bases, &ev.ref_allele, &VAllele::alt(&ev.alt_allele)) {
                        if let Some(i) = find(&result, &remapped) {
                            result[i].1.push(h);
                        }
                    }
                } else {
                    continue;
                }
            } else if emit_spanning_dels {
                let sd = VAllele::span_del();
                let i = match find(&result, &sd) {
                    Some(i) => i,
                    None => { result.push((sd, Vec::new())); result.len() - 1 }
                };
                result[i].1.push(h);
                break;
            } else {
                result[0].1.push(h);
                break;
            }
        }
    }
    result
}

/// `GATKVariantContextUtils.trimAlleles(vc, trimForward, trimReverse)` on the allele list of a site:
/// returns `(trimmed alleles, new start)`.
pub fn trim_alleles(alleles: &[VAllele], start: i64, trim_forward: bool, trim_reverse: bool) -> (Vec<VAllele>, i64) {
    if alleles.len() <= 1 || alleles.iter().any(|a| a.len() == 1 && !a.is_span_del()) {
        return (alleles.to_vec(), start);
    }
    let concrete: Vec<&VAllele> = alleles.iter().filter(|a| !a.is_symbolic() && !a.is_span_del()).collect();
    let sequences: Vec<&[u8]> = concrete.iter().map(|a| a.bases.as_slice()).collect();
    let mut ranges: Vec<IndexRange> = concrete.iter().map(|a| IndexRange::new(0, a.bases.len() as i32)).collect();
    let (shift_left, shift_right) = normalize_alleles(&sequences, &mut ranges, 0, true);
    let end_trim = shift_right;
    let start_trim = -shift_left;

    let empty_allele = ranges.iter().any(|r| r.size() == 0);
    let restore_one_base_at_end = empty_allele && start_trim == 0;
    let restore_one_base_at_start = empty_allele && start_trim > 0;

    let end_bases_to_clip = if restore_one_base_at_end { end_trim - 1 } else { end_trim };
    let start_bases_to_clip = if restore_one_base_at_start { start_trim - 1 } else { start_trim };

    let fwd_trim_end = (if trim_forward { start_bases_to_clip } else { 0 }) - 1;
    let rev_trim = if trim_reverse { end_bases_to_clip } else { 0 };
    if fwd_trim_end == -1 && rev_trim == 0 {
        return (alleles.to_vec(), start);
    }
    let trimmed = alleles
        .iter()
        .map(|a| {
            if a.is_symbolic() || a.is_span_del() {
                a.clone()
            } else {
                VAllele::new(&a.bases[(fwd_trim_end + 1) as usize..a.bases.len() - rev_trim as usize], a.is_ref)
            }
        })
        .collect();
    (trimmed, start + (fwd_trim_end + 1) as i64)
}

/// `GATKVariantContextUtils.findRepeatedSubstring`
pub fn find_repeated_substring(bases: &[u8]) -> usize {
    let mut rep_length = 1;
    while rep_length <= bases.len() {
        let candidate = &bases[..rep_length];
        let mut all_bases_match = true;
        let mut start = rep_length;
        while start < bases.len() {
            // Arrays.copyOfRange pads with zeros past the end, which never equals the candidate
            if start + rep_length > bases.len() || &bases[start..start + rep_length] != candidate {
                all_bases_match = false;
                break;
            }
            start += rep_length;
        }
        if all_bases_match {
            return rep_length;
        }
        rep_length += 1;
    }
    rep_length
}

/// `GATKVariantContextUtils.findNumberOfRepetitions(repeatUnit, testString, leadingRepeats = true)`
pub fn find_number_of_leading_repetitions(repeat_unit: &[u8], test_string: &[u8]) -> i32 {
    assert!(!repeat_unit.is_empty(), "empty repeatUnit");
    let mut n = 0;
    let mut start = 0;
    while start + repeat_unit.len() <= test_string.len() {
        if &test_string[start..start + repeat_unit.len()] == repeat_unit {
            n += 1;
        } else {
            return n;
        }
        start += repeat_unit.len();
    }
    n
}

/// `GATKVariantContextUtils.getNumTandemRepeatUnits(refBases, altBases, remainingRefContext)`:
/// `([repeats in ref, repeats in alt], repeat unit)`.
pub fn get_num_tandem_repeat_units_pair(ref_bases: &[u8], alt_bases: &[u8], remaining_ref_context: &[u8]) -> ([i32; 2], Vec<u8>) {
    let long_b = if alt_bases.len() > ref_bases.len() { alt_bases } else { ref_bases };
    let repeat_unit_length = find_repeated_substring(long_b);
    // Arrays.copyOf(longB, repeatUnitLength): for an empty longB this is one zero byte
    let repeat_unit: Vec<u8> = if repeat_unit_length <= long_b.len() { long_b[..repeat_unit_length].to_vec() } else { vec![0u8; repeat_unit_length] };
    let repetitions_in_ref = find_number_of_leading_repetitions(&repeat_unit, ref_bases);
    let cat = |a: &[u8]| { let mut v = a.to_vec(); v.extend_from_slice(remaining_ref_context); v };
    let c0 = find_number_of_leading_repetitions(&repeat_unit, &cat(ref_bases)) - repetitions_in_ref;
    let c1 = find_number_of_leading_repetitions(&repeat_unit, &cat(alt_bases)) - repetitions_in_ref;
    ([c0, c1], repeat_unit)
}

/// `GATKVariantContextUtils.getNumTandemRepeatUnits(refAllele, altAlleles, refBasesStartingAtVCWithoutPad)`:
/// `(repeat counts for ref and each alt, repeat unit)` or `None` if the site is not a tandem repeat.
pub fn get_num_tandem_repeat_units(ref_allele: &VAllele, alt_alleles: &[VAllele], ref_bases_starting_at_vc_without_pad: &[u8]) -> Option<(Vec<i32>, Vec<u8>)> {
    if alt_alleles.iter().all(|a| a.len() == ref_allele.len()) {
        return None;
    }
    let ref_allele_bases = &ref_allele.bases[1..];
    let mut repeat_unit: Option<Vec<u8>> = None;
    let mut lengths: Vec<i32> = Vec::new();
    for allele in alt_alleles {
        let (count, unit) = get_num_tandem_repeat_units_pair(ref_allele_bases, &allele.bases[1.min(allele.bases.len())..], ref_bases_starting_at_vc_without_pad);
        if count[0] == 0 || count[1] == 0 {
            return None;
        }
        if lengths.is_empty() {
            lengths.push(count[0]);
        }
        lengths.push(count[1]);
        repeat_unit = Some(unit);
    }
    Some((lengths, repeat_unit?))
}

/// `GATKVariantContextUtils.alleleIndices(alleles1, alleles2)`: for each allele of `alleles1` its index in
/// `alleles2` after bringing both lists to a common reference (both lists start with their reference allele).
pub fn allele_indices(alleles1: &[VAllele], alleles2: &[VAllele]) -> Vec<Option<usize>> {
    assert!(!alleles1.is_empty() && !alleles2.is_empty(), "alleles lists must at least contain a reference allele.");
    let ref1 = &alleles1[0];
    let ref2 = &alleles2[0];
    // determineReferenceAllele(ref1, ref2); Java throws for equally long but different references
    let common_ref: &[u8] = if ref1.bases.len() < ref2.bases.len() { &ref2.bases } else { &ref1.bases };
    if ref1.bases.len() == ref2.bases.len() && ref1.bases != ref2.bases {
        panic!("The provided reference alleles do not appear to represent the same position");
    }
    // the maps only hold the alternate alleles; a key missing from the map is Java `null`
    let to_common = |r: &VAllele, a: &VAllele| -> Option<VAllele> { if a.is_ref { None } else { remap_allele(common_ref, &r.bases, a) } };
    // Collectors.toMap(n -> alleles2ToCommon.get(alleles2.get(n)), n -> n): key null for the reference
    // (HashMap.merge would throw on duplicate keys; later duplicates are ignored here)
    let common2: Vec<Option<VAllele>> = alleles2.iter().enumerate().map(|(n, a)| if n == 0 { None } else { to_common(ref2, a) }).collect();
    alleles1
        .iter()
        .enumerate()
        .map(|(n, a)| {
            let key = if n == 0 { None } else { to_common(ref1, a) };
            common2.iter().position(|c| *c == key)
        })
        .collect()
}
