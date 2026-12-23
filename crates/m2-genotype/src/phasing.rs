//! `AssemblyBasedCallerUtils.phaseCalls` and helpers: physical phasing (PGT / PID / PS) of the calls of one
//! region from the set of called haplotypes.

use crate::allele::VAllele;
use crate::record::{Value, VariantRecord};
use m2_core::haplotype::EventMap;
use std::collections::BTreeSet;

/// `AssemblyBasedCallerUtils.PhaseGroup`
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PhaseGroup {
    Phase01,
    Phase10,
}

impl PhaseGroup {
    pub fn get_description(self) -> &'static str {
        match self { PhaseGroup::Phase01 => "0|1", PhaseGroup::Phase10 => "1|0" }
    }
    pub fn get_alt_allele_index(self) -> usize {
        match self { PhaseGroup::Phase01 => 1, PhaseGroup::Phase10 => 0 }
    }
}

/// `isSiteSpecificAltAllele`: not the reference, not `<NON_REF>`, not `*`.
fn is_site_specific_alt_allele(a: &VAllele) -> bool {
    !(a.is_ref || a.bases == b"<NON_REF>" || a.is_span_del())
}

/// `constructHaplotypeMapping`: per call, the called haplotypes (indices) that carry its single site-specific
/// alternate allele (empty for calls with zero or several such alleles).
pub fn construct_haplotype_mapping(calls: &[VariantRecord], called_haplotypes: &BTreeSet<usize>, event_maps: &[EventMap]) -> Vec<BTreeSet<usize>> {
    calls
        .iter()
        .map(|call| {
            let mut site_specific = call.alternate_alleles().iter().filter(|a| is_site_specific_alt_allele(a));
            let (Some(alt), None) = (site_specific.next(), site_specific.next()) else { return BTreeSet::new() };
            called_haplotypes
                .iter()
                .copied()
                .filter(|&h| event_maps[h].get_events().any(|e| e.start == call.start && e.alt_allele == alt.bases))
                .collect()
        })
        .collect()
}

/// `constructPhaseSetMapping`: per call `Some((phase set id, phase group))` if it could be phased.
/// An un-phasable situation clears the whole mapping (all `None`), as in Java.
pub fn construct_phase_set_mapping(haplotype_map: &[BTreeSet<usize>]) -> Vec<Option<(usize, PhaseGroup)>> {
    let num_calls = haplotype_map.len();
    let mut haplotypes_with_called_variants: BTreeSet<usize> = BTreeSet::new();
    for s in haplotype_map {
        haplotypes_with_called_variants.extend(s.iter().copied());
    }
    let total_available_haplotypes = haplotypes_with_called_variants.len();

    let mut phase_set_mapping: Vec<Option<(usize, PhaseGroup)>> = vec![None; num_calls];
    let mut unique_counter = 0usize;

    for i in 0..num_calls.saturating_sub(1) {
        let haplotypes_with_call = &haplotype_map[i];
        if haplotypes_with_call.is_empty() {
            continue;
        }
        let call_is_on_all_alt_haps = haplotypes_with_call.len() == total_available_haplotypes;
        let mut call_haplotypes_available_for_phasing = haplotypes_with_call.clone();

        for j in i + 1..num_calls {
            let haplotypes_with_comp = &haplotype_map[j];
            if haplotypes_with_comp.is_empty() {
                continue;
            }
            let comp_is_on_all_alt_haps = haplotypes_with_comp.len() == total_available_haplotypes;

            if (haplotypes_with_call.len() == haplotypes_with_comp.len() && haplotypes_with_call.is_superset(haplotypes_with_comp))
                || (call_is_on_all_alt_haps && call_haplotypes_available_for_phasing.is_superset(haplotypes_with_comp))
                || comp_is_on_all_alt_haps
            {
                if phase_set_mapping[i].is_none() {
                    // the comp already being in a group means it is in phase with something the call is not
                    if phase_set_mapping[j].is_some() {
                        return vec![None; num_calls];
                    }
                    phase_set_mapping[i] = Some((unique_counter, PhaseGroup::Phase01));
                    phase_set_mapping[j] = Some((unique_counter, PhaseGroup::Phase01));
                    call_haplotypes_available_for_phasing.retain(|h| haplotypes_with_comp.contains(h));
                    unique_counter += 1;
                } else if phase_set_mapping[j].is_none() {
                    phase_set_mapping[j] = phase_set_mapping[i];
                }
            } else if haplotypes_with_call.len() + haplotypes_with_comp.len() == total_available_haplotypes {
                // the variants are apart on *all* alternate haplotypes
                if haplotypes_with_call.is_disjoint(haplotypes_with_comp) {
                    if phase_set_mapping[i].is_none() {
                        if phase_set_mapping[j].is_some() {
                            return vec![None; num_calls];
                        }
                        phase_set_mapping[i] = Some((unique_counter, PhaseGroup::Phase01));
                        phase_set_mapping[j] = Some((unique_counter, PhaseGroup::Phase10));
                        unique_counter += 1;
                    } else if phase_set_mapping[j].is_none() {
                        let (id, group) = phase_set_mapping[i].unwrap();
                        let other = if group == PhaseGroup::Phase01 { PhaseGroup::Phase10 } else { PhaseGroup::Phase01 };
                        phase_set_mapping[j] = Some((id, other));
                    }
                }
            }
        }
    }
    phase_set_mapping
}

/// `phaseVC`: mark every genotype of the call as phased and add PID / PGT / PS.
fn phase_vc(rec: &mut VariantRecord, id: &str, phase_gt: PhaseGroup, phase_set_id: i64) {
    let alleles = rec.alleles.clone();
    for g in &mut rec.genotypes {
        let phased_alt_allele_index = phase_gt.get_alt_allele_index();
        // Genotype.isHet(): diploid-or-more call whose alleles are not all the same (no no-calls here)
        let is_het = g.alleles.len() >= 2 && g.alleles.iter().any(|&a| a != g.alleles[0]);
        if is_het && phased_alt_allele_index < g.alleles.len() && !is_site_specific_alt_allele(&alleles[g.alleles[phased_alt_allele_index]]) {
            g.alleles.reverse();
        }
        g.phased = true;
        g.attributes.insert("PID".to_string(), Value::Str(id.to_string()));
        g.attributes.insert("PGT".to_string(), Value::Str(phase_gt.get_description().to_string()));
        g.attributes.insert("PS".to_string(), Value::Int(phase_set_id));
    }
}

/// `AssemblyBasedCallerUtils.phaseCalls(calls, calledHaplotypes)`; the calls are modified in place
/// (same order). `event_maps[h]` is the event map of haplotype `h`.
pub fn phase_calls(calls: &mut [VariantRecord], called_haplotypes: &BTreeSet<usize>, event_maps: &[EventMap]) {
    let haplotype_map = construct_haplotype_mapping(calls, called_haplotypes, event_maps);
    let phase_set_mapping = construct_phase_set_mapping(&haplotype_map);
    let ids: BTreeSet<usize> = phase_set_mapping.iter().flatten().map(|p| p.0).collect();
    let unique_counter_end_value = ids.len();

    // constructPhaseGroups
    for count in 0..unique_counter_end_value {
        let indexes: Vec<usize> = (0..calls.len()).filter(|&i| matches!(phase_set_mapping[i], Some((c, _)) if c == count)).collect();
        if indexes.len() < 2 {
            // Java: IllegalStateException("Somehow we have a group of phased variants that has fewer than 2 members")
            debug_assert!(false, "phase group with fewer than 2 members");
            continue;
        }
        let first = &calls[indexes[0]];
        // createUniqueID: "%d_%s_%s" of start, ref and first alt
        let unique_id = format!("{}_{}_{}", first.start, first.alleles[0].display(), first.alleles[1].display());
        let phase_set_id = first.start;
        for &index in &indexes {
            let group = phase_set_mapping[index].unwrap().1;
            phase_vc(&mut calls[index], &unique_id, group, phase_set_id);
        }
    }
}
