//! [engine-b] `AlleleFiltering` / `AlleleFilteringMutect` (GATK 4.6.1.0): `--flow-filter-alleles`.
//!
//! Before genotyping, alleles (events of the haplotypes) that are weak (somatic log odds against "any other
//! haplotype" below `--flow-filter-alleles-qual-threshold`) or strand biased (SOR above
//! `--flow-filter-alleles-sor-threshold`) are removed one at a time together with the haplotypes that carry them,
//! as long as they compete with another allele (events that never occur on the same haplotype and are close or
//! differ only in the length of one hmer), or stand alone and have no support at all.
//!
//! Java iteration orders that reach the output are reproduced: the `HashSet<Haplotype>` of the active
//! haplotypes (order of the candidate alleles, i.e. the tie break between equally weak alleles), the two-key
//! `HashMap` of `getAlleleLikelihoodMatrix` (order of the allele and its `InverseAllele`), and the `HashMap` of
//! `AlleleLikelihoods.removeAllelesToSubset`, which decides the order of the surviving haplotypes.
//! Tree bins of `java.util.HashMap` (8 colliding keys in a table of at least 64 buckets) are not modelled.

use crate::ann_stats::{calculate_sor, java_hashmap_order};
use crate::engine::RegionInput;
use crate::params::GenotypingParams;
use m2_core::haplotype::{Event, EventMap, Haplotype};
use m2_core::types::Read;
use m2_likelihood::{Allele, AlleleLikelihoods};
use m2_math::somatic_likelihoods::{log_evidence, LogLikelihoodMatrix};
use std::collections::BTreeSet;

/// The two alleles of `getAlleleLikelihoodMatrix`: the alt allele of the event and its `InverseAllele`
/// (created with `isReference = true`).
#[derive(Clone, Debug, PartialEq)]
struct FAllele {
    inverse: bool,
}
impl Allele for FAllele {
    fn is_reference(&self) -> bool { self.inverse }
}

/// `Arrays.hashCode(byte[])`
fn java_bytes_hash(bases: &[u8]) -> i32 {
    bases.iter().fold(1i32, |h, &b| h.wrapping_mul(31).wrapping_add(b as i8 as i32))
}

/// `HashMap.hash(key)` reduced to a table of `n` buckets
fn bucket(hash: i32, n: usize) -> usize {
    let h = hash as u32;
    ((h ^ (h >> 16)) as usize) & (n - 1)
}

/// Iteration order of `new HashSet<>(collection)`: the table is sized once for the collection
/// (`max((int) (size / .75f) + 1, 16)` rounded up to a power of two), elements of a bucket stay in insertion order.
fn hash_set_copy_order(hashes: &[i32]) -> Vec<usize> {
    let initial_capacity = ((hashes.len() as f32 / 0.75f32) as usize + 1).max(16);
    let n = initial_capacity.next_power_of_two();
    let mut idx: Vec<usize> = (0..hashes.len()).collect();
    idx.sort_by_key(|&i| bucket(hashes[i], n));
    idx
}

/// `BaseUtils.equalUpToHmerChange(bases1, bases2)`: do the sequences differ only in the length of a single hmer?
/// (The Java code compares the boxed hmer lengths by identity: equal lengths above the `Integer` cache (127)
/// count as different.)
pub fn equal_up_to_hmer_change(bases1: &[u8], bases2: &[u8]) -> bool {
    fn next(bases: &[u8], offset: &mut usize) -> (u8, usize) {
        let base = bases[*offset];
        let start = *offset;
        *offset += 1;
        while *offset < bases.len() && bases[*offset] == base { *offset += 1; }
        (base, *offset - start)
    }
    let (mut o1, mut o2) = (0usize, 0usize);
    let mut acceptable_diff_already_found = false;
    while o1 < bases1.len() && o2 < bases2.len() {
        let p1 = next(bases1, &mut o1);
        let p2 = next(bases2, &mut o2);
        if p1.0 != p2.0 { return false; }
        if p1.1 == p2.1 && p1.1 <= 127 { continue; }
        if acceptable_diff_already_found { return false; }
        acceptable_diff_already_found = true;
    }
    (o1 < bases1.len()) == (o2 < bases2.len())
}

/// `identifyBadAlleles(collectedRPLs, collectedSORs, alleles, qualThreshold, sorThreshold)`: indices of the alleles
/// to consider for removal, the weakest quality first.
fn identify_bad_alleles(collected_rpls: &[i32], collected_sors: &[f64], qual_threshold: f64, sor_threshold: f64) -> Vec<usize> {
    // getSortedIndexList: stable sort by RPL
    let mut rpls_indices: Vec<usize> = (0..collected_rpls.len()).collect();
    rpls_indices.sort_by_key(|&i| collected_rpls[i]);
    let threshold = -1.0 * qual_threshold;
    let mut result: Vec<usize> = Vec::new();
    for &i in rpls_indices.iter().rev() {
        if !(collected_rpls[i] as f64 > threshold) { break; }
        result.push(i);
    }
    for &i in rpls_indices.iter().rev() {
        if collected_sors[i] > sor_threshold && !result.contains(&i) { result.push(i); }
    }
    result
}

/// `AlleleFiltering.filterAlleles(readLikelihoods, activeWindowStart, suspiciousLocations)` for Mutect2
/// (`AlleleFilteringMutect`), preceded by the `EventMap.buildEventMapsForHaplotypes` call of
/// `Mutect2Engine.callRegion`. Returns the likelihoods of the surviving haplotypes, in the order of the Java
/// `HashMap` of `removeAllelesToSubset`; start positions of alleles that competed with a removal candidate are
/// added to `suspicious_locations`.
pub fn filter_alleles(read_likelihoods: &AlleleLikelihoods<Read, Haplotype>, region: &RegionInput, params: &GenotypingParams, suspicious_locations: &mut BTreeSet<i64>) -> AlleleLikelihoods<Read, Haplotype> {
    let haplotypes = read_likelihoods.alleles();
    let n_haps = haplotypes.len();
    let n_samples = read_likelihoods.number_of_samples();
    // h.getEventMap().getEvents(): by start position
    let hap_events: Vec<Vec<Event>> = haplotypes.iter()
        .map(|h| EventMap::from_haplotype(h, region.full_reference_with_padding, region.padded_reference_loc, params.max_mnp_distance).get_events().cloned().collect())
        .collect();

    // OccurrenceMatrix: columns are the distinct events
    let mut columns: Vec<&Event> = Vec::new();
    let mut hap_cols: Vec<Vec<usize>> = Vec::with_capacity(n_haps);
    for events in &hap_events {
        let mut cols = Vec::with_capacity(events.len());
        for e in events {
            let c = match columns.iter().position(|x| *x == e) { Some(c) => c, None => { columns.push(e); columns.len() - 1 } };
            cols.push(c);
        }
        hap_cols.push(cols);
    }
    let n_cols = columns.len();
    let occurs = |h: usize, c: usize| hap_cols[h].contains(&c);

    // nonCoOcurringColumns + filterByDistance(0, 3) + filterSameUpToHmerPairs(filterByDistance(0, 20)); the pairs are
    // the edges of the graph whose connected components are the independent allele sets
    let ref_haplotype = haplotypes.iter().find(|h| h.is_ref);
    let mut component: Vec<usize> = (0..n_cols).collect();
    fn find(component: &mut [usize], mut x: usize) -> usize {
        while component[x] != x { component[x] = component[component[x]]; x = component[x]; }
        x
    }
    let modified = |e: &Event| -> Haplotype {
        ref_haplotype.expect("no reference haplotype").insert_allele(&e.ref_allele, &e.alt_allele, e.start)
            // Java dereferences the null result of insertAllele
            .unwrap_or_else(|| panic!("NullPointerException in AlleleFiltering.filterSameUpToHmerPairs: the allele at {} cannot be inserted into the reference haplotype", e.start))
    };
    for i in 0..n_cols {
        for j in i + 1..n_cols {
            if (0..n_haps).any(|h| occurs(h, i) && occurs(h, j)) { continue; }
            let distance = (columns[i].start - columns[j].start).abs();
            let connected = distance <= 3 || (distance <= 20 && equal_up_to_hmer_change(&modified(columns[i]).bases, &modified(columns[j]).bases));
            if connected {
                let (a, b) = (find(&mut component, i), find(&mut component, j));
                if a != b { component[a.max(b)] = a.min(b); }
            }
        }
    }
    let roots: Vec<usize> = (0..n_cols).map(|c| find(&mut component, c)).collect();
    let mut allele_sets: Vec<usize> = roots.clone();
    allele_sets.sort_unstable();
    allele_sets.dedup();

    // the evidence the filter looks at: strand of every read
    let is_reverse: Vec<Vec<bool>> = (0..n_samples).map(|s| read_likelihoods.sample_evidence(s).iter().map(|r| r.is_reverse()).collect()).collect();
    let total_reads: usize = is_reverse.iter().map(Vec::len).sum();
    let hap_hashes: Vec<i32> = haplotypes.iter().map(|h| h.java_hash_code()).collect();
    let active_order = hash_set_copy_order(&hap_hashes);
    let ref_pseudocount = 1.0;
    let alt_pseudocount = if params.min_af == 0.0 { 1.0 } else { 1.0 - 2f64.ln() / params.min_af.ln() };
    let prior = |n: usize| -> Vec<f64> { (0..n).map(|k| if k == 0 { ref_pseudocount } else { alt_pseudocount }).collect() };

    let mut disabled = vec![false; n_haps];
    for &set in &allele_sets {
        let in_set = |c: usize| roots[c] == set;
        let mut active = vec![true; n_haps];
        loop {
            // activeHaplotypes.stream().flatMap(events in the set).distinct()
            let mut active_alleles: Vec<usize> = Vec::new();
            for &h in &active_order {
                if !active[h] { continue; }
                for &c in &hap_cols[h] {
                    if in_set(c) && !active_alleles.contains(&c) { active_alleles.push(c); }
                }
            }
            let mut collected_rpls: Vec<i32> = Vec::with_capacity(active_alleles.len());
            let mut collected_sors: Vec<f64> = Vec::with_capacity(active_alleles.len());
            for &c in &active_alleles {
                // getAlleleLikelihoodMatrix: marginalize the enabled haplotypes onto {alt allele, InverseAllele}; the
                // order is the one of the HashMap with these two keys
                let alt_hash = java_bytes_hash(&columns[c].alt_allele).wrapping_mul(31).wrapping_add(1237);
                let inverse_hash = java_bytes_hash(&columns[c].alt_allele).wrapping_mul(31).wrapping_add(1231).wrapping_mul(31).wrapping_add(alt_hash);
                let alt_first = bucket(alt_hash, 16) <= bucket(inverse_hash, 16);
                let (alt_row, inv_row) = if alt_first { (0usize, 1usize) } else { (1, 0) };
                let mut values: Vec<Vec<f64>> = Vec::with_capacity(n_samples);
                for (s, strands) in is_reverse.iter().enumerate() {
                    let n = strands.len();
                    let old = read_likelihoods.sample_values(s);
                    let mut nv = vec![f64::NEG_INFINITY; 2 * n];
                    for h in 0..n_haps {
                        if !active[h] { continue; }
                        let row = if occurs(h, c) { alt_row } else { inv_row };
                        for r in 0..n {
                            let v = old[h * n + r];
                            if v > nv[row * n + r] { nv[row * n + r] = v; }
                        }
                    }
                    values.push(nv);
                }
                // AlleleFilteringMutect.getAlleleLikelihoodVsInverse: all samples combined
                let mut all = LogLikelihoodMatrix::new(2, total_reads);
                let mut without = LogLikelihoodMatrix::new(1, total_reads);
                let mut col = 0usize;
                for (s, strands) in is_reverse.iter().enumerate() {
                    let n = strands.len();
                    for r in 0..n {
                        all.data[col] = values[s][r];
                        all.data[total_reads + col] = values[s][n + r];
                        without.data[col] = values[s][inv_row * n + r];
                        col += 1;
                    }
                }
                let log_evidence_without_this_allele = if total_reads == 0 { 0.0 } else { log_evidence(&without, &prior(1)) };
                let log_evidence_with_all_alleles = if total_reads == 0 { 0.0 } else { log_evidence(&all, &prior(2)) };
                let allele_log_odds = -log_evidence_with_all_alleles + log_evidence_without_this_allele;
                collected_rpls.push((10.0 * allele_log_odds) as i32);

                // getAlleleSOR: StrandOddsRatio.getContingencyTableWrtAll(likelihoods, notAllele, [allele], 1)
                let alleles = if alt_first { vec![FAllele { inverse: false }, FAllele { inverse: true }] } else { vec![FAllele { inverse: true }, FAllele { inverse: false }] };
                let evidence: Vec<Vec<()>> = is_reverse.iter().map(|v| vec![(); v.len()]).collect();
                let light = AlleleLikelihoods::from_parts(alleles, evidence, None, values, read_likelihoods.is_natural_log());
                let mut table = [[0i32; 2]; 2];
                for (s, strands) in is_reverse.iter().enumerate() {
                    let mut sample_table = [0i32; 4];
                    for ba in light.best_alleles_breaking_ties_for_sample(s) {
                        if !ba.is_informative() { continue; }
                        let Some(a) = ba.allele_index else { continue };
                        let offset = if a == inv_row { 0 } else { 2 };
                        sample_table[offset + usize::from(strands[ba.evidence_index])] += 1;
                    }
                    // passesMinimumThreshold(sampleTable, minCount = 1)
                    if sample_table.iter().sum::<i32>() > 1 {
                        table[0][0] += sample_table[0];
                        table[0][1] += sample_table[1];
                        table[1][0] += sample_table[2];
                        table[1][1] += sample_table[3];
                    }
                }
                table[0][0] += table[1][0];
                table[0][1] += table[1][1];
                collected_sors.push(calculate_sor(table));
            }

            let filtering_candidates = identify_bad_alleles(&collected_rpls, &collected_sors, params.prefilter_qual_threshold as f64, params.prefilter_sor_threshold as f64);
            let filtering_candidates_stringent = identify_bad_alleles(&collected_rpls, &collected_sors, 1.0, i32::MAX as f64);
            if !filtering_candidates.is_empty() {
                for &c in &active_alleles { suspicious_locations.insert(columns[c].start); }
            }
            let remove = (!filtering_candidates.is_empty() && active_alleles.len() > 1)
                || (active_alleles.len() == 1 && !filtering_candidates_stringent.is_empty())
                || (!filtering_candidates.is_empty() && params.filter_lone_alleles);
            if !remove { break; }
            assert!(!filtering_candidates.is_empty(), "The thresholds for stringent allele filtering should always be higher than for the relaxed one");
            let candidate_to_disable = active_alleles[filtering_candidates[0]];
            for h in 0..n_haps {
                if active[h] && occurs(h, candidate_to_disable) {
                    disabled[h] = true;
                    active[h] = false;
                }
            }
        }
    }

    // readLikelihoods.removeAllelesToSubset(eventualAlleles): a HashSet copied into a HashMap, marginalized in the
    // iteration order of that map
    let kept: Vec<usize> = (0..n_haps).filter(|&h| !disabled[h]).collect();
    let kept_hashes: Vec<i32> = kept.iter().map(|&h| hap_hashes[h]).collect();
    let order: Vec<usize> = java_hashmap_order(&kept_hashes).into_iter().map(|k| kept[k]).collect();
    read_likelihoods.subset_alleles(&order)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hmer_change() {
        assert!(equal_up_to_hmer_change(b"ACGGGT", b"ACGGT"));
        assert!(equal_up_to_hmer_change(b"ACGT", b"ACGT"));
        assert!(!equal_up_to_hmer_change(b"ACGGGTT", b"ACGGT"));
        assert!(!equal_up_to_hmer_change(b"ACGT", b"ACCT"));
        assert!(!equal_up_to_hmer_change(b"ACGT", b"ACG"));
        // the Integer identity comparison of the Java code: equal hmers longer than 127 count as one difference
        let long = vec![b'A'; 128];
        assert!(equal_up_to_hmer_change(&long, &long));
        let (mut a, mut b) = (long.clone(), long.clone());
        a.extend_from_slice(b"CC");
        b.extend_from_slice(b"C");
        assert!(!equal_up_to_hmer_change(&a, &b));
    }

    #[test]
    fn bad_alleles_weakest_first_then_strand_biased() {
        // RPL = -10 * log odds: above -30 is weak; ties keep the later allele first
        assert_eq!(identify_bad_alleles(&[-100, -5, -5, -40], &[0.5, 0.5, 0.5, 4.0], 30.0, 3.0), vec![2, 1, 3]);
        assert_eq!(identify_bad_alleles(&[-100, -5], &[0.5, 0.5], 1.0, i32::MAX as f64), Vec::<usize>::new());
        assert_eq!(identify_bad_alleles(&[0, -5], &[0.5, 0.5], 1.0, i32::MAX as f64), vec![0]);
    }

    #[test]
    fn hash_set_copy_is_sized_for_the_collection() {
        // 12 elements: (int) (12 / .75f) + 1 = 17 -> 32 buckets; hash 16 stays behind hash 1
        let mut hashes = vec![16, 1];
        hashes.extend(100..110);
        let order = hash_set_copy_order(&hashes);
        assert!(order.iter().position(|&i| i == 1).unwrap() < order.iter().position(|&i| i == 0).unwrap());
    }
}
