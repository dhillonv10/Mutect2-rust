//! `utils/genotyper/AlleleLikelihoods.java` (+ `LikelihoodMatrix`, `SampleList` / `AlleleList` index semantics).
//!
//! A per-sample (alleles x evidence) matrix of `f64` likelihoods. Samples are identified by their index only
//! (the caller owns the sample names); alleles and evidence are stored by value.
//!
//! Evidence order inside a sample is significant downstream (annotations iterate in this order) and follows the
//! Java implementation exactly: construction order, order-preserving removals, and for [`AlleleLikelihoods::group_evidence`]
//! the iteration order of the `HashMap` that `Collectors.groupingBy` builds.

use crate::fragment::Fragment;
use crate::java_hash::{JavaHashKey, java_grouping_by_order_by, java_string_compare, java_string_hash};
use m2_core::haplotype::Haplotype;
use m2_core::types::Read;
use m2_math::mathutils;

/// `AlleleLikelihoods.LOG_10_INFORMATIVE_THRESHOLD`
pub const LOG_10_INFORMATIVE_THRESHOLD: f64 = 0.2;
/// `AlleleLikelihoods.NATURAL_LOG_INFORMATIVE_THRESHOLD` = `MathUtils.log10ToLog(0.2)`
pub const NATURAL_LOG_INFORMATIVE_THRESHOLD: f64 = LOG_10_INFORMATIVE_THRESHOLD * mathutils::LOG_10;

/// The one property of htsjdk `Allele` the container needs.
pub trait Allele {
    fn is_reference(&self) -> bool;
}

impl Allele for Haplotype {
    fn is_reference(&self) -> bool { self.is_ref }
}

/// `Math.max(double, double)` (NaN-propagating, `+0.0 > -0.0`).
#[inline]
fn java_max(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else if a > b {
        a
    } else if b > a {
        b
    } else if a == 0.0 && a.is_sign_negative() {
        b
    } else {
        a
    }
}

/// `AlleleLikelihoods.BestAllele`: the best (and second best) allele of one unit of evidence.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BestAllele {
    pub sample_index: usize,
    /// index of the evidence in its sample (`sample_evidence(sample_index)[evidence_index]`)
    pub evidence_index: usize,
    /// index of the best allele; `None` where Java has `allele == null`
    pub allele_index: Option<usize>,
    pub second_best_allele_index: Option<usize>,
    pub likelihood: f64,
    pub second_best_likelihood: f64,
    /// `likelihood - secondBestLikelihood`, 0 when they are equal
    pub confidence: f64,
}

impl BestAllele {
    fn new(sample_index: usize, evidence_index: usize, best: Option<usize>, likelihood: f64, second: Option<usize>, second_best_likelihood: f64) -> Self {
        BestAllele {
            sample_index,
            evidence_index,
            allele_index: best,
            second_best_allele_index: second,
            likelihood,
            second_best_likelihood,
            confidence: if likelihood == second_best_likelihood { 0.0 } else { likelihood - second_best_likelihood },
        }
    }

    /// `BestAllele.isInformative()`: `confidence > LOG_10_INFORMATIVE_THRESHOLD`.
    /// (Java compares against the log10 threshold even when the likelihoods are natural logs.)
    #[inline]
    pub fn is_informative(&self) -> bool { self.confidence > LOG_10_INFORMATIVE_THRESHOLD }
}

/// Read-only view of one sample (`LikelihoodMatrix`).
pub struct SampleMatrix<'a, E, A> {
    alleles: &'a [A],
    evidence: &'a [E],
    values: &'a [f64],
}

impl<'a, E, A> Clone for SampleMatrix<'a, E, A> {
    fn clone(&self) -> Self { *self }
}
impl<'a, E, A> Copy for SampleMatrix<'a, E, A> {}

impl<'a, E, A> SampleMatrix<'a, E, A> {
    #[inline] pub fn evidence(&self) -> &'a [E] { self.evidence }
    #[inline] pub fn alleles(&self) -> &'a [A] { self.alleles }
    #[inline] pub fn number_of_alleles(&self) -> usize { self.alleles.len() }
    #[inline] pub fn evidence_count(&self) -> usize { self.evidence.len() }
    #[inline] pub fn get_allele(&self, allele_index: usize) -> &'a A { &self.alleles[allele_index] }
    #[inline] pub fn get_evidence(&self, evidence_index: usize) -> &'a E { &self.evidence[evidence_index] }
    /// `LikelihoodMatrix.get(alleleIndex, evidenceIndex)`
    #[inline]
    pub fn get(&self, allele_index: usize, evidence_index: usize) -> f64 {
        debug_assert!(allele_index < self.alleles.len() && evidence_index < self.evidence.len());
        self.values[allele_index * self.evidence.len() + evidence_index]
    }
    /// The likelihoods of all evidence for one allele (the row `copyAlleleLikelihoods` copies).
    #[inline]
    pub fn allele_likelihoods(&self, allele_index: usize) -> &'a [f64] {
        let n = self.evidence.len();
        &self.values[allele_index * n..(allele_index + 1) * n]
    }
    /// `LikelihoodMatrix.copyAlleleLikelihoods(alleleIndex, dest, offset)`
    pub fn copy_allele_likelihoods(&self, allele_index: usize, dest: &mut [f64], offset: usize) {
        let row = self.allele_likelihoods(allele_index);
        dest[offset..offset + row.len()].copy_from_slice(row);
    }
    /// The likelihoods of one unit of evidence for all alleles, in allele order.
    pub fn evidence_likelihoods(&self, evidence_index: usize) -> impl Iterator<Item = f64> + 'a {
        let n = self.evidence.len();
        let values = self.values;
        (0..self.alleles.len()).map(move |a| values[a * n + evidence_index])
    }
    /// `indexOfAllele`
    pub fn index_of_allele(&self, allele: &A) -> Option<usize> where A: PartialEq {
        self.alleles.iter().position(|a| a == allele)
    }
}

/// Mutable view of one sample's values (`LikelihoodMatrix.set`).
pub struct SampleMatrixMut<'a, E, A> {
    alleles: &'a [A],
    evidence: &'a [E],
    values: &'a mut [f64],
}

impl<'a, E, A> SampleMatrixMut<'a, E, A> {
    #[inline] pub fn evidence(&self) -> &[E] { self.evidence }
    #[inline] pub fn alleles(&self) -> &[A] { self.alleles }
    #[inline] pub fn number_of_alleles(&self) -> usize { self.alleles.len() }
    #[inline] pub fn evidence_count(&self) -> usize { self.evidence.len() }
    #[inline]
    pub fn get(&self, allele_index: usize, evidence_index: usize) -> f64 { self.values[allele_index * self.evidence.len() + evidence_index] }
    #[inline]
    pub fn set(&mut self, allele_index: usize, evidence_index: usize, value: f64) {
        assert!(allele_index < self.alleles.len() && evidence_index < self.evidence.len(), "index out of range");
        self.values[allele_index * self.evidence.len() + evidence_index] = value;
    }
    /// Mutable row of one allele.
    #[inline]
    pub fn allele_likelihoods_mut(&mut self, allele_index: usize) -> &mut [f64] {
        let n = self.evidence.len();
        &mut self.values[allele_index * n..(allele_index + 1) * n]
    }
    /// All values, allele-major (`[allele * evidence_count + evidence]`).
    #[inline]
    pub fn values_mut(&mut self) -> &mut [f64] { self.values }
}

/// `AlleleLikelihoods<EVIDENCE, A>`.
#[derive(Clone, Debug)]
pub struct AlleleLikelihoods<E, A> {
    alleles: Vec<A>,
    reference_allele_index: Option<usize>,
    /// evidence by sample index
    evidence: Vec<Vec<E>>,
    /// evidence removed by `filter_poorly_modeled_evidence`, by sample index
    filtered_evidence: Vec<Vec<E>>,
    /// by sample index, allele-major: `values[s][a * evidence[s].len() + e]`
    values: Vec<Vec<f64>>,
    is_natural_log: bool,
}

impl<E, A: Allele> AlleleLikelihoods<E, A> {
    /// `new AlleleLikelihoods(samples, alleles, evidenceBySample)`: all likelihoods start at 0.
    /// `evidence_by_sample.len()` is the number of samples.
    pub fn new(alleles: Vec<A>, evidence_by_sample: Vec<Vec<E>>) -> Self {
        let n_alleles = alleles.len();
        let values = evidence_by_sample.iter().map(|e| vec![0.0; n_alleles * e.len()]).collect();
        let filtered_evidence = evidence_by_sample.iter().map(|_| Vec::new()).collect();
        AlleleLikelihoods { reference_allele_index: find_reference_allele(&alleles), alleles, evidence: evidence_by_sample, filtered_evidence, values, is_natural_log: false }
    }

    /// `AlleleLikelihoods.createAlleleLikelihoods(alleles, samples, evidenceBySampleIndex, filteredEvidenceBySampleIndex, values)`.
    /// `values[s]` is allele-major with stride `evidence[s].len()`; `filtered_evidence = None` means empty lists.
    pub fn from_parts(alleles: Vec<A>, evidence_by_sample: Vec<Vec<E>>, filtered_evidence: Option<Vec<Vec<E>>>, values: Vec<Vec<f64>>, is_natural_log: bool) -> Self {
        assert_eq!(evidence_by_sample.len(), values.len());
        for (e, v) in evidence_by_sample.iter().zip(&values) {
            assert_eq!(v.len(), e.len() * alleles.len(), "values do not match the alleles x evidence dimensions");
        }
        let filtered_evidence = filtered_evidence.unwrap_or_else(|| evidence_by_sample.iter().map(|_| Vec::new()).collect());
        assert_eq!(filtered_evidence.len(), evidence_by_sample.len());
        AlleleLikelihoods { reference_allele_index: find_reference_allele(&alleles), alleles, evidence: evidence_by_sample, filtered_evidence, values, is_natural_log }
    }

    /// Decomposes into `(alleles, evidence by sample, filtered evidence by sample, values by sample, is_natural_log)`;
    /// the inverse of [`AlleleLikelihoods::from_parts`].
    pub fn into_parts(self) -> (Vec<A>, Vec<Vec<E>>, Vec<Vec<E>>, Vec<Vec<f64>>, bool) {
        (self.alleles, self.evidence, self.filtered_evidence, self.values, self.is_natural_log)
    }

    /// `changeAlleles(newAlleles)`: replace the allele list (same length) keeping the values.
    /// (Like Java, the cached reference allele index is NOT recomputed.)
    pub fn change_alleles(&mut self, new_alleles: Vec<A>) {
        assert_eq!(new_alleles.len(), self.alleles.len());
        self.alleles = new_alleles;
    }

    /// `marginalize(Map<B, List<A>> newToOldAlleleMap)`: likelihood of a new allele = max over its old alleles
    /// (`-inf` for an empty list).
    ///
    /// The new allele order is the order of `new_to_old` (Java: the iteration order of the map's `keySet()`,
    /// so pass the entries in the order the Java map would iterate: insertion order for a `LinkedHashMap`).
    /// Old alleles are given by index. Evidence and filtered evidence are copied.
    pub fn marginalize<B: Allele>(&self, new_to_old: Vec<(B, Vec<usize>)>) -> AlleleLikelihoods<E, B> where E: Clone {
        let old_allele_count = self.alleles.len();
        let new_allele_count = new_to_old.len();
        let mut new_alleles = Vec::with_capacity(new_allele_count);
        let mut sets: Vec<Vec<usize>> = Vec::with_capacity(new_allele_count);
        for (b, mut olds) in new_to_old {
            for &o in &olds {
                assert!(o < old_allele_count, "missing old allele {o} in likelihood collection");
            }
            // BitSet semantics: ascending, distinct
            olds.sort_unstable();
            olds.dedup();
            new_alleles.push(b);
            sets.push(olds);
        }
        let mut new_values = Vec::with_capacity(self.values.len());
        for s in 0..self.evidence.len() {
            let n = self.evidence[s].len();
            let old = &self.values[s];
            let mut nv = vec![f64::NEG_INFINITY; new_allele_count * n];
            for (new_allele, set) in sets.iter().enumerate() {
                let row = &mut nv[new_allele * n..(new_allele + 1) * n];
                if let Some((&first, rest)) = set.split_first() {
                    row.copy_from_slice(&old[first * n..(first + 1) * n]);
                    for &o in rest {
                        let old_row = &old[o * n..(o + 1) * n];
                        for r in 0..n {
                            row[r] = java_max(row[r], old_row[r]);
                        }
                    }
                }
            }
            new_values.push(nv);
        }
        AlleleLikelihoods {
            reference_allele_index: find_reference_allele(&new_alleles),
            alleles: new_alleles,
            evidence: self.evidence.clone(),
            filtered_evidence: self.filtered_evidence.clone(),
            values: new_values,
            is_natural_log: self.is_natural_log,
        }
    }

    /// `removeAllelesToSubset`: marginalize onto a subset of the present alleles (given by index, in the wanted order).
    pub fn subset_alleles(&self, allele_indices: &[usize]) -> AlleleLikelihoods<E, A> where E: Clone, A: Clone {
        self.marginalize(allele_indices.iter().map(|&i| (self.alleles[i].clone(), vec![i])).collect())
    }

    /// `groupEvidence(groupingFunction, gather)`: groups the evidence of every sample by a key and sums the
    /// likelihoods of the members (`0.0 + m1 + m2 + ...` in member order). Used to turn reads into fragments.
    ///
    /// Order of the new evidence = iteration order of the Java `HashMap` built by `Collectors.groupingBy(key)`
    /// (see [`crate::java_hash::java_grouping_by_order`]); members of a group are in their original evidence order.
    /// `gather` receives the members of one group. The result has no filtered evidence (as in Java).
    pub fn group_evidence<K, N, FK, FG>(&self, grouping_function: FK, gather: FG) -> AlleleLikelihoods<N, A>
    where
        K: JavaHashKey,
        FK: Fn(&E) -> K,
        FG: FnMut(&[&E]) -> N,
        A: Clone,
    {
        self.group_evidence_impl(
            |ev: &[E]| {
                let keys: Vec<K> = ev.iter().map(&grouping_function).collect();
                let hashes: Vec<i32> = keys.iter().map(|k| k.java_hash_code()).collect();
                java_grouping_by_order_by(&hashes, |a, b| keys[a].java_compare_to(&keys[b]))
            },
            gather,
        )
    }

    /// `group_evidence` with the grouping (see [`java_grouping_by_order_by`]) computed by `grouper` for the
    /// evidence of one sample.
    fn group_evidence_impl<N, FO, FG>(&self, grouper: FO, mut gather: FG) -> AlleleLikelihoods<N, A>
    where
        FO: Fn(&[E]) -> (Vec<usize>, Vec<usize>),
        FG: FnMut(&[&E]) -> N,
        A: Clone,
    {
        let allele_count = self.alleles.len();
        let mut new_values = Vec::with_capacity(self.evidence.len());
        let mut new_evidence = Vec::with_capacity(self.evidence.len());
        for s in 0..self.evidence.len() {
            let ev = &self.evidence[s];
            let n_old = ev.len();
            let (order, group_of) = grouper(ev);
            let n_new = order.len();
            let mut groups: Vec<Vec<usize>> = vec![Vec::new(); n_new];
            for i in 0..n_old {
                groups[group_of[i]].push(i);
            }
            let old = &self.values[s];
            let mut nv = vec![0.0f64; allele_count * n_new];
            for a in 0..allele_count {
                let old_row = &old[a * n_old..(a + 1) * n_old];
                let new_row = &mut nv[a * n_new..(a + 1) * n_new];
                for (g, group) in groups.iter().enumerate() {
                    let mut sum = 0.0f64;
                    for &i in group {
                        sum += old_row[i];
                    }
                    new_row[g] = sum;
                }
            }
            let mut ne = Vec::with_capacity(n_new);
            for group in &groups {
                let m: Vec<&E> = group.iter().map(|&i| &ev[i]).collect();
                ne.push(gather(&m));
            }
            new_values.push(nv);
            new_evidence.push(ne);
        }
        AlleleLikelihoods {
            alleles: self.alleles.clone(),
            reference_allele_index: self.reference_allele_index,
            filtered_evidence: new_evidence.iter().map(|_| Vec::new()).collect(),
            evidence: new_evidence,
            values: new_values,
            is_natural_log: self.is_natural_log,
        }
    }
}

impl<A: Allele + Clone> AlleleLikelihoods<Read, A> {
    /// `logReadLikelihoods.groupEvidence(GATKRead::getName, Fragment::createAndAvoidFailure)` as used by
    /// `SomaticGenotypingEngine.callMutations` (default `--independent-mates false`).
    pub fn group_reads_into_fragments(&self) -> AlleleLikelihoods<Fragment, A> {
        self.group_evidence_impl(
            |ev: &[Read]| {
                let hashes: Vec<i32> = ev.iter().map(|r| java_string_hash(&r.name)).collect();
                java_grouping_by_order_by(&hashes, |a, b| java_string_compare(&ev[a].name, &ev[b].name))
            },
            Fragment::create_and_avoid_failure,
        )
    }
}

impl<A: Allele + Clone> AlleleLikelihoods<Read, A> {
    /// `logReadLikelihoods.groupEvidence(read -> read, Fragment::createAndAvoidFailure)` (`--independent-mates`):
    /// every read is its own fragment.
    ///
    /// NOTE: Java iterates a `HashMap<GATKRead, ..>` here, i.e. in the order of `SAMRecord.hashCode()` (which covers
    /// every field and tag of the record and is not reproducible from a [`Read`]). The fragments are created in read
    /// order instead; this only changes the order of floating point summations downstream.
    pub fn group_reads_independently(&self) -> AlleleLikelihoods<Fragment, A> {
        self.group_evidence_impl(
            |ev: &[Read]| ((0..ev.len()).collect(), (0..ev.len()).collect()),
            Fragment::create_and_avoid_failure,
        )
    }
}

fn find_reference_allele<A: Allele>(alleles: &[A]) -> Option<usize> {
    alleles.iter().position(|a| a.is_reference())
}

impl<E, A> AlleleLikelihoods<E, A> {
    #[inline] pub fn number_of_samples(&self) -> usize { self.evidence.len() }
    #[inline] pub fn number_of_alleles(&self) -> usize { self.alleles.len() }
    /// `alleles()` / `asListOfAlleles()`
    #[inline] pub fn alleles(&self) -> &[A] { &self.alleles }
    #[inline] pub fn get_allele(&self, allele_index: usize) -> &A { &self.alleles[allele_index] }
    /// `indexOfAllele(allele)` (`None` = Java -1)
    pub fn index_of_allele(&self, allele: &A) -> Option<usize> where A: PartialEq { self.alleles.iter().position(|a| a == allele) }
    /// `indexOfReference()`: index of the reference allele if there is one.
    #[inline] pub fn index_of_reference(&self) -> Option<usize> { self.reference_allele_index }
    #[inline] pub fn is_natural_log(&self) -> bool { self.is_natural_log }
    /// `sampleEvidence(sampleIndex)`
    #[inline] pub fn sample_evidence(&self, sample_index: usize) -> &[E] { &self.evidence[sample_index] }
    /// `filteredSampleEvidence(sampleIndex)`
    #[inline] pub fn filtered_sample_evidence(&self, sample_index: usize) -> &[E] { &self.filtered_evidence[sample_index] }
    /// `sampleEvidenceCount(sampleIndex)`
    #[inline] pub fn sample_evidence_count(&self, sample_index: usize) -> usize { self.evidence[sample_index].len() }
    /// `evidenceCount()`: over all samples
    pub fn evidence_count(&self) -> usize { self.evidence.iter().map(Vec::len).sum() }

    /// `sampleMatrix(sampleIndex)` (read-only view)
    pub fn sample_matrix(&self, sample_index: usize) -> SampleMatrix<'_, E, A> {
        SampleMatrix { alleles: &self.alleles, evidence: &self.evidence[sample_index], values: &self.values[sample_index] }
    }
    /// `sampleMatrix(sampleIndex)` for writing
    pub fn sample_matrix_mut(&mut self, sample_index: usize) -> SampleMatrixMut<'_, E, A> {
        SampleMatrixMut { alleles: &self.alleles, evidence: &self.evidence[sample_index], values: &mut self.values[sample_index] }
    }
    /// Raw values of one sample, allele-major: `[allele * sample_evidence_count + evidence]`.
    #[inline] pub fn sample_values(&self, sample_index: usize) -> &[f64] { &self.values[sample_index] }
    #[inline]
    pub fn get(&self, sample_index: usize, allele_index: usize, evidence_index: usize) -> f64 {
        self.values[sample_index][allele_index * self.evidence[sample_index].len() + evidence_index]
    }
    #[inline]
    pub fn set(&mut self, sample_index: usize, allele_index: usize, evidence_index: usize, value: f64) {
        let n = self.evidence[sample_index].len();
        assert!(allele_index < self.alleles.len() && evidence_index < n, "index out of range");
        self.values[sample_index][allele_index * n + evidence_index] = value;
    }

    #[inline]
    fn informative_threshold(&self) -> f64 {
        if self.is_natural_log { NATURAL_LOG_INFORMATIVE_THRESHOLD } else { LOG_10_INFORMATIVE_THRESHOLD }
    }

    /// `switchToNaturalLog()`: multiplies every value by ln(10); panics if already natural log (Java throws).
    pub fn switch_to_natural_log(&mut self) {
        assert!(!self.is_natural_log, "Likelihoods have already been switched to natural log");
        for sample_values in &mut self.values {
            for v in sample_values.iter_mut() {
                *v = mathutils::log10_to_log(*v);
            }
        }
        self.is_natural_log = true;
    }

    /// `normalizeLikelihoods(maximumLikelihoodDifferenceCap, symmetricallyNormalizeAllelesToReference)`:
    /// caps, per evidence, every likelihood from below at `best + cap` where best is taken over all alleles
    /// (symmetric) or over the non-reference alleles only. `cap` must be negative; `-inf` disables.
    pub fn normalize_likelihoods(&mut self, maximum_likelihood_difference_cap: f64, symmetrically_normalize_alleles_to_reference: bool) {
        assert!(maximum_likelihood_difference_cap < 0.0 && !maximum_likelihood_difference_cap.is_nan(), "the minimum reference likelihood fall must be negative");
        if maximum_likelihood_difference_cap == f64::NEG_INFINITY {
            return;
        }
        let allele_count = self.alleles.len();
        if allele_count <= 1 {
            return;
        }
        for s in 0..self.values.len() {
            let n = self.evidence[s].len();
            for r in 0..n {
                let best = self.search_best_allele(s, r, symmetrically_normalize_alleles_to_reference, None);
                let worst_likelihood_cap = best.likelihood + maximum_likelihood_difference_cap;
                let vals = &mut self.values[s];
                for a in 0..allele_count {
                    let v = &mut vals[a * n + r];
                    if *v < worst_likelihood_cap {
                        *v = worst_likelihood_cap;
                    }
                }
            }
        }
    }

    /// `searchBestAllele(sampleIndex, evidenceIndex, canBeReference, priorities)`
    fn search_best_allele(&self, sample_index: usize, evidence_index: usize, can_be_reference: bool, priorities: Option<&[f64]>) -> BestAllele {
        let allele_count = self.alleles.len();
        if allele_count == 0 || (allele_count == 1 && self.reference_allele_index == Some(0) && !can_be_reference) {
            return BestAllele::new(sample_index, evidence_index, None, f64::NEG_INFINITY, None, f64::NEG_INFINITY);
        }
        let n = self.evidence[sample_index].len();
        let vals = &self.values[sample_index];
        let val = |a: usize| vals[a * n + evidence_index];
        let reference = self.reference_allele_index;

        let mut best_allele_index = if can_be_reference || reference != Some(0) { 0 } else { 1 };
        let mut second_best_index = 0usize;
        let mut best_likelihood = val(best_allele_index);
        let mut second_best_likelihood = f64::NEG_INFINITY;
        for a in best_allele_index + 1..allele_count {
            if !can_be_reference && reference == Some(a) {
                continue;
            }
            let candidate_likelihood = val(a);
            if candidate_likelihood > best_likelihood {
                second_best_index = best_allele_index;
                best_allele_index = a;
                second_best_likelihood = best_likelihood;
                best_likelihood = candidate_likelihood;
            } else if candidate_likelihood > second_best_likelihood {
                second_best_index = a;
                second_best_likelihood = candidate_likelihood;
            }
        }
        if let Some(priorities) = priorities {
            let threshold = self.informative_threshold();
            if best_likelihood - second_best_likelihood < threshold {
                let mut best_priority = priorities[best_allele_index];
                let mut second_best_priority = priorities[second_best_index];
                for a in 0..allele_count {
                    let candidate_likelihood = val(a);
                    if a == best_allele_index || (!can_be_reference && reference == Some(a)) || best_likelihood - candidate_likelihood > threshold {
                        continue;
                    }
                    let candidate_priority = priorities[a];
                    if candidate_priority > best_priority {
                        second_best_index = best_allele_index;
                        best_allele_index = a;
                        second_best_priority = best_priority;
                        best_priority = candidate_priority;
                    } else if candidate_priority > second_best_priority {
                        second_best_index = a;
                        second_best_priority = candidate_priority;
                    }
                }
            }
        }
        best_likelihood = val(best_allele_index);
        second_best_likelihood = if second_best_index != best_allele_index { val(second_best_index) } else { f64::NEG_INFINITY };
        BestAllele::new(sample_index, evidence_index, Some(best_allele_index), best_likelihood, Some(second_best_index), second_best_likelihood)
    }

    /// `bestAllelesBreakingTies(sample, tieBreakingPriority)` for one sample: one entry per evidence, in evidence
    /// order. Among alleles within the informative threshold of the best, the one with the highest priority wins.
    pub fn best_alleles_breaking_ties_for_sample_with<F: Fn(&A) -> f64>(&self, sample_index: usize, tie_breaking_priority: F) -> Vec<BestAllele> {
        let priorities: Vec<f64> = self.alleles.iter().map(tie_breaking_priority).collect();
        (0..self.evidence[sample_index].len()).map(|r| self.search_best_allele(sample_index, r, true, Some(&priorities))).collect()
    }

    /// `bestAllelesBreakingTies(tieBreakingPriority)`: all samples, sample by sample.
    pub fn best_alleles_breaking_ties_with<F: Fn(&A) -> f64>(&self, tie_breaking_priority: F) -> Vec<BestAllele> {
        let priorities: Vec<f64> = self.alleles.iter().map(tie_breaking_priority).collect();
        let mut out = Vec::with_capacity(self.evidence_count());
        for s in 0..self.evidence.len() {
            for r in 0..self.evidence[s].len() {
                out.push(self.search_best_allele(s, r, true, Some(&priorities)));
            }
        }
        out
    }

    /// Best allele of one evidence without tie breaking (`searchBestAllele(s, r, true)`, as used by
    /// `evidenceByBestAlleleMap`).
    pub fn best_allele(&self, sample_index: usize, evidence_index: usize) -> BestAllele {
        self.search_best_allele(sample_index, evidence_index, true, None)
    }

    /// `changeEvidence(Map<EVIDENCE, EVIDENCE>)`: `replacement(sample, index, evidence)` returns the replacement
    /// of an evidence or `None` to keep it. Positions and likelihoods are unchanged.
    pub fn change_evidence<F: FnMut(usize, usize, &E) -> Option<E>>(&mut self, mut replacement: F) {
        for (s, sample_evidence) in self.evidence.iter_mut().enumerate() {
            for (r, e) in sample_evidence.iter_mut().enumerate() {
                if let Some(n) = replacement(s, r, e) {
                    *e = n;
                }
            }
        }
    }

    /// Mutable access to one evidence (e.g. to update a read in place instead of `change_evidence`).
    pub fn evidence_mut(&mut self, sample_index: usize, evidence_index: usize) -> &mut E { &mut self.evidence[sample_index][evidence_index] }

    /// `removeEvidenceByIndex(sampleIndex, evidencesToRemove)`: `indices` must be ascending and distinct.
    /// The remaining evidence keeps its relative order.
    pub fn remove_evidence_by_index(&mut self, sample_index: usize, indices: &[usize]) -> Vec<E> {
        if indices.is_empty() {
            return Vec::new();
        }
        debug_assert!(indices.windows(2).all(|w| w[0] < w[1]));
        let old_count = self.evidence[sample_index].len();
        let new_count = old_count - indices.len();
        let allele_count = self.alleles.len();
        let mut remove = vec![false; old_count];
        for &i in indices {
            remove[i] = true;
        }
        let old_values = std::mem::take(&mut self.values[sample_index]);
        let mut new_values = Vec::with_capacity(allele_count * new_count);
        for a in 0..allele_count {
            let row = &old_values[a * old_count..(a + 1) * old_count];
            new_values.extend(row.iter().zip(&remove).filter(|(_, rm)| !**rm).map(|(v, _)| *v));
        }
        self.values[sample_index] = new_values;
        let old_evidence = std::mem::take(&mut self.evidence[sample_index]);
        let mut kept = Vec::with_capacity(new_count);
        let mut removed = Vec::with_capacity(indices.len());
        for (i, e) in old_evidence.into_iter().enumerate() {
            if remove[i] { removed.push(e) } else { kept.push(e) }
        }
        self.evidence[sample_index] = kept;
        removed
    }

    /// `retainEvidence(predicate)`: drops the evidence (and filtered evidence) for which the predicate is false.
    pub fn retain_evidence<F: FnMut(&E) -> bool>(&mut self, mut predicate: F) {
        for s in 0..self.evidence.len() {
            let remove: Vec<usize> = (0..self.evidence[s].len()).filter(|&i| !predicate(&self.evidence[s][i])).collect();
            self.remove_evidence_by_index(s, &remove);
            self.filtered_evidence[s].retain(|e| predicate(e));
        }
    }

    /// `filterPoorlyModeledEvidence(log10MinTrueLikelihood)`: removes every evidence whose maximum likelihood over
    /// all alleles is below its threshold and appends it to the sample's filtered evidence.
    pub fn filter_poorly_modeled_evidence<F: FnMut(&E) -> f64>(&mut self, mut log10_min_true_likelihood: F) {
        assert!(!self.alleles.is_empty(), "unsupported for read-likelihood collections with no alleles");
        for s in 0..self.evidence.len() {
            let n = self.evidence[s].len();
            let remove: Vec<usize> = (0..n).filter(|&i| self.maximum_likelihood_over_all_alleles(s, i) < log10_min_true_likelihood(&self.evidence[s][i])).collect();
            let removed = self.remove_evidence_by_index(s, &remove);
            self.filtered_evidence[s].extend(removed);
        }
    }

    /// `maximumLikelihoodOverAllAlleles(sampleIndex, evidenceIndex)`
    pub fn maximum_likelihood_over_all_alleles(&self, sample_index: usize, evidence_index: usize) -> f64 {
        let n = self.evidence[sample_index].len();
        let vals = &self.values[sample_index];
        let mut result = f64::NEG_INFINITY;
        for a in 0..self.alleles.len() {
            let v = vals[a * n + evidence_index];
            if v > result {
                result = v;
            }
        }
        result
    }
}

impl<E, A: Allele> AlleleLikelihoods<E, A> {
    /// `bestAllelesBreakingTies(sample)`: ties are broken in favour of the reference allele.
    pub fn best_alleles_breaking_ties_for_sample(&self, sample_index: usize) -> Vec<BestAllele> {
        self.best_alleles_breaking_ties_for_sample_with(sample_index, |a| if a.is_reference() { 1.0 } else { 0.0 })
    }

    /// `bestAllelesBreakingTies()`: all samples; ties are broken in favour of the reference allele.
    pub fn best_alleles_breaking_ties(&self) -> Vec<BestAllele> {
        self.best_alleles_breaking_ties_with(|a| if a.is_reference() { 1.0 } else { 0.0 })
    }
}

// ---- reference-confidence (GVCF) support: `addNonReferenceAllele` -------------------------------------------
impl<E, A: Allele + PartialEq> AlleleLikelihoods<E, A> {
    /// `addNonReferenceAllele(nonRefAllele)`: appends the symbolic `<NON_REF>` allele (the caller passes its
    /// representation of `Allele.NON_REF_ALLELE`) unless it is already present (`addMissingAlleles` with
    /// `-inf`) and fills its likelihoods with `updateNonRefAlleleLikelihoods()`.
    pub fn add_non_reference_allele(&mut self, non_ref_allele: A) {
        if self.alleles.contains(&non_ref_allele) {
            return;
        }
        // addMissingAlleles(singleton(nonRef), NEGATIVE_INFINITY): new allele row at the end
        self.alleles.push(non_ref_allele);
        for s in 0..self.evidence.len() {
            let n = self.evidence[s].len();
            self.values[s].extend(std::iter::repeat_n(f64::NEG_INFINITY, n));
        }
        self.update_non_ref_allele_likelihoods(self.alleles.len() - 1);
    }

    /// `updateNonRefAlleleLikelihoods(alleles)` for the `<NON_REF>` allele at `non_ref_allele_index`: per
    /// evidence the median (commons-math `Median`) of the likelihoods of the concrete alleles that are worse
    /// than the best one; if there is none, the best likelihood (or NaN with at most one concrete allele).
    pub fn update_non_ref_allele_likelihoods(&mut self, non_ref_allele_index: usize) {
        let allele_count = self.alleles.len();
        let non_symbolic_allele_count = allele_count - 1;
        let mut qualified_allele_likelihoods: Vec<f64> = Vec::with_capacity(non_symbolic_allele_count);
        for s in 0..self.evidence.len() {
            let evidence_count = self.evidence[s].len();
            for r in 0..evidence_count {
                let best_likelihood = self.search_best_allele(s, r, true, None).likelihood;
                qualified_allele_likelihoods.clear();
                for i in 0..allele_count {
                    let allele_likelihood = self.values[s][i * evidence_count + r];
                    if i != non_ref_allele_index && allele_likelihood < best_likelihood && !allele_likelihood.is_nan() {
                        qualified_allele_likelihoods.push(allele_likelihood);
                    }
                }
                let non_ref_likelihood = m2_math::mathutils::median_f64(&qualified_allele_likelihoods);
                self.values[s][non_ref_allele_index * evidence_count + r] = if !non_ref_likelihood.is_nan() {
                    non_ref_likelihood
                } else if non_symbolic_allele_count <= 1 {
                    f64::NAN
                } else {
                    best_likelihood
                };
            }
        }
    }
}
