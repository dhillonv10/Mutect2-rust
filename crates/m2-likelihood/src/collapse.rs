//! [engine-b] `LongHomopolymerHaplotypeCollapsingEngine` (GATK 4.6.1.0), the part Mutect2 reaches:
//! `--flow-assembly-collapse-hmer-size N` (flow mode: N = the largest `mc` of the read groups).
//!
//! In 4.6.1.0 the engine is created by `AssemblyBasedCallerUtils.assembleReads` when the reference haplotype of
//! the (untrimmed) assembly region has a run of more than N identical bases, is NOT used by the assembler, and
//! `Mutect2Engine.callRegion` then "uncollapses" the haplotypes after the read likelihoods are computed: every
//! non-reference haplotype is aligned to the reference of its span, deletions that sit on a long reference
//! homopolymer are filled back in, haplotypes that became identical are merged (`identicalBySequence` +
//! `AlleleLikelihoods.marginalize`).

use crate::allele_likelihoods::AlleleLikelihoods;
use m2_core::haplotype::Haplotype;
use m2_core::types::{CigarOp, Loc};
use m2_math::sw::{self, SWOverhangStrategy, SWParameters};

/// `LongHomopolymerHaplotypeCollapsingEngine.needsCollapsing(bases, hmerSizeThreshold, logger)`
pub fn needs_collapsing(bases: &[u8], hmer_size_threshold: i32) -> bool {
    let mut last_base = 0u8;
    let mut base_same_count = 0i32;
    for &base in bases {
        if base == last_base {
            base_same_count += 1;
            if base_same_count >= hmer_size_threshold { return true; }
        } else {
            last_base = base;
            base_same_count = 0;
        }
    }
    false
}

/// htsjdk `SequenceUtil.reverseComplement(byte[])`
fn reverse_complement(bases: &mut [u8]) {
    bases.reverse();
    for b in bases.iter_mut() {
        *b = match *b { b'a' => b't', b'c' => b'g', b'g' => b'c', b't' => b'a', b'A' => b'T', b'C' => b'G', b'G' => b'C', b'T' => b'A', o => o };
    }
}

struct UncollapseResult {
    bases: Vec<u8>,
    offset: i32,
    collapsed: bool,
}

/// `LongHomopolymerHaplotypeCollapsingEngine`
pub struct CollapsingEngine<'a> {
    pub hmer_size_threshold: i32,
    pub partial_mode: bool,
    /// `fullReferenceWithPadding` of the assembly
    pub full_ref: &'a [u8],
    /// `paddedReferenceLoc` of the assembly
    pub ref_loc: Loc,
    /// `getHaplotypeToReferenceSWParameters()`
    pub sw_parameters: &'a SWParameters,
}

impl CollapsingEngine<'_> {
    /// `uncollapsedPartialRef(ucLoc)`
    fn uncollapsed_partial_ref(&self, uc_loc: Loc) -> &[u8] {
        let uc_ofs = (uc_loc.start - self.ref_loc.start) as usize;
        let size = (uc_loc.end - uc_loc.start + 1) as usize;
        &self.full_ref[uc_ofs..uc_ofs + size]
    }

    /// `sameBase(bases, ofs, base, length)` (an out-of-range offset is Java's caught `ArrayIndexOutOfBoundsException`)
    fn same_base(bases: &[u8], ofs: i64, base: u8, length: i64) -> bool {
        if ofs + length > bases.len() as i64 { return false; }
        if length != 0 && ofs < 0 { return false; }
        (0..length).all(|k| bases[(ofs + k) as usize] == base)
    }

    /// `onHomoPolymer(bases, ofs, base, length)`
    fn on_homo_polymer(&self, bases: &[u8], ofs: i64, base: u8, length: i64) -> bool {
        (0..self.hmer_size_threshold as i64).any(|tick| Self::same_base(bases, ofs + tick, base, length))
    }

    /// `uncollapseByRef(bases, ref, rev)`
    fn uncollapse_by_ref(&self, bases_arg: &[u8], ref_arg: &[u8], rev: bool) -> UncollapseResult {
        let mut bases = bases_arg.to_vec();
        let mut reference = ref_arg.to_vec();
        if rev {
            reverse_complement(&mut bases);
            reverse_complement(&mut reference);
        }
        let t = self.hmer_size_threshold as usize;
        let alignment = sw::align(&reference, &bases, self.sw_parameters, SWOverhangStrategy::Indel);
        let mut result_length = bases.len();
        for c in &alignment.cigar {
            if c.op == CigarOp::D { result_length += c.len as usize; }
        }
        let mut result = vec![0u8; result_length];
        let mut bases_ofs = alignment.alignment_offset as usize;
        let mut ref_ofs = 0usize;
        let mut result_ofs = 0usize;
        let mut collapsed = false;
        for c in &alignment.cigar {
            let len = c.len as usize;
            if c.op != CigarOp::D {
                if c.op.consumes_read() {
                    result[result_ofs..result_ofs + len].copy_from_slice(&bases[bases_ofs..bases_ofs + len]);
                    bases_ofs += len;
                    result_ofs += len;
                }
            } else {
                // check if we are on a long homopolymer of the haplotype, either forward or backward
                let fwd_slice = &bases[bases_ofs..(bases_ofs + t).min(bases.len())];
                let bck_slice = &bases[bases_ofs.saturating_sub(t)..bases_ofs];
                if needs_collapsing(fwd_slice, self.hmer_size_threshold - 1) || needs_collapsing(bck_slice, self.hmer_size_threshold - 1) {
                    if self.on_homo_polymer(&reference, ref_ofs as i64 - t as i64, reference[ref_ofs], t as i64) {
                        // fill with the base of the reference homopolymer that ends at the deletion
                        let base = reference[ref_ofs];
                        for size in 0..len {
                            if self.partial_mode && reference[ref_ofs + size] != base { break; }
                            result[result_ofs] = base;
                            result_ofs += 1;
                        }
                        collapsed = true;
                    } else if self.on_homo_polymer(&reference, (ref_ofs + len) as i64, reference[ref_ofs + len - 1], t as i64) {
                        // fill with the base of the reference homopolymer that starts after the deletion
                        let base = reference[ref_ofs + len - 1];
                        for size in 0..len {
                            if self.partial_mode && reference[ref_ofs + len - 1 - size] != base { break; }
                            result[result_ofs] = base;
                            result_ofs += 1;
                        }
                        collapsed = true;
                    }
                }
            }
            if c.op.consumes_ref() { ref_ofs += len; }
        }
        result.truncate(result_ofs);
        if rev { reverse_complement(&mut result); }
        UncollapseResult { bases: result, offset: alignment.alignment_offset, collapsed }
    }

    /// `uncollapseSingleHaplotype(h, limitToHmerSizeThreshold = false, refMap)` for a non-reference haplotype
    fn uncollapse_single_haplotype(&self, h: &Haplotype) -> Haplotype {
        let loc = h.genome_location.expect("haplotype has no genome location");
        let reference = self.uncollapsed_partial_ref(loc);
        let result_fwd = self.uncollapse_by_ref(&h.bases, reference, false);
        let result_rev = self.uncollapse_by_ref(&h.bases, reference, true);
        let result = if result_rev.bases.len() > result_fwd.bases.len() { result_rev } else { result_fwd };
        let mut aligned = Haplotype::new(&result.bases, false);
        aligned.score = h.score;
        aligned.genome_location = h.genome_location;
        aligned.event_map = h.event_map.clone();
        aligned.alignment_start_hap_wrt_ref = result.offset;
        aligned.is_collapsed = result.collapsed;
        aligned
    }

    /// `uncollapseHmersInHaplotypes(haplotypes, limitToHmerSizeThreshold = false, refBasesArg = null)`.
    /// Like Java this also numbers the haplotypes (`setUniquenessValue(index)`), the reference haplotype included.
    pub fn uncollapse_hmers_in_haplotypes(&self, haplotypes: &[Haplotype]) -> Vec<Haplotype> {
        let reference = haplotypes.iter().find(|h| h.is_ref);
        let mut result: Vec<Haplotype> = Vec::with_capacity(haplotypes.len());
        for h in haplotypes {
            let mut aligned = if h.is_ref { h.clone() } else { self.uncollapse_single_haplotype(h) };
            aligned.uniqueness_value = result.len() as i32;
            result.push(aligned);
        }
        // if we had a reference, generate cigar against it
        if let Some(reference) = reference {
            for h in result.iter_mut().filter(|h| !h.is_ref) {
                let alignment = sw::align(&reference.bases, &h.bases, self.sw_parameters, SWOverhangStrategy::Indel);
                h.set_cigar(&alignment.cigar);
                h.alignment_start_hap_wrt_ref = alignment.alignment_offset + reference.alignment_start_hap_wrt_ref;
            }
        }
        result
    }
}

/// `LongHomopolymerHaplotypeCollapsingEngine.identicalBySequence(haplotypes)`: groups of haplotypes with the same
/// bases as `(key index, member indices)`, in the iteration order of the Java `LinkedHashMap` (first occurrence
/// of the sequence; the group of the reference haplotype is keyed by the reference haplotype and moves to the
/// end when the reference is not its first member).
pub fn identical_by_sequence(haplotypes: &[Haplotype]) -> Vec<(usize, Vec<usize>)> {
    let mut groups: Vec<(usize, Vec<usize>)> = Vec::new();
    for (i, h) in haplotypes.iter().enumerate() {
        match groups.iter_mut().find(|g| haplotypes[g.0].bases == h.bases) {
            Some(g) => g.1.push(i),
            None => groups.push((i, vec![i])),
        }
    }
    let ref_index = haplotypes.iter().position(|h| h.is_ref).expect("Reference haplotype missing from the list of alleles");
    if !groups.iter().any(|g| g.0 == ref_index) {
        let k = groups.iter().position(|g| g.1.contains(&ref_index)).expect("the reference haplotype is in a group");
        let (_, members) = groups.remove(k);
        groups.push((ref_index, members));
    }
    groups
}

/// The uncollapsing step of `Mutect2Engine.callRegion`:
/// ```text
/// haplotypes = haplotypeCollapsing.uncollapseHmersInHaplotypes(haplotypes, false, null);
/// identicalHaplotypesMap = LongHomopolymerHaplotypeCollapsingEngine.identicalBySequence(haplotypes);
/// readLikelihoods.changeAlleles(haplotypes);
/// uncollapsedReadLikelihoods = readLikelihoods.marginalize(identicalHaplotypesMap);
/// ```
pub fn uncollapse_likelihoods<E: Clone>(engine: &CollapsingEngine, mut read_likelihoods: AlleleLikelihoods<E, Haplotype>) -> AlleleLikelihoods<E, Haplotype> {
    let haplotypes = engine.uncollapse_hmers_in_haplotypes(read_likelihoods.alleles());
    let map = identical_by_sequence(&haplotypes);
    let new_to_old: Vec<(Haplotype, Vec<usize>)> = map.into_iter().map(|(key, members)| (haplotypes[key].clone(), members)).collect();
    read_likelihoods.change_alleles(haplotypes);
    read_likelihoods.marginalize(new_to_old)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn needs_collapsing_counts_repeats_after_the_first_base() {
        // a run of threshold + 1 identical bases
        assert!(!needs_collapsing(b"ACGTAAAACGT", 4));
        assert!(needs_collapsing(b"ACGTAAAAACGT", 4));
        assert!(!needs_collapsing(b"", 1));
    }

    #[test]
    fn identical_by_sequence_keeps_first_seen_order_and_keys_the_reference_group_by_the_reference() {
        let h = |b: &[u8], r: bool, u: i32| { let mut h = Haplotype::new(b, r); h.uniqueness_value = u; h };
        let haps = vec![h(b"ACGT", false, 0), h(b"AAGT", false, 1), h(b"ACGT", true, 2), h(b"AAGT", false, 3), h(b"ATGT", false, 4)];
        // the reference shares its bases with haplotype 0: its group moves to the end, keyed by the reference
        assert_eq!(identical_by_sequence(&haps), vec![(1, vec![1, 3]), (4, vec![4]), (2, vec![0, 2])]);
        let haps = vec![h(b"ACGT", true, 0), h(b"AAGT", false, 1), h(b"ACGT", false, 2)];
        assert_eq!(identical_by_sequence(&haps), vec![(0, vec![0, 2]), (1, vec![1])]);
    }

    #[test]
    fn reverse_complement_matches_htsjdk() {
        let mut b = b"ACGTNacgt".to_vec();
        reverse_complement(&mut b);
        assert_eq!(b, b"acgtNACGT");
    }
}
