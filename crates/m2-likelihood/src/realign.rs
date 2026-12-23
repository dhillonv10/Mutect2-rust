//! `AssemblyBasedCallerUtils.realignReadsToTheirBestHaplotype` and `Mutect2Engine.splitReadsBySample`.

use crate::allele_likelihoods::AlleleLikelihoods;
use m2_core::alignment::{self, SwAlignment};
use m2_core::haplotype::Haplotype;
use m2_core::types::{Loc, Read};
use m2_math::sw::{SWOverhangStrategy, SWParameters, SmithWatermanAligner};

/// `AssemblyBasedCallerUtils.HAPLOTYPE_ALIGNMENT_TIEBREAKING_PRIORITY`: prefer the reference haplotype, then
/// haplotypes with fewer cigar elements.
pub fn haplotype_alignment_tiebreaking_priority(h: &Haplotype) -> f64 {
    let reference_term = if h.is_ref { 1 } else { 0 };
    let cigar_term = match &h.cigar {
        None => 0,
        Some(c) => 1 - c.len() as i32,
    };
    (reference_term + cigar_term) as f64
}

/// `AssemblyBasedCallerUtils.splitReadsBySample`: reads per sample index (`Read::sample`), preserving the
/// input order within each sample.
pub fn split_reads_by_sample(reads: Vec<Read>, n_samples: usize) -> Vec<Vec<Read>> {
    let mut out: Vec<Vec<Read>> = (0..n_samples).map(|_| Vec::new()).collect();
    for read in reads {
        let s = read.sample as usize;
        assert!(s < n_samples, "read {} has sample index {} but there are only {} samples", read.name, s, n_samples);
        out[s].push(read);
    }
    out
}

/// `AssemblyBasedCallerUtils.realignReadsToTheirBestHaplotype` followed by
/// `readLikelihoods.changeEvidence(readRealignments)`: every read is replaced, in place, by its realignment
/// (`AlignmentUtils.createReadAlignedToRef`) to its best haplotype, ties broken with
/// [`haplotype_alignment_tiebreaking_priority`]. The Smith-Waterman uses `SWOverhangStrategy.SOFTCLIP`.
///
/// Returns the best-allele index of every read, by sample, for callers that want it (e.g. a bamout `HC` tag).
pub fn realign_reads_to_their_best_haplotype(
    read_likelihoods: &mut AlleleLikelihoods<Read, Haplotype>,
    ref_hap_index: usize,
    padded_reference_loc: Loc,
    aligner: &mut SmithWatermanAligner,
    read_to_haplotype_sw_parameters: &SWParameters,
) -> Vec<Vec<usize>> {
    let best_alleles = read_likelihoods.best_alleles_breaking_ties_with(haplotype_alignment_tiebreaking_priority);
    let mut best_by_sample: Vec<Vec<usize>> = (0..read_likelihoods.number_of_samples()).map(|s| Vec::with_capacity(read_likelihoods.sample_evidence_count(s))).collect();
    for best in &best_alleles {
        let Some(best_index) = best.allele_index else { continue };
        best_by_sample[best.sample_index].push(best_index);
        let realigned = {
            let original_read = &read_likelihoods.sample_evidence(best.sample_index)[best.evidence_index];
            let alleles = read_likelihoods.alleles();
            alignment::create_read_aligned_to_ref(
                original_read,
                &alleles[best_index],
                &alleles[ref_hap_index],
                padded_reference_loc.start,
                best.is_informative(),
                |hap, read| {
                    let a = aligner.align(hap, read, read_to_haplotype_sw_parameters, SWOverhangStrategy::SoftClip);
                    SwAlignment { alignment_offset: a.alignment_offset, cigar: a.cigar }
                },
            )
        };
        *read_likelihoods.evidence_mut(best.sample_index, best.evidence_index) = realigned;
    }
    best_by_sample
}
