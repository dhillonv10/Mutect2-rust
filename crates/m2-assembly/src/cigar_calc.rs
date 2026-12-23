//! `CigarUtils.calculateCigar` (+ `isSWFailure`), GATK 4.6.1.0.

use m2_core::alignment::{left_align_indels, trim_cigar_by_bases};
use m2_core::types::{Cigar, CigarElement, CigarOp};
use m2_math::sw::{SWOverhangStrategy, SWParameters, SmithWatermanAligner};

/// `CigarUtils.SW_PAD`
pub const SW_PAD: &[u8] = b"NNNNNNNNNN";

/// Scratch buffers for the padded sequences.
#[derive(Default)]
pub struct CigarCalcScratch { padded_ref: Vec<u8>, padded_alt: Vec<u8> }

/// `CigarUtils.calculateCigar(refSeq, altSeq, aligner, haplotypeToReferenceSWParameters, strategy)`:
/// the cigar of `alt_seq` against `ref_seq`, left aligned; `None` if the Smith-Waterman alignment failed
/// (does not start at the first base or contains soft clips).
pub fn calculate_cigar(ref_seq: &[u8], alt_seq: &[u8], aligner: &mut SmithWatermanAligner, params: &SWParameters, strategy: SWOverhangStrategy, scratch: &mut CigarCalcScratch) -> Option<Cigar> {
    if alt_seq.is_empty() {
        // horrible edge case from the unit tests, where this path has no bases
        return Some(vec![CigarElement::new(ref_seq.len() as u32, CigarOp::D)]);
    }
    // Note: this is a performance optimization. If two strings are equal (a O(n) check) then it's trivial to get
    // the cigar for them. Furthermore, if their lengths are equal and their element-by-element comparison yields
    // two or fewer mismatches it's also a trivial M-only CIGAR ... (only the exact-equality shortcut exists in 4.6.1.0)
    if ref_seq == alt_seq {
        return Some(vec![CigarElement::new(ref_seq.len() as u32, CigarOp::M)]);
    }
    scratch.padded_ref.clear();
    scratch.padded_ref.extend_from_slice(SW_PAD); scratch.padded_ref.extend_from_slice(ref_seq); scratch.padded_ref.extend_from_slice(SW_PAD);
    scratch.padded_alt.clear();
    scratch.padded_alt.extend_from_slice(SW_PAD); scratch.padded_alt.extend_from_slice(alt_seq); scratch.padded_alt.extend_from_slice(SW_PAD);
    let alignment = aligner.align(&scratch.padded_ref, &scratch.padded_alt, params, strategy);
    // isSWFailure
    if alignment.alignment_offset > 0 { return None; }
    if alignment.cigar.iter().any(|ce| ce.op == CigarOp::S) { return None; }

    // cut off the padding bases
    let base_start = SW_PAD.len() as i32;
    let base_end = scratch.padded_alt.len() as i32 - SW_PAD.len() as i32 - 1; // -1 because it's inclusive
    let trimmed = trim_cigar_by_bases(&alignment.cigar, base_start, base_end);
    let mut non_standard = trimmed.cigar;
    // leading deletion removed by cigar trimming shift the alignment start to the right
    let trimmed_leading_deletions = trimmed.leading_deletion_bases_removed;
    // trailing deletions should be kept in order to left-align
    let trimmed_trailing_deletions = trimmed.trailing_deletion_bases_removed;
    if trimmed_trailing_deletions > 0 { non_standard.push(CigarElement::new(trimmed_trailing_deletions as u32, CigarOp::D)); }

    let left_alignment_result = left_align_indels(&non_standard, ref_seq, alt_seq, trimmed_leading_deletions);
    // we must account for possible leading deletions removed when trimming the padding and when left-aligning
    // trailing deletions removed when trimming have already been restored for left-alignment, but left-alingment may have removed them again.
    let total_leading_deletions_removed = trimmed_leading_deletions + left_alignment_result.leading_deletion_bases_removed;
    let total_trailing_deletions_removed = left_alignment_result.trailing_deletion_bases_removed;
    if total_leading_deletions_removed == 0 && total_trailing_deletions_removed == 0 {
        Some(left_alignment_result.cigar)
    } else {
        let mut result = Vec::with_capacity(left_alignment_result.cigar.len() + 2);
        if total_leading_deletions_removed > 0 { result.push(CigarElement::new(total_leading_deletions_removed as u32, CigarOp::D)); }
        result.extend_from_slice(&left_alignment_result.cigar);
        if total_trailing_deletions_removed > 0 { result.push(CigarElement::new(total_trailing_deletions_removed as u32, CigarOp::D)); }
        Some(result)
    }
}
