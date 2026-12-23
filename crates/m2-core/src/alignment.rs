//! Port of GATK `utils/read/AlignmentUtils.java` (4.6.1.0) and `utils/IndexRange.java`.
//!
//! Panics where the Java code throws (see `cigar.rs` for the crate-wide convention).

use crate::cigar::{count_ref_bases_and_soft_clips, CigarBuilder, CigarBuilderResult};
use crate::clipping::hard_clip_soft_clipped_bases;
use crate::haplotype::Haplotype;
use crate::read_utils::{get_end, get_start};
use crate::types::{cigar_read_len, cigar_ref_len, cigar_to_string, flag, Cigar, CigarElement, CigarOp, Read};

/// `AlignmentUtils.GAP_CHARACTER`
pub const GAP_CHARACTER: u8 = b'-';
/// `PileupElement.DELETION_BASE`
pub const DELETION_BASE: u8 = b'D';

/// GATK `IndexRange`: half-open `[from, to)`; mutators panic if the range becomes negative-sized or negative.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct IndexRange { from: i32, to: i32 }
impl IndexRange {
    pub fn new(from: i32, to: i32) -> Self { let r = IndexRange { from, to }; r.validate(); r }
    fn validate(&self) {
        assert!(self.from <= self.to, "the range size cannot be negative");
        assert!(self.from >= 0, "the range cannot contain negative indices");
    }
    pub fn shift(&mut self, s: i32) { self.to += s; self.from += s; self.validate(); }
    pub fn shift_left(&mut self, s: i32) { self.shift(-s) }
    pub fn shift_start(&mut self, s: i32) { self.from += s; self.validate(); }
    pub fn shift_start_left(&mut self, s: i32) { self.shift_start(-s) }
    pub fn shift_end(&mut self, s: i32) { self.to += s; self.validate(); }
    pub fn shift_end_left(&mut self, s: i32) { self.shift_end(-s) }
    #[inline] pub fn get_start(&self) -> i32 { self.from }
    #[inline] pub fn get_end(&self) -> i32 { self.to }
    #[inline] pub fn size(&self) -> i32 { self.to - self.from }
}

/// Result of a Smith-Waterman alignment as needed by `create_read_aligned_to_ref`
/// (`SmithWatermanAlignment.getAlignmentOffset()` / `getCigar()`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SwAlignment { pub alignment_offset: i32, pub cigar: Cigar }

/// `AlignmentUtils.createReadAlignedToRef`.
///
/// `aligner(haplotype_bases, read_bases)` must perform the read-to-haplotype Smith-Waterman alignment with
/// `SWOverhangStrategy.SOFTCLIP` and the read-to-haplotype parameters (the aligner lives in another crate).
/// Returns the realigned copy of the read (a plain clone if the SW offset is -1).
/// Deviation: the `HC` attribute (haplotype hash, set when `isInformative`) is not stored because `Read` has no
/// attribute map; callers writing a bamout can obtain it from `Haplotype::java_hash_code`.
pub fn create_read_aligned_to_ref<F>(original_read: &Read, haplotype: &Haplotype, ref_haplotype: &Haplotype, reference_start: i64, _is_informative: bool, mut aligner: F) -> Read
where F: FnMut(&[u8], &[u8]) -> SwAlignment {
    assert!(reference_start >= 1, "reference start much be >= 1 but got {reference_start}");
    assert!(haplotype.cigar.is_some(), "haplotype has no cigar");

    let read_minus_soft_clips = hard_clip_soft_clipped_bases(original_read);
    let soft_clipped_bases = original_read.len() - read_minus_soft_clips.len();

    let sw = aligner(&haplotype.bases, &read_minus_soft_clips.bases);
    if sw.alignment_offset == -1 { return original_read.clone(); }

    let sw_cigar = CigarBuilder::new(true).add_all(&sw.cigar).make();

    let mut copied = original_read.clone();

    let right_padded_haplotype_vs_ref_cigar = haplotype.get_consolidated_padded_cigar(1000);
    let read_start_on_reference_haplotype = read_start_on_reference_haplotype(&right_padded_haplotype_vs_ref_cigar, sw.alignment_offset);
    let read_start_on_reference = reference_start + haplotype.alignment_start_hap_wrt_ref as i64 + read_start_on_reference_haplotype as i64;

    let haplotype_to_ref = trim_cigar_by_bases(&right_padded_haplotype_vs_ref_cigar, sw.alignment_offset, cigar_read_len(&right_padded_haplotype_vs_ref_cigar) as i32 - 1).cigar;
    let read_to_ref_cigar = apply_cigar_to_cigar(&sw_cigar, &haplotype_to_ref);
    let left_aligned = left_align_indels(&read_to_ref_cigar, &ref_haplotype.bases, &read_minus_soft_clips.bases, read_start_on_reference_haplotype);

    // setPosition (also clears the unmapped flag)
    copied.start = read_start_on_reference + left_aligned.leading_deletion_bases_removed as i64;
    copied.flags &= !flag::UNMAPPED;

    copied.cigar = append_clipped_elements_from_cigar_to_cigar(&left_aligned.cigar, &original_read.cigar);

    if cigar_read_len(&left_aligned.cigar) + soft_clipped_bases != copied.len() {
        panic!("Cigar {} with read length {} != read length {} for read {}\nhapToRef {}\nreadToHap {}",
            cigar_to_string(&left_aligned.cigar), cigar_read_len(&left_aligned.cigar), copied.len(), copied.name,
            cigar_to_string(&haplotype_to_ref), cigar_to_string(&sw_cigar));
    }
    copied
}

/// `AlignmentUtils.appendClippedElementsFromCigarToCigar`: re-attach the leading/trailing clip elements of
/// `original_clipped_cigar` (must be non-empty) around `cigar_to_have_clipped_elements_added`.
pub fn append_clipped_elements_from_cigar_to_cigar(cigar_to_have_clipped_elements_added: &[CigarElement], original_clipped_cigar: &[CigarElement]) -> Cigar {
    let mut first_index = 0usize;
    let mut last_index = original_clipped_cigar.len() - 1;
    let mut first_element = original_clipped_cigar[0];
    let mut last_element = original_clipped_cigar[last_index];
    let mut out: Cigar = Vec::new();
    while first_element.op.is_clipping() && first_index != last_index {
        out.push(first_element);
        first_index += 1;
        first_element = original_clipped_cigar[first_index];
    }
    out.extend_from_slice(cigar_to_have_clipped_elements_added);
    let mut end_rev: Cigar = Vec::new();
    while last_element.op.is_clipping() && first_index != last_index {
        end_rev.push(last_element);
        last_index -= 1;
        last_element = original_clipped_cigar[last_index];
    }
    out.extend(end_rev.into_iter().rev());
    out
}

/// `AlignmentUtils.getBasesCoveringRefInterval(refStart, refEnd, bases, basesStartOnRef, basesToRefCigar)`.
/// 0-based inclusive ref offsets. `None` if the interval starts or ends inside a deletion.
pub fn get_bases_covering_ref_interval(ref_start: i32, ref_end: i32, bases: &[u8], bases_start_on_ref: i32, bases_to_ref_cigar: &[CigarElement]) -> Option<Vec<u8>> {
    assert!(ref_start >= 0 && ref_end >= ref_start, "Bad start {ref_start} and/or stop {ref_end}");
    assert!(bases_start_on_ref >= 0, "BasesStartOnRef must be >= 0 but got {bases_start_on_ref}");
    assert!(bases.len() == cigar_read_len(bases_to_ref_cigar), "Mismatch in length between reference bases {} and cigar length {}", bases.len(), cigar_to_string(bases_to_ref_cigar));
    let mut ref_pos = bases_start_on_ref;
    let mut bases_pos: i32 = 0;
    let mut bases_start: i32 = -1;
    let mut bases_stop: i32 = -1;
    let mut done = false;
    for ce in bases_to_ref_cigar {
        if done { break; }
        let len = ce.len as i32;
        match ce.op {
            CigarOp::I => bases_pos += len,
            CigarOp::M | CigarOp::X | CigarOp::Eq => {
                // closed-form equivalent of the Java per-base loop
                if ref_start >= ref_pos && ref_start < ref_pos + len { bases_start = bases_pos + (ref_start - ref_pos); }
                if ref_end >= ref_pos && ref_end < ref_pos + len {
                    bases_stop = bases_pos + (ref_end - ref_pos);
                    done = true;
                } else {
                    ref_pos += len;
                    bases_pos += len;
                }
            }
            CigarOp::D => {
                if (ref_end >= ref_pos && ref_end < ref_pos + len) || (ref_start >= ref_pos && ref_start < ref_pos + len) { return None; }
                ref_pos += len;
            }
            _ => panic!("Unsupported operator {}{}", ce.len, ce.op.to_char()),
        }
    }
    if bases_start == -1 || bases_stop == -1 {
        panic!("Never found start {bases_start} or stop {bases_stop} given cigar {}", cigar_to_string(bases_to_ref_cigar));
    }
    Some(bases[bases_start as usize..=bases_stop as usize].to_vec())
}

/// `AlignmentUtils.getBasesAndBaseQualitiesAlignedOneToOne(read)`: "IGV view" of bases/quals: insertions dropped,
/// deletions padded with `GAP_CHARACTER` / qual 0; soft clips kept. Without I/D elements the read's own arrays
/// are returned unchanged.
pub fn get_bases_and_base_qualities_aligned_one_to_one(read: &Read) -> (Vec<u8>, Vec<u8>) {
    if !read.cigar.iter().any(|e| e.op == CigarOp::I || e.op == CigarOp::D) {
        return (read.bases.clone(), read.quals.clone());
    }
    let n = count_ref_bases_and_soft_clips(&read.cigar, 0, read.cigar.len()) as usize;
    let mut padded_bases = vec![0u8; n];
    let mut padded_quals = vec![0u8; n];
    let mut literal_pos = 0usize;
    let mut padded_pos = 0usize;
    for ce in &read.cigar {
        let len = ce.len as usize;
        if ce.op.consumes_read() {
            if !ce.op.consumes_ref() {
                // NB: soft clips consume read but not reference => skipped like insertions (as in Java), so the
                // tail of the padded arrays stays zero-filled when soft clips are present.
                literal_pos += len;
            } else {
                padded_bases[padded_pos..padded_pos + len].copy_from_slice(&read.bases[literal_pos..literal_pos + len]);
                padded_quals[padded_pos..padded_pos + len].copy_from_slice(&read.quals[literal_pos..literal_pos + len]);
                literal_pos += len;
                padded_pos += len;
            }
        } else if ce.op.consumes_ref() {
            for _ in 0..len {
                padded_bases[padded_pos] = GAP_CHARACTER;
                padded_quals[padded_pos] = 0;
                padded_pos += 1;
            }
        }
    }
    (padded_bases, padded_quals)
}

/// `AlignmentUtils.unclippedReadLength`: read length minus soft-clipped bases.
pub fn unclipped_read_length(read: &Read) -> i32 {
    read.len() as i32 - read.cigar.iter().filter(|e| e.op == CigarOp::S).map(|e| e.len as i32).sum::<i32>()
}

/// `AlignmentUtils.MismatchCount`
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct MismatchCount { pub num_mismatches: i32, pub mismatch_qualities: i64 }

/// `AlignmentUtils.getMismatchCount(r, refSeq, refIndex)` (whole read)
pub fn get_mismatch_count(r: &Read, ref_seq: &[u8], ref_index: i32) -> MismatchCount {
    get_mismatch_count_range(r, ref_seq, ref_index, 0, r.len() as i32)
}

/// `AlignmentUtils.getMismatchCount(r, refSeq, refIndex, startOnRead, nReadBases)`
pub fn get_mismatch_count_range(r: &Read, ref_seq: &[u8], ref_index: i32, start_on_read: i32, n_read_bases: i32) -> MismatchCount {
    assert!(ref_index >= 0, "attempting to calculate the mismatch count with a reference index that is negative");
    assert!(start_on_read >= 0, "attempting to calculate the mismatch count with a read start that is negative");
    assert!(n_read_bases >= 0, "attempting to calculate the mismatch count for a negative number of read bases");
    assert!(ref_seq.len() as i64 - ref_index as i64 >= get_end(r) - get_start(r), "attempting to calculate the mismatch count against a reference string that is smaller than the read");
    let mut mc = MismatchCount::default();
    let mut ref_index = ref_index as usize;
    let mut read_idx: i32 = 0;
    let end_on_read = start_on_read + n_read_bases - 1;
    for ce in &r.cigar {
        if read_idx > end_on_read { break; }
        let len = ce.len as i32;
        match ce.op {
            CigarOp::X => {
                mc.num_mismatches += len;
                for j in 0..len { mc.mismatch_qualities += r.quals[(read_idx + j) as usize] as i64; }
                ref_index += len as usize;
                read_idx += len;
            }
            CigarOp::Eq => { ref_index += len as usize; read_idx += len; }
            CigarOp::M => {
                // faithful port of the Java loop including its `continue`/`break` behaviour (the loop increments
                // run on `continue`, not on `break`)
                let mut j = 0;
                while j < len {
                    if ref_index >= ref_seq.len() || read_idx < start_on_read {
                        j += 1; ref_index += 1; read_idx += 1;
                        continue;
                    }
                    if read_idx > end_on_read { break; }
                    if r.bases[read_idx as usize] != ref_seq[ref_index] {
                        mc.num_mismatches += 1;
                        mc.mismatch_qualities += r.quals[read_idx as usize] as i64;
                    }
                    j += 1; ref_index += 1; read_idx += 1;
                }
            }
            CigarOp::I | CigarOp::S => read_idx += len,
            CigarOp::D | CigarOp::N => ref_index += len as usize,
            CigarOp::H | CigarOp::P => {}
        }
    }
    mc
}

/// `AlignmentUtils.getNumAlignmentBlocks`: number of M/=/X elements.
pub fn get_num_alignment_blocks(r: &Read) -> i32 { r.cigar.iter().filter(|e| e.op.is_alignment()).count() as i32 }

/// `AlignmentUtils.getNumAlignedBasesCountingSoftClips`
pub fn get_num_aligned_bases_counting_soft_clips(r: &Read) -> i32 {
    r.cigar.iter().filter(|e| e.op.is_alignment() || e.op == CigarOp::S).map(|e| e.len as i32).sum()
}

/// `AlignmentUtils.getNumHardClippedBases`
pub fn get_num_hard_clipped_bases(r: &Read) -> i32 { r.cigar.iter().filter(|e| e.op == CigarOp::H).map(|e| e.len as i32).sum() }

/// `AlignmentUtils.countHighQualitySoftClips(read, qualThreshold)`: soft-clipped bases with qual > threshold.
pub fn count_high_quality_soft_clips(read: &Read, qual_threshold: u8) -> i32 {
    let mut n = 0;
    let mut align_pos = 0usize;
    for elem in &read.cigar {
        let len = elem.len as usize;
        if elem.op == CigarOp::S {
            for _ in 0..len {
                if read.quals[align_pos] > qual_threshold { n += 1; }
                align_pos += 1;
            }
        } else if elem.op.consumes_read() {
            align_pos += len;
        }
    }
    n
}

/// `AlignmentUtils.calcAlignmentByteArrayOffset(cigar, offset, isDeletion, alignmentStart, refLocus)`
pub fn calc_alignment_byte_array_offset(cigar: &[CigarElement], offset: i32, is_deletion: bool, alignment_start: i32, ref_locus: i32) -> i32 {
    assert!(offset >= -1, "attempting to find the alignment position with an offset that is negative (and not -1)");
    assert!(alignment_start >= 0, "attempting to find the alignment position from an alignment start that is negative");
    assert!(ref_locus >= 0, "attempting to find the alignment position from a reference position that is negative");
    assert!((offset as i64) < cigar_read_len(cigar) as i64, "attempting to find the alignment position of an offset than is larger than the read length");
    let mut pileup_offset = offset;
    if is_deletion {
        pileup_offset = ref_locus - alignment_start;
        let ce = cigar[0];
        if ce.op == CigarOp::S { pileup_offset += ce.len as i32; }
    }
    let mut pos = 0;
    let mut alignment_pos = 0;
    for ce in cigar {
        let len = ce.len as i32;
        match ce.op {
            CigarOp::I | CigarOp::S => {
                pos += len;
                if pos >= pileup_offset { return alignment_pos; }
            }
            CigarOp::D => {
                if !is_deletion { alignment_pos += len; }
                else if pos + len - 1 >= pileup_offset { return alignment_pos + (pileup_offset - pos); }
                else { pos += len; alignment_pos += len; }
            }
            CigarOp::M | CigarOp::Eq | CigarOp::X => {
                if pos + len - 1 >= pileup_offset { return alignment_pos + (pileup_offset - pos); }
                else { pos += len; alignment_pos += len; }
            }
            CigarOp::H | CigarOp::P | CigarOp::N => {}
        }
    }
    alignment_pos
}

/// `AlignmentUtils.isInsideDeletion(cigar, offset)`
pub fn is_inside_deletion(cigar: &[CigarElement], offset: i32) -> bool {
    if offset < 0 { return false; }
    let mut pos = 0;
    let mut prev_pos = 0;
    for ce in cigar {
        match ce.op {
            CigarOp::I | CigarOp::S | CigarOp::D | CigarOp::M | CigarOp::Eq | CigarOp::X => { prev_pos = pos; pos += ce.len as i32; }
            CigarOp::H | CigarOp::P | CigarOp::N => {}
        }
        if prev_pos < offset && pos >= offset && ce.op == CigarOp::D { return true; }
    }
    false
}

/// `AlignmentUtils.readToAlignmentByteArray(cigar, read)`: bases aligned to the reference; deletions/N as
/// `DELETION_BASE`; the base before an insertion is replaced by the `PileupElement.*_FOLLOWED_BY_INSERTION_BASE`
/// codes (87, 88, 89, 90 for A, C, T, G).
pub fn read_to_alignment_byte_array(cigar: &[CigarElement], read: &[u8]) -> Vec<u8> {
    let mut alignment = vec![0u8; cigar_ref_len(cigar) as usize];
    let mut align_pos = 0usize;
    let mut read_pos = 0usize;
    for ce in cigar {
        let len = ce.len as usize;
        match ce.op {
            CigarOp::I => {
                if align_pos > 0 {
                    let p = align_pos - 1;
                    alignment[p] = match alignment[p] { b'A' => 87, b'C' => 88, b'T' => 89, b'G' => 90, o => o };
                }
                read_pos += len;
            }
            CigarOp::S => read_pos += len,
            CigarOp::D | CigarOp::N => { for _ in 0..len { alignment[align_pos] = DELETION_BASE; align_pos += 1; } }
            CigarOp::M | CigarOp::Eq | CigarOp::X => {
                alignment[align_pos..align_pos + len].copy_from_slice(&read[read_pos..read_pos + len]);
                align_pos += len; read_pos += len;
            }
            CigarOp::H | CigarOp::P => {}
        }
    }
    alignment
}

#[inline] fn length_on_read(e: &CigarElement) -> i32 { if e.op.consumes_read() { e.len as i32 } else { 0 } }
#[inline] fn length_on_reference(e: &CigarElement) -> i32 { if e.op.consumes_ref() { e.len as i32 } else { 0 } }

/// `AlignmentUtils.leftAlignIndels(cigar, ref, read, readStart)`.
///
/// `read_start` is the 0-based offset on `ref_bases` of the first aligned read base; soft-clipped bases are
/// presumed present in `read`. Returns the left-aligned cigar plus the leading/trailing deletion bases the
/// `CigarBuilder` removed (if the cigar has no indel it is returned untouched with 0/0).
pub fn left_align_indels(cigar: &[CigarElement], ref_bases: &[u8], read: &[u8], read_start: i32) -> CigarBuilderResult {
    assert!(read_start >= 0, "read start within reference base array must be non-negative");
    let last_indel = match cigar.iter().rposition(|e| e.op.is_indel()) {
        None => return CigarBuilderResult { cigar: cigar.to_vec(), leading_deletion_bases_removed: 0, trailing_deletion_bases_removed: 0 },
        Some(i) => i,
    };
    let necessary_ref_length = read_start + cigar[..=last_indel].iter().map(length_on_reference).sum::<i32>();
    assert!(necessary_ref_length as usize <= ref_bases.len(), "read goes past end of reference");

    // at this point, we are one base past the end of the read.  Now we traverse the cigar from right to left
    let mut result_right_to_left: Vec<CigarElement> = Vec::with_capacity(cigar.len() + 4);
    let ref_length = cigar_ref_len(cigar) as i32;
    let mut ref_indel_range = IndexRange::new(read_start + ref_length, read_start + ref_length);
    let mut read_indel_range = IndexRange::new(read.len() as i32, read.len() as i32);
    for n in (0..cigar.len()).rev() {
        let element = cigar[n];
        if element.op.is_indel() {
            ref_indel_range.shift_start_left(length_on_reference(&element));
            read_indel_range.shift_start_left(length_on_read(&element));
        } else if ref_indel_range.size() == 0 && read_indel_range.size() == 0 {
            // no indel, just add the cigar element to the result
            result_right_to_left.push(element);
            ref_indel_range.shift_left(length_on_reference(&element));
            read_indel_range.shift_left(length_on_read(&element));
        } else {
            // there's an indel that we need to left-align
            let max_shift = if element.op.is_alignment() { element.len as i32 } else { 0 };
            let mut bounds = [ref_indel_range, read_indel_range];
            let (shift_left, shift_right) = normalize_alleles(&[ref_bases, read], &mut bounds, max_shift, true);
            ref_indel_range = bounds[0];
            read_indel_range = bounds[1];

            // account for new match alignments on the right due to left-alignment
            result_right_to_left.push(CigarElement::new(shift_right as u32, CigarOp::M));

            // emit if we didn't go all the way to the start of an alignment block OR we have reached clips OR we have reached the start of the cigar
            let emit_indel = n == 0 || shift_left < max_shift || !element.op.is_alignment();
            let new_match_on_left_due_to_trimming = if shift_left < 0 { -shift_left } else { 0 };
            let remaining_bases_on_left = if shift_left < 0 { element.len as i32 } else { element.len as i32 - shift_left };

            if emit_indel {
                result_right_to_left.push(CigarElement::new(ref_indel_range.size() as u32, CigarOp::D));
                result_right_to_left.push(CigarElement::new(read_indel_range.size() as u32, CigarOp::I));
                ref_indel_range.shift_end_left(ref_indel_range.size());
                read_indel_range.shift_end_left(read_indel_range.size());
                ref_indel_range.shift_left(new_match_on_left_due_to_trimming + if element.op.consumes_ref() { remaining_bases_on_left } else { 0 });
                read_indel_range.shift_left(new_match_on_left_due_to_trimming + if element.op.consumes_read() { remaining_bases_on_left } else { 0 });
            }
            result_right_to_left.push(CigarElement::new(new_match_on_left_due_to_trimming as u32, CigarOp::M));
            result_right_to_left.push(CigarElement::new(remaining_bases_on_left as u32, element.op));
        }
    }
    // account for any indels at the start of the cigar that weren't processed because they have no adjacent non-indel element to the left
    result_right_to_left.push(CigarElement::new(ref_indel_range.size() as u32, CigarOp::D));
    result_right_to_left.push(CigarElement::new(read_indel_range.size() as u32, CigarOp::I));
    assert!(read_indel_range.get_start() == 0, "Given cigar does not account for all bases of the read");
    result_right_to_left.reverse();
    CigarBuilder::new(true).add_all(&result_right_to_left).make_and_record_deletions_removed_result()
}

/// `AlignmentUtils.normalizeAlleles(sequences, bounds, maxShift, trim)`: left-align (and optionally trim) the
/// allele ranges `bounds[i]` within `sequences[i]`; `bounds` is updated in place. Returns `(startShift, endShift)`.
pub fn normalize_alleles(sequences: &[&[u8]], bounds: &mut [IndexRange], max_shift: i32, trim: bool) -> (i32, i32) {
    assert!(!sequences.is_empty());
    assert!(sequences.len() == bounds.len(), "Must have one initial allele range per sequence");
    for b in bounds.iter() { assert!(max_shift <= b.get_start(), "maxShift goes past the start of a sequence"); }
    let mut start_shift = 0;
    let mut end_shift = 0;
    let mut min_size = bounds.iter().map(|b| b.size()).min().unwrap();

    let last_base_on_right_is_same = |bounds: &[IndexRange]| {
        let b0 = sequences[0][(bounds[0].get_end() - 1) as usize];
        (0..sequences.len()).all(|n| sequences[n][(bounds[n].get_end() - 1) as usize] == b0)
    };
    let first_base_on_left_is_same = |bounds: &[IndexRange]| {
        let b0 = sequences[0][bounds[0].get_start() as usize];
        (0..sequences.len()).all(|n| sequences[n][bounds[n].get_start() as usize] == b0)
    };
    let next_base_on_left_is_same = |bounds: &[IndexRange]| {
        let b0 = sequences[0][(bounds[0].get_start() - 1) as usize];
        (0..sequences.len()).all(|n| sequences[n][(bounds[n].get_start() - 1) as usize] == b0)
    };

    // consume any redundant shared bases at the end of the alleles
    while trim && min_size > 0 && last_base_on_right_is_same(bounds) {
        for b in bounds.iter_mut() { b.shift_end_left(1); }
        min_size -= 1;
        end_shift += 1;
    }
    while trim && min_size > 0 && first_base_on_left_is_same(bounds) {
        for b in bounds.iter_mut() { b.shift_start(1); }
        min_size -= 1;
        start_shift -= 1;
    }
    // we shift left as long as the last bases on the right are equal among all sequences and the next bases on the left are all equal.
    while start_shift < max_shift && next_base_on_left_is_same(bounds) && last_base_on_right_is_same(bounds) {
        for b in bounds.iter_mut() { b.shift_left(1); }
        start_shift += 1;
        end_shift += 1;
    }
    (start_shift, end_shift)
}

/// `AlignmentUtils.readStartOnReferenceHaplotype(haplotypeVsRefCigar, readStartOnHaplotype)`
pub fn read_start_on_reference_haplotype(haplotype_vs_ref_cigar: &[CigarElement], read_start_on_haplotype: i32) -> i32 {
    if read_start_on_haplotype == 0 { return 0; }
    let mut ref_bases_consumed_before_read_start = 0;
    let mut haplotype_bases_consumed = 0;
    for element in haplotype_vs_ref_cigar {
        ref_bases_consumed_before_read_start += length_on_reference(element);
        haplotype_bases_consumed += length_on_read(element);
        if haplotype_bases_consumed >= read_start_on_haplotype {
            let excess = if element.op.consumes_ref() { haplotype_bases_consumed - read_start_on_haplotype } else { 0 };
            return ref_bases_consumed_before_read_start - excess;
        }
    }
    panic!("Cigar doesn't reach the read start");
}

/// `AlignmentUtils.removeTrailingDeletions`: drops ONE trailing D element if present (cigar must be non-empty).
pub fn remove_trailing_deletions(c: &[CigarElement]) -> Cigar {
    if c[c.len() - 1].op != CigarOp::D { return c.to_vec(); }
    c[..c.len() - 1].to_vec()
}

/// `AlignmentUtils.startsOrEndsWithInsertionOrDeletion`
pub fn starts_or_ends_with_insertion_or_deletion(cigar: &[CigarElement]) -> bool {
    if cigar.is_empty() { return false; }
    cigar[0].op.is_indel() || cigar[cigar.len() - 1].op.is_indel()
}

/// `AlignmentUtils.trimCigarByReference(cigar, start, end)`: keep reference offsets `start..=end` (0-based).
pub fn trim_cigar_by_reference(cigar: &[CigarElement], start: i32, end: i32) -> CigarBuilderResult { trim_cigar(cigar, start, end, true) }

/// `AlignmentUtils.trimCigarByBases(cigar, start, end)`: keep read-base offsets `start..=end` (0-based).
pub fn trim_cigar_by_bases(cigar: &[CigarElement], start: i32, end: i32) -> CigarBuilderResult { trim_cigar(cigar, start, end, false) }

fn trim_cigar(cigar: &[CigarElement], start: i32, end: i32, by_reference: bool) -> CigarBuilderResult {
    assert!(start >= 0, "start position can't be negative");
    assert!(end >= start, "end {end} is before start {start}");
    let mut new_elements = CigarBuilder::new(true);
    // these variables track the inclusive start and exclusive end of the current cigar element in reference (if byReference) or read (otherwise) coordinates
    let mut element_start;
    let mut element_end = 0;
    for elt in cigar {
        element_start = element_end;
        element_end = element_start + if by_reference { length_on_reference(elt) } else { length_on_read(elt) };
        // we are careful to include zero-length elements at both ends, that is, elements with elementStart == elementEnd == start and elementStart == elementEnd == end + 1
        if element_end < start || (element_end == start && element_start < start) {
            continue;
        } else if element_start > end && element_end > end + 1 {
            break;
        }
        let overlap_length = if element_end == element_start { elt.len as i32 } else { (end + 1).min(element_end) - start.max(element_start) };
        new_elements.add(CigarElement::new(overlap_length as u32, elt.op));
    }
    assert!(element_end > end, "cigar elements don't reach end position (inclusive) {end}");
    new_elements.make_and_record_deletions_removed_result()
}

/// `CigarPairTransform` table collapsed to a match: returns `(op13, advance12, advance23)`.
fn get_transformer(op12: CigarOp, op23: CigarOp) -> (Option<CigarOp>, u32, u32) {
    #[derive(PartialEq)] enum K { M, I, D }
    let class = |op: CigarOp| match op {
        CigarOp::M | CigarOp::Eq | CigarOp::X => K::M,
        CigarOp::I | CigarOp::S => K::I,
        CigarOp::D => K::D,
        _ => panic!("No transformer for operators {} and {}", op12.to_char(), op23.to_char()),
    };
    match (class(op12), class(op23)) {
        (K::M, K::M) => (Some(CigarOp::M), 1, 1),
        (K::M, K::I) => (Some(CigarOp::I), 1, 1),
        (K::M, K::D) => (Some(CigarOp::D), 0, 1),
        (K::D, K::M) => (Some(CigarOp::D), 1, 1),
        (K::D, K::D) => (Some(CigarOp::D), 0, 1),
        (K::D, K::I) => (None, 1, 1),
        (K::I, K::M) => (Some(CigarOp::I), 1, 0),
        (K::I, K::D) => (Some(CigarOp::I), 1, 0),
        (K::I, K::I) => (Some(CigarOp::I), 1, 0),
    }
}

/// `AlignmentUtils.applyCigarToCigar(firstToSecond, secondToThird)`: compose read->hap and hap->ref alignments.
pub fn apply_cigar_to_cigar(first_to_second: &[CigarElement], second_to_third: &[CigarElement]) -> Cigar {
    let mut new_elements = CigarBuilder::new(true);
    let (n12, n23) = (first_to_second.len(), second_to_third.len());
    let (mut cigar12_i, mut cigar23_i) = (0usize, 0usize);
    let (mut elt12_i, mut elt23_i) = (0u32, 0u32);
    while cigar12_i < n12 && cigar23_i < n23 {
        let elt12 = first_to_second[cigar12_i];
        let elt23 = second_to_third[cigar23_i];
        let (op13, advance12, advance23) = get_transformer(elt12.op, elt23.op);
        if let Some(op) = op13 { new_elements.add(CigarElement::new(1, op)); }
        elt12_i += advance12;
        elt23_i += advance23;
        // if have exhausted our current element, advance to the next one
        if elt12_i == elt12.len { cigar12_i += 1; elt12_i = 0; }
        if elt23_i == elt23.len { cigar23_i += 1; elt23_i = 0; }
    }
    new_elements.make()
}
