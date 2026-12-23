//! Port of the parts of GATK `utils/read/ReadUtils.java` (4.6.1.0) used by the Mutect2 path, together with the
//! `SAMRecordToGATKReadAdapter` accessor semantics that those methods rely on.
//!
//! IMPORTANT: `Read::start` / `Read::mate_start` / `Read::tid` hold the *assigned* values (what is in the BAM
//! record, `GATKRead.getAssignedStart()`), whereas `GATKRead.getStart()/getEnd()/getMateStart()/...` return
//! `ReadConstants.UNSET_POSITION` (0) for unmapped reads / mates. The `get_*` helpers below reproduce the
//! GATKRead accessors; ported code in this crate consistently goes through them.
//!
//! Not ported (not reachable from default Mutect2, or need data `Read` does not carry): everything that needs
//! the mate cigar (MC tag), header utilities, SAM writers, OQ handling, `getReadToMateMap`.

use crate::types::{flag, CigarElement, CigarOp, Read};

/// `ReadUtils.READ_INDEX_NOT_FOUND`
pub const READ_INDEX_NOT_FOUND: i32 = -1;
/// `ReadUtils.CANNOT_COMPUTE_ADAPTOR_BOUNDARY` (Integer.MIN_VALUE)
pub const CANNOT_COMPUTE_ADAPTOR_BOUNDARY: i32 = i32::MIN;
/// `ReadUtils.DEFAULT_INSERTION_DELETION_QUAL`
pub const DEFAULT_INSERTION_DELETION_QUAL: u8 = 45;
/// `ReadUtils.DEFAULT_ADAPTOR_SIZE` (private in Java)
const DEFAULT_ADAPTOR_SIZE: i32 = 100;
/// `ReadConstants.UNSET_POSITION`
pub const UNSET_POSITION: i64 = 0;
/// `QualityUtils.MAPPING_QUALITY_UNAVAILABLE`
pub const MAPPING_QUALITY_UNAVAILABLE: u8 = 255;

// ---- SAMRecordToGATKReadAdapter accessor semantics -------------------------------------------------------

/// `GATKRead.isUnmapped()`: unmapped flag set, or no contig, or assigned start == 0.
#[inline] pub fn is_unmapped(read: &Read) -> bool { read.flags & flag::UNMAPPED != 0 || read.tid < 0 || read.start == 0 }
/// `GATKRead.mateIsUnmapped()`. (Java throws for unpaired reads; here unpaired reads simply fall through to the
/// flag/position test - callers ported from Java always check `is_paired` first.)
#[inline] pub fn mate_is_unmapped(read: &Read) -> bool { read.flags & flag::MATE_UNMAPPED != 0 || read.mate_tid < 0 || read.mate_start == 0 }
/// `GATKRead.getStart()`: 0 for unmapped reads.
#[inline] pub fn get_start(read: &Read) -> i64 { if is_unmapped(read) { UNSET_POSITION } else { read.start } }
/// `GATKRead.getEnd()`: 0 for unmapped reads, else htsjdk `getAlignmentEnd()` = start + refLength - 1.
#[inline] pub fn get_end(read: &Read) -> i64 { if is_unmapped(read) { UNSET_POSITION } else { read.end() } }
/// `GATKRead.getUnclippedStart()`: 0 for unmapped reads.
#[inline] pub fn get_unclipped_start(read: &Read) -> i64 { if is_unmapped(read) { UNSET_POSITION } else { read.unclipped_start() } }
/// `GATKRead.getUnclippedEnd()`: 0 for unmapped reads.
#[inline] pub fn get_unclipped_end(read: &Read) -> i64 { if is_unmapped(read) { UNSET_POSITION } else { read.unclipped_end() } }
/// `GATKRead.getMateStart()`: 0 if the mate is unmapped.
#[inline] pub fn get_mate_start(read: &Read) -> i64 { if mate_is_unmapped(read) { UNSET_POSITION } else { read.mate_start } }

// ---- ReadUtils ---------------------------------------------------------------------------------------------

/// `ReadUtils.readHasNoAssignedPosition`
pub fn read_has_no_assigned_position(read: &Read) -> bool { read.tid < 0 || read.start == UNSET_POSITION }

/// `ReadUtils.getStrandedUnclippedStart`
pub fn get_stranded_unclipped_start(read: &Read) -> i64 { if read.is_reverse() { get_unclipped_end(read) } else { get_unclipped_start(read) } }

/// `ReadUtils.readHasMappedMate`
pub fn read_has_mapped_mate(read: &Read) -> bool { read.is_paired() && !mate_is_unmapped(read) }

/// `ReadUtils.readAndMateAreUnmapped`
pub fn read_and_mate_are_unmapped(read: &Read) -> bool { is_unmapped(read) && (!read.is_paired() || mate_is_unmapped(read)) }

/// `ReadUtils.isNonPrimary`
pub fn is_non_primary(read: &Read) -> bool { read.is_secondary() || read.is_supplementary() || is_unmapped(read) }

/// `ReadUtils.readHasReasonableMQ`
pub fn read_has_reasonable_mq(read: &Read) -> bool { read.mapq != 0 && read.mapq != MAPPING_QUALITY_UNAVAILABLE }

/// `ReadUtils.isF2R1`
pub fn is_f2r1(read: &Read) -> bool { read.is_reverse() == read.is_first_of_pair() }
/// `ReadUtils.isF1R2`
pub fn is_f1r2(read: &Read) -> bool { read.is_reverse() != read.is_first_of_pair() }

/// `ReadUtils.hasWellDefinedFragmentSize`
pub fn has_well_defined_fragment_size(read: &Read) -> bool {
    if read.tlen == 0 { return false; }
    if !read.is_paired() { return false; }
    if is_unmapped(read) || mate_is_unmapped(read) { return false; }
    if read.is_reverse() == read.mate_is_reverse() { return false; }
    if read.is_reverse() {
        // we're on the negative strand, so our read runs right to left
        get_end(read) > get_mate_start(read)
    } else {
        // we're on the positive strand, so our mate should be to our right
        get_start(read) <= get_mate_start(read) + read.tlen as i64
    }
}

/// `ReadUtils.getAdaptorBoundary` / `GATKRead.getAdaptorBoundary()`: reference coordinate of the first adaptor base
/// (the base *adjacent* to the fragment), or `CANNOT_COMPUTE_ADAPTOR_BOUNDARY`.
pub fn get_adaptor_boundary(read: &Read) -> i32 {
    if !has_well_defined_fragment_size(read) {
        CANNOT_COMPUTE_ADAPTOR_BOUNDARY
    } else if read.is_reverse() {
        (get_mate_start(read) - 1) as i32
    } else {
        // Java int arithmetic (wrapping abs for Integer.MIN_VALUE)
        (get_start(read) as i32).wrapping_add(read.tlen.wrapping_abs())
    }
}

/// `ReadUtils.isBaseInsideAdaptor(read, basePos)`
pub fn is_base_inside_adaptor(read: &Read, base_pos: i64) -> bool {
    let adaptor_boundary = get_adaptor_boundary(read);
    if adaptor_boundary == CANNOT_COMPUTE_ADAPTOR_BOUNDARY || read.tlen > DEFAULT_ADAPTOR_SIZE { return false; }
    if read.is_reverse() { base_pos <= adaptor_boundary as i64 } else { base_pos >= adaptor_boundary as i64 }
}

/// `ReadUtils.getFirstInsertionOffset`: length of a leading I element, else 0 (cigar must be non-empty).
pub fn get_first_insertion_offset(read: &Read) -> i32 {
    let e = read.cigar[0];
    if e.op == CigarOp::I { e.len as i32 } else { 0 }
}
/// `ReadUtils.getLastInsertionOffset`: length of a trailing I element, else 0 (cigar must be non-empty).
pub fn get_last_insertion_offset(read: &Read) -> i32 {
    let e = read.cigar[read.cigar.len() - 1];
    if e.op == CigarOp::I { e.len as i32 } else { 0 }
}

/// `ReadUtils.getSoftStart` / `GATKRead.getSoftStart()`: alignment start minus leading soft clips (hard clips skipped).
pub fn get_soft_start(read: &Read) -> i64 {
    let mut soft_start = get_start(read);
    for cig in &read.cigar {
        if cig.op == CigarOp::S { soft_start -= cig.len as i64; }
        else if cig.op != CigarOp::H { break; }
    }
    soft_start
}

/// `ReadUtils.getSoftEnd` / `GATKRead.getSoftEnd()`: alignment end plus trailing soft clips; for a read without any
/// aligned base (e.g. 64H14S) the alignment end.
pub fn get_soft_end(read: &Read) -> i64 {
    let mut found_aligned_base = false;
    let mut soft_end = get_end(read);
    for cig in read.cigar.iter().rev() {
        if cig.op == CigarOp::S { soft_end += cig.len as i64; }
        else if cig.op != CigarOp::H { found_aligned_base = true; break; }
    }
    if !found_aligned_base { soft_end = get_end(read); }
    soft_end
}

/// `ReadUtils.getReadIndexForReferenceCoordinate(alignmentStart, cigar, refCoord)`.
///
/// Returns `(read offset, operator)`; `(READ_INDEX_NOT_FOUND, None)` if the coordinate is not spanned. Soft clips
/// count as consuming reference here, so `alignment_start` must be the *soft* start if the cigar has leading soft
/// clips. For a coordinate inside a deletion the offset of the base after the deletion is returned with `Some(D)`.
pub fn get_read_index_for_reference_coordinate(alignment_start: i64, cigar: &[CigarElement], ref_coord: i64) -> (i32, Option<CigarOp>) {
    if ref_coord < alignment_start { return (READ_INDEX_NOT_FOUND, None); }
    let mut last_read_pos_of_element: i64 = 0;              // exclusive
    let mut last_ref_pos_of_element: i64 = alignment_start; // exclusive
    for element in cigar {
        let operator = element.op;
        let len = element.len as i64;
        let first_read_pos_of_element = last_read_pos_of_element;
        let first_ref_pos_of_element = last_ref_pos_of_element;
        last_read_pos_of_element += if operator.consumes_read() { len } else { 0 };
        last_ref_pos_of_element += if operator.consumes_ref() || operator == CigarOp::S { len } else { 0 };
        if first_ref_pos_of_element <= ref_coord && ref_coord < last_ref_pos_of_element {
            let read_pos = first_read_pos_of_element + if operator.consumes_read() { ref_coord - first_ref_pos_of_element } else { 0 };
            return (read_pos as i32, Some(operator));
        }
    }
    (READ_INDEX_NOT_FOUND, None)
}

/// `ReadUtils.getReadIndexForReferenceCoordinate(read, refCoord)` (uses the read's soft start).
pub fn get_read_index_for_reference_coordinate_read(read: &Read, ref_coord: i64) -> (i32, Option<CigarOp>) {
    get_read_index_for_reference_coordinate(get_soft_start(read), &read.cigar, ref_coord)
}

/// `ReadUtils.getReadBaseAtReferenceCoordinate`
pub fn get_read_base_at_reference_coordinate(read: &Read, ref_coord: i64) -> Option<u8> {
    if ref_coord < get_start(read) || get_end(read) < ref_coord { return None; }
    match get_read_index_for_reference_coordinate_read(read, ref_coord) {
        (i, Some(op)) if i != READ_INDEX_NOT_FOUND && op.consumes_read() => Some(read.bases[i as usize]),
        _ => None,
    }
}

/// `ReadUtils.getReadBaseQualityAtReferenceCoordinate`
pub fn get_read_base_quality_at_reference_coordinate(read: &Read, ref_coord: i64) -> Option<u8> {
    if ref_coord < get_start(read) || get_end(read) < ref_coord { return None; }
    match get_read_index_for_reference_coordinate_read(read, ref_coord) {
        (i, Some(op)) if op.consumes_read() => Some(read.quals[i as usize]),
        _ => None,
    }
}

/// `ReadUtils.isInsideRead`
pub fn is_inside_read(read: &Read, reference_coordinate: i64) -> bool {
    reference_coordinate >= get_start(read) && reference_coordinate <= get_end(read)
}

/// `ReadUtils.emptyRead`: copy of the read flagged unmapped, mapq 0, empty cigar/bases/quals, attributes cleared
/// (BI/BD dropped; read group kept). As in Java the *assigned* contig and start are left untouched (so
/// `get_start()` returns 0 but `read.start` keeps its old value).
pub fn empty_read(read: &Read) -> Read {
    Read {
        name: read.name.clone(), flags: read.flags | flag::UNMAPPED, tid: read.tid, start: read.start, mapq: 0,
        cigar: Vec::new(), bases: Vec::new(), quals: Vec::new(),
        mate_tid: read.mate_tid, mate_start: read.mate_start, tlen: read.tlen, sample: read.sample, read_group: read.read_group,
        base_ins_quals: None, base_del_quals: None, id: read.id, _reserved: (),
    }
}

/// `ReadUtils.hasBaseIndelQualities`
pub fn has_base_indel_qualities(read: &Read) -> bool { read.base_ins_quals.is_some() || read.base_del_quals.is_some() }

/// `ReadUtils.getBaseInsertionQualities`: BI qualities, or flat Q45 if absent.
pub fn get_base_insertion_qualities(read: &Read) -> Vec<u8> {
    read.base_ins_quals.clone().unwrap_or_else(|| vec![DEFAULT_INSERTION_DELETION_QUAL; read.quals.len()])
}
/// `ReadUtils.getBaseDeletionQualities`: BD qualities, or flat Q45 if absent.
pub fn get_base_deletion_qualities(read: &Read) -> Vec<u8> {
    read.base_del_quals.clone().unwrap_or_else(|| vec![DEFAULT_INSERTION_DELETION_QUAL; read.quals.len()])
}

/// `ReadUtils.getFirstAlignedBaseOffset`: number of read bases before the first M/=/X element.
pub fn get_first_aligned_base_offset(read: &Read) -> i32 {
    assert!(!is_unmapped(read), "the input read is unmapped and therefore does not have any base aligned");
    assert!(!read.cigar.is_empty(), "the input read is mapped yet contains no cigar-elements");
    let mut result = 0;
    for ce in &read.cigar {
        if ce.len > 0 && ce.op.is_alignment() { return result; }
        else if ce.op.consumes_read() { result += ce.len as i32; }
    }
    panic!("the input read cigar does not contain any alignment element");
}

/// `BaseUtils.simpleBaseToBaseIndex(base) != -1`: A, C, G, T (either case) or '*'.
#[inline] pub fn is_regular_base(base: u8) -> bool { matches!(base, b'A' | b'a' | b'C' | b'c' | b'G' | b'g' | b'T' | b't' | b'*') }
/// `BaseUtils.isAllRegularBases`
pub fn is_all_regular_bases(bases: &[u8]) -> bool { bases.iter().all(|&b| is_regular_base(b)) }
