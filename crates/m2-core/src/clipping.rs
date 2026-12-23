//! Port of GATK `utils/clipping/{ReadClipper,ClippingOp,ClippingRepresentation}.java` (4.6.1.0).
//!
//! All entry points take `&Read` and return a new `Read` (where Java returns the same object unchanged, a clone
//! is returned). A fully clipped read is the "empty read" of `read_utils::empty_read`: UNMAPPED flag set, mapq 0,
//! empty cigar/bases/quals, BI/BD dropped, assigned tid/start unchanged.
//!
//! Hard clipping updates: cigar (`CigarUtils.clipCigar` with H), bases, quals, BI/BD (if EITHER is present BOTH are
//! written, the missing one from the flat-Q45 default, exactly as `ClippingOp.applyHardClipBases`), and - only when
//! clipping the left end of a mapped read - the start (`+ CigarUtils.alignmentStartShift`).
//!
//! `hardClipToRegionIncludingClippedBases` and `hardClipLeadingInsertions` do not exist in GATK 4.6.1.0 (only the
//! soft-clip variant `softClipToRegionIncludingClippedBases` exists), so they are not provided.

use crate::cigar::{alignment_start_shift, clip_cigar, count_ref_bases_and_clips, revert_soft_clips};
use crate::read_utils::*;
use crate::types::{flag, Cigar, CigarOp, Read};

/// GATK `ClippingRepresentation`
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ClippingRepresentation { WriteNs, WriteQ0s, WriteNsQ0s, SoftclipBases, HardclipBases, RevertSoftclippedBases }

/// GATK `ClippingOp`: clip read-base indices `start..=stop`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ClippingOp { pub start: i32, pub stop: i32 }

/// `GATKRead.setPosition(contig, start)`: sets the start and clears the unmapped flag.
fn set_position(read: &mut Read, start: i64) {
    read.start = start;
    read.flags &= !flag::UNMAPPED;
}

impl ClippingOp {
    pub fn new(start: i32, stop: i32) -> Self { ClippingOp { start, stop } }
    pub fn get_length(&self) -> i32 { self.stop - self.start + 1 }

    /// `ClippingOp.apply(algorithm, originalRead)`
    pub fn apply(&self, algorithm: ClippingRepresentation, original: &Read) -> Read {
        match algorithm {
            ClippingRepresentation::WriteNs => { let mut r = original.clone(); self.overwrite(&mut r.bases, b'N'); r }
            ClippingRepresentation::WriteQ0s => { let mut r = original.clone(); self.overwrite(&mut r.quals, 0); r }
            ClippingRepresentation::WriteNsQ0s => { let mut r = original.clone(); self.overwrite(&mut r.bases, b'N'); self.overwrite(&mut r.quals, 0); r }
            ClippingRepresentation::HardclipBases => apply_hard_clip_bases(original, self.start, self.stop),
            ClippingRepresentation::SoftclipBases => self.apply_soft_clip_bases(original.clone()),
            ClippingRepresentation::RevertSoftclippedBases => apply_revert_soft_clipped_bases(original),
        }
    }

    fn overwrite(&self, arr: &mut [u8], v: u8) {
        let end = arr.len().min((self.stop + 1) as usize);
        arr[self.start as usize..end].fill(v);
    }

    fn apply_soft_clip_bases(&self, mut read: Read) -> Read {
        assert!(!is_unmapped(&read), "Read Clipper cannot soft clip unmapped reads");
        let len = read.len() as i32;
        if len <= 2 { return read; } // see GATK issue #2022 -- we can't soft-clip all bases
        let (start, stop) = (self.start, self.stop);
        let my_stop = stop.min(start + len - 2);
        assert!(start <= 0 || my_stop == len - 1, "Cannot apply soft clipping operator to the middle of a read: {} to be clipped at {}-{}", read.name, start, my_stop);
        let new_cigar = clip_cigar(&read.cigar, start, my_stop + 1, CigarOp::S);
        // NB: Java uses `stop + 1` (not myStop) for the start shift.
        let shift = if start == 0 { alignment_start_shift(&read.cigar, stop + 1) } else { 0 };
        read.cigar = new_cigar;
        let new_start = get_start(&read) + shift as i64;
        set_position(&mut read, new_start);
        read
    }
}

/// `ClippingOp.applyRevertSoftClippedBases`
fn apply_revert_soft_clipped_bases(read: &Read) -> Read {
    let orig = &read.cigar;
    if orig.is_empty() || !(orig[0].op.is_clipping() || orig[orig.len() - 1].op.is_clipping()) {
        return read.clone();
    }
    // Java: setPosition(read.getContig() == null, ..) throws for unmapped reads
    assert!(!is_unmapped(read), "cannot revert soft clips of an unmapped read (GATK throws in setPosition)");
    let mut unclipped = read.clone();
    unclipped.cigar = revert_soft_clips(orig);
    let new_start = get_soft_start(read);
    if new_start <= 0 {
        // the unclipped read would start before the contig: hard clip the overhanging bases; final start is 1
        set_position(&mut unclipped, 1);
        let mut unclipped = apply_hard_clip_bases(&unclipped, 0, (-new_start) as i32);
        if !is_unmapped(&unclipped) { set_position(&mut unclipped, 1); }
        unclipped
    } else {
        set_position(&mut unclipped, new_start);
        unclipped
    }
}

/// `ClippingOp.applyHardClipBases(read, start, stop)`
fn apply_hard_clip_bases(read: &Read, start: i32, stop: i32) -> Read {
    let new_length = read.len() as i32 - (stop - start + 1);
    if new_length == 0 { return empty_read(read); }
    assert!(new_length > 0, "hard clip removes more bases than the read has");
    let new_length = new_length as usize;
    let unmapped = is_unmapped(read);
    let new_cigar: Cigar = if unmapped { Vec::new() } else { clip_cigar(&read.cigar, start, stop + 1, CigarOp::H) };
    let copy_start = if start == 0 { (stop + 1) as usize } else { 0 };
    let range = copy_start..copy_start + new_length;
    let mut out = Read {
        name: read.name.clone(), flags: read.flags, tid: read.tid, start: read.start, mapq: read.mapq,
        cigar: new_cigar, bases: read.bases[range.clone()].to_vec(), quals: read.quals[range.clone()].to_vec(),
        mate_tid: read.mate_tid, mate_start: read.mate_start, tlen: read.tlen, sample: read.sample, read_group: read.read_group,
        base_ins_quals: None, base_del_quals: None, id: read.id, _reserved: (),
    };
    if start == 0 && !unmapped {
        set_position(&mut out, get_start(read) + alignment_start_shift(&read.cigar, stop + 1) as i64);
    }
    if has_base_indel_qualities(read) {
        out.base_ins_quals = Some(match &read.base_ins_quals { Some(q) => q[range.clone()].to_vec(), None => vec![DEFAULT_INSERTION_DELETION_QUAL; new_length] });
        out.base_del_quals = Some(match &read.base_del_quals { Some(q) => q[range].to_vec(), None => vec![DEFAULT_INSERTION_DELETION_QUAL; new_length] });
    }
    out
}

/// GATK `ReadClipper`: accumulates `ClippingOp`s for one read and applies them.
pub struct ReadClipper<'a> {
    read: &'a Read,
    ops: Vec<ClippingOp>,
    extra_bases_to_clip: i32,
}

impl<'a> ReadClipper<'a> {
    pub fn new(read: &'a Read) -> Self { ReadClipper { read, ops: Vec::new(), extra_bases_to_clip: 0 } }
    pub fn with_extra_bases(read: &'a Read, clip_extra_bases: i32) -> Self { ReadClipper { read, ops: Vec::new(), extra_bases_to_clip: clip_extra_bases } }
    pub fn add_op(&mut self, op: ClippingOp) { self.ops.push(op); }

    /// `ReadClipper.clipRead(algorithm)`: applies the queued ops in order (ops that start past the current read
    /// end are skipped, stops are capped at the read end).
    pub fn clip_read(&mut self, algorithm: ClippingRepresentation) -> Read {
        if self.ops.is_empty() { return self.read.clone(); }
        let mut clipped: Option<Read> = None;
        for op in std::mem::take(&mut self.ops) {
            let cur = clipped.as_ref().unwrap_or(self.read);
            let read_length = cur.len() as i32;
            if op.start < read_length {
                let fixed = if op.stop >= read_length { ClippingOp::new(op.start, read_length - 1) } else { op };
                clipped = Some(fixed.apply(algorithm, cur));
            }
        }
        let clipped = clipped.unwrap_or_else(|| self.read.clone());
        if clipped.is_empty() { return empty_read(&clipped); }
        clipped
    }

    /// `ReadClipper.clipByReferenceCoordinates(refStart, refStop, clippingOp)`: exactly one of the two coordinates
    /// must be negative. `ref_start < 0`: clip the left tail up to and including `ref_stop`; `ref_stop < 0`: clip
    /// the right tail from `ref_start` (inclusive).
    pub fn clip_by_reference_coordinates(&mut self, ref_start: i64, ref_stop: i64, clipping_op: ClippingRepresentation) -> Read {
        let read = self.read;
        if read.is_empty() { return read.clone(); }
        if clipping_op == ClippingRepresentation::SoftclipBases && is_unmapped(read) {
            panic!("Cannot soft-clip read {} by reference coordinates because it is unmapped", read.name);
        }
        let len = read.len() as i32;
        let (start, stop);
        if ref_start < 0 {
            if ref_stop < 0 { panic!("Only one of refStart or refStop must be < 0, not both ({ref_start}, {ref_stop})"); }
            start = 0;
            let (idx, op) = get_read_index_for_reference_coordinate_read(read, ref_stop);
            // if refStop falls in a deletion the index is that of the base after the deletion; the stop is
            // inclusive so decrement to avoid overclipping by one base. (Java NPEs when not found.)
            let op = op.expect("clipByReferenceCoordinates: reference coordinate not found in read (NullPointerException in GATK)");
            stop = idx - if op.consumes_read() { 0 } else { 1 };
        } else {
            if ref_stop >= 0 { panic!("Either refStart or refStop must be < 0 ({ref_start}, {ref_stop})"); }
            start = get_read_index_for_reference_coordinate_read(read, ref_start).0;
            stop = len - 1;
        }
        if start == READ_INDEX_NOT_FOUND || stop == READ_INDEX_NOT_FOUND { return read.clone(); }
        if start < 0 || stop > len - 1 { panic!("Trying to clip before the start or after the end of a read"); }
        if start > stop { panic!("START ({start}) > ({stop}) STOP -- this should never happen, please check read: {}", read.name); }
        if start > 0 && stop < len - 1 { panic!("Trying to clip the middle of the read: start {start}, stop {stop}"); }
        self.add_op(ClippingOp::new(start, stop));
        self.clip_read(clipping_op)
    }

    fn hard_clip_both_ends_by_reference_coordinates(&mut self, left: i64, right: i64) -> Read {
        if self.read.is_empty() || left == right { return empty_read(self.read); }
        let left_tail_read = self.clip_by_reference_coordinates(right, -1, ClippingRepresentation::HardclipBases);
        // after clipping one tail, the hard clipping of adjacent deletions may make the left cut index no longer
        // part of the read. In that case, clip the read entirely.
        if left > get_end(&left_tail_read) { return empty_read(self.read); }
        ReadClipper::new(&left_tail_read).clip_by_reference_coordinates(-1, left, ClippingRepresentation::HardclipBases)
    }

    fn soft_clip_both_ends_by_reference_coordinates(&mut self, left: i64, right: i64) -> Read {
        if self.read.is_empty() { return empty_read(self.read); }
        if left == right { return empty_read(self.read); }
        let left_tail_read = self.clip_by_reference_coordinates(right, -1, ClippingRepresentation::SoftclipBases);
        if left > get_end(&left_tail_read) { return empty_read(self.read); }
        ReadClipper::new(&left_tail_read).clip_by_reference_coordinates(-1, left, ClippingRepresentation::SoftclipBases)
    }

    fn clip_low_qual_ends(&mut self, algorithm: ClippingRepresentation, low_qual: u8) -> Read {
        let read = self.read;
        if read.is_empty() { return read.clone(); }
        let read_length = read.len() as i32;
        let mut left_clip_index: i32 = 0;
        let mut right_clip_index: i32 = read_length - 1;
        // check how far we can clip both sides
        while right_clip_index >= 0 && read.quals[right_clip_index as usize] <= low_qual { right_clip_index -= 1; }
        while left_clip_index < read_length && read.quals[left_clip_index as usize] <= low_qual { left_clip_index += 1; }
        // if the entire read should be clipped, then return an empty read.
        if left_clip_index > right_clip_index { return empty_read(read); }
        if right_clip_index < read_length - 1 { self.add_op(ClippingOp::new(right_clip_index + 1, read_length - 1)); }
        if left_clip_index > 0 { self.add_op(ClippingOp::new(0, left_clip_index - 1)); }
        self.clip_read(algorithm)
    }

    fn hard_clip_soft_clipped_bases(&mut self) -> Read {
        let read = self.read;
        if read.is_empty() { return read.clone(); }
        let mut read_index: i32 = 0;
        let mut cut_left: i32 = -1;   // last position to hard clip on the left (inclusive)
        let mut cut_right: i32 = -1;  // first position to hard clip on the right (inclusive)
        let mut right_tail = false;
        for ce in &read.cigar {
            if ce.op == CigarOp::S {
                if right_tail { cut_right = read_index; } else { cut_left = read_index + ce.len as i32 - 1; }
            } else if ce.op != CigarOp::H {
                right_tail = true;
            }
            if ce.op.consumes_read() { read_index += ce.len as i32; }
        }
        // It is extremely important that we cut the (right) end first otherwise the read coordinates change.
        if cut_right >= 0 {
            cut_right -= self.extra_bases_to_clip;
            self.add_op(ClippingOp::new(cut_right, read.len() as i32 - 1));
        }
        if cut_left >= 0 {
            cut_left += self.extra_bases_to_clip;
            self.add_op(ClippingOp::new(0, cut_left));
        }
        self.clip_read(ClippingRepresentation::HardclipBases)
    }
}

// ---- static entry points ------------------------------------------------------------------------------------

/// `ReadClipper.hardClipByReferenceCoordinatesLeftTail(read, refStop)`: hard clip everything up to and including
/// reference position `ref_stop`.
pub fn hard_clip_by_reference_coordinates_left_tail(read: &Read, ref_stop: i64) -> Read {
    ReadClipper::new(read).clip_by_reference_coordinates(-1, ref_stop, ClippingRepresentation::HardclipBases)
}
/// `ReadClipper.hardClipByReferenceCoordinatesRightTail(read, refStart)`: hard clip from reference position
/// `ref_start` (inclusive) to the end.
pub fn hard_clip_by_reference_coordinates_right_tail(read: &Read, ref_start: i64) -> Read {
    ReadClipper::new(read).clip_by_reference_coordinates(ref_start, -1, ClippingRepresentation::HardclipBases)
}
/// `ReadClipper.hardClipByReferenceCoordinates(refStart, refStop)` (protected instance method in Java).
pub fn hard_clip_by_reference_coordinates(read: &Read, ref_start: i64, ref_stop: i64) -> Read {
    ReadClipper::new(read).clip_by_reference_coordinates(ref_start, ref_stop, ClippingRepresentation::HardclipBases)
}
/// `ReadClipper.softClipByReferenceCoordinates(refStart, refStop)` (protected instance method in Java).
pub fn soft_clip_by_reference_coordinates(read: &Read, ref_start: i64, ref_stop: i64) -> Read {
    ReadClipper::new(read).clip_by_reference_coordinates(ref_start, ref_stop, ClippingRepresentation::SoftclipBases)
}
/// `ReadClipper.hardClipBothEndsByReferenceCoordinates(read, left, right)`: clip `..=left` and `right..`.
pub fn hard_clip_both_ends_by_reference_coordinates(read: &Read, left: i64, right: i64) -> Read {
    ReadClipper::new(read).hard_clip_both_ends_by_reference_coordinates(left, right)
}
/// `ReadClipper.softClipBothEndsByReferenceCoordinates(read, left, right)`
pub fn soft_clip_both_ends_by_reference_coordinates(read: &Read, left: i64, right: i64) -> Read {
    ReadClipper::new(read).soft_clip_both_ends_by_reference_coordinates(left, right)
}
/// `ReadClipper.clipLowQualEnds(read, lowQual, algorithm)`: clip both ends while base quality <= `low_qual`.
pub fn clip_low_qual_ends(read: &Read, low_qual: u8, algorithm: ClippingRepresentation) -> Read {
    ReadClipper::new(read).clip_low_qual_ends(algorithm, low_qual)
}
/// `ReadClipper.hardClipLowQualEnds(read, lowQual)`
pub fn hard_clip_low_qual_ends(read: &Read, low_qual: u8) -> Read { clip_low_qual_ends(read, low_qual, ClippingRepresentation::HardclipBases) }
/// `ReadClipper.softClipLowQualEnds(read, lowQual)`
pub fn soft_clip_low_qual_ends(read: &Read, low_qual: u8) -> Read { clip_low_qual_ends(read, low_qual, ClippingRepresentation::SoftclipBases) }
/// `ReadClipper.hardClipSoftClippedBases(read)`
pub fn hard_clip_soft_clipped_bases(read: &Read) -> Read { ReadClipper::new(read).hard_clip_soft_clipped_bases() }
/// `ReadClipper.hardClipSoftClippedBases(read, clipExtraBases)`
pub fn hard_clip_soft_clipped_bases_extra(read: &Read, clip_extra_bases: i32) -> Read {
    ReadClipper::with_extra_bases(read, clip_extra_bases).hard_clip_soft_clipped_bases()
}

/// `ReadClipper.hardClipToRegion(read, refStart, refStop)`: hard clip to the closed reference interval; reads not
/// overlapping it become empty reads.
pub fn hard_clip_to_region(read: &Read, ref_start: i64, ref_stop: i64) -> Read {
    let alignment_start = get_start(read);
    let alignment_stop = get_end(read);
    if alignment_start <= ref_stop && alignment_stop >= ref_start {
        if alignment_start < ref_start && alignment_stop > ref_stop {
            hard_clip_both_ends_by_reference_coordinates(read, ref_start - 1, ref_stop + 1)
        } else if alignment_start < ref_start {
            hard_clip_by_reference_coordinates_left_tail(read, ref_start - 1)
        } else if alignment_stop > ref_stop {
            hard_clip_by_reference_coordinates_right_tail(read, ref_stop + 1)
        } else {
            read.clone()
        }
    } else {
        empty_read(read)
    }
}

/// `ReadClipper.hardClipAdaptorSequence(read)`
pub fn hard_clip_adaptor_sequence(read: &Read) -> Read {
    let adaptor_boundary = get_adaptor_boundary(read);
    if adaptor_boundary == CANNOT_COMPUTE_ADAPTOR_BOUNDARY || !is_inside_read(read, adaptor_boundary as i64) {
        return read.clone();
    }
    if read.is_reverse() { hard_clip_by_reference_coordinates_left_tail(read, adaptor_boundary as i64) }
    else { hard_clip_by_reference_coordinates_right_tail(read, adaptor_boundary as i64) }
}

/// `ReadClipper.revertSoftClippedBases(read)`: soft clips become M; start moves to the soft start (bases that
/// would fall before position 1 are hard clipped and the start set to 1).
pub fn revert_soft_clipped_bases(read: &Read) -> Read {
    if read.is_empty() { return read.clone(); }
    let mut c = ReadClipper::new(read);
    c.add_op(ClippingOp::new(0, 0));
    c.clip_read(ClippingRepresentation::RevertSoftclippedBases)
}

/// `ReadClipper.softClipToRegionIncludingClippedBases(read, refStart, refStop)`
pub fn soft_clip_to_region_including_clipped_bases(read: &Read, ref_start: i64, ref_stop: i64) -> Read {
    let start = get_unclipped_start(read);
    let stop = start + count_ref_bases_and_clips(&read.cigar, 0, read.cigar.len()) as i64 - 1;
    if start <= ref_stop && stop >= ref_start {
        if start < ref_start && stop > ref_stop {
            soft_clip_both_ends_by_reference_coordinates(read, ref_start - 1, ref_stop + 1)
        } else if start < ref_start {
            soft_clip_by_reference_coordinates(read, -1, ref_start - 1)
        } else if stop > ref_stop {
            soft_clip_by_reference_coordinates(read, ref_stop + 1, -1)
        } else {
            read.clone()
        }
    } else {
        empty_read(read)
    }
}

/// `ReadClipper.softClipByReadCoordinates(read, start, stop)`
pub fn soft_clip_by_read_coordinates(read: &Read, start: i32, stop: i32) -> Read {
    if read.is_empty() { return empty_read(read); }
    if start == 0 && stop == read.len() as i32 - 1 { return empty_read(read); }
    let mut c = ReadClipper::new(read);
    c.add_op(ClippingOp::new(start, stop));
    c.clip_read(ClippingRepresentation::SoftclipBases)
}
