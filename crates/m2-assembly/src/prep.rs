//! Read preparation before assembly: `AssemblyBasedCallerUtils.cleanOverlappingReadPairs` (+ `FragmentCollection`,
//! `FragmentUtils.adjustQualsOfOverlappingPairedFragments`), `Mutect2Engine.removeUnmarkedDuplicates`,
//! `AssemblyBasedCallerUtils.finalizeRegion`, `ReadCoordinateComparator`.

use crate::params::HUGE_FRAGMENT_LENGTH;
use m2_core::clipping::{hard_clip_adaptor_sequence, hard_clip_low_qual_ends, hard_clip_soft_clipped_bases, hard_clip_to_region, revert_soft_clipped_bases};
use m2_core::read_utils::*;
use m2_core::types::*;
use std::cmp::Ordering;
use std::collections::HashMap;

/// `FragmentCollection.create(reads).getOverlappingPairs()` for the reads of ONE sample (in region order);
/// index pairs (first-seen read, later read).
fn overlapping_pairs(reads: &[Read], sample: u16, out: &mut Vec<(usize, usize)>) {
    let mut name_map: HashMap<&str, usize> = HashMap::new();
    for (i, read) in reads.iter().enumerate() {
        if read.sample != sample { continue; }
        if !read.is_paired() || mate_is_unmapped(read) || get_mate_start(read) == 0 || get_mate_start(read) > get_end(read) {
            continue; // singleton
        }
        match name_map.remove(read.name.as_str()) {
            Some(pe1) => out.push((pe1, i)),
            None => { name_map.insert(read.name.as_str(), i); }
        }
    }
}

/// `FragmentUtils.adjustQualsOfOverlappingPairedFragments(pair, setConflictingToZero = false, OptionalInt.of(halfOfPcrSnvQual),
/// OptionalInt.of(halfOfPcrIndelQual))`
pub fn adjust_quals_of_overlapping_paired_fragments(left: &mut Read, right: &mut Read, half_of_pcr_snv_qual: i32, half_of_pcr_indel_qual: i32) {
    let in_order = get_soft_start(left) < get_soft_start(right);
    let (first, second) = if in_order { (left, right) } else { (right, left) };
    if get_end(first) < get_start(second) || first.tid != second.tid { return; }
    let (offset, operator) = get_read_index_for_reference_coordinate_read(first, get_start(second));
    // no overlap or only overlap in clipped region
    if offset == READ_INDEX_NOT_FOUND || operator.is_none_or(|op| op.is_clipping()) { return; }
    let first_read_end_base = get_read_index_for_reference_coordinate_read(first, get_end(first)).0 as i64;
    let second_read_end_base = get_read_index_for_reference_coordinate_read(second, get_end(second)).0 as i64;
    let first_read_stop = offset as i64;
    // This operation handles softclipped bases in the qual/base array
    let second_offset = get_read_index_for_reference_coordinate_read(second, get_start(second)).0 as i64;
    // Add 1 here because if R1 ends on the same base that R2 starts then there is 1 base of overlap not 0
    let num_overlapping_bases = (first_read_end_base - first_read_stop).min(second_read_end_base - second_offset) + 1;
    let n = num_overlapping_bases.max(0) as usize;
    let (fs, so) = (first_read_stop.max(0) as usize, second_offset.max(0) as usize);
    // Java would throw ArrayIndexOutOfBounds on inconsistent records; leave such pairs alone
    if n > 0 && (first_read_stop < 0 || second_offset < 0 || fs + n > first.bases.len() || so + n > second.bases.len() || fs + n > first.quals.len() || so + n > second.quals.len()) { return; }
    for i in 0..n {
        if first.bases[fs + i] == second.bases[so + i] {
            first.quals[fs + i] = (first.quals[fs + i] as i32).min(half_of_pcr_snv_qual) as u8;
            second.quals[so + i] = (second.quals[so + i] as i32).min(half_of_pcr_snv_qual) as u8;
        }
        // setConflictingToZero == false: mismatching bases keep their qualities
    }
    // halfOfPcrIndelQual is present: the (default Q45 if absent) BI/BD arrays are capped and written back, which
    // materialises them on both reads even when nothing overlaps
    // [engine-b] with a flow engine the indel quality slots hold the tp / t0 tags (m2_core::flow_tags), not BI / BD
    if m2_core::flow_tags::enabled() { return; }
    for (r, from) in [(first, fs), (second, so)] {
        let len = r.quals.len();
        for quals in [&mut r.base_ins_quals, &mut r.base_del_quals] {
            let q = quals.get_or_insert_with(|| vec![DEFAULT_INSERTION_DELETION_QUAL; len]);
            if n > 0 { for v in q[from..from + n].iter_mut() { *v = (*v as i32).min(half_of_pcr_indel_qual) as u8; } }
        }
    }
}

/// `AssemblyBasedCallerUtils.cleanOverlappingReadPairs(reads, samplesList, header, false, OptionalInt.of(pcrSnvQual / 2),
/// OptionalInt.of(pcrIndelQual / 2))`. Idempotent (every adjustment is a `min` with a constant), which matters
/// because GATK applies it to the same read objects once per assembly region they overlap.
///
/// Java walks the samples in `HashMap` order; pairs never span samples so the order is irrelevant.
pub fn clean_overlapping_read_pairs(reads: &mut [Read], pcr_snv_qual: i32, pcr_indel_qual: i32) {
    let mut samples: Vec<u16> = Vec::new();
    for r in reads.iter() { if !samples.contains(&r.sample) { samples.push(r.sample); } }
    let mut pairs = Vec::new();
    for s in samples { overlapping_pairs(reads, s, &mut pairs); }
    for (a, b) in pairs {
        let (lo, hi) = reads.split_at_mut(b);
        adjust_quals_of_overlapping_paired_fragments(&mut lo[a], &mut hi[0], pcr_snv_qual / 2, pcr_indel_qual / 2);
    }
}

/// The equality `AssemblyRegion.removeAll` relies on (`SAMRecord.equals`: every field of the record), on the
/// fields a `Read` carries.
pub fn read_equals(a: &Read, b: &Read) -> bool {
    a.start == b.start && a.flags == b.flags && a.tid == b.tid && a.mapq == b.mapq && a.mate_tid == b.mate_tid && a.mate_start == b.mate_start
        && a.tlen == b.tlen && a.read_group == b.read_group && a.sample == b.sample && a.name == b.name && a.cigar == b.cigar && a.bases == b.bases
        && a.quals == b.quals && a.base_ins_quals == b.base_ins_quals && a.base_del_quals == b.base_del_quals
}

/// `AssemblyRegion.removeAll(readsToRemove)` (`ArrayList.removeAll`): drops every read equal to one of
/// `reads[i]` for `i` in `to_remove`.
pub fn remove_all(reads: &mut Vec<Read>, to_remove: &[usize]) {
    if to_remove.is_empty() { return; }
    let mut remove = vec![false; reads.len()];
    for &i in to_remove { remove[i] = true; }
    // reads equal to a removed read go as well; candidates must at least share name and start
    let mut by_key: HashMap<(&str, i64), Vec<usize>> = HashMap::new();
    for &i in to_remove { by_key.entry((reads[i].name.as_str(), reads[i].start)).or_default().push(i); }
    for i in 0..reads.len() {
        if remove[i] { continue; }
        if let Some(c) = by_key.get(&(reads[i].name.as_str(), reads[i].start)) {
            if c.iter().any(|&j| read_equals(&reads[i], &reads[j])) { remove[i] = true; }
        }
    }
    drop(by_key);
    let mut i = 0;
    reads.retain(|_| { let keep = !remove[i]; i += 1; keep });
}

/// `Mutect2Engine.removeUnmarkedDuplicates(assemblyRegion)`: reads whose mate maps to another contig or
/// implausibly far away are grouped by (sample, +-unclipped start by first/second of pair) and then by mate
/// contig. Java:
/// `duplicates = groups.flatMap(list -> byMateContig(list).flatMap(contigReads -> contigReads.skip(contigReads.size() > list.size() / 2 ? 1 : 0)))`
/// i.e. a mate-contig group holding more than half of its (sample, start) group keeps its first read, every other
/// read of the (sample, start) group is removed.
///
/// The groups are `HashMap`s in Java, but the result is a set of reads to remove, so their iteration order is
/// irrelevant; within a group the reads keep region order.
pub fn remove_unmarked_duplicates(reads: &mut Vec<Read>) {
    let mut possible_duplicates: HashMap<(u16, i64), Vec<usize>> = HashMap::new();
    let mut order: Vec<(u16, i64)> = Vec::new();
    for (i, read) in reads.iter().enumerate() {
        if read.is_paired() && !mate_is_unmapped(read) && (read.mate_tid != get_contig_tid(read) || read.tlen.unsigned_abs() > HUGE_FRAGMENT_LENGTH as u32) {
            let key = (read.sample, (if read.is_first_of_pair() { 1 } else { -1 }) * get_unclipped_start(read));
            let e = possible_duplicates.entry(key).or_default();
            if e.is_empty() { order.push(key); }
            e.push(i);
        }
    }
    if order.is_empty() { return; }
    let mut duplicates: Vec<usize> = Vec::new();
    for key in order {
        let list = &possible_duplicates[&key];
        let mut by_contig: Vec<(i32, Vec<usize>)> = Vec::new();
        for &i in list {
            let c = reads[i].mate_tid;
            match by_contig.iter_mut().find(|(k, _)| *k == c) { Some((_, v)) => v.push(i), None => by_contig.push((c, vec![i])) }
        }
        for (_, contig_reads) in by_contig {
            let skip = if contig_reads.len() > list.len() / 2 { 1 } else { 0 };
            duplicates.extend(contig_reads.into_iter().skip(skip));
        }
    }
    remove_all(reads, &duplicates);
}

/// `GATKRead.getContig()` as a tid: -1 ("null") for unmapped reads
#[inline]
fn get_contig_tid(read: &Read) -> i32 { if is_unmapped(read) { -1 } else { read.tid } }

/// `GATKRead.overlaps(loc)` (`Locatable.overlaps`: same contig and intersecting; false for unmapped reads)
#[inline]
pub fn read_overlaps(read: &Read, loc: &Loc) -> bool {
    !is_unmapped(read) && read.tid == loc.tid && get_start(read) <= loc.end && loc.start <= get_end(read)
}

/// `ReadUtils.getSAMFlagsForRead(read)`
pub fn get_sam_flags_for_read(read: &Read) -> i32 {
    let mut f = 0u16;
    if read.is_paired() { f |= flag::PAIRED; }
    if read.is_proper_pair() { f |= flag::PROPER_PAIR; }
    if is_unmapped(read) { f |= flag::UNMAPPED; }
    if read.is_paired() && mate_is_unmapped(read) { f |= flag::MATE_UNMAPPED; }
    if !is_unmapped(read) && read.is_reverse() { f |= flag::REVERSE; }
    if read.is_paired() && !mate_is_unmapped(read) && read.mate_is_reverse() { f |= flag::MATE_REVERSE; }
    if read.is_first_of_pair() { f |= flag::FIRST; }
    if read.is_second_of_pair() { f |= flag::SECOND; }
    if read.is_secondary() { f |= flag::SECONDARY; }
    if read.fails_vendor_qc() { f |= flag::QCFAIL; }
    if read.is_duplicate() { f |= flag::DUP; }
    if read.is_supplementary() { f |= flag::SUPPLEMENTARY; }
    f as i32
}

/// `ReadCoordinateComparator.compare(first, second)`
pub fn read_coordinate_compare(first: &Read, second: &Read) -> Ordering {
    // compareCoordinates: assigned reference index (-1 = none sorts last), then assigned start
    let c = match (first.tid, second.tid) {
        (-1, -1) => Ordering::Equal,
        (-1, _) => Ordering::Greater,
        (_, -1) => Ordering::Less,
        (a, b) => a.cmp(&b).then_with(|| first.start.cmp(&second.start)),
    };
    if c != Ordering::Equal { return c; }
    // This is done to mimic SAMRecordCoordinateComparator's behavior
    if first.is_reverse() != second.is_reverse() { return if first.is_reverse() { Ordering::Greater } else { Ordering::Less }; }
    // String.compareTo: UTF-16 code unit order; identical to byte order for ASCII read names
    let c = first.name.as_bytes().cmp(second.name.as_bytes());
    if c != Ordering::Equal { return c; }
    let c = get_sam_flags_for_read(first).cmp(&get_sam_flags_for_read(second));
    if c != Ordering::Equal { return c; }
    let c = first.mapq.cmp(&second.mapq);
    if c != Ordering::Equal { return c; }
    if first.is_paired() && second.is_paired() {
        // ReadUtils.getMateReferenceIndex: -1 when the mate is unmapped; getMateStart: 0 when the mate is unmapped
        let m = |r: &Read| if mate_is_unmapped(r) { -1 } else { r.mate_tid };
        let c = m(first).cmp(&m(second));
        if c != Ordering::Equal { return c; }
        let c = get_mate_start(first).cmp(&get_mate_start(second));
        if c != Ordering::Equal { return c; }
    }
    first.tlen.cmp(&second.tlen)
}

/// `min_tail_quality` value for "no tail clipping" (`--min-base-quality-score 0`: the Java tail quality is -1)
pub const NO_TAIL_CLIP: u8 = u8::MAX;

/// `AssemblyBasedCallerUtils.finalizeRegion(region, errorCorrectReads = false, dontUseSoftClippedBases = false,
/// minTailQuality, header, samplesList, correctOverlappingBaseQualities = false, softClipLowQualityEnds = false,
/// overrideSoftclipFragmentCheck = false, trackHardclippedReads = true)`: the region's new read list.
///
/// The "hard clipped pileup reads" Java also collects are only consumed by pileup detection (off by default) and
/// are not produced.
pub fn finalize_region(reads: &[Read], padded_span: Loc, min_tail_quality: u8) -> Vec<Read> {
    finalize_region_with(reads, padded_span, min_tail_quality, false)
}

/// [`finalize_region`] with `dontUseSoftClippedBases` (`--dont-use-soft-clipped-bases`)
pub fn finalize_region_with(reads: &[Read], padded_span: Loc, min_tail_quality: u8, dont_use_soft_clipped_bases: bool) -> Vec<Read> {
    finalize_region_full(reads, padded_span, min_tail_quality, dont_use_soft_clipped_bases, false, false, false).0
}

/// `AssemblyBasedCallerUtils.finalizeRegion` with all the options Mutect2 can set: `dontUseSoftClippedBases`,
/// `softClipLowQualityEnds` (`--soft-clip-low-quality-ends`), `overrideSoftclipFragmentCheck`
/// (`--override-fragment-softclip-check`) and `trackHardclippedReads`. Returns `(readsToUse,
/// hardClippedReadsToUse)`; the second list (the region's "hard clipped pileup reads", used by pileup detection)
/// is only built with `track_hard_clipped_reads`.
pub fn finalize_region_full(reads: &[Read], padded_span: Loc, min_tail_quality: u8, dont_use_soft_clipped_bases: bool, soft_clip_low_quality_ends: bool,
                            override_soft_clip_fragment_check: bool, track_hard_clipped_reads: bool) -> (Vec<Read>, Vec<Read>) {
    let mut reads_to_use: Vec<Read> = Vec::with_capacity(reads.len());
    let mut hard_clipped_reads_to_use: Vec<Read> = Vec::new();
    // HardClipAndPossiblyAddToCollection
    let add = |read: &Read, out: &mut Vec<Read>| {
        if get_start(read) <= get_end(read) && !is_unmapped(read) {
            let adaptor_clipped_read = hard_clip_adaptor_sequence(read);
            if !adaptor_clipped_read.is_empty() && cigar_read_len(&adaptor_clipped_read.cigar) > 0 {
                let clipped = hard_clip_to_region(&adaptor_clipped_read, padded_span.start, padded_span.end);
                if get_start(&clipped) <= get_end(&clipped) && clipped.len() > 0 && read_overlaps(&adaptor_clipped_read, &padded_span) {
                    out.push(clipped);
                }
            }
        }
    };
    for original_read in reads {
        // TODO unclipping soft clips may introduce bases that aren't in the extended region if the unclipped bases
        // TODO include a deletion w.r.t. the reference.  We must remove kmers that occur before the reference haplotype start
        let read_temp = if dont_use_soft_clipped_bases || !(override_soft_clip_fragment_check || has_well_defined_fragment_size(original_read)) { hard_clip_soft_clipped_bases(original_read) } else { revert_soft_clipped_bases(original_read) };
        // [engine-b] NO_TAIL_CLIP: `(byte)(minBaseQualityScore - 1)` is negative, no base quality is at or below it
        let no_clip = min_tail_quality == NO_TAIL_CLIP;
        let read = if no_clip { read_temp.clone() } else if soft_clip_low_quality_ends { m2_core::clipping::soft_clip_low_qual_ends(&read_temp, min_tail_quality) } else { hard_clip_low_qual_ends(&read_temp, min_tail_quality) };
        add(&read, &mut reads_to_use);
        if track_hard_clipped_reads {
            let hard_clipped_read = if no_clip { hard_clip_soft_clipped_bases(original_read) } else { hard_clip_low_qual_ends(&hard_clip_soft_clipped_bases(original_read), min_tail_quality) };
            add(&hard_clipped_read, &mut hard_clipped_reads_to_use);
        }
    }
    // List.sort is a stable merge sort
    reads_to_use.sort_by(read_coordinate_compare);
    hard_clipped_reads_to_use.sort_by(read_coordinate_compare);
    (reads_to_use, hard_clipped_reads_to_use)
}
