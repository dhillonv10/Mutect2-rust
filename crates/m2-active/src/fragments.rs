//! `AssemblyBasedCallerUtils.cleanOverlappingReadPairs` as called at the top of `Mutect2Engine.callRegion`
//! (`setConflictingToZero = false`, `halfOfPcrSnvQual = pcrSnvQual / 2`, `halfOfPcrIndelQual = pcrIndelQual / 2`),
//! with `FragmentCollection.create` and `FragmentUtils.adjustQualsOfOverlappingPairedFragments`.
//!
//! Why this lives in the traversal crate: GATK mutates the shared read objects in place, the same objects are
//! still referenced by the locus iterator (so later `isActive` calls see the lowered qualities) and by the
//! following assembly regions. The traversal therefore has to apply this step itself, at the same point in
//! time as GATK does.

use crate::local_util::*;
use m2_core::types::*;
use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};

/// FNV-1a: read names are short and the map lives for one region, SipHash is wasted here.
#[derive(Default)]
struct NameHasher(u64);
impl Hasher for NameHasher {
    #[inline] fn write(&mut self, bytes: &[u8]) {
        let mut h = if self.0 == 0 { 0xcbf29ce484222325 } else { self.0 };
        for &b in bytes { h = (h ^ b as u64).wrapping_mul(0x100000001b3); }
        self.0 = h;
    }
    #[inline] fn finish(&self) -> u64 { self.0 }
}
type NameMap<'a> = HashMap<&'a str, usize, BuildHasherDefault<NameHasher>>;

/// `FragmentCollection.create(reads).getOverlappingPairs()` for the reads of ONE sample (`reads` are in region
/// order); returns index pairs (first-seen read, later read).
fn overlapping_pairs<'a>(reads: impl Iterator<Item = (usize, &'a Read)>) -> Vec<(usize, usize)> {
    let mut name_map: NameMap<'a> = NameMap::default();
    let mut out = Vec::new();
    for (i, read) in reads {
        if !read.is_paired() || mate_is_unmapped(read) || get_mate_start(read) == 0 || get_mate_start(read) > read.end() {
            continue; // singleton
        }
        match name_map.remove(read.name.as_str()) {
            Some(pe1) => out.push((pe1, i)),
            None => { name_map.insert(read.name.as_str(), i); }
        }
    }
    out
}

/// `FragmentUtils.adjustQualsOfOverlappingPairedFragments(pair, false, OptionalInt.of(half_snv), half_indel)`
pub fn adjust_quals_of_overlapping_paired_fragments(left: &mut Read, right: &mut Read, half_of_pcr_snv_qual: i32, half_of_pcr_indel_qual: Option<i32>) {
    let in_order = get_soft_start(left) < get_soft_start(right);
    let (first, second) = if in_order { (left, right) } else { (right, left) };
    if first.end() < second.start || first.tid != second.tid { return; }
    let Some((offset, operator)) = get_read_index_for_reference_coordinate(get_soft_start(first), &first.cigar, second.start) else { return };
    if operator.is_clipping() { return; }
    // Java does not check these three lookups for READ_INDEX_NOT_FOUND; they always succeed for mapped reads
    let Some((first_read_end_base, _)) = get_read_index_for_reference_coordinate(get_soft_start(first), &first.cigar, first.end()) else { return };
    let Some((second_read_end_base, _)) = get_read_index_for_reference_coordinate(get_soft_start(second), &second.cigar, second.end()) else { return };
    let first_read_stop = offset as i64;
    let Some((second_offset, _)) = get_read_index_for_reference_coordinate(get_soft_start(second), &second.cigar, second.start) else { return };
    let second_offset = second_offset as i64;
    let num_overlapping_bases = (first_read_end_base as i64 - first_read_stop).min(second_read_end_base as i64 - second_offset) + 1;
    if num_overlapping_bases <= 0 { return_after_indel(first, second, half_of_pcr_indel_qual); return; }
    let n = num_overlapping_bases as usize;
    let (fs, so) = (first_read_stop as usize, second_offset as usize);
    if fs + n > first.bases.len() || so + n > second.bases.len() || fs + n > first.quals.len() || so + n > second.quals.len() { return; }
    let half = half_of_pcr_snv_qual;
    for i in 0..n {
        if first.bases[fs + i] == second.bases[so + i] {
            first.quals[fs + i] = (first.quals[fs + i] as i32).min(half) as u8;
            second.quals[so + i] = (second.quals[so + i] as i32).min(half) as u8;
        }
        // setConflictingToZero == false: mismatching bases keep their qualities
    }
    // [engine-b] with a flow engine the indel quality slots hold the tp / t0 tags (bam_input::flow_tags), not BI / BD
    if let Some(max_indel_qual) = half_of_pcr_indel_qual.filter(|_| !crate::bam_input::flow_tags::enabled()) {
        let cap = |r: &mut Read, from: usize| {
            let len = r.quals.len();
            for quals in [&mut r.base_ins_quals, &mut r.base_del_quals] {
                // ReadUtils.getBaseInsertionQualities / getBaseDeletionQualities: flat Q45 when absent
                let q = quals.get_or_insert_with(|| vec![DEFAULT_INSERTION_DELETION_QUAL; len]);
                for v in q[from..from + n].iter_mut() { *v = (*v as i32).min(max_indel_qual) as u8; }
            }
        };
        cap(first, fs);
        cap(second, so);
    }
}

/// With zero overlapping bases Java still writes the (unchanged, default Q45) indel quality arrays back to both
/// reads when `halfOfPcrIndelQual` is present, which materialises the BI/BD attributes.
fn return_after_indel(first: &mut Read, second: &mut Read, half_of_pcr_indel_qual: Option<i32>) {
    if half_of_pcr_indel_qual.is_some() && !crate::bam_input::flow_tags::enabled() {
        for r in [first, second] {
            let len = r.quals.len();
            r.base_ins_quals.get_or_insert_with(|| vec![DEFAULT_INSERTION_DELETION_QUAL; len]);
            r.base_del_quals.get_or_insert_with(|| vec![DEFAULT_INSERTION_DELETION_QUAL; len]);
        }
    }
}

/// `AssemblyBasedCallerUtils.cleanOverlappingReadPairs(reads, samplesList, header, false, OptionalInt.of(pcr_snv_qual / 2),
/// OptionalInt.of(pcr_indel_qual / 2))` on a slice of owned reads (in region order). Idempotent.
pub fn clean_overlapping_read_pairs(reads: &mut [Read], pcr_snv_qual: i32, pcr_indel_qual: i32) {
    let pairs = pairs_by_sample(reads.iter().enumerate());
    for (a, b) in pairs {
        debug_assert!(a < b);
        let (lo, hi) = reads.split_at_mut(b);
        adjust_quals_of_overlapping_paired_fragments(&mut lo[a], &mut hi[0], pcr_snv_qual / 2, Some(pcr_indel_qual / 2));
    }
}

/// overlapping pairs of every sample (the per-sample lists preserve region order; the order in which samples are
/// processed does not matter because pairs never span samples and each adjustment is a min())
pub(crate) fn pairs_by_sample<'a>(reads: impl Iterator<Item = (usize, &'a Read)> + Clone) -> Vec<(usize, usize)> {
    let mut samples: Vec<u16> = reads.clone().map(|(_, r)| r.sample).collect();
    samples.sort_unstable();
    samples.dedup();
    let mut out = Vec::new();
    for s in samples {
        out.extend(overlapping_pairs(reads.clone().filter(|(_, r)| r.sample == s)));
    }
    out
}
