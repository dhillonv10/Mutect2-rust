//! `Mutect2Engine.isActive(...)` and its helpers (`PileupQualBuffer`, `getCurrentOrFollowingIndelLength`,
//! `indelQual`, `isNextToUsefulSoftClip`, callable-site counting), default code path:
//! no pileup detection, no mutect3 training mode. Germline-resource, panel-of-normals and given-alleles
//! (`--alleles`) lookups are available through the [`LocusResources`] hook; F1R2 collection is in `f1r2.rs`.

use crate::libs::{AlignmentContext, LocusIteratorByState, PileupElement};
use crate::local_util::*;
use crate::params::Params;
use crate::store::ReadStore;
use m2_core::types::*;

/// `Mutect2Engine.INDEL_START_QUAL`
pub const INDEL_START_QUAL: i32 = 30;
/// `Mutect2Engine.INDEL_CONTINUATION_QUAL`
pub const INDEL_CONTINUATION_QUAL: i32 = 10;
/// `Mutect2Engine.MAX_ALT_FRACTION_IN_NORMAL`
pub const MAX_ALT_FRACTION_IN_NORMAL: f64 = 0.3;
/// `Mutect2Engine.MAX_NORMAL_QUAL_SUM`
pub const MAX_NORMAL_QUAL_SUM: i64 = 100;
/// `Mutect2Engine.MINIMUM_BASE_QUALITY` (for active region determination)
pub const MINIMUM_BASE_QUALITY: u8 = 6;
/// `QualityUtils.MAX_QUAL`
const MAX_QUAL: f64 = 254.0;

const OTHER_SUBSTITUTION: usize = 4;
const INDEL: usize = 5;

/// One ALT allele of a germline-resource record overlapping a locus (what `isActive` looks at).
#[derive(Clone, Copy, Debug)]
pub struct GermlineAllele {
    /// population allele frequency (INFO/AF of this ALT; 0.0 if missing)
    pub af: f64,
    /// length of the record's REF allele
    pub ref_len: usize,
    /// length of this ALT allele
    pub alt_len: usize,
    /// first base of the record's REF allele (GATK compares the tumor's substitution base with THIS base -
    /// `germlineRef.getBases()[0]` - which looks like a bug but is ported as is)
    pub ref_first_base: u8,
}

/// Plug-in point for the per-locus lookups `isActive` performs when a germline resource (`--germline-resource`,
/// tumor-only mode) and/or a panel of normals (`--panel-of-normals`) is given. The default (no resources) is `None`.
pub trait LocusResources: Send {
    /// ALT alleles of all germline-resource variants overlapping the locus (`features.getValues(MTAC.germlineResource, refInterval)`),
    /// in file order / ALT order.
    fn germline_alleles(&mut self, tid: i32, pos: i64) -> Vec<GermlineAllele>;
    /// true if any panel-of-normals record overlaps the locus.
    fn in_pon(&mut self, tid: i32, pos: i64) -> bool;
    /// An independent instance answering the same queries, for use on another thread. The multi-threaded
    /// traversal needs one per worker; the default (`None`) makes a traversal with resources single-threaded.
    /// Lookups must not depend on the order in which loci are queried.
    fn try_clone(&self) -> Option<Box<dyn LocusResources>> { None }
    /// Force-calling (`--alleles`): true if the locus is covered by a record of the given-alleles VCF that counts
    /// for `isActive`, i.e. `features.getValues(MTAC.alleles, ref).stream().anyMatch(vc -> MTAC.forceCallFiltered ||
    /// vc.isNotFiltered())` - any record whose span (start .. end, as htsjdk computes it) contains `pos` and that
    /// is unfiltered (or any record at all with `--force-call-filtered-alleles`). Such a locus is active
    /// (probability 1) whatever the pileup, even without reads; it is not counted as callable and no F1R2
    /// counts are taken there. Default: no given alleles.
    fn is_forced_active(&mut self, _tid: i32, _pos: i64) -> bool { false }
    /// The smallest locus `>= from` on contig `tid` for which [`LocusResources::is_forced_active`] is true, if
    /// any. Must be consistent with `is_forced_active`; the traversal uses it to step over read-free stretches
    /// and to place the chunk boundaries of the parallel mode. Default: none.
    fn next_forced_active(&mut self, _tid: i32, _from: i64) -> Option<i64> { None }
}

/// `Mutect2Engine.PileupQualBuffer`
#[derive(Clone, Debug, Default)]
struct PileupQualBuffer { buffers: [Vec<u8>; 6], size: usize }

impl PileupQualBuffer {
    fn clear(&mut self) { for b in self.buffers.iter_mut() { b.clear(); } self.size = 0; }
    fn qual_sum(&self, index: usize) -> i64 { self.buffers[index].iter().map(|&q| q as i64).sum() }
    /// `likeliestIndexAndQuals` (index of the first buffer with the strictly largest qual sum; 0 if all empty)
    fn likeliest_index(&self) -> usize {
        let mut best_index = 0;
        let mut best_sum = 0i64;
        for n in 0..6 {
            let sum = self.qual_sum(n);
            if sum > best_sum { best_sum = sum; best_index = n; }
        }
        best_index
    }
}

/// `Mutect2Engine.indelQual`
#[inline]
fn indel_qual(indel_length: i32) -> u8 { (INDEL_START_QUAL + (indel_length - 1) * INDEL_CONTINUATION_QUAL).min(i8::MAX as i32) as u8 }

/// `Mutect2Engine.getCurrentOrFollowingIndelLength`:
/// `pe.isDeletion() ? pe.getCurrentCigarElement().getLength() : pe.getLengthOfImmediatelyFollowingIndel()`
#[inline]
fn current_or_following_indel_length(cigar: &[CigarElement], pe: &PileupElement) -> i32 {
    let ci = pe.cigar_index as usize;
    let cur = pe.current;
    if cur.op == CigarOp::D { return cur.len as i32; }
    if pe.offset_in_cigar != cur.len - 1 { return 0; } // !atEndOfCurrentCigar
    // isBeforeDeletionStart: next ON-GENOME element (M, =, X, D) is a deletion
    for e in &cigar[ci + 1..] {
        if matches!(e.op, CigarOp::M | CigarOp::Eq | CigarOp::X | CigarOp::D) {
            if e.op == CigarOp::D { return e.len as i32; }
            break;
        }
    }
    // isBeforeInsertion: the adjacent element is an insertion
    match cigar.get(ci + 1) { Some(e) if e.op == CigarOp::I => e.len as i32, _ => 0 }
}

/// `Mutect2Engine.isNextToUsefulSoftClip`
#[inline]
fn is_next_to_useful_soft_clip(read: &Read, pe: &PileupElement, qual: u8) -> bool {
    if qual <= MINIMUM_BASE_QUALITY { return false; }
    let ci = pe.cigar_index as usize;
    let cur = pe.current;
    let offset = pe.offset as usize;
    let before_soft_clip = pe.offset_in_cigar == cur.len - 1 && matches!(read.cigar.get(ci + 1), Some(e) if e.op == CigarOp::S);
    if before_soft_clip && read.quals[offset + 1] > MINIMUM_BASE_QUALITY { return true; }
    let after_soft_clip = pe.offset_in_cigar == 0 && ci > 0 && read.cigar[ci - 1].op == CigarOp::S;
    after_soft_clip && read.quals[offset - 1] > MINIMUM_BASE_QUALITY
}

/// Could lowering the base qualities of `read` from `read.quals` to `quals_after` (what
/// `cleanOverlappingReadPairs` does: `min(q, pcr_snv_qual / 2)` on some bases) change the result of
/// [`MutectActivityEvaluator::is_active`] at any locus after `after_locus`?
///
/// This mirrors how `accumulate_quals` uses base qualities and must be kept in sync with it:
/// * the soft-clip test only compares qualities with `MINIMUM_BASE_QUALITY`, which a cap above that value
///   cannot change;
/// * otherwise a quality only enters through a base that differs from the reference, and there it is already
///   capped at `pcr_snv_qual / 2` when the locus lies inside the mate according to `overlaps_mate`.
/// So the answer is yes only for a changed quality on a non-reference base outside that mate window
/// (conservative: deletions / bases next to indels, whose quality is not used at all, are not excluded).
pub(crate) fn lowered_quals_could_change_activity(read: &Read, quals_after: &[u8], after_locus: i64, contig: &[u8], pcr_snv_qual: i32) -> bool {
    if read.quals == quals_after { return false; }
    if pcr_snv_qual / 2 <= MINIMUM_BASE_QUALITY as i32 || read.quals.len() != quals_after.len() { return true; }
    let mate_start = if !read.is_proper_pair() || mate_is_unmapped(read) { i32::MAX as i64 } else { get_mate_start(read) };
    let (mut pos, mut offset) = (read.start, 0usize);
    for e in &read.cigar {
        let len = e.len as usize;
        match e.op {
            CigarOp::M | CigarOp::Eq | CigarOp::X => {
                for k in 0..len {
                    let (p, i) = (pos + k as i64, offset + k);
                    if p <= after_locus || i >= quals_after.len() || read.quals[i] == quals_after[i] { continue; }
                    let ref_base = contig.get((p - 1) as usize).copied().unwrap_or(b'N');
                    let overlaps_mate = mate_start <= p && p < mate_start + read.bases.len() as i64;
                    if read.bases[i] != ref_base && !overlaps_mate { return true; }
                }
                pos += len as i64;
                offset += len;
            }
            CigarOp::I | CigarOp::S => offset += len,
            CigarOp::D | CigarOp::N => pos += len as i64,
            CigarOp::H | CigarOp::P => {}
        }
    }
    false
}

/// The pileup at one locus as `isActive` sees it.
pub(crate) trait Pileup {
    /// number of elements (all samples)
    fn len(&self) -> usize;
    /// the elements of the tumor (`want_normal == false`) or of the normal samples, in pileup order
    fn for_each<F: FnMut(&Read, &PileupElement)>(&self, is_normal: &[bool], want_normal: bool, f: F);
}

/// A materialised `AlignmentContext`.
struct ContextPileup<'a> { ctx: &'a AlignmentContext, store: &'a ReadStore }
impl Pileup for ContextPileup<'_> {
    fn len(&self) -> usize { self.ctx.elements.len() }
    #[inline]
    fn for_each<F: FnMut(&Read, &PileupElement)>(&self, is_normal: &[bool], want_normal: bool, mut f: F) {
        for pe in &self.ctx.elements {
            let read = self.store.get(pe.read_id);
            if is_normal[read.sample as usize] != want_normal { continue; }
            f(read, pe);
        }
    }
}

/// The read states of the locus iterator at its current locus, looked at in place (no `AlignmentContext`).
pub(crate) struct StatePileup<'a> { pub libs: &'a LocusIteratorByState, pub store: &'a ReadStore, pub pos: i64, pub size: usize }
impl Pileup for StatePileup<'_> {
    fn len(&self) -> usize { self.size }
    #[inline]
    fn for_each<F: FnMut(&Read, &PileupElement)>(&self, is_normal: &[bool], want_normal: bool, mut f: F) {
        // the read states are kept per sample, in canonical sample order
        for sample in 0..self.libs.n_samples() {
            if is_normal[sample] != want_normal { continue; }
            self.libs.for_each_element_of_sample(sample, self.pos, |pe| f(self.store.get(pe.read_id), pe));
        }
    }
}

/// The `AssemblyRegionEvaluator` of Mutect2.
pub struct MutectActivityEvaluator {
    /// per sample index: is it one of the `-normal` samples
    is_normal: Vec<bool>,
    has_normal: bool,
    min_callable_depth: usize,
    pcr_snv_qual: i32,
    correction: f64,
    initial_log_odds: f64,
    genotype_germline_sites: bool,
    mutect3_training_mode: bool,
    genotype_pon_sites: bool,
    max_population_allele_frequency: f64,
    tumor: PileupQualBuffer,
    normal: PileupQualBuffer,
    math: LlrMath,
    resources: Option<Box<dyn LocusResources>>,
    /// `Mutect2Engine.f1R2CountsCollector` (`--f1r2-tar-gz`)
    f1r2: Option<crate::f1r2::F1r2Collector>,
    /// false while the parallel mode pre-computes activity on reads whose qualities are not yet in the state
    /// GATK would see (the counts are then taken when the chunk is replayed by the serial engine)
    pub(crate) f1r2_collecting: bool,
    /// `Mutect2Engine.callableSites` (written to the `.stats` file as "callable")
    pub callable_sites: u64,
}

impl MutectActivityEvaluator {
    pub fn new(is_normal: Vec<bool>, p: &Params) -> Self {
        MutectActivityEvaluator {
            has_normal: is_normal.iter().any(|&b| b),
            is_normal,
            min_callable_depth: p.callable_depth,
            pcr_snv_qual: p.pcr_snv_qual,
            correction: p.multiple_substitution_base_qual_correction as f64,
            initial_log_odds: p.initial_tumor_log10_odds * std::f64::consts::LN_10, // MathUtils.log10ToLog
            genotype_germline_sites: p.genotype_germline_sites,
            mutect3_training_mode: p.mutect3_training_mode,
            genotype_pon_sites: p.genotype_pon_sites,
            max_population_allele_frequency: p.max_population_allele_frequency,
            tumor: PileupQualBuffer::default(),
            normal: PileupQualBuffer::default(),
            math: LlrMath::new(),
            resources: None,
            f1r2: None,
            f1r2_collecting: true,
            callable_sites: 0,
        }
    }

    /// Switch on F1R2 collection for the tumor samples (`samples`: all sample names in canonical order).
    pub(crate) fn enable_f1r2(&mut self, params: crate::f1r2::F1r2Params, samples: &[String]) {
        self.f1r2 = Some(crate::f1r2::F1r2Collector::new(params, samples, &self.is_normal));
    }
    pub(crate) fn has_f1r2(&self) -> bool { self.f1r2.is_some() }
    /// The F1R2 counts collected since the last call (None if collection is off).
    pub(crate) fn take_f1r2(&mut self) -> Option<crate::f1r2::F1r2Counts> { self.f1r2.as_mut().map(|c| c.take()) }
    pub(crate) fn drain_f1r2_alt(&mut self) -> Option<Vec<Vec<crate::f1r2::AltSiteRecord>>> { self.f1r2.as_mut().map(|c| c.drain_alt()) }

    /// `forceCallingAllelesPresent && features.getValues(MTAC.alleles, ref)...anyMatch(...)`: the first statement
    /// of `Mutect2Engine.isActive`, evaluated for every locus (also those without reads).
    #[inline]
    pub(crate) fn is_forced_active(&mut self, tid: i32, pos: i64) -> bool {
        match self.resources.as_mut() { Some(r) => r.is_forced_active(tid, pos), None => false }
    }
    /// See [`LocusResources::next_forced_active`].
    #[inline]
    pub(crate) fn next_forced_active(&mut self, tid: i32, from: i64) -> Option<i64> {
        match self.resources.as_mut() { Some(r) => r.next_forced_active(tid, from), None => None }
    }

    pub fn set_resources(&mut self, r: Option<Box<dyn LocusResources>>) { self.resources = r; }
    pub fn has_resources(&self) -> bool { self.resources.is_some() }
    pub(crate) fn clone_resources(&self) -> Option<Box<dyn LocusResources>> { self.resources.as_ref().and_then(|r| r.try_clone()) }

    /// `PileupQualBuffer.accumulateQuals` restricted to the elements of the tumor (`want_normal == false`) or normal
    /// samples (i.e. of `pileup.makeFilteredPileup(...)`). `buf.size` receives the filtered pileup size.
    fn accumulate_quals<P: Pileup>(buf: &mut PileupQualBuffer, is_normal: &[bool], want_normal: bool, pileup: &P, position: i64, ref_base: u8, pcr_error_qual: i32, correction: f64) {
        buf.clear();
        pileup.for_each(is_normal, want_normal, |read, pe| {
            buf.size += 1;
            let indel_length = current_or_following_indel_length(&read.cigar, pe);
            if indel_length > 0 {
                buf.buffers[INDEL].push(indel_qual(indel_length));
                return;
            }
            // not a deletion from here on
            let offset = pe.offset as usize;
            let qual = read.quals[offset];
            let base = read.bases[offset];
            if is_next_to_useful_soft_clip(read, pe, qual) {
                buf.buffers[INDEL].push(indel_qual(1));
            } else if base != ref_base && qual > MINIMUM_BASE_QUALITY {
                let mate_start = if !read.is_proper_pair() || mate_is_unmapped(read) { i32::MAX as i64 } else { get_mate_start(read) };
                // Java int arithmetic: Integer.MAX_VALUE + length overflows, but then mateStart <= position is false anyway
                let overlaps_mate = mate_start <= position && position < mate_start + read.bases.len() as i64;
                let q = if overlaps_mate { (qual as i32).min(pcr_error_qual / 2) as u8 } else { qual };
                // accumulateSubstitution
                let index = simple_base_to_base_index(base);
                if index == -1 {
                    buf.buffers[OTHER_SUBSTITUTION].push(q);
                } else {
                    buf.buffers[index as usize].push((q as f64 + correction).min(MAX_QUAL) as i32 as u8);
                }
            }
        });
    }

    /// `Mutect2Engine.isActive`: returns the activity probability (0.0 or 1.0) of the locus.
    /// `contig`: the (normalised) bases of the whole contig.
    pub(crate) fn is_active(&mut self, ctx: &AlignmentContext, store: &ReadStore, contig: &[u8]) -> f64 {
        self.is_active_pileup(&ContextPileup { ctx, store }, ctx.tid, ctx.pos, contig)
    }

    /// `Mutect2Engine.isActive`: returns the activity probability (0.0 or 1.0) of the locus.
    /// `contig`: the (normalised) bases of the whole contig. The caller has already dealt with forced alleles
    /// ([`MutectActivityEvaluator::is_forced_active`]).
    pub(crate) fn is_active_pileup<P: Pileup>(&mut self, ctx: &P, tid: i32, pos: i64, contig: &[u8]) -> f64 {
        let ref_base = contig.get((pos - 1) as usize).copied().unwrap_or(b'N');
        let pileup_size = ctx.len();
        if pileup_size == 0 { return 0.0; }
        if pileup_size >= self.min_callable_depth { self.callable_sites += 1; }
        // f1R2CountsCollector.ifPresent(collector -> collector.process(tumorPileup, ref))
        if self.f1r2_collecting {
            if let Some(c) = self.f1r2.as_mut() { c.process(ctx, &self.is_normal, pos, contig); }
        }

        Self::accumulate_quals(&mut self.tumor, &self.is_normal, false, ctx, pos, ref_base, self.pcr_snv_qual, self.correction);
        let best_tumor = self.tumor.likeliest_index();
        let alt_quals = &self.tumor.buffers[best_tumor];
        // shortcut: without any alt evidence the log odds are -log(n + 1) <= 0
        if alt_quals.is_empty() && self.initial_log_odds > 0.0 { return 0.0; }
        let tumor_log_odds = self.math.log_likelihood_ratio(self.tumor.size - alt_quals.len(), alt_quals);
        if tumor_log_odds < self.initial_log_odds {
            return 0.0;
        } else if self.mutect3_training_mode {
            // [engine-b] `else if (MTAC.mutect3TrainingDataMode) return new ActivityProfileState(ref.getInterval(), 1.0)`
            return 1.0;
        } else if self.has_normal && !self.genotype_germline_sites {
            Self::accumulate_quals(&mut self.normal, &self.is_normal, true, ctx, pos, ref_base, self.pcr_snv_qual, self.correction);
            let best_normal = self.normal.likeliest_index();
            if best_normal == best_tumor {
                let normal_alt_count = self.normal.buffers[best_normal].len();
                let normal_qual_sum = self.normal.qual_sum(best_normal);
                if (normal_alt_count as f64) > self.normal.size as f64 * MAX_ALT_FRACTION_IN_NORMAL && normal_qual_sum > MAX_NORMAL_QUAL_SUM {
                    return 0.0;
                }
            }
        } else if !self.genotype_germline_sites {
            if let Some(res) = self.resources.as_mut() {
                for g in res.germline_alleles(tid, pos) {
                    if g.af < self.max_population_allele_frequency { continue; }
                    if best_tumor == INDEL && g.alt_len != g.ref_len {
                        return 0.0;
                    } else if best_tumor < OTHER_SUBSTITUTION && g.alt_len == g.ref_len && b"ACGT"[best_tumor] == g.ref_first_base {
                        return 0.0;
                    }
                }
            }
        }
        if !self.genotype_pon_sites {
            if let Some(res) = self.resources.as_mut() {
                if res.in_pon(tid, pos) { return 0.0; }
            }
        }
        // (sic) GATK counts active sites below the callable depth here as well
        if pileup_size < self.min_callable_depth { self.callable_sites += 1; }
        1.0
    }
}
