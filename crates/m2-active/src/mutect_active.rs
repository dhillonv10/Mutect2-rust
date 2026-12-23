//! `Mutect2Engine.isActive(...)` and its helpers (`PileupQualBuffer`, `getCurrentOrFollowingIndelLength`,
//! `indelQual`, `isNextToUsefulSoftClip`, callable-site counting), default code path:
//! no forced alleles (`--alleles`), no pileup detection, no f1r2 collection, no mutect3 training mode.
//! Germline-resource and panel-of-normals lookups are available through the [`LocusResources`] hook.

use crate::libs::{AlignmentContext, PileupElement};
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
    let cur = cigar[ci];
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
    let cur = read.cigar[ci];
    let offset = pe.offset as usize;
    let before_soft_clip = pe.offset_in_cigar == cur.len - 1 && matches!(read.cigar.get(ci + 1), Some(e) if e.op == CigarOp::S);
    if before_soft_clip && read.quals[offset + 1] > MINIMUM_BASE_QUALITY { return true; }
    let after_soft_clip = pe.offset_in_cigar == 0 && ci > 0 && read.cigar[ci - 1].op == CigarOp::S;
    after_soft_clip && read.quals[offset - 1] > MINIMUM_BASE_QUALITY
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
    genotype_pon_sites: bool,
    max_population_allele_frequency: f64,
    tumor: PileupQualBuffer,
    normal: PileupQualBuffer,
    math: LlrMath,
    resources: Option<Box<dyn LocusResources>>,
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
            genotype_pon_sites: p.genotype_pon_sites,
            max_population_allele_frequency: p.max_population_allele_frequency,
            tumor: PileupQualBuffer::default(),
            normal: PileupQualBuffer::default(),
            math: LlrMath::new(),
            resources: None,
            callable_sites: 0,
        }
    }

    pub fn set_resources(&mut self, r: Option<Box<dyn LocusResources>>) { self.resources = r; }

    /// `PileupQualBuffer.accumulateQuals` restricted to the elements of the tumor (`want_normal == false`) or normal
    /// samples (i.e. of `pileup.makeFilteredPileup(...)`). `buf.size` receives the filtered pileup size.
    fn accumulate_quals(buf: &mut PileupQualBuffer, is_normal: &[bool], want_normal: bool, ctx: &AlignmentContext, store: &ReadStore, ref_base: u8, pcr_error_qual: i32, correction: f64) {
        buf.clear();
        let position = ctx.pos;
        for pe in &ctx.elements {
            let read = store.get(pe.read_id);
            if is_normal[read.sample as usize] != want_normal { continue; }
            buf.size += 1;
            let indel_length = current_or_following_indel_length(&read.cigar, pe);
            if indel_length > 0 {
                buf.buffers[INDEL].push(indel_qual(indel_length));
                continue;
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
        }
    }

    /// `Mutect2Engine.isActive`: returns the activity probability (0.0 or 1.0) of the locus.
    /// `ref_base` is the (normalised) reference base at the locus.
    pub(crate) fn is_active(&mut self, ctx: &AlignmentContext, store: &ReadStore, ref_base: u8) -> f64 {
        if ctx.elements.is_empty() { return 0.0; }
        let pileup_size = ctx.elements.len();
        if pileup_size >= self.min_callable_depth { self.callable_sites += 1; }

        Self::accumulate_quals(&mut self.tumor, &self.is_normal, false, ctx, store, ref_base, self.pcr_snv_qual, self.correction);
        let best_tumor = self.tumor.likeliest_index();
        let alt_quals = &self.tumor.buffers[best_tumor];
        // shortcut: without any alt evidence the log odds are -log(n + 1) <= 0
        if alt_quals.is_empty() && self.initial_log_odds > 0.0 { return 0.0; }
        let tumor_log_odds = self.math.log_likelihood_ratio(self.tumor.size - alt_quals.len(), alt_quals);
        if tumor_log_odds < self.initial_log_odds {
            return 0.0;
        } else if self.has_normal && !self.genotype_germline_sites {
            Self::accumulate_quals(&mut self.normal, &self.is_normal, true, ctx, store, ref_base, self.pcr_snv_qual, self.correction);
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
                for g in res.germline_alleles(ctx.tid, ctx.pos) {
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
                if res.in_pon(ctx.tid, ctx.pos) { return 0.0; }
            }
        }
        // (sic) GATK counts active sites below the callable depth here as well
        if pileup_size < self.min_callable_depth { self.callable_sites += 1; }
        1.0
    }
}
