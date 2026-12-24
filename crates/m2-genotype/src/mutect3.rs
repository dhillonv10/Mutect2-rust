//! [engine-b] `--mutect3-dataset`: the per-call data of `Mutect3DatasetEngine.addData` (GATK 4.6.1.0) and
//! `FeaturizedReadSets`.
//!
//! `addData` is not a pure function of the call: in `--mutect3-training-mode` the labels depend on a queue of
//! artifact alt counts that is filled and drained in genomic order. The genotyping workers therefore only collect
//! a [`Datum`] per call (thread-local, [`take_pending`]); the writer ([`Writer`]) consumes them in region order,
//! decides the labels and prints, so the files do not depend on the number of threads.
//!
//! Downsampling: GATK shuffles the reads of an allele with `Collections.shuffle(list)`, i.e. an unseeded
//! `java.util.Random`: when an allele has more reads than its limit, GATK's choice differs from run to run and
//! cannot be reproduced. Here the choice is a deterministic function of the site and the allele.

use crate::allele::VAllele;
use crate::annotations::{get_base_quality, get_position};
use crate::engine::{Ev, RegionInput};
use crate::params::GenotypingContext;
use crate::record::{Value, VariantRecord};
use crate::resources::VcfSites;
use m2_core::haplotype::{EventMap, Haplotype};
use m2_core::read_utils;
use m2_core::types::{CigarOp, Read};
use m2_likelihood::{Allele, AlleleLikelihoods, Fragment};
use m2_math::mathutils::log10_to_log;
use m2_math::sw::{SWOverhangStrategy, SmithWatermanAligner, ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS};
use std::cell::RefCell;
use std::collections::{HashMap, VecDeque};
use std::io::Write;
use std::sync::OnceLock;

/// A Java `null` in a read vector (printed as `null` by `String.format("%d", null)`).
pub const NULL: i32 = i32::MIN;
const DEFAULT_BASE_QUALITY: i32 = 25;
const FEATURES_PER_RANGE: usize = 5;
const RANGES: [i32; 4] = [5, 10, 25, 50];
const VERY_BAD_QUAL_THRESHOLD: i8 = 10;
const BAD_QUAL_THRESHOLD: i8 = 20;
const RARE_POPAF_THRESHOLD: f64 = 5.9;
const COMMON_POPAF_THRESHOLD: f64 = 1.0;
const TLOD_THRESHOLD: f64 = 6.0;
/// `Mutect3DatasetEngine.CAPACITY`
pub const CAPACITY: usize = 100000;

/// The settings the genotyping workers need.
pub struct Config {
    /// `--mutect3-training-mode`
    pub training_mode: bool,
    /// `--mutect3-ref-downsample` / `--mutect3-alt-downsample`
    pub max_ref_count: usize,
    pub max_alt_count: usize,
    /// `--mutect3-dataset-mode ULTIMA` (else ILLUMINA)
    pub ultima: bool,
    /// `--mutect3-training-truth`
    pub truth: Option<VcfSites>,
    /// the `si` and `rq` tags of a read (ULTIMA mode)
    pub ultima_tags: Option<fn(&Read) -> (Option<i32>, Option<f32>)>,
}

static CONFIG: OnceLock<Config> = OnceLock::new();
thread_local! { static PENDING: RefCell<Vec<Datum>> = const { RefCell::new(Vec::new()) }; }

/// Turns the collection on (once per process).
pub fn configure(config: Config) { let _ = CONFIG.set(config); }
#[inline] pub fn enabled() -> bool { CONFIG.get().is_some() }
/// The data collected by this thread since the last call, in call order.
pub fn take_pending() -> Vec<Datum> { PENDING.with(|p| std::mem::take(&mut *p.borrow_mut())) }

/// The featurized reads of one allele.
#[derive(Clone, Debug, Default)]
pub struct AlleleReads {
    /// the reads in `bestAllelesBreakingTies` order; already downsampled when the limit is known to the worker
    pub reads: Vec<Vec<i32>>,
    /// alt alleles in training mode (their limit comes from the artifact queue): a shuffled order of `reads`
    pub shuffled: Option<Vec<u32>>,
}

/// Everything `addData` needs from one annotated call.
#[derive(Clone, Debug)]
pub struct Datum {
    /// contig index in the header of the reads (the writer's caller maps it to the best available dictionary)
    pub contig_index: i32,
    pub position: i64,
    pub ref_allele: String,
    pub alt_alleles: Vec<String>,
    /// `ReferenceBases.annotate(ref, vc)`
    pub ref_bases: String,
    pub popafs: Vec<f64>,
    /// the TLOD attribute (log10)
    pub tlods: Vec<f64>,
    /// the NALOD attribute, with a normal sample
    pub nalods: Option<Vec<f64>>,
    pub tumor_ads: Vec<i32>,
    pub normal_ads: Vec<i32>,
    pub has_normal_samples: bool,
    /// with `--mutect3-training-truth`: per alt allele, is it in the truth VCF
    pub truth: Option<Vec<bool>>,
    /// `AssemblyComplexity.annotate(vc, logFragmentLikelihoods, false)`
    pub hec: Vec<i32>,
    pub hapcomp: Vec<i32>,
    pub hapdom: Vec<f64>,
    /// per allele of the call (reference first)
    pub tumor_reads: Vec<AlleleReads>,
}

/// `java.util.Collections.shuffle` (Fisher-Yates from the end) with a SplitMix64 generator seeded by the site.
fn shuffled_order(n: usize, seed: u64) -> Vec<u32> {
    let mut state = seed;
    let mut next = move || {
        state = state.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^ (z >> 31)
    };
    let mut order: Vec<u32> = (0..n as u32).collect();
    for i in (2..=n).rev() {
        let j = (next() % i as u64) as usize;
        order.swap(i - 1, j);
    }
    order
}

/// `Mutect3DatasetEngine.countRepeats(refBases, k)`
fn count_repeats(ref_bases: &[u8], k: usize) -> i32 {
    let big_n = ref_bases.len() as i64;
    let n = (big_n - 1) / 2;
    let k = k as i64;
    assert!(k <= n, "Too few ref bases for given repeat length");
    let b = |i: i64| ref_bases[i as usize];
    let mut front = n + k;
    while front < big_n && b(front) == b(front - k) { front += 1; }
    let mut back = n - 1;
    while back >= 0 && b(back) == b(back + k) { back -= 1; }
    let forward_repeats = (front - back - 1) / k;
    back = n - k;
    while back >= 0 && b(back) == b(back + k) { back -= 1; }
    front = n + 1;
    while front < big_n && b(front) == b(front - k) { front += 1; }
    let backward_repeats = (front - back - 1) / k;
    forward_repeats.max(backward_repeats) as i32
}

/// `FeaturizedReadSets.featurize(read, vc, bestHaplotypes, mutect3DatasetMode, readGroupIndices)`
fn featurize(read: &Read, vc_start: i64, vc_end: i64, haplotype: Option<&[u8]>, cfg: &Config, aligner: &mut SmithWatermanAligner) -> Vec<i32> {
    let mut result: Vec<i32> = Vec::with_capacity(12 + FEATURES_PER_RANGE * RANGES.len());
    // readGroupIndices.get(read.getReadGroup()): read group metadata rather than part of the tensor
    result.push(if read.read_group == u16::MAX { NULL } else { read.read_group as i32 });
    result.push(read.mapq as i32);
    result.push(get_base_quality(read, vc_start).unwrap_or(DEFAULT_BASE_QUALITY));
    result.push(i32::from(read.is_paired() && read.is_first_of_pair()));
    result.push(i32::from(read.is_reverse()));
    let read_position_of_variant_start = get_position(read, vc_start, vc_end).unwrap_or(0);
    result.push(read_position_of_variant_start);
    result.push(read.len() as i32 - read_position_of_variant_start);
    result.push(read.tlen.abs());
    if !cfg.ultima {
        // read.getMateStart() validates the pairing
        assert!(read.is_paired(), "Cannot get mate information for an unpaired read");
        let fragment_start = read_utils::get_mate_start(read).min(read_utils::get_unclipped_start(read));
        let fragment_end = fragment_start + read.tlen.abs() as i64;
        result.push((vc_start - fragment_start) as i32);
        result.push((fragment_end - vc_end) as i32);
    } else {
        let (si, rq) = cfg.ultima_tags.map(|f| f(read)).unwrap_or((None, None));
        result.push(si.unwrap_or(NULL));
        // (int) (1000 * read.getAttributeAsFloat("rq")): float arithmetic; a missing tag is a NullPointerException
        result.push((1000f32 * rq.unwrap_or_else(|| panic!("NullPointerException: read {} has no rq tag (--mutect3-dataset-mode ULTIMA)", read.name))) as i32);
    }
    match haplotype {
        None => {
            result.push(3);
            result.push(2);
            result.extend(std::iter::repeat(0).take(FEATURES_PER_RANGE * RANGES.len()));
        }
        Some(haplotype_bases) => {
            let alignment = aligner.align(haplotype_bases, &read.bases, &ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS, SWOverhangStrategy::SoftClip);
            let cigar = &alignment.cigar;
            let read_start_in_haplotype = alignment.alignment_offset as i64;
            // AlignmentUtils.getMismatchCount(copy, haplotypeBases, alignmentOffset).numMismatches
            let mut mismatch_count = 0i32;
            let (mut read_idx, mut ref_index) = (0usize, read_start_in_haplotype as usize);
            for ce in cigar {
                let len = ce.len as usize;
                match ce.op {
                    CigarOp::X => { mismatch_count += len as i32; ref_index += len; read_idx += len; }
                    CigarOp::Eq => { ref_index += len; read_idx += len; }
                    CigarOp::M => {
                        for _ in 0..len {
                            if ref_index < haplotype_bases.len() && read_idx < read.bases.len() && read.bases[read_idx] != haplotype_bases[ref_index] { mismatch_count += 1; }
                            ref_index += 1;
                            read_idx += 1;
                        }
                    }
                    CigarOp::I | CigarOp::S => read_idx += len,
                    CigarOp::D | CigarOp::N => ref_index += len,
                    CigarOp::H | CigarOp::P => {}
                }
            }
            result.push(mismatch_count);
            result.push(cigar.iter().filter(|e| matches!(e.op, CigarOp::I | CigarOp::D)).count() as i32);

            // AlignmentStateMachine over the read with the read-to-haplotype cigar
            let mut ranged_features = [[0i32; FEATURES_PER_RANGE]; RANGES.len()];
            let (mut read_offset, mut genome_offset) = (-1i64, -1i64);
            for (k, ce) in cigar.iter().enumerate() {
                let len = ce.len as i64;
                match ce.op {
                    CigarOp::H | CigarOp::P => {}
                    CigarOp::I | CigarOp::S => read_offset += len,
                    CigarOp::D | CigarOp::N | CigarOp::M | CigarOp::Eq | CigarOp::X => {
                        let is_deletion = ce.op == CigarOp::D;
                        if is_deletion {
                            assert!(read_offset >= 0, "read starts with deletion");
                            assert!(k + 1 < cigar.len(), "read ends with deletion");
                        }
                        for offset_into_element in 0..len {
                            if matches!(ce.op, CigarOp::M | CigarOp::Eq | CigarOp::X) { read_offset += 1; }
                            genome_offset += 1;
                            let distance_from_variant = (read_offset - read_position_of_variant_start as i64).abs();
                            let Some(range) = RANGES.iter().position(|&r| distance_from_variant <= r as i64) else { continue };
                            let features = &mut ranged_features[range];
                            // pe.isAfterInsertion(): at the start of its cigar element, right after an insertion
                            if offset_into_element == 0 && k > 0 && cigar[k - 1].op == CigarOp::I { features[0] += 1; }
                            if is_deletion {
                                features[1] += 1;
                            } else {
                                let base = read.bases[read_offset as usize];
                                let qual = read.quals[read_offset as usize] as i8;
                                let haplotype_base = haplotype_bases[(genome_offset + read_start_in_haplotype) as usize];
                                if base != haplotype_base { features[2] += 1; }
                                if qual < VERY_BAD_QUAL_THRESHOLD { features[3] += 1; } else if qual < BAD_QUAL_THRESHOLD { features[4] += 1; }
                            }
                        }
                    }
                }
            }
            for f in &ranged_features { result.extend_from_slice(f); }
        }
    }
    result
}

/// Iteration order of a Java `HashSet<String>` / `HashMap<String, _>` filled in the given order.
pub fn java_string_set_order(names: &[&str]) -> Vec<usize> {
    let hashes: Vec<i32> = names.iter().map(|n| m2_likelihood::java_hash::java_string_hash(n)).collect();
    crate::ann_stats::java_hashmap_order(&hashes)
}

/// Is the label of alt `n` possibly not IGNORE in training mode, whatever the state of the artifact queue?
fn may_be_labeled(d: &Datum, n: usize) -> bool {
    let c = classify(d, n);
    c.probable_artifact || c.true_variant || c.unlabeled
}

struct Classification { probable_artifact: bool, true_variant: bool, unlabeled: bool }

/// The queue-independent part of the training-mode label of alt `n`.
fn classify(d: &Datum, n: usize) -> Classification {
    let tumor_depth: i32 = d.tumor_ads.iter().sum();
    let normal_depth: i32 = d.normal_ads.iter().sum();
    let has_normal = normal_depth > 0;
    let tumor_af = d.tumor_ads[n + 1] as f64 / tumor_depth as f64;
    let normal_af = if has_normal { d.normal_ads[n + 1] as f64 / normal_depth as f64 } else { 0.0 };
    let tumor_lod = log10_to_log(d.tlods[n]);
    let likely_seq_error = tumor_lod < TLOD_THRESHOLD;
    let definite_germline = !likely_seq_error && d.popafs[n] < COMMON_POPAF_THRESHOLD && tumor_af > 0.35 && (!has_normal || normal_af > 0.35);
    let true_variant = match &d.truth { Some(t) => t[n], None => definite_germline };
    let probable_artifact = !likely_seq_error && match &d.truth { Some(t) => !t[n], None => tumor_af < 0.2 && d.popafs[n] > RARE_POPAF_THRESHOLD };
    Classification { probable_artifact, true_variant, unlabeled: tumor_lod > 4.0 && tumor_af < 0.3 }
}

/// Called by `callMutations` for every annotated call: `mutect3DatasetEngine.addData(referenceContext,
/// annotatedCall, truthVCs, trimmedLikelihoodsForAnnotation, logFragmentLikelihoods, logLikelihoods, mode)` up to
/// the decisions that depend on the artifact queue.
#[allow(clippy::too_many_arguments)]
pub fn add_data(call: &VariantRecord, merged_start: i64, likelihoods: &AlleleLikelihoods<Ev, VAllele>, haplotype_likelihoods: &AlleleLikelihoods<Ev, impl Allele>,
                reads_by_sample: &[Vec<Read>], fragments_by_sample: &[Vec<Fragment>], haplotypes: &[Haplotype], event_maps: &[EventMap], region: &RegionInput, ctx: &GenotypingContext) {
    let Some(cfg) = CONFIG.get() else { return };
    let n_alleles = call.alleles.len();
    let num_alt = n_alleles - 1;
    let doubles = |key: &str| -> Option<Vec<f64>> { match call.info.get(key) { Some(Value::Doubles(v)) => Some(v.clone()), Some(Value::Double(v)) => Some(vec![*v]), _ => None } };
    let n_samples = ctx.is_normal.len();
    let sum_ads = |normal: bool| -> Vec<i32> {
        let mut ads = vec![0i32; n_alleles];
        for s in (0..n_samples).filter(|&s| ctx.is_normal[s] == normal) {
            let ad = call.genotypes[s].ad.as_ref().expect("NullPointerException: genotype without AD (Mutect3DatasetEngine.sumADsOverSamples)");
            for a in 0..n_alleles { ads[a] += ad[a]; }
        }
        ads
    };
    // ReferenceBases.annotate(ref, vc)
    let w = region.reference_context_window;
    let bases = &region.contig_reference[(w.start - 1) as usize..(w.end as usize).min(region.contig_reference.len())];
    let front = (call.start - w.start - 10).max(0) as usize;
    let end = (front + 21).min(bases.len());
    let mut ref_bases = String::from_utf8_lossy(&bases[front.min(end)..end]).into_owned();
    while ref_bases.len() < 21 { ref_bases.push('N'); }

    // truth alleles: the alleles of the unfiltered truth records that start at the merged variant, on the longest reference
    let truth: Option<Vec<bool>> = cfg.truth.as_ref().map(|sites| {
        let truth_set = sites.records_overlapping(call.tid, merged_start, merged_start);
        let truth_vcs: Vec<_> = truth_set.iter().filter(|r| r.start == merged_start).collect();
        let vc_ref = &call.alleles[0].bases;
        // the longest reference allele, the first one among equally long ones (stable sort)
        let mut longest_ref: &[u8] = vc_ref;
        for r in &truth_vcs { if r.ref_allele.len() > longest_ref.len() { longest_ref = r.ref_allele; } }
        let remap = |allele: &[u8], own_ref: &[u8]| -> Vec<u8> {
            if allele.first() == Some(&b'<') || allele == b"*" || allele == b"." { return allele.to_vec(); }
            let extra = longest_ref.len() - own_ref.len();
            let mut v = allele.to_vec();
            v.extend_from_slice(&longest_ref[longest_ref.len() - extra..]);
            v
        };
        let truth_alleles: Vec<Vec<u8>> = truth_vcs.iter().filter(|r| !r.filtered).flat_map(|r| r.alt_alleles.iter().map(|a| remap(a, r.ref_allele)).collect::<Vec<_>>()).collect();
        call.alleles[1..].iter().map(|a| { let remapped = remap(&a.bases, vc_ref); truth_alleles.contains(&remapped) }).collect()
    });

    let mut datum = Datum {
        contig_index: call.tid,
        position: call.start,
        ref_allele: String::from_utf8_lossy(&call.alleles[0].bases).into_owned(),
        // Allele.getBaseString(): a symbolic allele (<NON_REF> with -ERC) has no bases
        alt_alleles: call.alleles[1..].iter().map(|a| if a.is_symbolic() { String::new() } else { String::from_utf8_lossy(&a.bases).into_owned() }).collect(),
        ref_bases,
        popafs: doubles("POPAF").unwrap_or_default(),
        tlods: doubles("TLOD").unwrap_or_default(),
        nalods: doubles("NALOD"),
        tumor_ads: sum_ads(false),
        normal_ads: sum_ads(true),
        has_normal_samples: ctx.is_normal.iter().any(|&b| b),
        truth,
        hec: Vec::new(), hapcomp: Vec::new(), hapdom: Vec::new(),
        tumor_reads: Vec::new(),
    };
    assert!(datum.popafs.len() >= num_alt && datum.tlods.len() >= num_alt, "ArrayIndexOutOfBoundsException: fewer POPAF / TLOD values than alt alleles (Mutect3DatasetEngine.addData)");
    // training mode: nothing is written for a call whose alleles are all labeled IGNORE
    if cfg.training_mode && !(0..num_alt).any(|n| may_be_labeled(&datum, n)) { return; }

    // AssemblyComplexity.annotate(vc, logFragmentLikelihoods, false)
    let mut counts = vec![0i32; haplotype_likelihoods.number_of_alleles()];
    for b in haplotype_likelihoods.best_alleles_breaking_ties() { if let Some(a) = b.allele_index { counts[a] += 1; } }
    let hap_bases: Vec<&[u8]> = haplotypes.iter().map(|h| h.bases.as_slice()).collect();
    let (hec, hapcomp, hapdom) = crate::ann_ext::assembly_complexity(&call.alleles, call.start, event_maps, &counts, &hap_bases, None);
    datum.hec = hec;
    datum.hapcomp = hapcomp;
    datum.hapdom = hapdom;

    // FeaturizedReadSets.getReadVectors(vc, tumorSamples, likelihoods, logFragmentLikelihoods, ...): the samples are a HashSet
    let tumor: Vec<usize> = (0..n_samples).filter(|&s| !ctx.is_normal[s]).collect();
    let names: Vec<&str> = tumor.iter().map(|&s| ctx.samples[s].as_str()).collect();
    let tumor: Vec<usize> = java_string_set_order(&names).into_iter().map(|k| tumor[k]).collect();
    let mut reads_by_allele: Vec<Vec<&Read>> = vec![Vec::new(); n_alleles];
    for &s in &tumor {
        let evidence = likelihoods.sample_evidence(s);
        for ba in likelihoods.best_alleles_breaking_ties_for_sample(s) {
            if !ba.is_informative() { continue; }
            if let Some(a) = ba.allele_index { reads_by_allele[a].push(&reads_by_sample[s][evidence[ba.evidence_index].idx as usize]); }
        }
    }
    let mut best_haplotypes: HashMap<u64, usize> = HashMap::new();
    for &s in &tumor {
        let evidence = haplotype_likelihoods.sample_evidence(s);
        for ba in haplotype_likelihoods.best_alleles_breaking_ties_for_sample(s) {
            let Some(h) = ba.allele_index else { continue };
            for read in &fragments_by_sample[s][evidence[ba.evidence_index].idx as usize].reads { best_haplotypes.insert(read.id, h); }
        }
    }
    let mut aligner = SmithWatermanAligner::new();
    let mut featurize_read = |read: &Read| featurize(read, call.start, call.end, best_haplotypes.get(&read.id).map(|&h| haplotypes[h].bases.as_slice()), cfg, &mut aligner);
    for (a, reads) in reads_by_allele.iter().enumerate() {
        let seed = (call.tid as u64).wrapping_mul(0x9E3779B97F4A7C15) ^ (call.start as u64).wrapping_mul(0xD1B54A32D192ED03) ^ a as u64;
        let is_ref = call.alleles[a].is_ref;
        if cfg.training_mode && !is_ref {
            // the limit of an alt allele may come from the artifact queue: the writer applies it
            datum.tumor_reads.push(AlleleReads { reads: reads.iter().map(|r| featurize_read(r)).collect(), shuffled: Some(shuffled_order(reads.len(), seed)) });
        } else {
            let downsample = if is_ref { cfg.max_ref_count } else { cfg.max_alt_count };
            let chosen: Vec<&Read> = if reads.len() > downsample { shuffled_order(reads.len(), seed)[..downsample].iter().map(|&i| reads[i as usize]).collect() } else { reads.clone() };
            datum.tumor_reads.push(AlleleReads { reads: chosen.iter().map(|r| featurize_read(r)).collect(), shuffled: None });
        }
    }
    PENDING.with(|p| p.borrow_mut().push(datum));
}

/// `String.format("%.<prec>f", x)` as `Mutect3DatasetEngine.numberString` prints the variant features: through `float`.
fn float_string(x: f64, prec: usize) -> String { crate::javafmt::format_fixed(x as f32 as f64, prec) }

/// The part of `Mutect3DatasetEngine` that must see the calls in genomic order: labels, the artifact queue, the
/// final downsampling of the alt reads and the output.
pub struct Writer<W: Write> {
    out: W,
    training_mode: bool,
    max_alt_count: usize,
    non_artifact_per_artifact: usize,
    /// `unmatchedArtifactAltCounts` per variant type (SNV, INSERTION, DELETION)
    unmatched_artifact_alt_counts: [VecDeque<i32>; 3],
}

#[derive(Clone, Copy, PartialEq, Debug)]
enum Label { Artifact, Variant, Unlabeled, Ignore }

impl<W: Write> Writer<W> {
    pub fn new(out: W, training_mode: bool, max_alt_count: usize, non_artifact_per_artifact: usize) -> Self {
        Writer { out, training_mode, max_alt_count, non_artifact_per_artifact, unmatched_artifact_alt_counts: [VecDeque::new(), VecDeque::new(), VecDeque::new()] }
    }

    /// The rest of `addData` for one call.
    pub fn add(&mut self, d: &Datum) -> std::io::Result<()> {
        let num_alt = d.alt_alleles.len();
        let tumor_depth: i32 = d.tumor_ads.iter().sum();
        let normal_depth: i32 = d.normal_ads.iter().sum();
        let mut labels: Vec<Label> = Vec::with_capacity(num_alt);
        let mut alt_downsample: Vec<Option<i32>> = vec![None; num_alt];
        for n in 0..num_alt {
            let diff = d.alt_alleles[n].len() as i64 - d.ref_allele.len() as i64;
            let variant_type = if diff == 0 { 0 } else if diff > 0 { 1 } else { 2 };
            if self.training_mode {
                let queue = &mut self.unmatched_artifact_alt_counts[variant_type];
                let c = classify(d, n);
                if c.probable_artifact {
                    if queue.len() as f64 > 0.9 * CAPACITY as f64 {
                        labels.push(Label::Ignore);
                    } else {
                        labels.push(Label::Artifact);
                        for _ in 0..self.non_artifact_per_artifact { queue.push_back(d.tumor_ads[n + 1]); }
                    }
                } else if c.true_variant && !queue.is_empty() {
                    labels.push(Label::Variant);
                    alt_downsample[n] = queue.pop_front();
                } else if c.unlabeled {
                    labels.push(Label::Unlabeled);
                } else {
                    labels.push(Label::Ignore);
                }
            } else if let Some(truth) = &d.truth {
                labels.push(if truth[n] { Label::Variant } else { Label::Artifact });
            } else {
                labels.push(Label::Unlabeled);
            }
        }
        if self.training_mode && labels.iter().all(|&l| l == Label::Ignore) { return Ok(()); }

        let int_line = |r: &[i32]| -> String { r.iter().map(|&x| if x == NULL { "null".to_string() } else { x.to_string() }).collect::<Vec<_>>().join(" ") };
        let tumor_ref_reads = &d.tumor_reads[0].reads;
        for n in 0..num_alt {
            if labels[n] == Label::Ignore { continue; }
            // variantFeatures(n, assemblyComplexity, refBases)
            let total: f64 = d.hec.iter().map(|&x| x as f64).sum();
            let mut features: Vec<f64> = vec![
                if d.hec.len() < 2 { 0.0 } else { d.hec[1] as f64 / total },
                if d.hec.len() < 3 { 0.0 } else { d.hec[2] as f64 / total },
                d.hapcomp[n] as f64,
                d.hapdom[n],
            ];
            for repeat_length in 1..6 { features.push(count_repeats(d.ref_bases.as_bytes(), repeat_length) as f64); }

            // the alt reads, downsampled to the count from the artifact queue (or --mutect3-alt-downsample)
            let alt = &d.tumor_reads[n + 1];
            let tumor_alt_reads: Vec<&Vec<i32>> = match &alt.shuffled {
                Some(order) => {
                    let downsample = alt_downsample[n].map(|x| x.max(0) as usize).unwrap_or(self.max_alt_count);
                    if alt.reads.len() > downsample { order[..downsample].iter().map(|&i| &alt.reads[i as usize]).collect() } else { alt.reads.iter().collect() }
                }
                None => alt.reads.iter().collect(),
            };

            let label = match labels[n] { Label::Artifact => "ARTIFACT", Label::Variant => "VARIANT", Label::Unlabeled => "UNLABELED", Label::Ignore => "IGNORE" };
            writeln!(self.out, "{label}")?;
            writeln!(self.out, "{}:{},{}->{}", d.contig_index, d.position, d.ref_allele, d.alt_alleles[n])?;
            writeln!(self.out, "{}", d.ref_bases)?;
            writeln!(self.out, "{}", features.iter().map(|&x| float_string(x, 2)).collect::<Vec<_>>().join(" "))?;
            writeln!(self.out, "{} {} {} {}", tumor_ref_reads.len(), tumor_alt_reads.len(), 0, 0)?;
            for r in tumor_ref_reads { writeln!(self.out, "{}", int_line(r))?; }
            for r in &tumor_alt_reads { writeln!(self.out, "{}", int_line(r))?; }
            writeln!(self.out, "{} {} {} {}", tumor_depth, d.tumor_ads[n + 1], normal_depth, d.normal_ads[n + 1])?;
            let seq_error_log_likelihood = -log10_to_log(d.tlods[n]) - ((tumor_depth + 1) as f64).ln();
            writeln!(self.out, "{}", crate::javafmt::format_fixed(seq_error_log_likelihood, 3))?;
            let nalod = if !d.has_normal_samples { 0.0 } else { d.nalods.as_ref().expect("NullPointerException: no NALOD")[n] };
            let normal_seq_error_log_likelihood = -log10_to_log(nalod) - ((normal_depth + 1) as f64).ln();
            writeln!(self.out, "{}", crate::javafmt::format_fixed(normal_seq_error_log_likelihood, 3))?;
        }
        Ok(())
    }

    pub fn finish(mut self) -> std::io::Result<()> { self.out.flush() }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn repeats() {
        // 21 bases, the variant in the middle (index 10)
        let b = b"ACGTACGTAAAAAAAACGTAC";
        assert_eq!(count_repeats(b, 1), 8);
        let b = b"ACGTACGTACACACACACGTT";
        assert_eq!(count_repeats(b, 2), 5);
        assert_eq!(count_repeats(b"ACGTACGTACGTTGCATGCAT", 1), 1);
        // the example of the Java source
        assert_eq!(count_repeats(b"GACTACTACTG", 3), 3);
    }

    #[test]
    fn shuffle_is_a_permutation_and_deterministic() {
        let a = shuffled_order(50, 7);
        let mut s = a.clone();
        s.sort_unstable();
        assert_eq!(s, (0..50).collect::<Vec<u32>>());
        assert_eq!(a, shuffled_order(50, 7));
        assert_ne!(a, shuffled_order(50, 8));
    }

    #[test]
    fn training_labels_follow_the_artifact_queue() {
        let datum = |tlod: f64, popaf: f64, alt: i32, depth: i32| Datum {
            contig_index: 0, position: 100, ref_allele: "A".into(), alt_alleles: vec!["C".into()], ref_bases: "ACGTACGTACGTACGTACGTA".into(), popafs: vec![popaf], tlods: vec![tlod], nalods: None,
            tumor_ads: vec![depth - alt, alt], normal_ads: vec![0, 0], has_normal_samples: false, truth: None, hec: vec![10, 3], hapcomp: vec![1], hapdom: vec![0.5],
            tumor_reads: vec![AlleleReads { reads: vec![vec![0, 60]], shuffled: None }, AlleleReads { reads: (0..alt).map(|i| vec![i, NULL]).collect(), shuffled: Some(shuffled_order(alt as usize, 1)) }],
        };
        let mut out = Vec::new();
        let mut w = Writer::new(&mut out, true, 20, 1);
        // a germline het with an empty queue and a high allele fraction: IGNORE, nothing written
        w.add(&datum(30.0, 0.5, 20, 40)).unwrap();
        // a rare low-fraction call: ARTIFACT, its alt count (3) goes to the queue
        w.add(&datum(30.0, 7.3, 3, 40)).unwrap();
        // the next germline het is a VARIANT downsampled to 3 alt reads
        w.add(&datum(30.0, 0.5, 20, 40)).unwrap();
        w.finish().unwrap();
        let text = String::from_utf8(out).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines[0], "ARTIFACT");
        assert_eq!(lines[1], "0:100,A->C");
        assert_eq!(lines[3], "0.23 0.00 1.00 0.50 1.00 1.00 1.00 5.00 1.00");
        assert_eq!(lines[4], "1 3 0 0");
        assert_eq!(lines[5], "0 60");
        assert_eq!(lines[6], "0 null");
        let second = lines.iter().position(|&l| l == "VARIANT").unwrap();
        assert_eq!(lines[second + 4], "1 3 0 0");
        // label, site, reference bases, features, counts, 1 ref read, 3 alt reads, then the depths
        assert_eq!(lines[second + 9], "40 20 0 0");
        assert_eq!(lines.iter().filter(|&&l| l == "ARTIFACT" || l == "VARIANT" || l == "UNLABELED").count(), 2);
    }
}
