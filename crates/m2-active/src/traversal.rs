//! The traversal itself: ports of `AssemblyRegionWalker.traverse` / `processReadShard`,
//! `MultiIntervalLocalReadShard.iterator`, `PushToPullIterator`, `ReadCachingIterator`,
//! `IntervalAlignmentContextIterator` (+ `IntervalLocusIterator`) and `AssemblyRegionIterator`.

use crate::activity::{BandPassActivityProfile, ProfileRegion};
use crate::bam_input::MergedBamReader;
use crate::downsampler::MutectDownsampler;
use crate::filters::{first_failing_filter, FilterCounts};
use crate::fragments::{adjust_quals_of_overlapping_paired_fragments, pairs_by_sample};
use crate::header::MergedHeader;
use crate::libs::{AlignmentContext, LocusIteratorByState, ReadFeed};
use crate::local_util::{url_decode, JavaRandom};
use crate::mutect_active::{LocusResources, MutectActivityEvaluator};
use crate::params::Params;
use crate::reference::Reference;
use crate::store::{ReadStore, REF_REGION};
use crate::transformer::palindrome_artifact_clip;
use crate::{Error, Result};
use m2_core::types::*;
use std::collections::VecDeque;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::Arc;

/// An assembly region with the reads GATK attaches to it.
#[derive(Clone, Debug)]
pub struct AssemblyRegion {
    /// active span (`AssemblyRegion.getSpan()`)
    pub loc: Loc,
    /// span padded by `assembly_region_padding`, clipped to the contig (`getPaddedSpan()`)
    pub padded_loc: Loc,
    /// `isActive()` (after `--force-active` if set)
    pub is_active: bool,
    /// The reads of the region, same set and order as `AssemblyRegion.getReads()` in GATK, in the state they
    /// have right after the first statement of `Mutect2Engine.callRegion`
    /// (`cleanOverlappingReadPairs`, which is idempotent - re-applying it downstream is harmless).
    pub reads: Vec<Read>,
}

/// Everything Mutect2 accumulates during traversal (the `.stats` file content and the read filter summary).
#[derive(Clone, Debug, Default)]
pub struct TraversalStats {
    /// `callable` statistic of the `.stats` file (`Mutect2Engine.callableSites`)
    pub callable_sites: u64,
    /// per-filter counts (GATK logs these at the end of the traversal)
    pub filter_counts: FilterCounts,
    /// reads removed by the MutectDownsampler
    pub reads_downsampled: u64,
    /// regions emitted so far / of which active
    pub regions: u64,
    pub active_regions: u64,
}

struct PendingRegion { loc: Loc, padded: Loc, is_active: bool, read_ids: Vec<u64> }

/// Source of the reads that enter the locus iterator (after read filters, transformer and downsampler),
/// in stream order.
pub(crate) trait ReadSource {
    fn next_read(&mut self) -> Result<Option<Read>>;
    /// Only meaningful once `next_read` has returned `None`: the last locus the engine may still iterate
    /// (used by the parallel mode for chunks whose end is only known when their read stream ends).
    fn end_limit(&self) -> Option<i64> { None }
}

/// What a [`Shard`] needs besides its own state.
pub(crate) struct Env<'a> {
    pub src: &'a mut dyn ReadSource,
    pub evaluator: &'a mut MutectActivityEvaluator,
    pub params: &'a Params,
}

/// `MultiIntervalLocalReadShard.iterator()`: source -> read filter -> post-filter transformer -> downsampler
/// (`ReadsDownsamplingIterator` = `PushToPullIterator` around the `MutectDownsampler`).
struct Pipeline { downsampler: MutectDownsampler, cached: VecDeque<Read>, input_done: bool, finished: bool }

impl Pipeline {
    fn new(p: &Params) -> Pipeline {
        Pipeline { downsampler: MutectDownsampler::new(p.max_reads_per_alignment_start, p.max_suspicious_reads_per_alignment_start, p.downsampling_stride), cached: VecDeque::new(), input_done: false, finished: false }
    }
}

/// The serial read pipeline (state shared by all shards of the single-threaded mode).
struct SerialSource {
    reader: MergedBamReader,
    header: Arc<MergedHeader>,
    params: Params,
    counts: FilterCounts,
    rng: JavaRandom,
    pipeline: Pipeline,
    contig: Arc<Vec<u8>>,
    reads_downsampled: u64,
}

impl SerialSource {
    fn next_filtered(&mut self) -> Result<Option<Read>> {
        while let Some((mut read, extra)) = self.reader.next_read(&self.header)? {
            self.counts.processed += 1;
            if let Some(f) = first_failing_filter(&read, &extra, &self.header, &self.params) { self.counts.bump(f); continue; }
            if !self.params.dont_clip_itr_artifacts { palindrome_artifact_clip(&mut read, &self.contig, self.params.min_palindrome_size); }
            return Ok(Some(read));
        }
        Ok(None)
    }
}

impl ReadSource for SerialSource {
    /// `PushToPullIterator.next` (lazy instead of one-ahead; the element sequence is identical)
    fn next_read(&mut self) -> Result<Option<Read>> {
        if let Some(r) = self.pipeline.cached.pop_front() { return Ok(Some(r)); }
        if self.pipeline.finished { return Ok(None); }
        // fillCache
        while !self.pipeline.input_done && !self.pipeline.downsampler.has_finalized_items() {
            match self.next_filtered()? {
                Some(r) => self.pipeline.downsampler.submit(r, &mut self.rng),
                None => self.pipeline.input_done = true,
            }
        }
        if self.pipeline.input_done { self.pipeline.downsampler.signal_end_of_input(&mut self.rng); }
        self.pipeline.cached = self.pipeline.downsampler.consume_finalized_items().into();
        if self.pipeline.cached.is_empty() { self.pipeline.finished = true; }
        Ok(self.pipeline.cached.pop_front())
    }
}

/// `PeekableIterator` over the `ReadCachingIterator`: every read handed to the locus iterator is registered in
/// the store and appended to the read cache of the AssemblyRegionIterator.
struct Feed<'a> {
    src: &'a mut dyn ReadSource,
    read_cache: &'a mut VecDeque<u64>,
    peeked: &'a mut Option<(u64, i32, i64)>,
}

impl ReadFeed for Feed<'_> {
    fn peek(&mut self, store: &mut ReadStore) -> Result<Option<(u64, i32, i64)>> {
        if self.peeked.is_none() {
            if let Some(mut read) = self.src.next_read()? {
                read.id = store.next_id();
                *self.peeked = Some((read.id, read.tid, read.start));
                self.read_cache.push_back(read.id);
                store.insert(read, REF_REGION);
            }
        }
        Ok(*self.peeked)
    }
    fn advance(&mut self) { *self.peeked = None; }
}

/// One contig's worth of traversal (`MultiIntervalLocalReadShard` + `AssemblyRegionIterator`) - or, in the
/// parallel mode, one chunk of a contig (see `parallel.rs`).
pub(crate) struct Shard {
    tid: i32,
    contig_len: i64,
    contig_seq: Arc<Vec<u8>>,
    intervals: Vec<Loc>,
    // IntervalLocusIterator
    iv_idx: usize,
    iv_pos: i64,
    // IntervalAlignmentContextIterator
    current_interval: Option<i64>,
    current_ctx: AlignmentContext,
    libs_done: bool,
    // reads
    store: ReadStore,
    read_cache: VecDeque<u64>,
    peeked: Option<(u64, i32, i64)>,
    libs: LocusIteratorByState,
    // AssemblyRegionIterator
    profile: BandPassActivityProfile,
    pending_regions: VecDeque<ProfileRegion>,
    ready_region: Option<PendingRegion>,
    previous_region_reads: Vec<u64>,
}

impl Shard {
    /// A (chunk of a) contig. `intervals`: the loci to iterate (sorted, non-abutting, non-empty list);
    /// `origin`: if the first interval is the continuation of a longer one, the start of the inactive region
    /// that is open at its first locus (all loci from there to the first locus have probability zero).
    pub(crate) fn new(tid: i32, contig_len: i64, contig_seq: Arc<Vec<u8>>, intervals: Vec<Loc>, origin: Option<i64>, first_read_id: u64, n_samples: usize, p: &Params) -> Shard {
        let mut profile = BandPassActivityProfile::new(p.max_prob_propagation_distance, p.active_prob_threshold, p.max_assembly_region_size, tid, contig_len);
        if let (Some(o), Some(first)) = (origin, intervals.first()) {
            if o < first.start { profile.add_zeros(o, first.start - o); }
        }
        Shard {
            tid, contig_len, contig_seq, iv_idx: 0, iv_pos: intervals.first().map(|l| l.start).unwrap_or(0), intervals,
            current_interval: None, current_ctx: AlignmentContext::default(), libs_done: false,
            store: ReadStore::new(first_read_id), read_cache: VecDeque::new(), peeked: None,
            libs: LocusIteratorByState::new(n_samples),
            profile, pending_regions: VecDeque::new(), ready_region: None, previous_region_reads: Vec::new(),
        }
    }

    /// Position the iterators and load the first region (the constructor of `AssemblyRegionIterator`).
    pub(crate) fn start(&mut self, env: &mut Env) -> Result<()> {
        self.locus_init(env)?;
        self.ready_region = self.load_next_assembly_region(env)?;
        Ok(())
    }

    pub(crate) fn next_read_id(&self) -> u64 { self.store.next_id() }
    pub(crate) fn live_reads(&self) -> usize { self.store.live() }

    fn libs_next(&mut self, env: &mut Env) -> Result<Option<AlignmentContext>> {
        if self.libs_done { return Ok(None); }
        let mut feed = Feed { src: &mut *env.src, read_cache: &mut self.read_cache, peeked: &mut self.peeked };
        let r = self.libs.next(&mut feed, &mut self.store)?;
        if r.is_none() {
            self.libs_done = true;
            if let Some(limit) = env.src.end_limit() { self.truncate_intervals(limit); }
        }
        Ok(r)
    }

    /// Remove all loci beyond `limit` from the traversal intervals (none of them has been visited yet).
    fn truncate_intervals(&mut self, limit: i64) {
        self.intervals.retain(|l| l.start <= limit);
        if let Some(last) = self.intervals.last_mut() { last.end = last.end.min(limit); }
        if self.iv_idx < self.intervals.len() && self.iv_pos > self.intervals[self.iv_idx].end { self.iv_idx += 1; }
        if self.iv_idx > self.intervals.len() { self.iv_idx = self.intervals.len(); }
        if matches!(self.current_interval, Some(c) if c > limit) { self.current_interval = None; }
    }

    // ---- IntervalAlignmentContextIterator ----
    fn advance_interval_locus(&mut self) {
        if self.iv_idx < self.intervals.len() {
            self.current_interval = Some(self.iv_pos);
            if self.iv_pos >= self.intervals[self.iv_idx].end {
                self.iv_idx += 1;
                if self.iv_idx < self.intervals.len() { self.iv_pos = self.intervals[self.iv_idx].start; }
            } else {
                self.iv_pos += 1;
            }
        } else {
            self.current_interval = None;
        }
    }
    fn advance_alignment_context(&mut self, env: &mut Env) -> Result<()> {
        self.current_ctx = match self.libs_next(env)? {
            Some(c) => c,
            // createEmptyAlignmentContext(currentInterval)
            None => AlignmentContext { tid: self.tid, pos: self.current_interval.unwrap_or(0), elements: Vec::new() },
        };
        Ok(())
    }
    fn advance_alignment_context_to_current_interval(&mut self, env: &mut Env) -> Result<()> {
        let Some(cur) = self.current_interval else { return Ok(()) };
        while cur > self.current_ctx.pos { self.advance_alignment_context(env)?; }
        Ok(())
    }
    fn locus_init(&mut self, env: &mut Env) -> Result<()> {
        self.advance_interval_locus();
        self.advance_alignment_context(env)?;
        self.advance_alignment_context_to_current_interval(env)
    }
    #[inline] fn locus_has_next(&self) -> bool { self.current_interval.is_some() }
    fn locus_next(&mut self, env: &mut Env) -> Result<AlignmentContext> {
        let cur = self.current_interval.expect("locus_next without has_next");
        if cur == self.current_ctx.pos {
            let result = std::mem::replace(&mut self.current_ctx, AlignmentContext { tid: self.tid, pos: cur, elements: Vec::new() });
            // NOTE: Java keeps the returned context as currentAlignmentContext until it is advanced; the advance below
            // always happens when the interval moves forward, except at the very end where it no longer matters.
            self.advance_interval_locus();
            if self.current_interval.is_some() {
                // equivalent of advanceAlignmentContextToCurrentInterval(): the old context is now behind
                self.advance_alignment_context(env)?;
                self.advance_alignment_context_to_current_interval(env)?;
            }
            Ok(result)
        } else {
            self.advance_interval_locus();
            if let Some(next) = self.current_interval {
                if next > self.current_ctx.pos { self.advance_alignment_context_to_current_interval(env)?; }
            }
            Ok(AlignmentContext { tid: self.tid, pos: cur, elements: Vec::new() })
        }
    }

    // ---- AssemblyRegionIterator ----
    fn make_region(&self, r: ProfileRegion, padding: i64) -> PendingRegion {
        // AssemblyRegion.makePaddedSpan -> IntervalUtils.trimIntervalToContig
        let padded = Loc::new(r.loc.tid, (r.loc.start - padding).max(1), (r.loc.end + padding).min(self.contig_len));
        PendingRegion { loc: r.loc, padded, is_active: r.is_active, read_ids: Vec::new() }
    }

    /// PERFORMANCE SHORTCUT (no GATK counterpart): process a run of consecutive loci that are known to have an
    /// empty pileup in one step. Only taken when every skipped locus would do nothing but append a zero
    /// probability to the activity profile, i.e. (a) no read pileup before the next non-empty locus,
    /// (b) the profile cannot pop a region at any of the skipped loci, (c) no pending region becomes ready,
    /// (d) all skipped loci and the following one lie in the same traversal interval. Returns true if it skipped.
    fn skip_empty_loci(&mut self, padding: i64, evaluator: &mut MutectActivityEvaluator) -> bool {
        let Some(cur) = self.current_interval else { return false };
        // the interval containing `cur` must continue beyond it (then iv_pos == cur + 1)
        if self.iv_idx >= self.intervals.len() || self.iv_pos != cur + 1 { return false; }
        let mut m = self.intervals[self.iv_idx].end - cur - 1;
        if self.libs_done {
            // the current context is the empty placeholder that travels with the current locus
            if !(self.current_ctx.pos == cur && self.current_ctx.elements.is_empty()) { return false; }
        } else {
            m = m.min(self.current_ctx.pos - cur);
        }
        if !self.profile.is_empty() && self.profile.end() + 1 != cur { return false; } // forceConversion needed
        m = m.min(self.profile.loci_until_possible_pop());
        if let Some(front) = self.pending_regions.front() {
            m = m.min((front.loc.end + padding).min(self.contig_len) - cur + 1);
        }
        if m <= 0 { return false; }
        // (e) none of the skipped loci is active without reads (given alleles)
        if evaluator.has_resources() {
            if let Some(f) = evaluator.next_forced_active(self.tid, cur) { m = m.min(f - cur); }
            if m <= 0 { return false; }
        }
        self.profile.add_zeros(cur, m);
        self.current_interval = Some(cur + m);
        self.iv_pos = cur + m + 1;
        if self.libs_done { self.current_ctx.pos = cur + m; }
        true
    }

    /// `AssemblyRegionIterator.loadNextAssemblyRegion`
    fn load_next_assembly_region(&mut self, env: &mut Env) -> Result<Option<PendingRegion>> {
        let (min_size, max_size, padding) = (env.params.min_assembly_region_size, env.params.max_assembly_region_size, env.params.assembly_region_padding);
        let mut next_region: Option<ProfileRegion> = None;
        while self.locus_has_next() && next_region.is_none() {
            if self.skip_empty_loci(padding, env.evaluator) { continue; }
            let pileup = self.locus_next(env)?;
            if !self.profile.is_empty() {
                let force_conversion = pileup.pos != self.profile.end() + 1;
                self.profile.pop_ready_assembly_regions(min_size, max_size, force_conversion, &mut self.pending_regions);
            }
            // Mutect2Engine.isActive: given alleles first (also for an empty pileup), then the empty-pileup case
            let prob = if env.evaluator.is_forced_active(self.tid, pileup.pos) { 1.0 } else if pileup.elements.is_empty() { 0.0 } else {
                env.evaluator.is_active(&pileup, &self.store, &self.contig_seq)
            };
            self.profile.add(pileup.pos, prob);
            // a pending region becomes ready once the locus iterator is past the end of its padded span
            if let Some(front) = self.pending_regions.front() {
                if pileup.pos > (front.loc.end + padding).min(self.contig_len) { next_region = self.pending_regions.pop_front(); }
            }
        }
        if !self.locus_has_next() {
            // exhaust the locus iterator so that the reads of the final padded region reach the read cache
            while self.libs_next(env)?.is_some() {}
            if !self.profile.is_empty() {
                self.profile.pop_ready_assembly_regions(min_size, max_size, true, &mut self.pending_regions);
            }
            if next_region.is_none() { next_region = self.pending_regions.pop_front(); }
        }
        Ok(next_region.map(|r| {
            let mut region = self.make_region(r, padding);
            self.fill_next_assembly_region_with_reads(&mut region);
            region
        }))
    }

    /// `AssemblyRegionIterator.fillNextAssemblyRegionWithReads`
    fn fill_next_assembly_region_with_reads(&mut self, region: &mut PendingRegion) {
        let padded = region.padded;
        let overlaps = |r: &Read| r.tid == padded.tid && padded.start <= r.end() && r.start <= padded.end;
        for &id in &self.previous_region_reads {
            if overlaps(self.store.get(id)) { region.read_ids.push(id); }
        }
        while let Some(&id) = self.read_cache.front() {
            let r = self.store.get(id);
            // IntervalUtils.isAfter(read, paddedSpan)
            if r.tid > padded.tid || (r.tid == padded.tid && r.start > padded.end) { break; }
            self.read_cache.pop_front();
            if overlaps(r) { region.read_ids.push(id); } else { self.store.release(id, REF_REGION); }
        }
    }

    /// `AssemblyRegionIterator.next()` followed by the part of `Mutect2Engine.callRegion` that has side effects
    /// on the traversal (`cleanOverlappingReadPairs`).
    pub(crate) fn next_region(&mut self, env: &mut Env) -> Result<Option<AssemblyRegion>> {
        let Some(region) = self.ready_region.take() else { return Ok(None) };
        // AssemblyRegionIterator.next(): previousRegionReads = toReturn.getReads(); readyRegion = loadNextAssemblyRegion()
        let old_previous = std::mem::replace(&mut self.previous_region_reads, region.read_ids.clone());
        for id in old_previous {
            if region.read_ids.binary_search(&id).is_err() { self.store.release(id, REF_REGION); }
        }
        self.ready_region = self.load_next_assembly_region(env)?;
        // Mutect2.apply -> Mutect2Engine.callRegion: cleanOverlappingReadPairs mutates the shared reads in place,
        // for inactive regions too. It runs after the NEXT region has been loaded and before the one after that.
        let pairs = pairs_by_sample(region.read_ids.iter().enumerate().map(|(i, &id)| (i, self.store.get(id))));
        let (half_snv, half_indel) = (env.params.pcr_snv_qual / 2, env.params.pcr_indel_qual / 2);
        for (a, b) in pairs {
            let (ia, ib) = (region.read_ids[a], region.read_ids[b]);
            if ia == ib { continue; }
            let mut sa = self.store.take(ia);
            let mut sb = self.store.take(ib);
            adjust_quals_of_overlapping_paired_fragments(&mut sa.read, &mut sb.read, half_snv, Some(half_indel));
            self.store.put_back(ia, sa);
            self.store.put_back(ib, sb);
        }
        let is_active = region.is_active || env.params.force_active;
        let reads: Vec<Read> = if is_active || env.params.inactive_region_reads {
            region.read_ids.iter().map(|&id| self.store.get(id).clone()).collect()
        } else { Vec::new() };
        Ok(Some(AssemblyRegion { loc: region.loc, padded_loc: region.padded, is_active, reads }))
    }
}

/// The loci of one contig: (tid, traversal intervals, the same padded by the region padding and merged - the
/// intervals the reads are fetched for).
#[derive(Clone, Debug)]
pub(crate) struct ShardPlan { pub tid: i32, pub intervals: Vec<Loc>, pub padded: Vec<Loc> }

/// Streaming iterator over the assembly regions of a Mutect2 run.
///
/// Two modes produce the same sequence of regions (see NOTES.md, "Parallel mode"):
/// * `Params::threads == 1`: everything on the calling thread, a line-by-line port of GATK's traversal;
/// * otherwise: reading, filtering and downsampling stay logically serial, the locus iteration / activity
///   detection / region building run on worker threads for independent chunks of the read stream.
pub struct Traversal {
    header: Arc<MergedHeader>,
    params: Params,
    bams: Vec<PathBuf>,
    reference_path: PathBuf,
    src: SerialSource,
    evaluator: MutectActivityEvaluator,
    reference: Reference,
    shards: Arc<Vec<ShardPlan>>,
    next_shard: usize,
    cur: Option<Shard>,
    next_read_id: u64,
    is_normal: Vec<bool>,
    regions: u64,
    active_regions: u64,
    failed: bool,
    started: bool,
    par: Option<crate::parallel::ParallelTraversal>,
    f1r2: Option<crate::f1r2::F1r2Sink>,
}

/// sort + merge overlapping/abutting intervals (`IntervalMergingRule.ALL`)
fn sort_and_merge(mut v: Vec<Loc>) -> Vec<Loc> {
    v.sort_by_key(|l| (l.tid, l.start, l.end));
    let mut out: Vec<Loc> = Vec::new();
    for l in v {
        match out.last_mut() {
            Some(last) if last.tid == l.tid && l.start <= last.end + 1 => { last.end = last.end.max(l.end); }
            _ => out.push(l),
        }
    }
    out
}

impl Traversal {
    /// Open a traversal.
    /// * `bams`: coordinate-sorted, indexed BAMs in command-line (`-I`) order
    /// * `reference`: indexed FASTA (`.fai` next to it)
    /// * `intervals`: `-L` intervals (any order, may overlap); empty = every contig of the dictionary
    /// * `normal_samples`: `-normal` sample names (empty = tumor-only)
    /// * `params.threads`: 1 = single-threaded reference mode, 0 = one thread per available core
    pub fn new<P: AsRef<Path>, Q: AsRef<Path>>(bams: &[P], reference: Q, intervals: &[Loc], normal_samples: &[String], params: Params) -> Result<Traversal> {
        params.validate()?;
        let reference_path = reference.as_ref().to_path_buf();
        let reference = Reference::open(&reference_path)?;
        let (reader, header) = MergedBamReader::open_with_reference(bams, Some(&reference_path))?;
        if header.samples.is_empty() {
            // GATK: "UserException: ... no samples" - every read needs a read group with a sample
            return Err(Error::msg("the input files have no @RG header line with an SM (sample) field; read groups with sample names are required (e.g. picard AddOrReplaceReadGroups)"));
        }
        // Mutect2Engine: decodeSampleNameIfNecessary + checkSampleInBamHeader
        let mut is_normal = vec![false; header.samples.len()];
        for n in normal_samples {
            let name = if header.samples.contains(n) { n.clone() } else { url_decode(n) };
            match header.sample_index(&name) {
                Some(i) => is_normal[i as usize] = true,
                None => return Err(Error::msg(format!("Sample {} is not in BAM header: {:?}", name, header.samples))),
            }
        }
        let dict = &header.seq_dict;
        let mut ivs: Vec<Loc> = if params.traverse_nothing { Vec::new() } else if intervals.is_empty() {
            (0..dict.names.len()).map(|i| Loc::new(i as i32, 1, dict.lengths[i])).collect()
        } else { intervals.to_vec() };
        for l in &ivs {
            if l.tid < 0 || l.tid as usize >= dict.names.len() || l.start < 1 || l.end > dict.len(l.tid) || l.end < l.start {
                return Err(Error::msg(format!("interval {} is outside the sequence dictionary", l)));
            }
        }
        if !params.keep_abutting_intervals { ivs = sort_and_merge(ivs); }
        let mut shards: Vec<ShardPlan> = Vec::new();
        for l in ivs {
            match shards.last_mut() { Some(s) if s.tid == l.tid => s.intervals.push(l), _ => shards.push(ShardPlan { tid: l.tid, intervals: vec![l], padded: Vec::new() }) }
        }
        for s in shards.iter_mut() {
            let len = dict.len(s.tid);
            s.padded = sort_and_merge(s.intervals.iter().map(|l| l.expand_within_contig(params.assembly_region_padding, len)).collect());
        }
        // contigs that are only in the reads are an error when (and if) the traversal reaches them
        if !params.skip_dictionary_validation { reference.check_compatible(dict, &[])?; }
        let mut evaluator = MutectActivityEvaluator::new(is_normal.clone(), &params);
        let f1r2 = match &params.f1r2 {
            Some(f) => {
                if is_normal.iter().all(|&n| n) { return Err(Error::msg("F1R2 collection needs at least one tumor sample")); }
                evaluator.enable_f1r2(f.clone(), &header.samples);
                Some(crate::f1r2::F1r2Sink::new(f.clone(), &header.samples, &is_normal)?)
            }
            None => None,
        };
        let rng = JavaRandom::new(params.random_seed);
        let header = Arc::new(header);
        let src = SerialSource { reader, header: header.clone(), params: params.clone(), counts: FilterCounts::default(), rng, pipeline: Pipeline::new(&params), contig: Arc::new(Vec::new()), reads_downsampled: 0 };
        Ok(Traversal {
            header, params, bams: bams.iter().map(|p| p.as_ref().to_path_buf()).collect(), reference_path, src, evaluator,
            reference, shards: Arc::new(shards), next_shard: 0, cur: None, next_read_id: 0, is_normal, regions: 0, active_regions: 0, failed: false,
            started: false, par: None, f1r2,
        })
    }

    /// Merged header: sequence dictionary, read groups (`Read::read_group`), samples (`Read::sample`).
    pub fn header(&self) -> &MergedHeader { &self.header }
    pub fn params(&self) -> &Params { &self.params }
    /// For each sample (canonical order), whether it is a normal sample.
    pub fn is_normal(&self) -> &[bool] { &self.is_normal }
    /// Install germline-resource / panel-of-normals lookups used by `isActive` (default: none).
    /// Must be called before the first region is requested. The parallel mode needs one instance per worker
    /// ([`LocusResources::try_clone`]); if the resource cannot be cloned the traversal runs single-threaded.
    pub fn set_locus_resources(&mut self, r: Option<Box<dyn LocusResources>>) { self.evaluator.set_resources(r); }
    /// Statistics accumulated so far (complete once the iterator is exhausted).
    pub fn stats(&self) -> TraversalStats {
        if let Some(par) = &self.par {
            let (callable_sites, filter_counts, reads_downsampled) = par.stats();
            return TraversalStats { callable_sites, filter_counts, reads_downsampled, regions: self.regions, active_regions: self.active_regions };
        }
        let live = if self.cur.is_some() { self.src.pipeline.downsampler.discarded } else { 0 };
        TraversalStats { callable_sites: self.evaluator.callable_sites, filter_counts: self.src.counts.clone(), reads_downsampled: self.src.reads_downsampled + live, regions: self.regions, active_regions: self.active_regions }
    }
    /// Number of reads currently held in memory by the traversal (diagnostics).
    pub fn live_reads(&self) -> usize {
        if let Some(par) = &self.par { return par.live_reads(); }
        self.cur.as_ref().map(|s| s.live_reads()).unwrap_or(0)
    }
    /// Whether the regions are being produced by the multi-threaded pipeline (known after the first `next()`).
    pub fn is_parallel(&self) -> bool { self.par.is_some() }
    /// Diagnostics of the parallel mode: (chunks processed so far, of which re-run with the serial engine,
    /// chunks processed as a stream).
    pub fn parallel_chunk_counts(&self) -> Option<(usize, usize, usize)> { self.par.as_ref().map(|p| p.chunk_counts()) }

    /// `Mutect2.onTraversalSuccess` / `closeTool`: write the F1R2 counts (`Params::f1r2`) gathered by the
    /// traversal as `--f1r2-tar-gz` file. To be called once, after the iterator is exhausted.
    pub fn write_f1r2<P: AsRef<Path>>(&mut self, output: P) -> Result<()> {
        match self.f1r2.take() {
            Some(sink) => sink.finish(output),
            None => Err(Error::msg("F1R2 collection was not requested (Params::f1r2) or its output has already been written")),
        }
    }
    /// Alt-site records gathered so far by the F1R2 collection (None if it is off).
    pub fn f1r2_alt_records(&self) -> Option<u64> { self.f1r2.as_ref().map(|s| s.alt_records()) }

    /// Number of threads the traversal may use (`Params::threads`, 0 = all cores).
    fn resolved_threads(&self) -> usize {
        if self.params.threads == 0 { std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1) } else { self.params.threads }
    }

    fn start(&mut self) -> Result<()> {
        self.started = true;
        let threads = self.resolved_threads();
        // --force-active: every region is "active", nothing can be skipped - not worth a second code path
        if threads <= 1 || self.params.force_active { return Ok(()); }
        let n_workers = crate::parallel::worker_count(threads);
        let mut evaluators = Vec::with_capacity(n_workers);
        for _ in 0..n_workers {
            let mut e = MutectActivityEvaluator::new(self.is_normal.clone(), &self.params);
            if self.evaluator.has_resources() {
                match self.evaluator.clone_resources() {
                    Some(r) => e.set_resources(Some(r)),
                    None => return Ok(()), // resources cannot be shared between workers: stay single-threaded
                }
            }
            if let Some(f) = &self.params.f1r2 { e.enable_f1r2(f.clone(), &self.header.samples); }
            evaluators.push(e);
        }
        // one more instance for the merge thread (it must not cut the read stream next to a forced-active locus)
        let forced = if self.evaluator.has_resources() {
            match self.evaluator.clone_resources() { Some(r) => Some(r), None => return Ok(()) }
        } else { None };
        self.par = Some(crate::parallel::ParallelTraversal::start(crate::parallel::Config {
            bams: self.bams.clone(), reference_path: self.reference_path.clone(), header: self.header.clone(), params: self.params.clone(),
            shards: self.shards.clone(), evaluators, forced,
        })?);
        Ok(())
    }

    fn open_shard(&mut self, idx: usize) -> Result<Shard> {
        let plan = self.shards[idx].clone();
        let name = self.header.seq_dict.name(plan.tid).to_string();
        let contig_len = self.header.seq_dict.len(plan.tid);
        let ref_tid = self.reference.dict().tid(&name).ok_or_else(|| Error::msg(format!("contig {} of the reads is not in the reference", name)))?;
        let contig_seq = self.reference.contig(ref_tid)?;
        self.src.reader.set_traversal_bounds(&plan.padded, &self.header)?;
        self.src.pipeline = Pipeline::new(&self.params);
        self.src.contig = contig_seq.clone();
        let mut shard = Shard::new(plan.tid, contig_len, contig_seq, plan.intervals, None, self.next_read_id, self.header.samples.len(), &self.params);
        shard.start(&mut Env { src: &mut self.src, evaluator: &mut self.evaluator, params: &self.params })?;
        Ok(shard)
    }

    fn next_region(&mut self) -> Result<Option<AssemblyRegion>> {
        if !self.started { self.start()?; }
        if let Some(par) = self.par.as_mut() {
            let r = par.next_region()?;
            if let Some(sink) = self.f1r2.as_mut() {
                for c in par.take_f1r2() { sink.absorb(c)?; }
            }
            return Ok(r);
        }
        loop {
            if self.cur.is_none() {
                if self.next_shard >= self.shards.len() {
                    if let (Some(sink), Some(c)) = (self.f1r2.as_mut(), self.evaluator.take_f1r2()) { sink.absorb(c)?; }
                    return Ok(None);
                }
                let idx = self.next_shard;
                self.next_shard += 1;
                self.cur = Some(self.open_shard(idx)?);
            }
            let shard = self.cur.as_mut().unwrap();
            match shard.next_region(&mut Env { src: &mut self.src, evaluator: &mut self.evaluator, params: &self.params })? {
                Some(region) => {
                    // keep the alt-site records out of memory (the histograms stay in the collector)
                    if let (Some(sink), Some(alt)) = (self.f1r2.as_mut(), self.evaluator.drain_f1r2_alt()) { sink.absorb_alt(alt)?; }
                    return Ok(Some(region));
                }
                None => {
                    self.next_read_id = shard.next_read_id();
                    self.src.reads_downsampled += self.src.pipeline.downsampler.discarded;
                    self.cur = None;
                }
            }
        }
    }
}

impl Iterator for Traversal {
    type Item = Result<AssemblyRegion>;
    fn next(&mut self) -> Option<Self::Item> {
        if self.failed { return None; }
        match self.next_region() {
            Ok(Some(r)) => {
                self.regions += 1;
                if r.is_active { self.active_regions += 1; }
                Some(Ok(r))
            }
            Ok(None) => None,
            Err(e) => { self.failed = true; Some(Err(e)) }
        }
    }
}

/// `IGVUtils.printIGVFormatHeader(out, "line", "AssemblyRegions")`
pub fn write_igv_header<W: Write>(out: &mut W) -> std::io::Result<()> {
    writeln!(out, "#track graphType=line")?;
    writeln!(out, "Chromosome\tStart\tEnd\tFeature\tAssemblyRegions")
}

/// `AssemblyRegionWalker.writeAssemblyRegion` (the two IGV rows GATK writes per region with `--assembly-region-out`)
pub fn write_igv_region<W: Write>(out: &mut W, contig: &str, loc: &Loc, is_active: bool) -> std::io::Result<()> {
    writeln!(out, "{}\t{}\t{}\tend-marker\t0.00000", contig, loc.start - 1, loc.start)?;
    writeln!(out, "{}\t{}\t{}\tsize={}\t{}", contig, loc.start - 1, loc.end, loc.size(), if is_active { "1.00000" } else { "-1.00000" })
}

#[cfg(test)]
mod tests {
    use super::*;
    fn assert_send<T: Send>() {}
    #[test]
    fn traversal_is_send() { assert_send::<Traversal>(); assert_send::<AssemblyRegion>(); }
    #[test]
    fn merge() {
        let v = sort_and_merge(vec![Loc::new(0, 10, 20), Loc::new(0, 1, 5), Loc::new(0, 21, 30), Loc::new(1, 1, 2), Loc::new(0, 40, 41)]);
        assert_eq!(v, vec![Loc::new(0, 1, 5), Loc::new(0, 10, 30), Loc::new(0, 40, 41), Loc::new(1, 1, 2)]);
    }
}
