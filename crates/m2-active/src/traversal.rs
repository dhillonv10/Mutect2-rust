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
use std::path::Path;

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

/// State shared by all shards.
struct Shared {
    reader: MergedBamReader,
    header: MergedHeader,
    params: Params,
    counts: FilterCounts,
    rng: JavaRandom,
    evaluator: MutectActivityEvaluator,
    reads_downsampled: u64,
}

/// `MultiIntervalLocalReadShard.iterator()`: source -> read filter -> post-filter transformer -> downsampler
/// (`ReadsDownsamplingIterator` = `PushToPullIterator` around the `MutectDownsampler`).
struct Pipeline { downsampler: MutectDownsampler, cached: VecDeque<Read>, input_done: bool, finished: bool }

impl Pipeline {
    fn next_filtered(reader: &mut MergedBamReader, header: &MergedHeader, params: &Params, counts: &mut FilterCounts, contig: &[u8]) -> Result<Option<Read>> {
        while let Some((mut read, extra)) = reader.next_read(header)? {
            counts.processed += 1;
            if let Some(f) = first_failing_filter(&read, &extra, header, params) { counts.filtered[f] += 1; continue; }
            if !params.dont_clip_itr_artifacts { palindrome_artifact_clip(&mut read, contig, params.min_palindrome_size); }
            return Ok(Some(read));
        }
        Ok(None)
    }
    /// `PushToPullIterator.next` (lazy instead of one-ahead; the element sequence is identical)
    fn next(&mut self, reader: &mut MergedBamReader, header: &MergedHeader, params: &Params, counts: &mut FilterCounts, rng: &mut JavaRandom, contig: &[u8]) -> Result<Option<Read>> {
        if let Some(r) = self.cached.pop_front() { return Ok(Some(r)); }
        if self.finished { return Ok(None); }
        // fillCache
        while !self.input_done && !self.downsampler.has_finalized_items() {
            match Self::next_filtered(reader, header, params, counts, contig)? {
                Some(r) => self.downsampler.submit(r, rng),
                None => self.input_done = true,
            }
        }
        if self.input_done { self.downsampler.signal_end_of_input(rng); }
        self.cached = self.downsampler.consume_finalized_items().into();
        if self.cached.is_empty() { self.finished = true; }
        Ok(self.cached.pop_front())
    }
}

/// `PeekableIterator` over the `ReadCachingIterator`: every read handed to the locus iterator is registered in
/// the store and appended to the read cache of the AssemblyRegionIterator.
struct Feed<'a> {
    pipeline: &'a mut Pipeline,
    reader: &'a mut MergedBamReader,
    header: &'a MergedHeader,
    params: &'a Params,
    counts: &'a mut FilterCounts,
    rng: &'a mut JavaRandom,
    contig: &'a [u8],
    read_cache: &'a mut VecDeque<u64>,
    peeked: &'a mut Option<(u64, i32, i64)>,
}

impl ReadFeed for Feed<'_> {
    fn peek(&mut self, store: &mut ReadStore) -> Result<Option<(u64, i32, i64)>> {
        if self.peeked.is_none() {
            if let Some(mut read) = self.pipeline.next(self.reader, self.header, self.params, self.counts, self.rng, self.contig)? {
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

/// One contig's worth of traversal (`MultiIntervalLocalReadShard` + `AssemblyRegionIterator`).
struct Shard {
    tid: i32,
    contig_len: i64,
    contig_seq: Vec<u8>,
    intervals: Vec<Loc>,
    // IntervalLocusIterator
    iv_idx: usize,
    iv_pos: i64,
    // IntervalAlignmentContextIterator
    current_interval: Option<i64>,
    current_ctx: AlignmentContext,
    libs_done: bool,
    // reads
    pipeline: Pipeline,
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
    fn libs_next(&mut self, sh: &mut Shared) -> Result<Option<AlignmentContext>> {
        if self.libs_done { return Ok(None); }
        let mut feed = Feed { pipeline: &mut self.pipeline, reader: &mut sh.reader, header: &sh.header, params: &sh.params, counts: &mut sh.counts, rng: &mut sh.rng,
                              contig: &self.contig_seq, read_cache: &mut self.read_cache, peeked: &mut self.peeked };
        let r = self.libs.next(&mut feed, &mut self.store)?;
        if r.is_none() { self.libs_done = true; }
        Ok(r)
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
    fn advance_alignment_context(&mut self, sh: &mut Shared) -> Result<()> {
        self.current_ctx = match self.libs_next(sh)? {
            Some(c) => c,
            // createEmptyAlignmentContext(currentInterval)
            None => AlignmentContext { tid: self.tid, pos: self.current_interval.unwrap_or(0), elements: Vec::new() },
        };
        Ok(())
    }
    fn advance_alignment_context_to_current_interval(&mut self, sh: &mut Shared) -> Result<()> {
        let Some(cur) = self.current_interval else { return Ok(()) };
        while cur > self.current_ctx.pos { self.advance_alignment_context(sh)?; }
        Ok(())
    }
    fn locus_init(&mut self, sh: &mut Shared) -> Result<()> {
        self.advance_interval_locus();
        self.advance_alignment_context(sh)?;
        self.advance_alignment_context_to_current_interval(sh)
    }
    #[inline] fn locus_has_next(&self) -> bool { self.current_interval.is_some() }
    fn locus_next(&mut self, sh: &mut Shared) -> Result<AlignmentContext> {
        let cur = self.current_interval.expect("locus_next without has_next");
        if cur == self.current_ctx.pos {
            let result = std::mem::replace(&mut self.current_ctx, AlignmentContext { tid: self.tid, pos: cur, elements: Vec::new() });
            // NOTE: Java keeps the returned context as currentAlignmentContext until it is advanced; the advance below
            // always happens when the interval moves forward, except at the very end where it no longer matters.
            self.advance_interval_locus();
            if self.current_interval.is_some() {
                // equivalent of advanceAlignmentContextToCurrentInterval(): the old context is now behind
                self.advance_alignment_context(sh)?;
                self.advance_alignment_context_to_current_interval(sh)?;
            }
            Ok(result)
        } else {
            self.advance_interval_locus();
            if let Some(next) = self.current_interval {
                if next > self.current_ctx.pos { self.advance_alignment_context_to_current_interval(sh)?; }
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
    fn skip_empty_loci(&mut self, padding: i64) -> bool {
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
        self.profile.add_zeros(cur, m);
        self.current_interval = Some(cur + m);
        self.iv_pos = cur + m + 1;
        if self.libs_done { self.current_ctx.pos = cur + m; }
        true
    }

    /// `AssemblyRegionIterator.loadNextAssemblyRegion`
    fn load_next_assembly_region(&mut self, sh: &mut Shared) -> Result<Option<PendingRegion>> {
        let (min_size, max_size, padding) = (sh.params.min_assembly_region_size, sh.params.max_assembly_region_size, sh.params.assembly_region_padding);
        let mut next_region: Option<ProfileRegion> = None;
        while self.locus_has_next() && next_region.is_none() {
            if self.skip_empty_loci(padding) { continue; }
            let pileup = self.locus_next(sh)?;
            if !self.profile.is_empty() {
                let force_conversion = pileup.pos != self.profile.end() + 1;
                self.profile.pop_ready_assembly_regions(min_size, max_size, force_conversion, &mut self.pending_regions);
            }
            let prob = if pileup.elements.is_empty() { 0.0 } else {
                let ref_base = self.contig_seq.get((pileup.pos - 1) as usize).copied().unwrap_or(b'N');
                sh.evaluator.is_active(&pileup, &self.store, ref_base)
            };
            self.profile.add(pileup.pos, prob);
            // a pending region becomes ready once the locus iterator is past the end of its padded span
            if let Some(front) = self.pending_regions.front() {
                if pileup.pos > (front.loc.end + padding).min(self.contig_len) { next_region = self.pending_regions.pop_front(); }
            }
        }
        if !self.locus_has_next() {
            // exhaust the locus iterator so that the reads of the final padded region reach the read cache
            while self.libs_next(sh)?.is_some() {}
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
}

/// Streaming, single-threaded iterator over the assembly regions of a Mutect2 run.
pub struct Traversal {
    sh: Shared,
    reference: Reference,
    /// per contig: (tid, intervals, padded intervals)
    shards: Vec<(i32, Vec<Loc>, Vec<Loc>)>,
    next_shard: usize,
    cur: Option<Shard>,
    next_read_id: u64,
    is_normal: Vec<bool>,
    regions: u64,
    active_regions: u64,
    failed: bool,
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
    pub fn new<P: AsRef<Path>, Q: AsRef<Path>>(bams: &[P], reference: Q, intervals: &[Loc], normal_samples: &[String], params: Params) -> Result<Traversal> {
        params.validate()?;
        let (reader, header) = MergedBamReader::open(bams)?;
        let reference = Reference::open(reference)?;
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
        let mut ivs: Vec<Loc> = if intervals.is_empty() {
            (0..dict.names.len()).map(|i| Loc::new(i as i32, 1, dict.lengths[i])).collect()
        } else { intervals.to_vec() };
        for l in &ivs {
            if l.tid < 0 || l.tid as usize >= dict.names.len() || l.start < 1 || l.end > dict.len(l.tid) || l.end < l.start {
                return Err(Error::msg(format!("interval {} is outside the sequence dictionary", l)));
            }
        }
        ivs = sort_and_merge(ivs);
        let mut shards: Vec<(i32, Vec<Loc>, Vec<Loc>)> = Vec::new();
        for l in ivs {
            match shards.last_mut() { Some(s) if s.0 == l.tid => s.1.push(l), _ => shards.push((l.tid, vec![l], Vec::new())) }
        }
        for s in shards.iter_mut() {
            let len = dict.len(s.0);
            s.2 = sort_and_merge(s.1.iter().map(|l| l.expand_within_contig(params.assembly_region_padding, len)).collect());
        }
        let evaluator = MutectActivityEvaluator::new(is_normal.clone(), &params);
        let rng = JavaRandom::new(params.random_seed);
        Ok(Traversal {
            sh: Shared { reader, header, params, counts: FilterCounts::default(), rng, evaluator, reads_downsampled: 0 },
            reference, shards, next_shard: 0, cur: None, next_read_id: 0, is_normal, regions: 0, active_regions: 0, failed: false,
        })
    }

    /// Merged header: sequence dictionary, read groups (`Read::read_group`), samples (`Read::sample`).
    pub fn header(&self) -> &MergedHeader { &self.sh.header }
    pub fn params(&self) -> &Params { &self.sh.params }
    /// For each sample (canonical order), whether it is a normal sample.
    pub fn is_normal(&self) -> &[bool] { &self.is_normal }
    /// Install germline-resource / panel-of-normals lookups used by `isActive` (default: none).
    pub fn set_locus_resources(&mut self, r: Option<Box<dyn LocusResources>>) { self.sh.evaluator.set_resources(r); }
    /// Statistics accumulated so far (complete once the iterator is exhausted).
    pub fn stats(&self) -> TraversalStats {
        let live = self.cur.as_ref().map(|s| s.pipeline.downsampler.discarded).unwrap_or(0);
        TraversalStats { callable_sites: self.sh.evaluator.callable_sites, filter_counts: self.sh.counts.clone(), reads_downsampled: self.sh.reads_downsampled + live, regions: self.regions, active_regions: self.active_regions }
    }
    /// Number of reads currently held in memory by the traversal (diagnostics).
    pub fn live_reads(&self) -> usize { self.cur.as_ref().map(|s| s.store.live()).unwrap_or(0) }

    fn open_shard(&mut self, idx: usize) -> Result<Shard> {
        let (tid, intervals, padded) = self.shards[idx].clone();
        let name = self.sh.header.seq_dict.name(tid).to_string();
        let contig_len = self.sh.header.seq_dict.len(tid);
        let contig_seq = self.reference.load_contig(&name)?;
        self.sh.reader.set_traversal_bounds(&padded, &self.sh.header)?;
        let p = &self.sh.params;
        let mut shard = Shard {
            tid, contig_len, contig_seq, iv_idx: 0, iv_pos: intervals[0].start, intervals,
            current_interval: None, current_ctx: AlignmentContext::default(), libs_done: false,
            pipeline: Pipeline { downsampler: MutectDownsampler::new(p.max_reads_per_alignment_start, p.max_suspicious_reads_per_alignment_start, p.downsampling_stride), cached: VecDeque::new(), input_done: false, finished: false },
            store: ReadStore::new(self.next_read_id), read_cache: VecDeque::new(), peeked: None,
            libs: LocusIteratorByState::new(self.sh.header.samples.len()),
            profile: BandPassActivityProfile::new(p.max_prob_propagation_distance, p.active_prob_threshold, p.max_assembly_region_size, tid, contig_len),
            pending_regions: VecDeque::new(), ready_region: None, previous_region_reads: Vec::new(),
        };
        shard.locus_init(&mut self.sh)?;
        shard.ready_region = shard.load_next_assembly_region(&mut self.sh)?;
        Ok(shard)
    }

    fn next_region(&mut self) -> Result<Option<AssemblyRegion>> {
        loop {
            if self.cur.is_none() {
                if self.next_shard >= self.shards.len() { return Ok(None); }
                let idx = self.next_shard;
                self.next_shard += 1;
                self.cur = Some(self.open_shard(idx)?);
            }
            let shard = self.cur.as_mut().unwrap();
            let Some(region) = shard.ready_region.take() else {
                self.next_read_id = shard.store.next_id();
                self.sh.reads_downsampled += shard.pipeline.downsampler.discarded;
                self.cur = None;
                continue;
            };
            // AssemblyRegionIterator.next(): previousRegionReads = toReturn.getReads(); readyRegion = loadNextAssemblyRegion()
            let old_previous = std::mem::replace(&mut shard.previous_region_reads, region.read_ids.clone());
            for id in old_previous {
                if region.read_ids.binary_search(&id).is_err() { shard.store.release(id, REF_REGION); }
            }
            shard.ready_region = shard.load_next_assembly_region(&mut self.sh)?;
            // Mutect2.apply -> Mutect2Engine.callRegion: cleanOverlappingReadPairs mutates the shared reads in place,
            // for inactive regions too. It runs after the NEXT region has been loaded and before the one after that.
            let pairs = pairs_by_sample(region.read_ids.iter().enumerate().map(|(i, &id)| (i, shard.store.get(id))));
            let (half_snv, half_indel) = (self.sh.params.pcr_snv_qual / 2, self.sh.params.pcr_indel_qual / 2);
            for (a, b) in pairs {
                let (ia, ib) = (region.read_ids[a], region.read_ids[b]);
                if ia == ib { continue; }
                let mut sa = shard.store.take(ia);
                let mut sb = shard.store.take(ib);
                adjust_quals_of_overlapping_paired_fragments(&mut sa.read, &mut sb.read, half_snv, Some(half_indel));
                shard.store.put_back(ia, sa);
                shard.store.put_back(ib, sb);
            }
            let reads: Vec<Read> = region.read_ids.iter().map(|&id| shard.store.get(id).clone()).collect();
            let is_active = region.is_active || self.sh.params.force_active;
            self.regions += 1;
            if is_active { self.active_regions += 1; }
            return Ok(Some(AssemblyRegion { loc: region.loc, padded_loc: region.padded, is_active, reads }));
        }
    }
}

impl Iterator for Traversal {
    type Item = Result<AssemblyRegion>;
    fn next(&mut self) -> Option<Self::Item> {
        if self.failed { return None; }
        match self.next_region() {
            Ok(Some(r)) => Some(Ok(r)),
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
