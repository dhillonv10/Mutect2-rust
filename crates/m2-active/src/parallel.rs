//! The multi-threaded traversal (no GATK counterpart; it reproduces the output of the single-threaded port).
//!
//! ```text
//!  reader threads per BAM     ~200 kb segments: decode, convert, read filters, palindrome clipping (pure per read)
//!        |  (bounded channels)
//!  merge thread               htsjdk merge order, filter counts, MutectDownsampler + RNG, read ids,
//!        |                    cutting the read stream into chunks at coverage gaps      (logically serial)
//!        |  (bounded channel + read budget)
//!  worker threads             per chunk: locus iteration + isActive, activity profile / regions,
//!        |                    reads of the regions, cleanOverlappingReadPairs
//!  Traversal::next            re-orders the chunks and hands out the regions in genomic order
//! ```
//!
//! Why the chunks are independent, and how the few couplings between neighbouring chunks are handled, is
//! derived in NOTES.md ("Parallel mode"). In short, with `M = chunk_margin()`:
//! * a cut is made only where the next read starts more than `2 M` after the end of every earlier read, at
//!   locus `m = (largest read end) + M`; within `M` of the cut there is no read, hence no pileup, hence
//!   activity probability zero on both sides, beyond the reach of the band-pass kernel;
//! * region boundaries are a function of the final probabilities and of where the open inactive region
//!   started ("origin"); a chunk that continues an interval receives that origin from its predecessor, which
//!   in turn does not emit its last (truncated, read-less, inactive) region - the successor emits it whole;
//! * the only way a region can influence later `isActive` calls is `cleanOverlappingReadPairs` lowering the
//!   qualities of reads that are still in the pileup. Workers first compute all probabilities with untouched
//!   reads and then check, per region, whether a quality lowered at the moment the serial traversal cleans
//!   that region could have been seen by a later `isActive` call; if so (rare) the chunk is re-run with the
//!   serial engine itself;
//! * no worker waits for another chunk: a chunk that needs the origin before its predecessor has published
//!   it is parked and finished by whichever worker publishes the origin.

use crate::activity::{BandPassActivityProfile, ProfileRegion};
use crate::bam_input::{coordinate_compare_keys, empty_read, fill_light_read, fill_read, overlaps_any, FetchUnit, FileLayout, SortKey};
use crate::downsampler::{Downsampled, MutectDownsampler};
use crate::f1r2::F1r2Counts;
use crate::filters::{first_failing_cheap_filter, first_failing_expensive_filter, FilterCounts};
use crate::fragments::{adjust_quals_of_overlapping_paired_fragments, pairs_by_sample};
use crate::header::MergedHeader;
use crate::libs::{LocusIteratorByState, ReadFeed};
use crate::local_util::{JavaPriorityQueue, JavaRandom};
use crate::mutect_active::{lowered_quals_could_change_activity, MutectActivityEvaluator, StatePileup};
use crate::params::Params;
use crate::reference::Reference;
use crate::store::{ReadStore, REF_REGION};
use crate::transformer::palindrome_artifact_clip;
use crate::traversal::{AssemblyRegion, Env, ReadSource, Shard, ShardPlan};
use crate::{Error, Result};
use m2_core::types::*;
use rust_htslib::bam::{self, Read as _};
use std::collections::{BTreeMap, HashMap, VecDeque};
use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::mpsc::{channel, sync_channel, Receiver, Sender, SyncSender};
use std::sync::{Arc, Condvar, Mutex};
use std::time::Duration;

/// reads per message of a streamed chunk
const READER_BATCH: usize = 512;
/// loci per unit of work of the reader threads, and how many units a file may be ahead of the merge
const SEGMENT_BP: i64 = 200_000;
const SEGMENT_READ_AHEAD: usize = 6;
/// a coverage gap only ends a chunk that already has this many reads (keeps the per-chunk overhead negligible)
const MIN_CHUNK_READS: usize = 2_000;
/// a chunk that reaches this size without a usable gap is handed to a worker as a stream (bounded memory)
const STREAM_CHUNK_READS: usize = 150_000;
/// reads handed to workers and not yet consumed by the caller (back-pressure for the merge thread)
const READ_BUDGET: usize = 600_000;
const PASS: u8 = u8::MAX;

/// Knobs of the pipeline. The defaults can be overridden through environment variables for testing only
/// (`M2_ACTIVE_MIN_CHUNK_READS`, `M2_ACTIVE_STREAM_CHUNK_READS`, `M2_ACTIVE_FORCE_EXACT=1`,
/// `M2_ACTIVE_CHECK_PILEUPS=1`: evaluate every locus a second time through a materialised pileup); none of them
/// changes the output. `M2_ACTIVE_UNSAFE_NEVER_EXACT=1` disables the serial re-run and CAN change the output; it
/// exists only to demonstrate in tests that the re-run is needed.
#[derive(Clone, Copy, Debug)]
struct Tuning { min_chunk_reads: usize, stream_chunk_reads: usize, force_exact: bool, never_exact: bool, check_pileups: bool }

impl Tuning {
    fn from_env() -> Tuning {
        let num = |k: &str, d: usize| std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
        Tuning { min_chunk_reads: num("M2_ACTIVE_MIN_CHUNK_READS", MIN_CHUNK_READS), stream_chunk_reads: num("M2_ACTIVE_STREAM_CHUNK_READS", STREAM_CHUNK_READS).max(1),
                 force_exact: num("M2_ACTIVE_FORCE_EXACT", 0) != 0, never_exact: num("M2_ACTIVE_UNSAFE_NEVER_EXACT", 0) != 0,
                 check_pileups: num("M2_ACTIVE_CHECK_PILEUPS", 0) != 0 }
    }
}

pub(crate) struct Config {
    pub bams: Vec<PathBuf>,
    pub reference_path: PathBuf,
    pub header: Arc<MergedHeader>,
    pub params: Params,
    pub shards: Arc<Vec<ShardPlan>>,
    /// one per worker thread
    pub evaluators: Vec<MutectActivityEvaluator>,
    /// given-alleles lookup for the merge thread (chunk boundaries must keep away from forced-active loci)
    pub forced: Option<Box<dyn crate::mutect_active::LocusResources>>,
}

/// Worker threads for a budget of `threads` busy threads: the readers and the merge thread together need
/// about one core, the caller is assumed to do its own work elsewhere.
pub(crate) fn worker_count(threads: usize) -> usize { threads.saturating_sub(1).max(1) }

/// Distance kept between a chunk boundary and the nearest read on either side.
///
/// Needed on the left of a cut `m` (reads end at or before `m - M`):
/// * every region whose padded span can contain a read starts at or before `m - M + padding`; it is popped
///   from the activity profile without a forced conversion once `maxRegion + maxProp + filter` states follow
///   its start (plus up to `filter` look-ahead states), so the chunk sees it exactly as the serial run does;
/// * the last region of the chunk (cut short at `m`) starts after `m - maxRegion` and must not reach a read.
/// Needed on the right (reads start after `m + M`): the kernel (`filter` <= 50 loci) must not reach `m`, and
/// the region that was open at the cut has to be out of the way before the first read arrives.
pub(crate) fn chunk_margin(p: &Params) -> i64 {
    p.assembly_region_padding + 2 * p.max_assembly_region_size as i64 + 2 * (p.max_prob_propagation_distance as i64 + 51) + 100
}

// ------------------------------------------------------------------------------------------------------------
// shared control state

struct Control {
    cancel: AtomicBool,
    /// hand-over of the "origin" between consecutive chunks of one interval
    anchors: Mutex<AnchorBoard>,
    in_flight: Mutex<usize>,
    in_flight_cv: Condvar,
    /// (filter counts, reads removed by the downsampler), written by the merge thread
    stats: Mutex<(FilterCounts, u64)>,
    /// diagnostics: chunks processed in total / re-run with the serial engine / processed as a stream
    chunks: AtomicUsize,
    chunks_exact: AtomicUsize,
    chunks_stream: AtomicUsize,
}

/// chunk seq -> start of the last region of that chunk, and the chunks waiting for such a value (keyed by the
/// seq of the chunk they wait for)
#[derive(Default)]
struct AnchorBoard { anchors: HashMap<u64, i64>, parked: HashMap<u64, Parked> }

fn cancelled() -> Error { Error::msg("traversal cancelled") }

impl Control {
    fn cancel(&self) {
        self.cancel.store(true, Ordering::SeqCst);
        self.anchors.lock().unwrap().parked.clear();
        self.in_flight_cv.notify_all();
    }
    fn is_cancelled(&self) -> bool { self.cancel.load(Ordering::SeqCst) }
    /// Announce the origin for the chunk after `seq` (the start of the last region of chunk `seq`). If that
    /// chunk is already parked waiting for it, it is returned and the caller has to finish it.
    fn publish_anchor(&self, seq: u64, start: i64) -> Option<Parked> {
        let mut g = self.anchors.lock().unwrap();
        match g.parked.remove(&seq) {
            Some(p) => Some(p),
            None => { g.anchors.insert(seq, start); None }
        }
    }
    /// The origin published by chunk `seq`, or - if it is not known yet - park `work` until it is
    /// (no worker ever blocks on another chunk).
    fn anchor_or_park(&self, seq: u64, work: Parked) -> Option<(i64, Parked)> {
        let mut g = self.anchors.lock().unwrap();
        match g.anchors.remove(&seq) {
            Some(v) => Some((v, work)),
            None => { g.parked.insert(seq, work); None }
        }
    }
    fn acquire_reads(&self, n: usize) -> Result<()> {
        let mut g = self.in_flight.lock().unwrap();
        while *g > 0 && *g + n > READ_BUDGET {
            if self.is_cancelled() { return Err(cancelled()); }
            g = self.in_flight_cv.wait_timeout(g, Duration::from_millis(200)).unwrap().0;
        }
        *g += n;
        Ok(())
    }
    fn release_reads(&self, n: usize) {
        let mut g = self.in_flight.lock().unwrap();
        *g = g.saturating_sub(n);
        self.in_flight_cv.notify_all();
    }
}

/// Reference contigs shared by all threads (loaded on first use, dropped when the merge thread is past them).
struct ContigCache { reference: Reference, header: Arc<MergedHeader>, map: Mutex<HashMap<i32, Arc<Vec<u8>>>> }

impl ContigCache {
    fn get(&self, tid: i32) -> Result<Arc<Vec<u8>>> {
        let mut g = self.map.lock().unwrap();
        if let Some(c) = g.get(&tid) { return Ok(c.clone()); }
        let c = Arc::new(self.reference.load_contig(self.header.seq_dict.name(tid))?);
        g.insert(tid, c.clone());
        Ok(c)
    }
    fn evict(&self, tid: i32) { self.map.lock().unwrap().remove(&tid); }
}

// ------------------------------------------------------------------------------------------------------------
// reader threads

/// A read as it travels from the reader threads through the merge to the workers: the sort key and the
/// filter verdict inline, everything else serialised in a per-segment byte arena. The worker that processes the
/// read turns it into an `m2_core::Read` - so the many small allocations of a `Read` are made (and, for the
/// reads that are never handed out, freed again) by one and the same thread.
#[derive(Clone)]
struct PackedRead {
    arena: Arc<Vec<u8>>,
    /// offset of the name in the arena; the body (see `pack_body`) follows the name for reads that pass the filters
    offset: usize,
    name_len: u32,
    /// index of the first failing read filter, or `PASS`
    verdict: u8,
    mapq: u8,
    flags: u16,
    tid: i32,
    mate_tid: i32,
    tlen: i32,
    start: i64,
    /// alignment end (after the post-filter transformer)
    end: i64,
    mate_start: i64,
    /// assigned by the merge thread
    id: u64,
}
type Item = PackedRead;

impl PackedRead {
    fn name(&self) -> &[u8] { &self.arena[self.offset..self.offset + self.name_len as usize] }
    fn sort_key(&self) -> SortKey<'_> {
        SortKey { tid: self.tid, start: self.start, flags: self.flags, name: self.name(), mapq: self.mapq, mate_tid: self.mate_tid, mate_start: self.mate_start, tlen: self.tlen }
    }
    /// The read itself (only for reads that passed the filters).
    fn unpack(&self) -> Read {
        let mut c = Cursor { buf: &self.arena, pos: self.offset };
        let name = match String::from_utf8(c.bytes(self.name_len as usize).to_vec()) { Ok(s) => s, Err(e) => String::from_utf8_lossy(e.as_bytes()).into_owned() };
        let sample = c.u32() as u16;
        let read_group = c.u32() as u16;
        let n_cigar = c.u32() as usize;
        let mut cigar = Cigar::with_capacity(n_cigar);
        for _ in 0..n_cigar { let v = c.u32(); cigar.push(CigarElement::new(v >> 4, CIGAR_OPS[((v & 0xf) as usize).min(8)])); }
        let n = c.u32() as usize;
        let bases = c.bytes(n).to_vec();
        let n = c.u32() as usize;
        let quals = c.bytes(n).to_vec();
        let mut optional = || { if c.u32() == 0 { None } else { let n = c.u32() as usize; Some(c.bytes(n).to_vec()) } };
        let base_ins_quals = optional();
        let base_del_quals = optional();
        Read { name, flags: self.flags, tid: self.tid, start: self.start, mapq: self.mapq, cigar, bases, quals, mate_tid: self.mate_tid, mate_start: self.mate_start,
               tlen: self.tlen, sample, read_group, base_ins_quals, base_del_quals, id: self.id, _reserved: () }
    }
}

impl Downsampled for PackedRead {
    #[inline] fn ds_tid(&self) -> i32 { self.tid }
    #[inline] fn ds_start(&self) -> i64 { self.start }
    #[inline] fn ds_mapq(&self) -> u8 { self.mapq }
}

const CIGAR_OPS: [CigarOp; 9] = [CigarOp::M, CigarOp::I, CigarOp::D, CigarOp::N, CigarOp::S, CigarOp::H, CigarOp::P, CigarOp::Eq, CigarOp::X];

struct Cursor<'a> { buf: &'a [u8], pos: usize }
impl<'a> Cursor<'a> {
    fn u32(&mut self) -> u32 { let b = &self.buf[self.pos..self.pos + 4]; self.pos += 4; u32::from_le_bytes([b[0], b[1], b[2], b[3]]) }
    fn bytes(&mut self, n: usize) -> &'a [u8] { let b = &self.buf[self.pos..self.pos + n]; self.pos += n; b }
}

/// Serialise everything of `r` that is not in the inline fields of [`PackedRead`] (inverse: `PackedRead::unpack`).
fn pack_body(buf: &mut Vec<u8>, r: &Read) {
    let u32le = |buf: &mut Vec<u8>, v: u32| buf.extend_from_slice(&v.to_le_bytes());
    u32le(buf, r.sample as u32);
    u32le(buf, r.read_group as u32);
    u32le(buf, r.cigar.len() as u32);
    for e in &r.cigar {
        let op = CIGAR_OPS.iter().position(|&o| o == e.op).unwrap_or(0) as u32;
        u32le(buf, e.len << 4 | op);
    }
    u32le(buf, r.bases.len() as u32);
    buf.extend_from_slice(&r.bases);
    u32le(buf, r.quals.len() as u32);
    buf.extend_from_slice(&r.quals);
    for q in [&r.base_ins_quals, &r.base_del_quals] {
        match q {
            None => u32le(buf, 0),
            Some(v) => { u32le(buf, 1); u32le(buf, v.len() as u32); buf.extend_from_slice(v); }
        }
    }
}

/// A unit of work for the reader threads of one file: a few consecutive fetches. `(interval, previous end)`:
/// records starting at or before `previous end` were already returned by the fetch before (htsjdk returns a
/// record overlapping several query intervals once).
struct Segment { tid: i32, shard: usize, fetches: Vec<FetchUnit> }

/// a CRAM segment covers at least this many slices (the slice at each segment boundary is decoded twice)
const CRAM_SLICES_PER_SEGMENT: usize = 4;

/// Cut the padded intervals of all shards into segments of roughly `SEGMENT_BP` loci. Splitting an interval
/// into consecutive pieces does not change the record sequence: a record is returned by the first piece it
/// overlaps and skipped (start <= previous end) by the following ones.
///
/// The plan is per file: a CRAM query decodes whole slices, so there the intervals are coalesced
/// (`FileLayout::fetch_units`) and the cuts are placed on slice starts, several slices apart.
fn plan_segments(shards: &[ShardPlan], layout: &FileLayout) -> (Vec<Segment>, Vec<(usize, usize)>) {
    let mut segments = Vec::new();
    let mut ranges = Vec::new();
    for (shard, plan) in shards.iter().enumerate() {
        let first = segments.len();
        let mut cur = Segment { tid: plan.tid, shard, fetches: Vec::new() };
        let mut bp = 0i64;
        let mut slices = 0usize;
        let mut prev_end = 0i64;
        let slice_starts: &[i64] = layout.slice_starts.as_ref().and_then(|v| v.get(plan.tid as usize)).map(|v| v.as_slice()).unwrap_or(&[]);
        let by_slices = layout.is_cram && !slice_starts.is_empty();
        let segment_bp = if layout.is_cram && !by_slices { 5 * SEGMENT_BP } else { SEGMENT_BP };
        for unit in layout.fetch_units(&plan.padded) {
            let iv = unit.span;
            let mut start = iv.start;
            if by_slices { slices += 1; }
            while start <= iv.end {
                let end = if by_slices {
                    // the first slice start beyond `start` that completes the quota of this segment
                    let mut k = slice_starts.partition_point(|&s| s <= start);
                    let mut end = iv.end;
                    while k < slice_starts.len() && slice_starts[k] <= iv.end {
                        slices += 1;
                        if slices > CRAM_SLICES_PER_SEGMENT && bp + (slice_starts[k] - start) >= segment_bp { end = slice_starts[k] - 1; break; }
                        k += 1;
                    }
                    end
                } else {
                    iv.end.min(start + (segment_bp - bp).max(1) - 1)
                };
                cur.fetches.push(FetchUnit { span: Loc::new(iv.tid, start, end), prev_end, filter: unit.filter });
                bp += end - start + 1;
                prev_end = end;
                start = end + 1;
                let full = if by_slices { end < iv.end } else { bp >= segment_bp };
                if full || cur.fetches.len() >= 256 {
                    segments.push(std::mem::replace(&mut cur, Segment { tid: plan.tid, shard, fetches: Vec::new() }));
                    bp = 0;
                    slices = 0;
                }
            }
        }
        if !cur.fetches.is_empty() { segments.push(cur); }
        ranges.push((first, segments.len()));
    }
    (segments, ranges)
}

/// Hand-over of the segments of one file from its reader threads to the merge thread, in order, with a
/// bounded read-ahead.
struct SegmentQueue { state: Mutex<SegmentState>, cv: Condvar }
struct SegmentState { next_to_read: usize, consumed: usize, done: HashMap<usize, Vec<Item>> }

impl SegmentQueue {
    /// next segment index for a reader thread (blocks while the read-ahead window is full); None = nothing left
    fn claim(&self, n_segments: usize, ctl: &Control) -> Option<usize> {
        let mut g = self.state.lock().unwrap();
        loop {
            if ctl.is_cancelled() || g.next_to_read >= n_segments { return None; }
            if g.next_to_read < g.consumed + SEGMENT_READ_AHEAD { g.next_to_read += 1; return Some(g.next_to_read - 1); }
            g = self.cv.wait_timeout(g, Duration::from_millis(200)).unwrap().0;
        }
    }
    fn deliver(&self, idx: usize, items: Vec<Item>) {
        self.state.lock().unwrap().done.insert(idx, items);
        self.cv.notify_all();
    }
    /// the items of segment `idx` (segments are taken in order)
    fn take(&self, idx: usize, ctl: &Control) -> Result<Vec<Item>> {
        let mut g = self.state.lock().unwrap();
        loop {
            if let Some(v) = g.done.remove(&idx) { g.consumed = idx + 1; self.cv.notify_all(); return Ok(v); }
            if ctl.is_cancelled() { return Err(cancelled()); }
            g = self.cv.wait_timeout(g, Duration::from_millis(200)).unwrap().0;
        }
    }
}

/// Reader thread of one BAM file (there may be several per file): the records of whole segments, each record
/// converted and run through the read filters and (if it passes) the post-filter transformer. Everything done
/// here is a pure function of the single record, so it can run ahead of the merge and out of order.
fn reader_thread(file_index: usize, path: PathBuf, reference_path: PathBuf, header: Arc<MergedHeader>, params: Params, shards: Arc<Vec<ShardPlan>>, segments: Arc<Vec<Segment>>,
                 queue: Arc<SegmentQueue>, cache: Arc<ContigCache>, ctl: Arc<Control>) -> Result<()> {
    let mut reader = crate::bam_input::open_indexed(&path, Some(&reference_path))?;
    let mut rec = bam::Record::new();
    let mut scratch = empty_read();
    while let Some(idx) = queue.claim(segments.len(), &ctl) {
        let seg = &segments[idx];
        let contig = cache.get(seg.tid)?;
        // (item without its arena, offset) - the arena is shared once the segment is complete
        let mut arena: Vec<u8> = Vec::new();
        let mut protos: Vec<PackedRead> = Vec::new();
        let placeholder: Arc<Vec<u8>> = Arc::new(Vec::new());
        for &FetchUnit { span: iv, prev_end, filter } in &seg.fetches {
            let Some(tid) = crate::bam_input::file_tid(header.tid_map(file_index), iv.tid) else { continue };
            reader.fetch((tid, iv.start - 1, iv.end)).map_err(|e| Error::msg(format!("query of {} failed: {}", path.display(), e)))?;
            let mut last_pos = -1i64;
            while let Some(r) = reader.read(&mut rec) {
                r.map_err(|e| Error::msg(format!("reading {} failed: {}", path.display(), e)))?;
                crate::bam_input::remap_record(&mut rec, header.tid_map(file_index));
                crate::bam_input::check_sorted(&path, &rec, &mut last_pos)?;
                if rec.pos() + 1 <= prev_end { continue; }
                if filter && !overlaps_any(&shards[seg.shard].padded, &rec) { continue; }
                let verdict = convert_record(&rec, file_index, &header, &params, &contig, &mut scratch)?;
                let offset = arena.len();
                arena.extend_from_slice(scratch.name.as_bytes());
                let end = if verdict == PASS { pack_body(&mut arena, &scratch); scratch.end() } else { scratch.start };
                protos.push(PackedRead { arena: placeholder.clone(), offset, name_len: scratch.name.len() as u32, verdict, mapq: scratch.mapq, flags: scratch.flags, tid: scratch.tid,
                                         mate_tid: scratch.mate_tid, tlen: scratch.tlen, start: scratch.start, end, mate_start: scratch.mate_start, id: 0 });
            }
        }
        let arena = Arc::new(arena);
        for p in protos.iter_mut() { p.arena = arena.clone(); }
        queue.deliver(idx, protos);
    }
    Ok(())
}

/// Convert + filter + transform one record into `read` (a scratch `Read` whose buffers are reused); returns the
/// index of the first failing read filter or `PASS`. A read that fails one of the flag / MAPQ filters is not
/// decoded further (the merge only needs its sort key to keep htsjdk's order).
fn convert_record(rec: &bam::Record, file_index: usize, header: &MergedHeader, params: &Params, contig: &[u8], read: &mut Read) -> Result<u8> {
    if let Some(chain) = &params.read_filter_chain {
        // non-default filter set: decode everything, then run the chain in order
        let extra = fill_read(rec, file_index, header, read)?;
        if let Some(f) = chain.first_failing(read, &extra, header) { return Ok((crate::filters::CHAIN_BASE + f) as u8); }
        if !params.dont_clip_itr_artifacts { palindrome_artifact_clip(read, contig, params.min_palindrome_size); }
        return Ok(PASS);
    }
    fill_light_read(rec, read);
    if let Some(f) = first_failing_cheap_filter(read, params) { return Ok(f as u8); }
    let extra = fill_read(rec, file_index, header, read)?;
    if let Some(f) = first_failing_expensive_filter(read, &extra, header, params) { return Ok(f as u8); }
    if !params.dont_clip_itr_artifacts { palindrome_artifact_clip(read, contig, params.min_palindrome_size); }
    Ok(PASS)
}

// ------------------------------------------------------------------------------------------------------------
// merge thread: htsjdk merge, filter counts, downsampler, read ids, chunking

struct FileHead { queue: Arc<SegmentQueue>, next_segment: usize, shard_end: usize, batch: std::vec::IntoIter<Item>, head: Option<Item> }

impl FileHead {
    /// load the next record of this file (within the current shard) into the head slot
    fn advance(&mut self, ctl: &Control) -> Result<()> {
        self.head = None;
        loop {
            if let Some(it) = self.batch.next() { self.head = Some(it); return Ok(()); }
            if self.next_segment >= self.shard_end { return Ok(()); }
            self.batch = self.queue.take(self.next_segment, ctl)?.into_iter();
            self.next_segment += 1;
        }
    }
}

enum StreamMsg {
    Reads(Vec<PackedRead>),
    /// end of the chunk: last locus of the chunk (`None` = end of the contig's intervals) and whether the next
    /// chunk continues the same interval
    End { limit: Option<i64>, continues_next: bool },
}

struct ChunkJob {
    seq: u64,
    tid: i32,
    contig: Arc<Vec<u8>>,
    contig_len: i64,
    /// loci of the chunk; for a stream: all remaining loci of the contig (cut when the stream ends)
    pieces: Vec<Loc>,
    /// the first piece continues an interval begun in the previous chunk
    continues_prev: bool,
    continues_next: bool,
    first_id: u64,
    reads: Vec<PackedRead>,
    stream: Option<Receiver<StreamMsg>>,
}

struct Chunker<'a> {
    plan: &'a ShardPlan,
    contig: Arc<Vec<u8>>,
    contig_len: i64,
    margin: i64,
    /// first locus not yet assigned to a chunk: interval index and position
    iv_idx: usize,
    pos: i64,
    continues_prev: bool,
    reads: Vec<PackedRead>,
    max_end: i64,
    n_in_chunk: usize,
    first_id: u64,
    stream: Option<SyncSender<StreamMsg>>,
    seq: &'a mut u64,
    tuning: Tuning,
    job_tx: &'a SyncSender<ChunkJob>,
    ctl: &'a Control,
    forced: Option<&'a mut Box<dyn crate::mutect_active::LocusResources>>,
}

impl Chunker<'_> {
    /// The loci from the cursor up to `limit` (None: all remaining); advances the cursor unless `peek`.
    /// Returns the pieces and whether the locus after `limit` lies in the same interval.
    fn take_pieces(&mut self, limit: Option<i64>, peek: bool) -> (Vec<Loc>, bool) {
        let (mut iv_idx, mut pos) = (self.iv_idx, self.pos);
        let mut pieces = Vec::new();
        let mut continues = false;
        while iv_idx < self.plan.intervals.len() {
            let iv = self.plan.intervals[iv_idx];
            let start = pos.max(iv.start);
            match limit {
                Some(m) if m < start => break,
                Some(m) if m < iv.end => { pieces.push(Loc::new(iv.tid, start, m)); pos = m + 1; continues = true; break; }
                _ => { pieces.push(Loc::new(iv.tid, start, iv.end)); iv_idx += 1; pos = 0; }
            }
        }
        if !peek { self.iv_idx = iv_idx; self.pos = pos; }
        (pieces, continues)
    }

    fn send_job(&mut self, job: ChunkJob) -> Result<()> {
        let r = self.job_tx.send(job).map_err(|_| cancelled());
        r
    }

    fn push(&mut self, read: PackedRead) -> Result<()> {
        if self.n_in_chunk >= self.tuning.min_chunk_reads && read.start - self.max_end > 2 * self.margin {
            // Loci that are active without reads (`--alleles`) count like reads: the cut needs a stretch of
            // `2 M` without any of them. `g`: the last occupied locus before the candidate stretch.
            let (tid, two_m) = (self.plan.tid, 2 * self.margin);
            let mut g = self.max_end;
            let cut = loop {
                if read.start - g <= two_m { break None; }
                match self.forced.as_mut().and_then(|r| r.next_forced_active(tid, g + 1)) {
                    Some(f) if f <= g + two_m => g = f,
                    _ => break Some(g + self.margin),
                }
            };
            if let Some(limit) = cut { self.close(Some(limit))?; }
        }
        if self.n_in_chunk == 0 { self.first_id = read.id; self.max_end = i64::MIN; }
        self.max_end = self.max_end.max(read.end);
        self.n_in_chunk += 1;
        self.reads.push(read);
        if let Some(tx) = &self.stream {
            if self.reads.len() >= READER_BATCH {
                tx.send(StreamMsg::Reads(std::mem::take(&mut self.reads))).map_err(|_| cancelled())?;
            }
        } else if self.reads.len() >= self.tuning.stream_chunk_reads {
            // no gap in sight: let a worker start on what we have and feed it the rest as it comes
            let (tx, rx) = sync_channel(8);
            let (pieces, _) = self.take_pieces(None, true);
            let job = ChunkJob { seq: *self.seq, tid: self.plan.tid, contig: self.contig.clone(), contig_len: self.contig_len, pieces, continues_prev: self.continues_prev,
                                 continues_next: false, first_id: self.first_id, reads: std::mem::take(&mut self.reads), stream: Some(rx) };
            self.send_job(job)?;
            self.stream = Some(tx);
        }
        Ok(())
    }

    /// End the current chunk at locus `limit` (None: at the end of the contig's intervals).
    fn close(&mut self, limit: Option<i64>) -> Result<()> {
        let (pieces, continues_next) = self.take_pieces(limit, false);
        if let Some(tx) = self.stream.take() {
            if !self.reads.is_empty() { tx.send(StreamMsg::Reads(std::mem::take(&mut self.reads))).map_err(|_| cancelled())?; }
            tx.send(StreamMsg::End { limit, continues_next }).map_err(|_| cancelled())?;
        } else {
            if pieces.is_empty() && self.reads.is_empty() { return Ok(()); }
            let reads = std::mem::take(&mut self.reads);
            self.ctl.acquire_reads(reads.len())?;
            let job = ChunkJob { seq: *self.seq, tid: self.plan.tid, contig: self.contig.clone(), contig_len: self.contig_len, pieces, continues_prev: self.continues_prev,
                                 continues_next, first_id: self.first_id, reads, stream: None };
            self.send_job(job)?;
        }
        *self.seq += 1;
        self.continues_prev = continues_next;
        self.n_in_chunk = 0;
        Ok(())
    }
}

fn merge_thread(header: Arc<MergedHeader>, params: Params, shards: Arc<Vec<ShardPlan>>, cache: Arc<ContigCache>, queues: Vec<Arc<SegmentQueue>>,
                segment_ranges: Vec<Vec<(usize, usize)>>, job_tx: SyncSender<ChunkJob>, ctl: Arc<Control>, tuning: Tuning,
                mut forced: Option<Box<dyn crate::mutect_active::LocusResources>>) -> Result<()> {
    let mut files: Vec<FileHead> = queues.into_iter().map(|queue| FileHead { queue, next_segment: 0, shard_end: 0, batch: Vec::new().into_iter(), head: None }).collect();
    let mut rng = JavaRandom::new(params.random_seed);
    let mut counts = FilterCounts::default();
    let mut discarded = 0u64;
    let mut next_id = 0u64;
    let mut seq = 0u64;
    let margin = chunk_margin(&params);
    for (shard_index, plan) in shards.iter().enumerate() {
        let contig = cache.get(plan.tid)?;
        // MergingSamRecordIterator: a java.util.PriorityQueue of the per-file iterators, added in reader order
        let mut pq = JavaPriorityQueue::new();
        for i in 0..files.len() {
            files[i].next_segment = segment_ranges[i][shard_index].0;
            files[i].shard_end = segment_ranges[i][shard_index].1;
            files[i].advance(&ctl)?;
            if files[i].head.is_some() {
                let f = &files;
                pq.offer(i, &mut |a, b| coordinate_compare_keys(&f[a].head.as_ref().unwrap().sort_key(), &f[b].head.as_ref().unwrap().sort_key()));
            }
        }
        let mut downsampler: MutectDownsampler<PackedRead> = MutectDownsampler::new(params.max_reads_per_alignment_start, params.max_suspicious_reads_per_alignment_start, params.downsampling_stride);
        let mut chunker = Chunker { plan, contig, contig_len: header.seq_dict.len(plan.tid), margin, iv_idx: 0, pos: 0, continues_prev: false, reads: Vec::new(), max_end: i64::MIN,
                                    n_in_chunk: 0, first_id: next_id, stream: None, seq: &mut seq, tuning, job_tx: &job_tx, ctl: &ctl, forced: forced.as_mut() };
        loop {
            let polled = { let f = &files; pq.poll(&mut |a, b| coordinate_compare_keys(&f[a].head.as_ref().unwrap().sort_key(), &f[b].head.as_ref().unwrap().sort_key())) };
            let Some(i) = polled else { break };
            let item = files[i].head.take().expect("polled file has a head record");
            files[i].advance(&ctl)?;
            if files[i].head.is_some() {
                let f = &files;
                pq.offer(i, &mut |a, b| coordinate_compare_keys(&f[a].head.as_ref().unwrap().sort_key(), &f[b].head.as_ref().unwrap().sort_key()));
            }
            counts.processed += 1;
            if item.verdict != PASS { counts.bump(item.verdict as usize); continue; }
            // PushToPullIterator around the MutectDownsampler: finalized reads are consumed as soon as there are any
            downsampler.submit(item, &mut rng);
            if downsampler.has_finalized_items() {
                for mut r in downsampler.consume_finalized_items() { r.id = next_id; next_id += 1; chunker.push(r)?; }
            }
            if ctl.is_cancelled() { return Err(cancelled()); }
        }
        downsampler.signal_end_of_input(&mut rng);
        for mut r in downsampler.consume_finalized_items() { r.id = next_id; next_id += 1; chunker.push(r)?; }
        chunker.close(None)?;
        discarded += downsampler.discarded;
        cache.evict(plan.tid);
        *ctl.stats.lock().unwrap() = (counts.clone(), discarded);
    }
    Ok(())
}

// ------------------------------------------------------------------------------------------------------------
// workers

enum StreamOut { Regions(Vec<AssemblyRegion>), Done { callable: u64, f1r2: Option<F1r2Counts> } }
enum OutBody { Regions(Vec<AssemblyRegion>), Stream(Receiver<Result<StreamOut>>) }
struct ChunkOut { seq: u64, body: OutBody, callable: u64, n_reads: usize, f1r2: Option<F1r2Counts> }

/// A region as cut from the activity profile, plus the locus at which the serial engine hands it out
/// (`i64::MAX`: only when the loci of the chunk are exhausted).
struct BuiltRegion { loc: Loc, is_active: bool, ready_at: i64 }

/// The region-building half of `AssemblyRegionIterator.loadNextAssemblyRegion` for precomputed activity
/// probabilities: `nonzero` lists the loci (ascending, all inside `pieces`) with a non-zero probability, every
/// other locus of `pieces` has probability 0. Mirrors `Shard::load_next_assembly_region` step by step,
/// including the fact that at most one region is handed out per locus.
fn build_regions(nonzero: &[(i64, f64)], pieces: &[Loc], origin: Option<i64>, tid: i32, contig_len: i64, p: &Params) -> Vec<BuiltRegion> {
    let (min_size, max_size, padding) = (p.min_assembly_region_size, p.max_assembly_region_size, p.assembly_region_padding);
    let mut profile = BandPassActivityProfile::new(p.max_prob_propagation_distance, p.active_prob_threshold, p.max_assembly_region_size, tid, contig_len);
    if let (Some(o), Some(first)) = (origin, pieces.first()) {
        if o < first.start { profile.add_zeros(o, first.start - o); }
    }
    let mut pending: VecDeque<ProfileRegion> = VecDeque::new();
    let mut out = Vec::new();
    let mut k = 0usize;
    for piece in pieces {
        let mut pos = piece.start;
        while pos <= piece.end {
            let next_nonzero = nonzero.get(k).map(|x| x.0).unwrap_or(i64::MAX);
            if next_nonzero > pos && (profile.is_empty() || profile.end() + 1 == pos) {
                // a run of zero-probability loci during which no region can be popped or become ready
                let mut m = (piece.end - pos + 1).min(next_nonzero - pos).min(profile.loci_until_possible_pop());
                if let Some(front) = pending.front() { m = m.min((front.loc.end + padding).min(contig_len) - pos + 1); }
                if m > 0 { profile.add_zeros(pos, m); pos += m; continue; }
            }
            if !profile.is_empty() {
                let force_conversion = pos != profile.end() + 1;
                profile.pop_ready_assembly_regions(min_size, max_size, force_conversion, &mut pending);
            }
            let prob = if next_nonzero == pos { k += 1; nonzero[k - 1].1 } else { 0.0 };
            profile.add(pos, prob);
            if let Some(front) = pending.front() {
                if pos > (front.loc.end + padding).min(contig_len) {
                    let r = pending.pop_front().unwrap();
                    out.push(BuiltRegion { loc: r.loc, is_active: r.is_active, ready_at: pos });
                }
            }
            pos += 1;
        }
    }
    if !profile.is_empty() { profile.pop_ready_assembly_regions(min_size, max_size, true, &mut pending); }
    out.extend(pending.into_iter().map(|r| BuiltRegion { loc: r.loc, is_active: r.is_active, ready_at: i64::MAX }));
    out
}

/// LIBS input for a chunk whose reads are already in the store.
struct StoreFeed { next: u64, end: u64 }
impl ReadFeed for StoreFeed {
    fn peek(&mut self, store: &mut ReadStore) -> Result<Option<(u64, i32, i64)>> {
        if self.next >= self.end { return Ok(None); }
        let r = store.get(self.next);
        Ok(Some((self.next, r.tid, r.start)))
    }
    fn advance(&mut self) { self.next += 1; }
}

/// Reads of a chunk for the serial engine.
struct VecSource { reads: std::vec::IntoIter<Read> }
impl ReadSource for VecSource {
    fn next_read(&mut self) -> Result<Option<Read>> { Ok(self.reads.next()) }
}

/// Reads of a streamed chunk for the serial engine.
struct StreamSource { pending: VecDeque<PackedRead>, rx: Receiver<StreamMsg>, end: Option<(Option<i64>, bool)> }
impl ReadSource for StreamSource {
    fn next_read(&mut self) -> Result<Option<Read>> {
        loop {
            if let Some(r) = self.pending.pop_front() { return Ok(Some(r.unpack())); }
            if self.end.is_some() { return Ok(None); }
            match self.rx.recv() {
                Ok(StreamMsg::Reads(v)) => self.pending = v.into(),
                Ok(StreamMsg::End { limit, continues_next }) => self.end = Some((limit, continues_next)),
                Err(_) => return Err(cancelled()),
            }
        }
    }
    fn end_limit(&self) -> Option<i64> { self.end.and_then(|e| e.0) }
}

struct Worker {
    evaluator: MutectActivityEvaluator,
    params: Params,
    n_samples: usize,
    ctl: Arc<Control>,
    force_exact: bool,
    never_exact: bool,
    check_pileups: bool,
}

impl Worker {
    /// Run the serial engine over a chunk. All regions but the last are passed to `emit`; the last one is
    /// returned (the caller drops it if the next chunk continues the interval, see the module docs).
    fn run_engine(&mut self, tid: i32, contig_len: i64, contig: Arc<Vec<u8>>, pieces: Vec<Loc>, origin: Option<i64>, first_id: u64, src: &mut dyn ReadSource,
                  emit: &mut dyn FnMut(AssemblyRegion) -> Result<()>) -> Result<Option<AssemblyRegion>> {
        let mut shard = Shard::new(tid, contig_len, contig, pieces, origin, first_id, self.n_samples, &self.params);
        let mut held: Option<AssemblyRegion> = None;
        let mut env = Env { src, evaluator: &mut self.evaluator, params: &self.params };
        shard.start(&mut env)?;
        while let Some(r) = shard.next_region(&mut env)? {
            if let Some(h) = held.replace(r) { emit(h)?; }
        }
        Ok(held)
    }

    /// A streamed chunk: the serial engine itself, fed by the merge thread while it runs.
    fn process_stream(&mut self, mut job: ChunkJob, origin: Option<i64>, res_tx: &Sender<Result<ChunkOut>>, todo: &mut Vec<(Parked, i64)>) -> Result<()> {
        self.ctl.chunks_stream.fetch_add(1, Ordering::Relaxed);
        let rx_in = job.stream.take().expect("stream job");
        let (tx, rx) = sync_channel::<Result<StreamOut>>(4);
        res_tx.send(Ok(ChunkOut { seq: job.seq, body: OutBody::Stream(rx), callable: 0, n_reads: 0, f1r2: None })).map_err(|_| cancelled())?;
        let callable0 = self.evaluator.callable_sites;
        let mut src = StreamSource { pending: std::mem::take(&mut job.reads).into(), rx: rx_in, end: None };
        let mut batch: Vec<AssemblyRegion> = Vec::new();
        let result = self.run_engine(job.tid, job.contig_len, job.contig.clone(), std::mem::take(&mut job.pieces), origin, job.first_id, &mut src, &mut |r| {
            batch.push(r);
            if batch.len() >= 64 { tx.send(Ok(StreamOut::Regions(std::mem::take(&mut batch)))).map_err(|_| cancelled())?; }
            Ok(())
        });
        // the engine cannot finish before the read stream has ended, so `end` is known here
        let continues_next = src.end.map(|e| e.1).unwrap_or(false);
        let result = result.and_then(|held| match held {
            Some(h) if continues_next => {
                if h.is_active || !h.reads.is_empty() { return Err(Error::msg("internal error: the region at a chunk boundary is not an empty inactive region")); }
                if let Some(next) = self.ctl.publish_anchor(job.seq, h.loc.start) { todo.push((next, h.loc.start)); }
                Ok(())
            }
            Some(h) => { batch.push(h); Ok(()) }
            None => Ok(()),
        });
        match result {
            Ok(()) => {
                if !batch.is_empty() { tx.send(Ok(StreamOut::Regions(batch))).map_err(|_| cancelled())?; }
                let f1r2 = self.evaluator.take_f1r2();
                tx.send(Ok(StreamOut::Done { callable: self.evaluator.callable_sites - callable0, f1r2 })).map_err(|_| cancelled())?;
                Ok(())
            }
            Err(e) => { let _ = tx.send(Err(e.clone())); Err(e) }
        }
    }

    /// First half of a chunk: everything that does not depend on the previous chunk.
    fn analyse(&mut self, job: ChunkJob, todo: &mut Vec<(Parked, i64)>) -> Result<Analysed> {
        let ChunkJob { seq, tid, contig, contig_len, pieces, continues_prev, continues_next, first_id, reads, .. } = job;
        let n = reads.len();
        let p = self.params.clone();
        let callable0 = self.evaluator.callable_sites;

        // ---- P: locus iteration + isActive on the untouched reads -------------------------------------------
        let mut store = ReadStore::new(first_id);
        let mut starts: Vec<i64> = Vec::with_capacity(n);
        let mut ends: Vec<i64> = Vec::with_capacity(n);
        // max_end[i] = largest end among reads 0..=i
        let mut max_end: Vec<i64> = Vec::with_capacity(n);
        for packed in reads {
            let r = packed.unpack();
            drop(packed);
            let e = r.end();
            if let Some(&s) = starts.last() { if r.start < s { return Err(Error::msg("internal error: reads of a chunk are not sorted by start")); } }
            starts.push(r.start);
            ends.push(e);
            max_end.push(max_end.last().map_or(e, |&m: &i64| m.max(e)));
            store.insert(r, REF_REGION);
        }
        let mut nonzero: Vec<(i64, f64)> = Vec::new();
        // loci that are active whatever the pileup (given alleles), also those without any read
        let mut forced: Vec<i64> = Vec::new();
        if self.evaluator.has_resources() {
            for piece in &pieces {
                let mut from = piece.start;
                while let Some(f) = self.evaluator.next_forced_active(tid, from) {
                    if f > piece.end { break; }
                    forced.push(f);
                    from = f + 1;
                }
            }
        }
        // F1R2 counts depend on the base qualities as GATK sees them at each locus (after the cleaning of earlier
        // regions): they are taken when the chunk is replayed by the serial engine, not here
        self.evaluator.f1r2_collecting = false;
        {
            let mut fi = 0usize;
            let mut libs = LocusIteratorByState::new(self.n_samples);
            let mut feed = StoreFeed { next: first_id, end: first_id + n as u64 };
            let mut pi = 0usize;
            let check = self.check_pileups;
            while let Some((ctx_tid, pos)) = libs.load_next_locus(&mut feed, &mut store)? {
                while pi < pieces.len() && pieces[pi].end < pos { pi += 1; }
                if pi < pieces.len() && pieces[pi].start <= pos {
                    // loci with read states but no pileup element are skipped, as LocusIteratorByState.next does
                    let size = libs.pileup_size(pos);
                    while fi < forced.len() && forced[fi] < pos { fi += 1; }
                    let is_forced = fi < forced.len() && forced[fi] == pos;
                    if size > 0 && !is_forced {
                        let prob = self.evaluator.is_active_pileup(&StatePileup { libs: &libs, store: &store, pos, size }, ctx_tid, pos, &contig);
                        if check {
                            // test mode: the same locus through a materialised AlignmentContext must agree
                            let mut elements = Vec::new();
                            for s in 0..libs.n_samples() { libs.for_each_element_of_sample(s, pos, |pe| elements.push(*pe)); }
                            let ctx = crate::libs::AlignmentContext { tid: ctx_tid, pos, elements };
                            let callable = self.evaluator.callable_sites;
                            let expected = self.evaluator.is_active(&ctx, &store, &contig);
                            self.evaluator.callable_sites = callable;
                            if expected != prob || ctx.elements.len() != size { return Err(Error::msg(format!("internal error: pileup mismatch at {}", pos))); }
                        }
                        if prob != 0.0 { nonzero.push((pos, prob)); }
                    }
                }
                libs.step(&mut store);
            }
        }
        self.evaluator.f1r2_collecting = true;
        if !forced.is_empty() {
            let mut merged = Vec::with_capacity(nonzero.len() + forced.len());
            let (mut a, mut b) = (nonzero.into_iter().peekable(), forced.into_iter().peekable());
            loop {
                match (a.peek(), b.peek()) {
                    (Some(&(p, _)), Some(&f)) if p < f => merged.push(a.next().unwrap()),
                    (_, Some(_)) => merged.push((b.next().unwrap(), 1.0)),
                    (Some(_), None) => merged.push(a.next().unwrap()),
                    (None, None) => break,
                }
            }
            nonzero = merged;
        }
        // ---- B: region boundaries ---------------------------------------------------------------------------
        // If the chunk continues an interval, the origin of the inactive region that is open at its start comes
        // from the previous chunk. Our own last region does not depend on it if an active region or an interval
        // start lies in between: then the next chunk can be told right away.
        let regions = build_regions(&nonzero, &pieces, None, tid, contig_len, &p);
        let origin_independent = !continues_prev || pieces.len() > 1 || regions.iter().any(|r| r.is_active);
        let mut published = false;
        if continues_next && origin_independent {
            published = true;
            let start = regions.last().map(|r| r.loc.start).unwrap_or(0);
            if let Some(next) = self.ctl.publish_anchor(seq, start) { todo.push((next, start)); }
        }
        Ok(Analysed { seq, tid, contig, contig_len, pieces, continues_next, first_id, n, store, starts, ends, max_end, nonzero, regions, published,
                      callable: self.evaluator.callable_sites - callable0 })
    }

    /// Second half of a chunk, once the origin is known (`None`: the chunk starts at an interval start).
    fn finish(&mut self, a: Analysed, origin: Option<i64>, todo: &mut Vec<(Parked, i64)>) -> Result<ChunkOut> {
        let Analysed { seq, tid, contig, contig_len, pieces, continues_next, first_id, n, mut store, starts, ends, max_end, nonzero, regions, published, callable, .. } = a;
        let p = self.params.clone();
        let padding = p.assembly_region_padding;
        let regions = match origin {
            Some(o) if o != pieces[0].start => build_regions(&nonzero, &pieces, Some(o), tid, contig_len, &p),
            _ => regions,
        };
        if continues_next && !published {
            let start = regions.last().map(|r| r.loc.start).unwrap_or(0);
            if let Some(next) = self.ctl.publish_anchor(seq, start) { todo.push((next, start)); }
        }
        // the last region is cut short by the chunk boundary; the next chunk produces it in full
        let n_emit = if continues_next { regions.len() - 1 } else { regions.len() };
        if continues_next {
            let last = regions.last().unwrap();
            if last.is_active || max_end.last().is_some_and(|&e| e >= last.loc.start - padding) {
                return Err(Error::msg("internal error: the region at a chunk boundary is not an empty inactive region"));
            }
        }
        let padded_of = |loc: &Loc| Loc::new(tid, (loc.start - padding).max(1), (loc.end + padding).min(contig_len));

        // ---- could cleanOverlappingReadPairs have changed an isActive result in the serial order of events? ------
        // Region j is cleaned right after region j+1 has been handed out, i.e. after the locus `ready_at` of
        // region j+1 was evaluated. A pair cleaned there can only matter for later loci that both mates cover,
        // and only where the lowered qualities are actually looked at.
        let (half_snv, half_indel) = (p.pcr_snv_qual / 2, p.pcr_indel_qual / 2);
        // with F1R2 collection every chunk is replayed by the serial engine (see `analyse`)
        let collect_f1r2 = self.evaluator.has_f1r2();
        let mut exact = self.force_exact || collect_f1r2;
        for j in 0..n_emit {
            if exact { break; }
            let Some(next) = regions.get(j + 1) else { break };
            if next.ready_at == i64::MAX { continue; }
            let padded = padded_of(&regions[j].loc);
            let hi = starts.partition_point(|&s| s <= padded.end);
            if hi == 0 || max_end[hi - 1] <= next.ready_at { continue; }
            let lo = max_end.partition_point(|&e| e < padded.start);
            let in_region = (lo..hi).filter(|&i| ends[i] >= padded.start).map(|i| (i, store.get(first_id + i as u64)));
            for (a, b) in pairs_by_sample(in_region) {
                if a == b || ends[a].min(ends[b]) <= next.ready_at { continue; }
                let (ra, rb) = (store.get(first_id + a as u64), store.get(first_id + b as u64));
                let (mut ca, mut cb) = (ra.clone(), rb.clone());
                adjust_quals_of_overlapping_paired_fragments(&mut ca, &mut cb, half_snv, Some(half_indel));
                if lowered_quals_could_change_activity(ra, &ca.quals, next.ready_at, &contig, p.pcr_snv_qual)
                    || lowered_quals_could_change_activity(rb, &cb.quals, next.ready_at, &contig, p.pcr_snv_qual) { exact = true; break; }
            }
        }
        self.ctl.chunks.fetch_add(1, Ordering::Relaxed);
        if exact && (!self.never_exact || collect_f1r2) {
            // rare: redo the chunk exactly as the single-threaded traversal would
            self.ctl.chunks_exact.fetch_add(1, Ordering::Relaxed);
            // the sites are counted again by the engine (on this worker's evaluator)
            let callable0 = self.evaluator.callable_sites;
            let mut out = Vec::with_capacity(n_emit);
            let mut src = VecSource { reads: store.into_reads().into_iter() };
            let held = self.run_engine(tid, contig_len, contig, pieces, origin, first_id, &mut src, &mut |r| { out.push(r); Ok(()) })?;
            match held {
                Some(h) if continues_next => {
                    if h.is_active || h.loc.start != regions.last().unwrap().loc.start { return Err(Error::msg("internal error: chunk boundary mismatch")); }
                }
                Some(h) => out.push(h),
                None => {}
            }
            return Ok(ChunkOut { seq, body: OutBody::Regions(out), callable: self.evaluator.callable_sites - callable0, n_reads: n, f1r2: self.evaluator.take_f1r2() });
        }

        // ---- R: reads of each region, cleanOverlappingReadPairs in region order --------------------------------
        // Only the reads of emitted regions are observable from here on (all probabilities are computed), so a
        // pair needs cleaning only if one of its reads is still going to be handed out.
        let emits = |r: &BuiltRegion| r.is_active || p.inactive_region_reads;
        let mut observable = vec![false; n];
        {
            let (mut lo, mut hi) = (0usize, 0usize);
            for r in regions[..n_emit].iter().filter(|r| emits(r)) {
                let padded = padded_of(&r.loc);
                while lo < n && max_end[lo] < padded.start { lo += 1; }
                while hi < n && starts[hi] <= padded.end { hi += 1; }
                for i in lo..hi { if ends[i] >= padded.start { observable[i] = true; } }
            }
        }
        let mut out = Vec::with_capacity(n_emit);
        let (mut lo, mut hi) = (0usize, 0usize);
        let mut idx: Vec<usize> = Vec::new();
        for r in &regions[..n_emit] {
            let padded = padded_of(&r.loc);
            while lo < n && max_end[lo] < padded.start { lo += 1; }
            while hi < n && starts[hi] <= padded.end { hi += 1; }
            idx.clear();
            idx.extend((lo..hi).filter(|&i| ends[i] >= padded.start));
            if idx.len() >= 2 && idx.iter().any(|&i| observable[i]) {
                // the pairing itself (FragmentCollection) depends on all reads of the region
                let pairs = pairs_by_sample(idx.iter().map(|&i| (i, store.get(first_id + i as u64))));
                for (a, b) in pairs {
                    if a == b || !(observable[a] || observable[b]) { continue; }
                    let (ia, ib) = (first_id + a as u64, first_id + b as u64);
                    let mut sa = store.take(ia);
                    let mut sb = store.take(ib);
                    adjust_quals_of_overlapping_paired_fragments(&mut sa.read, &mut sb.read, half_snv, Some(half_indel));
                    store.put_back(ia, sa);
                    store.put_back(ib, sb);
                }
            }
            let reads: Vec<Read> = if emits(r) { idx.iter().map(|&i| store.get(first_id + i as u64).clone()).collect() } else { Vec::new() };
            out.push(AssemblyRegion { loc: r.loc, padded_loc: padded, is_active: r.is_active, reads });
        }
        drop(store);
        Ok(ChunkOut { seq, body: OutBody::Regions(out), callable, n_reads: n, f1r2: None })
    }

    /// Process one chunk as far as possible; chunks that were waiting for a result of this one are finished too.
    fn process(&mut self, job: ChunkJob, res_tx: &Sender<Result<ChunkOut>>) -> Result<()> {
        // (work that had been parked, the origin it was waiting for)
        let mut todo: Vec<(Parked, i64)> = Vec::new();
        let n = job.reads.len();
        let (seq, continues_prev) = (job.seq, job.continues_prev);
        let first = if job.stream.is_some() {
            Parked::Stream(job)
        } else if job.pieces.is_empty() {
            // reads without any traversal locus nearby cannot occur (they are fetched for the padded intervals)
            res_tx.send(Ok(ChunkOut { seq, body: OutBody::Regions(Vec::new()), callable: 0, n_reads: n, f1r2: None })).map_err(|_| cancelled())?;
            return Ok(());
        } else {
            Parked::Analysed(Box::new(self.analyse(job, &mut todo)?))
        };
        let mut next: Option<(Parked, Option<i64>)> = if continues_prev {
            self.ctl.anchor_or_park(seq - 1, first).map(|(o, w)| (w, Some(o)))
        } else {
            Some((first, None))
        };
        loop {
            match next.take() {
                Some((Parked::Stream(job), origin)) => self.process_stream(job, origin, res_tx, &mut todo)?,
                Some((Parked::Analysed(a), origin)) => {
                    let out = self.finish(*a, origin, &mut todo)?;
                    res_tx.send(Ok(out)).map_err(|_| cancelled())?;
                }
                None => {}
            }
            match todo.pop() {
                Some((work, origin)) => next = Some((work, Some(origin))),
                None => return Ok(()),
            }
            if self.ctl.is_cancelled() { return Err(cancelled()); }
        }
    }
}

/// The state of a chunk between the two halves of its processing.
struct Analysed {
    seq: u64,
    tid: i32,
    contig: Arc<Vec<u8>>,
    contig_len: i64,
    pieces: Vec<Loc>,
    continues_next: bool,
    first_id: u64,
    n: usize,
    store: ReadStore,
    starts: Vec<i64>,
    ends: Vec<i64>,
    /// max_end[i] = largest end among reads 0..=i
    max_end: Vec<i64>,
    /// loci with a non-zero activity probability
    nonzero: Vec<(i64, f64)>,
    /// regions for the case that the chunk starts a new inactive region at its first locus
    regions: Vec<BuiltRegion>,
    /// the origin for the next chunk has been announced already
    published: bool,
    /// callable sites counted during the locus iteration
    callable: u64,
}

/// A chunk that cannot proceed before the previous chunk has announced the origin.
enum Parked { Stream(ChunkJob), Analysed(Box<Analysed>) }

fn worker_thread(mut w: Worker, jobs: Arc<Mutex<Receiver<ChunkJob>>>, res_tx: Sender<Result<ChunkOut>>) -> Result<()> {
    loop {
        let job = { let g = jobs.lock().unwrap(); g.recv() };
        let Ok(job) = job else { return Ok(()) };
        if w.ctl.is_cancelled() { return Err(cancelled()); }
        w.process(job, &res_tx)?;
    }
}

// ------------------------------------------------------------------------------------------------------------
// the consumer side

pub(crate) struct ParallelTraversal {
    ctl: Arc<Control>,
    rx: Receiver<Result<ChunkOut>>,
    next_seq: u64,
    waiting: BTreeMap<u64, ChunkOut>,
    current: VecDeque<AssemblyRegion>,
    current_stream: Option<Receiver<Result<StreamOut>>>,
    callable_sites: u64,
    /// F1R2 counts of the chunks consumed so far, in chunk order, not yet fetched by the traversal
    f1r2: Vec<F1r2Counts>,
    done: bool,
}

/// Run a thread body; an error or a panic cancels the whole pipeline and is reported to the consumer.
fn spawn_guarded<F: FnOnce() -> Result<()> + Send + 'static>(name: &str, ctl: Arc<Control>, err_tx: Sender<Result<ChunkOut>>, body: F) -> Result<()> {
    std::thread::Builder::new().name(name.to_string()).spawn(move || {
        let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(body));
        let err = match r {
            Ok(Ok(())) => return,
            Ok(Err(e)) => e,
            Err(p) => {
                let msg = p.downcast_ref::<String>().cloned().or_else(|| p.downcast_ref::<&str>().map(|s| s.to_string())).unwrap_or_default();
                Error::msg(format!("internal error (panic in traversal thread): {}", msg))
            }
        };
        let was_cancelled = ctl.is_cancelled();
        ctl.cancel();
        if !was_cancelled { let _ = err_tx.send(Err(err)); }
    }).map(|_| ()).map_err(|e| Error::msg(format!("cannot spawn thread: {}", e)))
}

impl ParallelTraversal {
    pub(crate) fn start(cfg: Config) -> Result<ParallelTraversal> {
        let Config { bams, reference_path, header, params, shards, evaluators, forced } = cfg;
        let ctl = Arc::new(Control { cancel: AtomicBool::new(false), anchors: Mutex::new(AnchorBoard::default()), in_flight: Mutex::new(0),
                                     in_flight_cv: Condvar::new(), stats: Mutex::new((FilterCounts::default(), 0)),
                                     chunks: AtomicUsize::new(0), chunks_exact: AtomicUsize::new(0), chunks_stream: AtomicUsize::new(0) });
        let cache = Arc::new(ContigCache { reference: Reference::open(&reference_path)?, header: header.clone(), map: Mutex::new(HashMap::new()) });
        let (res_tx, res_rx) = channel::<Result<ChunkOut>>();
        let tuning = Tuning::from_env();
        let mut segment_ranges = Vec::new();
        let n_workers = evaluators.len();
        let readers_per_file = (n_workers.div_ceil(2)).clamp(1, 4);
        let mut queues = Vec::new();
        for (i, path) in bams.into_iter().enumerate() {
            let (segments, ranges) = plan_segments(&shards, &FileLayout::of(&path, header.seq_dict.names.len(), header.tid_map(i)));
            let segments = Arc::new(segments);
            segment_ranges.push(ranges);
            let queue = Arc::new(SegmentQueue { state: Mutex::new(SegmentState { next_to_read: 0, consumed: 0, done: HashMap::new() }), cv: Condvar::new() });
            queues.push(queue.clone());
            for k in 0..readers_per_file {
                let (h, p, sh, sg, q, c, ct, path, rp) = (header.clone(), params.clone(), shards.clone(), segments.clone(), queue.clone(), cache.clone(), ctl.clone(), path.clone(), reference_path.clone());
                spawn_guarded(&format!("m2-read-{}-{}", i, k), ctl.clone(), res_tx.clone(), move || reader_thread(i, path, rp, h, p, sh, sg, q, c, ct))?;
            }
        }
        let (job_tx, job_rx) = sync_channel::<ChunkJob>(n_workers * 2);
        {
            let (h, p, s, c, k) = (header.clone(), params.clone(), shards.clone(), cache.clone(), ctl.clone());
            spawn_guarded("m2-merge", ctl.clone(), res_tx.clone(), move || merge_thread(h, p, s, c, queues, segment_ranges, job_tx, k, tuning, forced))?;
        }
        let job_rx = Arc::new(Mutex::new(job_rx));
        for (i, evaluator) in evaluators.into_iter().enumerate() {
            let w = Worker { evaluator, params: params.clone(), n_samples: header.samples.len(), ctl: ctl.clone(), force_exact: tuning.force_exact, never_exact: tuning.never_exact, check_pileups: tuning.check_pileups };
            let (jobs, tx) = (job_rx.clone(), res_tx.clone());
            spawn_guarded(&format!("m2-region-{}", i), ctl.clone(), res_tx.clone(), move || worker_thread(w, jobs, tx))?;
        }
        Ok(ParallelTraversal { ctl, rx: res_rx, next_seq: 0, waiting: BTreeMap::new(), current: VecDeque::new(), current_stream: None, callable_sites: 0, f1r2: Vec::new(), done: false })
    }

    pub(crate) fn next_region(&mut self) -> Result<Option<AssemblyRegion>> {
        loop {
            if let Some(r) = self.current.pop_front() { return Ok(Some(r)); }
            if self.done { return Ok(None); }
            if let Some(rx) = &self.current_stream {
                match rx.recv() {
                    Ok(Ok(StreamOut::Regions(v))) => self.current = v.into(),
                    Ok(Ok(StreamOut::Done { callable, f1r2 })) => { self.callable_sites += callable; self.f1r2.extend(f1r2); self.current_stream = None; self.next_seq += 1; }
                    Ok(Err(e)) => return Err(e),
                    Err(_) => return Err(self.failure("a traversal worker terminated unexpectedly")),
                }
                continue;
            }
            if let Some(out) = self.waiting.remove(&self.next_seq) {
                match out.body {
                    OutBody::Regions(v) => {
                        self.current = v.into();
                        self.callable_sites += out.callable;
                        self.f1r2.extend(out.f1r2);
                        self.ctl.release_reads(out.n_reads);
                        self.next_seq += 1;
                    }
                    OutBody::Stream(rx) => self.current_stream = Some(rx),
                }
                continue;
            }
            match self.rx.recv() {
                Ok(Ok(out)) => { self.waiting.insert(out.seq, out); }
                Ok(Err(e)) => return Err(e),
                Err(_) => {
                    // all threads are gone: either everything has been delivered or something was lost
                    if !self.waiting.is_empty() { return Err(self.failure("internal error: a chunk of the traversal was lost")); }
                    self.done = true;
                }
            }
        }
    }

    fn failure(&self, msg: &str) -> Error {
        // prefer the error a thread reported, if any is queued
        while let Ok(m) = self.rx.try_recv() { if let Err(e) = m { return e; } }
        Error::msg(msg)
    }

    /// (callable sites of the chunks consumed so far, filter counts, reads removed by the downsampler)
    pub(crate) fn stats(&self) -> (u64, FilterCounts, u64) {
        let g = self.ctl.stats.lock().unwrap();
        (self.callable_sites, g.0.clone(), g.1)
    }
    pub(crate) fn live_reads(&self) -> usize { *self.ctl.in_flight.lock().unwrap() }
    /// The F1R2 counts of the chunks consumed since the last call, in genomic order.
    pub(crate) fn take_f1r2(&mut self) -> Vec<F1r2Counts> { std::mem::take(&mut self.f1r2) }
    /// (chunks, of which re-run with the serial engine, chunks processed as a stream)
    pub(crate) fn chunk_counts(&self) -> (usize, usize, usize) {
        (self.ctl.chunks.load(Ordering::Relaxed), self.ctl.chunks_exact.load(Ordering::Relaxed), self.ctl.chunks_stream.load(Ordering::Relaxed))
    }
}

impl Drop for ParallelTraversal {
    fn drop(&mut self) { self.ctl.cancel(); }
}
