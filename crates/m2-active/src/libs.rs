//! Locus iteration: ports of `AlignmentStateMachine`, `ReadStateManager` / `PerSampleReadStateManager` and
//! `LocusIteratorByState` (GATK utils/locusiterator) as used by `AssemblyRegionIterator`:
//! no LIBS-level downsampling (`DownsamplingMethod.NONE`), `includeReadsWithDeletionAtLoci = true`,
//! `includeReadsWithNsAtLoci = false`.

use crate::local_util::is_base_inside_adaptor;
use crate::store::{ReadStore, REF_LIBS};
use m2_core::types::*;

/// Minimal `PileupElement`: which read, and where in it.
#[derive(Clone, Copy, Debug)]
pub struct PileupElement {
    /// read id (key into the traversal's read store)
    pub read_id: u64,
    /// offset into the read's bases (for a deletion: offset of the last base before it, as in GATK)
    pub offset: i32,
    /// index of the current cigar element
    pub cigar_index: u32,
    /// 0-based offset into the current cigar element
    pub offset_in_cigar: u32,
    /// the current cigar element itself (`read.cigar[cigar_index]`)
    pub current: CigarElement,
}

/// `AlignmentContext` + `ReadPileup`: the pileup at one locus. Elements are ordered by sample (canonical sample
/// order) and, within a sample, by arrival order of the reads - the same order as GATK's LIBS.
#[derive(Clone, Debug, Default)]
pub struct AlignmentContext {
    pub tid: i32,
    pub pos: i64,
    pub elements: Vec<PileupElement>,
}

/// `AlignmentStateMachine`
#[derive(Clone, Debug)]
struct AlignmentStateMachine {
    read_id: u64,
    current_cigar_element_offset: i32,
    read_offset: i32,
    genome_offset: i32,
    offset_into_current_cigar_element: i32,
    /// copy of the current element (None at the edges)
    current_element: Option<CigarElement>,
    // cached facts about the read (so that the common per-locus work does not touch the read itself)
    /// alignment start
    start: i64,
    /// `ReadUtils.isBaseInsideAdaptor`: 0 = never, 1 = loci <= `adaptor_boundary` (reverse strand read),
    /// 2 = loci >= `adaptor_boundary`
    adaptor_mode: u8,
    adaptor_boundary: i64,
}

impl AlignmentStateMachine {
    fn new(read_id: u64, read: &Read, adaptor_boundary: i64) -> Self {
        // the three cases of ReadUtils.isBaseInsideAdaptor, decided once per read
        let adaptor_mode = if !is_base_inside_adaptor(read, adaptor_boundary, adaptor_boundary) { 0 } else if read.is_reverse() { 1 } else { 2 };
        AlignmentStateMachine { read_id, current_cigar_element_offset: -1, read_offset: -1, genome_offset: -1, offset_into_current_cigar_element: -1, current_element: None,
                                start: read.start, adaptor_mode, adaptor_boundary }
    }
    /// The pileup element of this read at locus `pos` (the locus the state is at), if it contributes one:
    /// `includeReadsWithNsAtLoci == false`, `includeReadsWithDeletionAtLoci == true` (deletions are kept),
    /// bases inside the adaptor are dropped.
    #[inline]
    fn element_at(&self, pos: i64) -> Option<PileupElement> {
        let e = self.current_element?;
        if e.op == CigarOp::N || self.is_inside_adaptor(pos) { return None; }
        Some(PileupElement { read_id: self.read_id, offset: self.read_offset, cigar_index: self.current_cigar_element_offset as u32,
                             offset_in_cigar: self.offset_into_current_cigar_element as u32, current: e })
    }
    #[inline]
    fn is_inside_adaptor(&self, pos: i64) -> bool {
        match self.adaptor_mode { 0 => false, 1 => pos <= self.adaptor_boundary, _ => pos >= self.adaptor_boundary }
    }
    /// `stepForwardOnGenome` for the common case "next base of the current M/=/X/D/N element"; false if the
    /// element is exhausted (then `step_forward_on_genome` has to be used).
    #[inline]
    fn step_within_element(&mut self) -> bool {
        let Some(e) = self.current_element else { return false };
        if self.offset_into_current_cigar_element + 1 >= e.len as i32 { return false; }
        match e.op {
            CigarOp::M | CigarOp::Eq | CigarOp::X => { self.offset_into_current_cigar_element += 1; self.read_offset += 1; self.genome_offset += 1; true }
            CigarOp::D | CigarOp::N => { self.offset_into_current_cigar_element += 1; self.genome_offset += 1; true }
            _ => false,
        }
    }
    /// `stepForwardOnGenome`; `None` when the read is exhausted.
    fn step_forward_on_genome(&mut self, cigar: &[CigarElement], read_len: usize) -> Option<CigarOp> {
        loop {
            let need_next = match self.current_element { None => true, Some(e) => self.offset_into_current_cigar_element + 1 >= e.len as i32 };
            if need_next {
                self.current_cigar_element_offset += 1;
                if (self.current_cigar_element_offset as usize) < cigar.len() {
                    self.current_element = Some(cigar[self.current_cigar_element_offset as usize]);
                    self.offset_into_current_cigar_element = -1;
                    continue;
                } else {
                    // GATK throws MalformedRead if the read ends with a deletion; GoodCigarReadFilter prevents that
                    self.offset_into_current_cigar_element = 0;
                    self.read_offset = read_len as i32;
                    self.current_element = None;
                    self.genome_offset += 1;
                    return None;
                }
            }
            self.offset_into_current_cigar_element += 1;
            let e = self.current_element.unwrap();
            let done = match e.op {
                CigarOp::H | CigarOp::P => { self.offset_into_current_cigar_element = e.len as i32; false }
                CigarOp::I | CigarOp::S => { self.offset_into_current_cigar_element = e.len as i32; self.read_offset += e.len as i32; false }
                // GATK throws MalformedRead for a read starting with a deletion; GoodCigarReadFilter prevents that
                CigarOp::D | CigarOp::N => { self.genome_offset += 1; true }
                CigarOp::M | CigarOp::Eq | CigarOp::X => { self.read_offset += 1; self.genome_offset += 1; true }
            };
            if done { return Some(e.op); }
        }
    }
}

/// Source of coordinate-sorted reads for the locus iterator (`PeekableIterator<GATKRead>` over the
/// `ReadCachingIterator`). Reads are registered in the store by the feed; LIBS only sees ids.
pub(crate) trait ReadFeed {
    /// (id, tid, start) of the next read without consuming it
    fn peek(&mut self, store: &mut ReadStore) -> crate::Result<Option<(u64, i32, i64)>>;
    /// consume the peeked read
    fn advance(&mut self);
}

/// `LocusIteratorByState` (+ `ReadStateManager`).
pub(crate) struct LocusIteratorByState {
    /// `readStatesBySample` in canonical sample order
    states: Vec<Vec<AlignmentStateMachine>>,
    total_read_states: usize,
}

impl LocusIteratorByState {
    pub fn new(n_samples: usize) -> Self { LocusIteratorByState { states: vec![Vec::new(); n_samples], total_read_states: 0 } }

    fn first_state(&self) -> Option<&AlignmentStateMachine> { self.states.iter().find_map(|s| s.first()) }

    /// `ReadStateManager.collectPendingReads`
    fn collect_pending_reads(&mut self, feed: &mut dyn ReadFeed, store: &mut ReadStore) -> crate::Result<()> {
        let Some((_, peek_tid, peek_start)) = feed.peek(store)? else { return Ok(()) };
        let (first_tid, first_start) = match self.first_state() {
            None => (peek_tid, peek_start),
            Some(s) => (store.get(s.read_id).tid, s.start + s.genome_offset as i64),
        };
        while let Some((id, tid, start)) = feed.peek(store)? {
            if !(start == first_start && tid == first_tid) { break; }
            feed.advance();
            // SamplePartitioner (pass-through) + addReadsToSample: new states are appended per sample in arrival order
            let (state, sample, stepped) = {
                let slot = store.slot(id);
                let r = &slot.read;
                let mut state = AlignmentStateMachine::new(id, r, slot.adaptor_boundary);
                let stepped = state.step_forward_on_genome(&r.cigar, r.bases.len());
                (state, r.sample as usize, stepped)
            };
            if stepped.is_some() {
                store.add_ref(id, REF_LIBS);
                self.states[sample].push(state);
                self.total_read_states += 1;
            }
        }
        Ok(())
    }

    // ---- the same iteration in three steps, for callers that look at the pileup in place (parallel mode) ----

    /// Move to the next locus covered by at least one read state and return it (the pileup there may still
    /// be empty); `None` at the end. Must be followed by [`Self::step`] before the next call.
    pub fn load_next_locus(&mut self, feed: &mut dyn ReadFeed, store: &mut ReadStore) -> crate::Result<Option<(i32, i64)>> {
        loop {
            if !(self.total_read_states > 0 || feed.peek(store)?.is_some()) { return Ok(None); }
            self.collect_pending_reads(feed, store)?;
            let Some(first) = self.first_state() else { continue };
            return Ok(Some((store.get(first.read_id).tid, first.start + first.genome_offset as i64)));
        }
    }

    /// Number of pileup elements at the current locus `pos`.
    pub fn pileup_size(&self, pos: i64) -> usize {
        self.states.iter().map(|per_sample| per_sample.iter().filter(|s| s.element_at(pos).is_some()).count()).sum()
    }

    /// The pileup elements of one sample at the current locus `pos`, in pileup order.
    #[inline]
    pub fn for_each_element_of_sample<F: FnMut(&PileupElement)>(&self, sample: usize, pos: i64, mut f: F) {
        for state in &self.states[sample] {
            if let Some(pe) = state.element_at(pos) { f(&pe); }
        }
    }

    pub fn n_samples(&self) -> usize { self.states.len() }

    /// `ReadStateManager.updateReadStates`: step every read state to the next locus, drop the exhausted ones.
    pub fn step(&mut self, store: &mut ReadStore) {
        let mut removed = 0;
        for per_sample in self.states.iter_mut() {
            per_sample.retain_mut(|state| {
                if state.step_within_element() { return true; }
                let r = store.get(state.read_id);
                let alive = state.step_forward_on_genome(&r.cigar, r.bases.len()).is_some();
                if !alive { removed += 1; let id = state.read_id; store.release(id, REF_LIBS); }
                alive
            });
        }
        self.total_read_states -= removed;
    }

    /// `next()` / `lazyLoadNextAlignmentContext`: the next locus with a non-empty pileup.
    pub fn next(&mut self, feed: &mut dyn ReadFeed, store: &mut ReadStore) -> crate::Result<Option<AlignmentContext>> {
        loop {
            if !(self.total_read_states > 0 || feed.peek(store)?.is_some()) { return Ok(None); }
            self.collect_pending_reads(feed, store)?;
            let Some(first) = self.first_state() else { continue };
            let (tid, pos) = (store.get(first.read_id).tid, first.start + first.genome_offset as i64);
            // one pass per sample list: the pileup element of every state at this locus, then
            // ReadStateManager.updateReadStates (step every state forward, drop the exhausted ones)
            let mut elements = Vec::with_capacity(self.total_read_states);
            let mut removed = 0;
            for per_sample in self.states.iter_mut() {
                per_sample.retain_mut(|state| {
                    if let Some(pe) = state.element_at(pos) { elements.push(pe); }
                    if state.step_within_element() { return true; }
                    let r = store.get(state.read_id);
                    let alive = state.step_forward_on_genome(&r.cigar, r.bases.len()).is_some();
                    if !alive { removed += 1; let id = state.read_id; store.release(id, REF_LIBS); }
                    alive
                });
            }
            self.total_read_states -= removed;
            if !elements.is_empty() { return Ok(Some(AlignmentContext { tid, pos, elements })); }
        }
    }
}
