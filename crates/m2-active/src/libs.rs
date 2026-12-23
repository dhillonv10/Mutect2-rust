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
}

impl AlignmentStateMachine {
    fn new(read_id: u64) -> Self {
        AlignmentStateMachine { read_id, current_cigar_element_offset: -1, read_offset: -1, genome_offset: -1, offset_into_current_cigar_element: -1, current_element: None }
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
            Some(s) => { let r = store.get(s.read_id); (r.tid, r.start + s.genome_offset as i64) }
        };
        while let Some((id, tid, start)) = feed.peek(store)? {
            if !(start == first_start && tid == first_tid) { break; }
            feed.advance();
            // SamplePartitioner (pass-through) + addReadsToSample: new states are appended per sample in arrival order
            let mut state = AlignmentStateMachine::new(id);
            let (sample, stepped) = {
                let r = store.get(id);
                (r.sample as usize, state.step_forward_on_genome(&r.cigar, r.bases.len()))
            };
            if stepped.is_some() {
                store.add_ref(id, REF_LIBS);
                self.states[sample].push(state);
                self.total_read_states += 1;
            }
        }
        Ok(())
    }

    /// `next()` / `lazyLoadNextAlignmentContext`: the next locus with a non-empty pileup.
    pub fn next(&mut self, feed: &mut dyn ReadFeed, store: &mut ReadStore) -> crate::Result<Option<AlignmentContext>> {
        loop {
            if !(self.total_read_states > 0 || feed.peek(store)?.is_some()) { return Ok(None); }
            self.collect_pending_reads(feed, store)?;
            let Some(first) = self.first_state() else { continue };
            let (tid, pos) = { let r = store.get(first.read_id); (r.tid, r.start + first.genome_offset as i64) };
            let mut elements = Vec::with_capacity(self.total_read_states);
            for per_sample in &self.states {
                for state in per_sample {
                    let Some(e) = state.current_element else { continue };
                    if e.op == CigarOp::N { continue; } // includeReadsWithNsAtLoci == false
                    let slot = store.slot(state.read_id);
                    if !is_base_inside_adaptor(&slot.read, slot.adaptor_boundary, pos) {
                        // includeReadsWithDeletionAtLoci == true: deletions are kept
                        elements.push(PileupElement { read_id: state.read_id, offset: state.read_offset, cigar_index: state.current_cigar_element_offset as u32, offset_in_cigar: state.offset_into_current_cigar_element as u32 });
                    }
                }
            }
            // ReadStateManager.updateReadStates
            let mut removed = 0;
            for per_sample in self.states.iter_mut() {
                per_sample.retain_mut(|state| {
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
