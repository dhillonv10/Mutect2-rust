//! Shared storage for the reads that are currently "live" in the traversal.
//!
//! In GATK the same `GATKRead` object is referenced by the locus iterator, by the read cache of the
//! AssemblyRegionIterator and by one or more assembly regions, and `Mutect2Engine.callRegion` mutates base
//! qualities in place (see `fragments.rs`). We mimic the sharing with a slab indexed by the read id.

use m2_core::types::Read;
use std::collections::VecDeque;

pub(crate) const REF_REGION: u8 = 1; // referenced by the read cache / a pending or previous region
pub(crate) const REF_LIBS: u8 = 2;   // referenced by a LocusIteratorByState read state

pub(crate) struct Slot {
    pub read: Read,
    /// cached `GATKRead.getAdaptorBoundary()`
    pub adaptor_boundary: i64,
    refs: u8,
}

#[derive(Default)]
pub(crate) struct ReadStore {
    base: u64,
    slots: VecDeque<Option<Slot>>,
}

impl ReadStore {
    pub fn new(first_id: u64) -> Self { ReadStore { base: first_id, slots: VecDeque::new() } }
    /// id the next inserted read must carry
    pub fn next_id(&self) -> u64 { self.base + self.slots.len() as u64 }
    pub fn insert(&mut self, read: Read, refs: u8) {
        debug_assert_eq!(read.id, self.next_id());
        let adaptor_boundary = crate::local_util::get_adaptor_boundary(&read);
        self.slots.push_back(Some(Slot { read, adaptor_boundary, refs }));
    }
    #[inline] pub fn slot(&self, id: u64) -> &Slot { self.slots[(id - self.base) as usize].as_ref().expect("read already released") }
    #[inline] pub fn get(&self, id: u64) -> &Read { &self.slot(id).read }
    /// temporarily take a read out (to mutate two reads at once); must be followed by `put_back`
    pub fn take(&mut self, id: u64) -> Slot { self.slots[(id - self.base) as usize].take().expect("read already released") }
    pub fn put_back(&mut self, id: u64, slot: Slot) { self.slots[(id - self.base) as usize] = Some(slot); }
    pub fn add_ref(&mut self, id: u64, r: u8) { if let Some(s) = self.slots[(id - self.base) as usize].as_mut() { s.refs |= r; } }
    /// drop one kind of reference; the read is freed once nobody references it
    pub fn release(&mut self, id: u64, r: u8) {
        let idx = (id - self.base) as usize;
        if let Some(s) = self.slots[idx].as_mut() {
            s.refs &= !r;
            if s.refs == 0 { self.slots[idx] = None; }
        }
        while let Some(None) = self.slots.front() { self.slots.pop_front(); self.base += 1; }
    }
    /// all reads still stored, in id order
    pub fn into_reads(self) -> Vec<Read> { self.slots.into_iter().flatten().map(|s| s.read).collect() }
    pub fn live(&self) -> usize { self.slots.iter().filter(|s| s.is_some()).count() }
}
