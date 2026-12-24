//! `ReadThreadingGraph` / `AbstractReadThreadingGraph` / `MultiDeBruijnVertex` / `Kmer` (GATK 4.6.1.0).
//!
//! Only what the default Mutect2 path needs: `numPruningSamples = 1`, `pruneFactor = 0` (adaptive pruning),
//! `minDanglingBranchLength = 4`, `recoverAllDanglingBranches = false`,
//! `minMatchingBasesToDanglingEndRecovery = -1` (=> legacy dangling head merging, tails need >= 1 matching base),
//! `startThreadingOnlyAtExistingVertex = false`, `increaseCountsThroughBranches = false`.
//!
//! Not modelled: `MultiSampleEdge`'s per-sample "pruning multiplicity". It is only read by
//! `findPath` as `edge.getPruningMultiplicity() < pruneFactor`, which is never true with `pruneFactor == 0`.

use crate::graph::{EId, Graph, VId};
use m2_core::alignment::remove_trailing_deletions;
use m2_core::types::{cigar_read_len, cigar_ref_len, Cigar, CigarOp};
use m2_math::sw::{SWOverhangStrategy, SWParameters, SmithWatermanAligner};
use std::collections::HashSet;
use std::hash::{BuildHasherDefault, Hasher};

/// A fast non-cryptographic hasher for byte strings (kmers).
#[derive(Default, Clone, Copy)]
pub struct KmerHasher(u64);
impl Hasher for KmerHasher {
    #[inline] fn finish(&self) -> u64 { self.0 }
    #[inline] fn write(&mut self, bytes: &[u8]) { self.0 = hash_bytes_seeded(self.0, bytes); }
    #[inline] fn write_usize(&mut self, i: usize) { self.0 = (self.0 ^ i as u64).wrapping_mul(0x9E3779B97F4A7C15); }
}
pub type KmerBuildHasher = BuildHasherDefault<KmerHasher>;

#[inline]
fn hash_bytes_seeded(mut h: u64, bytes: &[u8]) -> u64 {
    const K: u64 = 0x9E3779B97F4A7C15;
    let mut chunks = bytes.chunks_exact(8);
    for c in &mut chunks {
        let w = u64::from_le_bytes(c.try_into().unwrap());
        h = (h.rotate_left(5) ^ w).wrapping_mul(K);
    }
    let rem = chunks.remainder();
    if !rem.is_empty() {
        let mut buf = [0u8; 8];
        buf[..rem.len()].copy_from_slice(rem);
        h = (h.rotate_left(5) ^ u64::from_le_bytes(buf)).wrapping_mul(K);
    }
    h ^ (h >> 29)
}
#[inline]
pub fn hash_kmer(bytes: &[u8]) -> u64 { hash_bytes_seeded(0x243F6A8885A308D3, bytes) }

/// `kmerToVertexMap`: kmer -> vertex, the kmer bytes being those of the vertex (stored in the graph).
/// Open addressing with tombstones; only `get`/`put`/`remove`/`len` are needed (the Java `LinkedHashMap` is never
/// iterated in a way that matters: `buildGraphIfNecessary` only decorates vertex labels).
#[derive(Clone, Debug, Default)]
struct KmerTable {
    slots: Vec<u32>, // 0 = empty, 1 = tombstone, else vid + 2
    len: usize,
    used: usize,
}
impl KmerTable {
    fn clear(&mut self, expected: usize) {
        let cap = (expected * 2).next_power_of_two().max(1024);
        if self.slots.len() < cap || self.slots.len() > cap * 8 { self.slots = vec![0; cap]; } else { self.slots.iter_mut().for_each(|s| *s = 0); }
        self.len = 0; self.used = 0;
    }
    #[inline]
    fn get(&self, g: &Graph, kmer: &[u8], h: u64) -> Option<VId> {
        let mask = self.slots.len() - 1;
        let mut i = (h as usize) & mask;
        loop {
            let s = self.slots[i];
            if s == 0 { return None; }
            if s >= 2 && g.seq(s - 2) == kmer { return Some(s - 2); }
            i = (i + 1) & mask;
        }
    }
    fn grow(&mut self, g: &Graph) {
        let old = std::mem::take(&mut self.slots);
        self.slots = vec![0; (old.len() * 2).max(1024)];
        self.used = 0; self.len = 0;
        for s in old { if s >= 2 { self.insert_new(hash_kmer(g.seq(s - 2)), s - 2); } }
    }
    #[inline]
    fn insert_new(&mut self, h: u64, v: VId) {
        let mask = self.slots.len() - 1;
        let mut i = (h as usize) & mask;
        while self.slots[i] >= 2 || self.slots[i] == 1 { i = (i + 1) & mask; }
        self.slots[i] = v + 2;
        self.len += 1; self.used += 1;
    }
    /// caller guarantees the kmer is absent
    fn put(&mut self, g: &Graph, h: u64, v: VId) {
        if (self.used + 1) * 2 > self.slots.len() { self.grow(g); }
        self.insert_new(h, v);
    }
    fn remove(&mut self, g: &Graph, kmer: &[u8]) {
        if self.slots.is_empty() { return; }
        let mask = self.slots.len() - 1;
        let mut i = (hash_kmer(kmer) as usize) & mask;
        loop {
            let s = self.slots[i];
            if s == 0 { return; }
            if s >= 2 && g.seq(s - 2) == kmer { self.slots[i] = 1; self.len -= 1; return; }
            i = (i + 1) & mask;
        }
    }
}

/// `AbstractReadThreadingGraph.SequenceForKmers` (count is always 1 in this code path)
#[derive(Clone, Copy, Debug)]
pub struct SequenceForKmers<'a> {
    pub sequence: &'a [u8],
    pub start: usize,
    pub stop: usize,
    pub is_ref: bool,
}

/// scratch for `determineNonUniqueKmers`
#[derive(Default, Clone, Debug)]
pub struct NonUniqueScratch {
    table: Vec<(u64, u32, u32)>, // (hash, pos, generation)
    generation: u32,
}

/// `ReadThreadingGraph.determineNonUniqueKmers(seqForKmers, kmerSize)`: calls `found` for every kmer start
/// position `i` in `0..=stop - kmerSize` (NOTE: from 0, not from `start` - as in Java) whose kmer already occurred
/// at a smaller position of the same sequence.
pub fn determine_non_unique_kmers(seq: &SequenceForKmers, kmer_size: usize, scratch: &mut NonUniqueScratch, mut found: impl FnMut(&[u8])) {
    if seq.stop < kmer_size { return; }
    let n = seq.stop - kmer_size + 1;
    let cap = (n * 2).next_power_of_two().max(64);
    if scratch.table.len() < cap { scratch.table = vec![(0, 0, 0); cap]; scratch.generation = 0; }
    scratch.generation = scratch.generation.wrapping_add(1);
    if scratch.generation == 0 { scratch.table.iter_mut().for_each(|t| *t = (0, 0, 0)); scratch.generation = 1; }
    let generation = scratch.generation;
    let mask = scratch.table.len() - 1;
    let s = seq.sequence;
    for i in 0..n {
        let kmer = &s[i..i + kmer_size];
        let h = hash_kmer(kmer);
        let mut j = (h as usize) & mask;
        loop {
            let (th, tp, tg) = scratch.table[j];
            if tg != generation { scratch.table[j] = (h, i as u32, generation); break; }
            if th == h && &s[tp as usize..tp as usize + kmer_size] == kmer { found(kmer); break; }
            j = (j + 1) & mask;
        }
    }
}

/// true if `ReadThreadingGraph.determineNonUniqueKmers(seq, kmerSize)` is non-empty
pub fn has_non_unique_kmers(seq: &SequenceForKmers, kmer_size: usize, scratch: &mut NonUniqueScratch) -> bool {
    let mut any = false;
    determine_non_unique_kmers(seq, kmer_size, scratch, |_| any = true);
    any
}

/// `AbstractReadThreadingGraph.DanglingChainMergeHelper`
#[derive(Clone, Debug)]
pub struct DanglingChainMergeHelper {
    pub dangling_path: Vec<VId>,
    pub reference_path: Vec<VId>,
    pub dangling_path_string: Vec<u8>,
    pub reference_path_string: Vec<u8>,
    pub cigar: Cigar,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TraversalDirection { Downwards, Upwards }

const MAX_CIGAR_COMPLEXITY: usize = 3;

/// `ReadThreadingGraph`
#[derive(Clone, Debug)]
pub struct ReadThreadingGraph {
    pub g: Graph,
    kmer_table: KmerTable,
    non_unique_kmers: HashSet<Box<[u8]>, KmerBuildHasher>,
    ref_source: Option<Vec<u8>>,
    pub reference_path: Vec<VId>,
    already_built: bool,
    pub min_base_quality_to_use_in_assembly: u8,
    /// `minMatchingBasesToDanglingEndRecovery` (-1 by default)
    pub min_matching_bases_to_dangling_end_recovery: i32,
    /// `MultiSampleEdge`'s per-sample pruning multiplicities; only tracked for `--disable-adaptive-pruning`
    pruning: Option<PruningMultiplicities>,
    /// `JunctionTreeLinkedDeBruijnGraph` (`--linked-de-bruijn-graph`): no non-unique kmer handling (every kmer maps
    /// to one vertex, cycles are allowed), reference source / sink / path taken from the threaded reference
    pub linked: bool,
}

/// The `singleSampleMultiplicities` / `currentSingleSampleMultiplicity` state of every `MultiSampleEdge`, indexed by
/// edge id. Only needed when `pruneFactor > 0` (`--disable-adaptive-pruning`): `getPruningMultiplicity()` is read by
/// `LowWeightChainPruner` and by `findPath`.
#[derive(Clone, Debug)]
struct PruningMultiplicities {
    /// `singleSampleCapacity` (`--num-pruning-samples`)
    capacity: usize,
    current: Vec<i32>,
    /// the `PriorityQueue<Integer>` contents (at most `capacity` values)
    queues: Vec<Vec<i32>>,
}

impl PruningMultiplicities {
    /// `new MultiSampleEdge(isRef, 1, singleSampleCapacity)`
    fn on_new_edge(&mut self, e: EId) {
        let e = e as usize;
        if self.current.len() <= e { self.current.resize(e + 1, 1); self.queues.resize(e + 1, vec![1]); }
        self.current[e] = 1;
        self.queues[e] = vec![1];
    }
    /// `incMultiplicity(1)`
    #[inline] fn on_inc(&mut self, e: EId) { if let Some(c) = self.current.get_mut(e as usize) { *c += 1; } }
    /// `flushSingleSampleMultiplicity()` on every edge
    fn flush(&mut self) {
        for (c, q) in self.current.iter_mut().zip(self.queues.iter_mut()) {
            q.push(*c);
            if q.len() == self.capacity + 1 {
                // remove the lowest multiplicity from the list
                let i = (0..q.len()).min_by_key(|&i| q[i]).unwrap();
                q.swap_remove(i);
            }
            *c = 0;
        }
    }
    /// `getPruningMultiplicity()` = `singleSampleMultiplicities.peek()`; an edge created after the graph was built
    /// (dangling end recovery) is a fresh `MultiSampleEdge(false, 1, capacity)`
    fn get(&self, e: EId) -> i32 { self.queues.get(e as usize).map_or(1, |q| *q.iter().min().unwrap()) }
}

impl ReadThreadingGraph {
    pub fn new(kmer_size: usize, min_base_quality_to_use_in_assembly: u8, min_matching_bases_to_dangling_end_recovery: i32) -> Self {
        ReadThreadingGraph {
            g: Graph::new(kmer_size, true), kmer_table: KmerTable::default(), non_unique_kmers: HashSet::default(), ref_source: None,
            reference_path: Vec::new(), already_built: false, min_base_quality_to_use_in_assembly, min_matching_bases_to_dangling_end_recovery,
            pruning: None, linked: false,
        }
    }
    /// `new JunctionTreeLinkedDeBruijnGraph(kmerSize, ...)`
    pub fn new_linked(kmer_size: usize, min_base_quality_to_use_in_assembly: u8, min_matching_bases_to_dangling_end_recovery: i32) -> Self {
        let mut g = Self::new(kmer_size, min_base_quality_to_use_in_assembly, min_matching_bases_to_dangling_end_recovery);
        g.linked = true;
        g
    }
    /// `kmerToVertexMap.get(kmer)`
    pub fn kmer_vertex(&self, kmer: &[u8]) -> Option<VId> { self.kmer_table.get(&self.g, kmer, hash_kmer(kmer)) }
    /// `getReferenceSourceVertex()` of the linked graph: first vertex of the threaded reference
    pub fn linked_reference_source(&self) -> Option<VId> { self.reference_path.first().copied() }
    /// `getReferenceSinkVertex()` of the linked graph: last vertex of the threaded reference
    pub fn linked_reference_sink(&self) -> Option<VId> { self.reference_path.last().copied() }
    /// Track `MultiSampleEdge` pruning multiplicities with `numPruningSamples` (call before [`Self::build_by_sample`]).
    pub fn track_pruning_multiplicities(&mut self, num_pruning_samples: usize) {
        self.pruning = Some(PruningMultiplicities { capacity: num_pruning_samples.max(1), current: Vec::new(), queues: Vec::new() });
    }
    /// `edge.getPruningMultiplicity()` (requires [`Self::track_pruning_multiplicities`])
    pub fn pruning_multiplicity(&self, e: EId) -> i32 { self.pruning.as_ref().expect("pruning multiplicities are not tracked").get(e) }
    #[inline] pub fn kmer_size(&self) -> usize { self.g.kmer_size }

    /// `addRead(read)`: the maximal runs of usable bases (not `N`, quality >= min) of length >= kmerSize.
    pub fn read_segments<'a>(bases: &'a [u8], quals: &[u8], kmer_size: usize, min_qual: u8, out: &mut Vec<SequenceForKmers<'a>>) {
        let mut last_good: i64 = -1;
        let n = bases.len();
        for end in 0..=n {
            if end == n || !(bases[end] != b'N' && quals[end] >= min_qual) {
                let start = last_good;
                if start != -1 && end - start as usize >= kmer_size {
                    out.push(SequenceForKmers { sequence: bases, start: start as usize, stop: end, is_ref: false });
                }
                last_good = -1;
            } else if last_good == -1 {
                last_good = end as i64;
            }
        }
    }

    /// `buildGraphIfNecessary()` on the given pending sequences, which must be in the order of Java's
    /// `pending.values()` flattened: the reference first, then the reads grouped by sample in order of each sample's
    /// first read.
    pub fn build(&mut self, pending: &[SequenceForKmers], scratch: &mut NonUniqueScratch) {
        self.build_by_sample(pending, &[], scratch)
    }

    /// [`Self::build`] with the sample structure of `pending`: `group_ends` are the (exclusive) end indices of the
    /// per-sample lists of `pending.values()`, after each of which the single sample edge values are flushed.
    pub fn build_by_sample(&mut self, pending: &[SequenceForKmers], group_ends: &[usize], scratch: &mut NonUniqueScratch) {
        assert!(!self.already_built, "graph already built");
        let k = self.g.kmer_size;
        // preprocessReads(): nonUniqueKmers = determineNonUniques(kmerSize, all pending sequences)
        self.non_unique_kmers.clear();
        let nu = &mut self.non_unique_kmers;
        let mut total = 0usize;
        for s in pending {
            total += (s.stop - s.start).saturating_sub(k) + 1;
            // JunctionTreeLinkedDeBruijnGraph.preprocessReads() is a no-op
            if !self.linked { determine_non_unique_kmers(s, k, scratch, |kmer| { if !nu.contains(kmer) { nu.insert(kmer.into()); } }); }
        }
        let expected = (total / 8).max(pending.first().map(|s| s.sequence.len()).unwrap_or(0)) + 64;
        self.kmer_table.clear(expected);
        self.g.reserve(expected, expected * k);
        if self.pruning.is_none() {
            for s in pending { self.thread_sequence(s); }
        } else {
            let mut next_group = 0;
            for (i, s) in pending.iter().enumerate() {
                self.thread_sequence(s);
                if group_ends.get(next_group) == Some(&(i + 1)) {
                    // flush the single sample edge values from the graph
                    self.pruning.as_mut().unwrap().flush();
                    next_group += 1;
                }
            }
            assert_eq!(next_group, group_ends.len(), "bad sample groups");
        }
        self.already_built = true;
    }

    /// `findStart(seqForKmers)`
    fn find_start(&self, s: &SequenceForKmers) -> Option<usize> {
        if s.is_ref { return Some(0); }
        let k = self.g.kmer_size;
        let mut i = s.start;
        while i + k < s.stop {
            // JunctionTreeLinkedDeBruijnGraph.isThreadingStart: !startThreadingOnlyAtExistingVertex || kmers.contains(kmer)
            // (`kmers` is never filled)
            if self.linked { return Some(i); }
            // isThreadingStart with startThreadingOnlyAtExistingVertex == false
            if self.non_unique_kmers.is_empty() || !self.non_unique_kmers.contains(&s.sequence[i..i + k]) { return Some(i); }
            i += 1;
        }
        None
    }

    /// `threadSequence(seqForKmers)`
    fn thread_sequence(&mut self, s: &SequenceForKmers) {
        let k = self.g.kmer_size;
        let Some(start_pos) = self.find_start(s) else { return };
        let starting_vertex = self.get_or_create_kmer_vertex(&s.sequence[start_pos..start_pos + k]);
        // increaseCountsInMatchedKmers(seqForKmers, startingVertex, startingVertex.getSequence(), kmerSize - 2)
        {
            let mut v = starting_vertex;
            let mut offset = k as i64 - 2;
            while offset >= 0 {
                // increaseCountsThroughBranches == false: only walk back through vertices with a single incoming edge
                if self.g.in_degree(v) != 1 { break; }
                let e = self.g.in_edges(v)[0];
                let prev = self.g.source(e);
                if self.g.suffix(prev) != self.g.seq(starting_vertex)[offset as usize] { break; }
                self.g.inc_mult(e, 1);
                if let Some(pm) = self.pruning.as_mut() { pm.on_inc(e); }
                v = prev;
                offset -= 1;
            }
        }
        if s.is_ref {
            assert!(self.ref_source.is_none(), "Found two refSources!");
            self.reference_path = Vec::with_capacity(s.sequence.len().saturating_sub(k) + 1);
            self.reference_path.push(starting_vertex);
            self.ref_source = Some(s.sequence[s.start..s.start + k].to_vec());
        }
        let mut vertex = starting_vertex;
        let mut i = start_pos + 1;
        while i + k <= s.stop {
            vertex = self.extend_chain_by_one(vertex, s.sequence, i, s.is_ref);
            if s.is_ref { self.reference_path.push(vertex); }
            i += 1;
        }
    }

    /// `getOrCreateKmerVertex(sequence, start)`
    fn get_or_create_kmer_vertex(&mut self, kmer: &[u8]) -> VId {
        let h = hash_kmer(kmer);
        match self.kmer_table.get(&self.g, kmer, h) {
            Some(v) => v,
            None => self.create_vertex(kmer, h, true),
        }
    }

    /// `createVertex(kmer)` + `trackKmer`; `absent_from_map`: the caller's lookup of the kmer in
    /// `kmerToVertexMap` found nothing
    fn create_vertex(&mut self, kmer: &[u8], h: u64, absent_from_map: bool) -> VId {
        let v = self.g.add_vertex(kmer);
        // trackKmer: if (!nonUniqueKmers.contains(kmer) && !kmerToVertexMap.containsKey(kmer)) put
        if absent_from_map && (self.non_unique_kmers.is_empty() || !self.non_unique_kmers.contains(kmer)) {
            self.kmer_table.put(&self.g, h, v);
        }
        v
    }

    /// `extendChainByOne(prevVertex, sequence, kmerStart, count = 1, isRef)`
    #[inline]
    fn extend_chain_by_one(&mut self, prev: VId, sequence: &[u8], kmer_start: usize, is_ref: bool) -> VId {
        let k = self.g.kmer_size;
        let next_base = sequence[kmer_start + k - 1];
        for &e in self.g.out_edges(prev) {
            let t = self.g.target(e);
            if self.g.suffix(t) == next_base {
                self.g.inc_mult(e, 1);
                if let Some(pm) = self.pruning.as_mut() { pm.on_inc(e); }
                return t;
            }
        }
        let kmer = &sequence[kmer_start..kmer_start + k];
        // getNextKmerVertexForChainExtension -> getKmerVertex(kmer, allowRefSource = false)
        let h = hash_kmer(kmer);
        // (JunctionTreeLinkedDeBruijnGraph: kmerToVertexMap.get(kmer), the reference may revisit a vertex)
        let is_ref_source = !self.linked && self.ref_source.as_deref() == Some(kmer);
        let in_table = self.kmer_table.get(&self.g, kmer, h);
        let merge_vertex = if is_ref_source { None } else { in_table };
        assert!(self.linked || !(is_ref && merge_vertex.is_some()), "Found a unique vertex to merge into the reference graph");
        let next = match merge_vertex {
            Some(v) => v,
            None => self.create_vertex(kmer, h, in_table.is_none()),
        };
        let new_edge = self.g.add_edge(prev, next, is_ref, 1);
        if let (Some(pm), Some(e)) = (self.pruning.as_mut(), new_edge) { pm.on_new_edge(e); }
        next
    }

    /// `getNonUniqueKmers().size()`
    pub fn non_unique_kmer_count(&self) -> usize { self.non_unique_kmers.len() }

    /// `isLowQualityGraph()`
    pub fn is_low_quality_graph(&self) -> bool { !self.linked && self.non_unique_kmers.len() * 4 > self.kmer_table.len }

    /// `AbstractReadThreadingGraph.removeVertex(v)`: also forgets the vertex's kmer (whichever vertex it maps to)
    pub fn remove_vertex(&mut self, v: VId) -> bool {
        if !self.g.contains_vertex(v) { return false; }
        self.kmer_table.remove(&self.g, self.g.seq(v));
        self.g.remove_vertex(v)
    }
    pub fn remove_all_vertices(&mut self, vs: &[VId]) { for &v in vs { self.remove_vertex(v); } }

    /// `AbstractReadThreadingGraph.removeSingletonOrphanVertices()` (unlike `BaseGraph`'s, it also removes an
    /// isolated reference source)
    pub fn remove_singleton_orphan_vertices(&mut self) {
        let to_remove: Vec<VId> = self.g.vertices().filter(|&v| self.g.in_degree(v) == 0 && self.g.out_degree(v) == 0).collect();
        self.remove_all_vertices(&to_remove);
    }

    /// `removePathsNotConnectedToRef()`
    pub fn remove_paths_not_connected_to_ref(&mut self) {
        let to_remove = if self.linked {
            // getReferenceSourceVertex() / getReferenceSinkVertex() are the ends of the threaded reference
            let (src, snk) = (self.linked_reference_source().expect("ref source"), self.linked_reference_sink().expect("ref sink"));
            let from_source = self.g.reachable(src, false, true);
            let from_sink = self.g.reachable(snk, true, false);
            self.g.vertices().filter(|&v| !(from_source[v as usize] && from_sink[v as usize])).collect()
        } else { self.g.vertices_not_on_paths_connected_to_ref() };
        self.remove_all_vertices(&to_remove);
        assert!(self.g.get_sinks().len() <= 1, "Should have eliminated all but the reference sink");
        assert!(self.g.get_sources().len() <= 1, "Should have eliminated all but the reference source");
    }

    // ------------------------------------------------------------------------------------------
    // dangling tails / heads
    // ------------------------------------------------------------------------------------------

    /// `recoverDanglingTails(pruneFactor, minDanglingBranchLength, recoverAll = false, aligner, params)`
    pub fn recover_dangling_tails(&mut self, prune_factor: i32, min_dangling_branch_length: usize, aligner: &mut SmithWatermanAligner, sw: &SWParameters) -> (usize, usize) {
        self.recover_dangling_tails_all(prune_factor, min_dangling_branch_length, false, aligner, sw)
    }
    /// `recoverDanglingTails(pruneFactor, minDanglingBranchLength, recoverAll, aligner, params)`
    pub fn recover_dangling_tails_all(&mut self, prune_factor: i32, min_dangling_branch_length: usize, recover_all: bool, aligner: &mut SmithWatermanAligner, sw: &SWParameters) -> (usize, usize) {
        assert!(self.already_built, "recoverDanglingTails requires the graph be already built");
        let (mut attempted, mut recovered) = (0, 0);
        // Java iterates the live vertex set; only edges are added during the loop
        let n = self.g.vertex_capacity() as VId;
        for v in 0..n {
            if !self.g.contains_vertex(v) { continue; }
            if self.g.out_degree(v) == 0 && !self.g.is_ref_sink(v) {
                attempted += 1;
                recovered += self.recover_dangling_tail(v, prune_factor, min_dangling_branch_length, recover_all, aligner, sw);
            }
        }
        (recovered, attempted)
    }

    /// `recoverDanglingHeads(...)`
    pub fn recover_dangling_heads(&mut self, prune_factor: i32, min_dangling_branch_length: usize, aligner: &mut SmithWatermanAligner, sw: &SWParameters) -> (usize, usize) {
        self.recover_dangling_heads_all(prune_factor, min_dangling_branch_length, false, aligner, sw)
    }
    /// `recoverDanglingHeads(pruneFactor, minDanglingBranchLength, recoverAll, aligner, params)`
    pub fn recover_dangling_heads_all(&mut self, prune_factor: i32, min_dangling_branch_length: usize, recover_all: bool, aligner: &mut SmithWatermanAligner, sw: &SWParameters) -> (usize, usize) {
        assert!(self.already_built, "recoverDanglingHeads requires the graph be already built");
        let dangling_heads: Vec<VId> = self.g.vertices().filter(|&v| self.g.in_degree(v) == 0 && !self.g.is_ref_source(v)).collect();
        let (mut attempted, mut recovered) = (0, 0);
        for v in dangling_heads {
            attempted += 1;
            recovered += self.recover_dangling_head(v, prune_factor, min_dangling_branch_length, recover_all, aligner, sw);
        }
        (recovered, attempted)
    }

    fn recover_dangling_tail(&mut self, vertex: VId, prune_factor: i32, min_dangling_branch_length: usize, recover_all: bool, aligner: &mut SmithWatermanAligner, sw: &SWParameters) -> usize {
        assert!(self.g.out_degree(vertex) == 0, "Attempting to recover a dangling tail but it has out-degree > 0");
        let Some(h) = self.generate_cigar_against_downwards_reference_path_all(vertex, prune_factor, min_dangling_branch_length, recover_all, aligner, sw) else { return 0 };
        if !cigar_is_okay_to_merge(&h.cigar, false, true) { return 0; }
        self.merge_dangling_tail(&h)
    }

    fn recover_dangling_head(&mut self, vertex: VId, prune_factor: i32, min_dangling_branch_length: usize, recover_all: bool, aligner: &mut SmithWatermanAligner, sw: &SWParameters) -> usize {
        assert!(self.g.in_degree(vertex) == 0, "Attempting to recover a dangling head but it has in-degree > 0");
        let Some(mut h) = self.generate_cigar_against_upwards_reference_path_all(vertex, prune_factor, min_dangling_branch_length, recover_all, aligner, sw) else { return 0 };
        if !cigar_is_okay_to_merge(&h.cigar, true, false) { return 0; }
        if self.min_matching_bases_to_dangling_end_recovery >= 0 { self.merge_dangling_head(&mut h) } else { self.merge_dangling_head_legacy(&mut h) }
    }

    /// `mergeDanglingTail(danglingTailMergeResult)`
    pub fn merge_dangling_tail(&mut self, h: &DanglingChainMergeHelper) -> usize {
        let elements = &h.cigar;
        let last_element = elements[elements.len() - 1];
        assert!(last_element.op == CigarOp::M, "The last Cigar element must be an M");
        let last_ref_index = cigar_ref_len(&h.cigar) as i32 - 1;
        let matching_suffix = longest_suffix_match(&h.reference_path_string, &h.dangling_path_string, last_ref_index).min(last_element.len as i32);
        let min_matching = self.min_matching_bases_to_dangling_end_recovery;
        if if min_matching >= 0 { matching_suffix < min_matching } else { matching_suffix == 0 } { return 0; }
        let alt_index_to_merge = (cigar_read_len(&h.cigar) as i32 - matching_suffix - 1).max(0);
        // there is an important edge condition that we need to handle here: Smith-Waterman correctly calculates that there is a
        // deletion, that deletion is left-aligned such that the LCA node is part of that deletion, and the rest of the dangling
        // tail is a perfect match to the suffix of the reference path
        let first_element_is_deletion = elements[0].op == CigarOp::D;
        let must_handle_leading_deletion_case = first_element_is_deletion && (elements[0].len as i32 + matching_suffix == last_ref_index + 1);
        let ref_index_to_merge = last_ref_index - matching_suffix + 1 + if must_handle_leading_deletion_case { 1 } else { 0 };
        // another edge condition occurs here: if Smith-Waterman places the whole tail into an insertion then it will try to
        // merge back to the LCA, which results in a cycle in the graph
        if ref_index_to_merge == 0 { return 0; }
        self.g.add_edge(h.dangling_path[alt_index_to_merge as usize], h.reference_path[ref_index_to_merge as usize], false, 1);
        1
    }

    /// `mergeDanglingHeadLegacy(danglingHeadMergeResult)`
    pub fn merge_dangling_head_legacy(&mut self, h: &mut DanglingChainMergeHelper) -> usize {
        let first_element = h.cigar[0];
        assert!(first_element.op == CigarOp::M, "The first Cigar element must be an M");
        let indexes_to_merge = self.best_prefix_match_legacy(&h.reference_path_string, &h.dangling_path_string, first_element.len as usize);
        if indexes_to_merge <= 0 { return 0; }
        let idx = indexes_to_merge as usize;
        // we can't push back the reference path
        if idx + 1 >= h.reference_path.len() { return 0; }
        // but we can manipulate the dangling path if we need to
        if idx >= h.dangling_path.len() && !self.extend_dangling_path_against_reference(h, idx - h.dangling_path.len() + 2) { return 0; }
        self.g.add_edge(h.reference_path[idx + 1], h.dangling_path[idx], false, 1);
        1
    }

    /// `mergeDanglingHead(danglingHeadMergeResult)` (only with `minMatchingBasesToDanglingEndRecovery >= 0`)
    pub fn merge_dangling_head(&mut self, h: &mut DanglingChainMergeHelper) -> usize {
        assert!(h.cigar[0].op == CigarOp::M, "The first Cigar element must be an M");
        let (ref_idx, read_idx) = self.best_prefix_match(&h.cigar, &h.reference_path_string, &h.dangling_path_string);
        if ref_idx <= 0 || read_idx <= 0 { return 0; }
        let (ref_idx, read_idx) = (ref_idx as usize, read_idx as usize);
        if ref_idx + 1 >= h.reference_path.len() { return 0; }
        if read_idx >= h.dangling_path.len() && !self.extend_dangling_path_against_reference(h, read_idx - h.dangling_path.len() + 2) { return 0; }
        self.g.add_edge(h.reference_path[ref_idx + 1], h.dangling_path[read_idx], false, 1);
        1
    }

    /// `bestPrefixMatch(cigarElements, path1, path2)`
    fn best_prefix_match(&self, cigar: &Cigar, path1: &[u8], path2: &[u8]) -> (i32, i32) {
        let min_matching_bases = self.min_matching_bases_to_dangling_end_recovery;
        let mut ref_idx = cigar.iter().map(|ce| if ce.op.consumes_ref() { ce.len as i32 } else { 0 }).sum::<i32>() - 1;
        let mut read_idx = path2.len() as i32 - 1;
        'cigar: for ce in cigar.iter().rev() {
            if !(ce.op.consumes_read() && ce.op.consumes_ref()) { break; }
            for _ in 0..ce.len {
                if path1[ref_idx as usize] != path2[read_idx as usize] { break 'cigar; }
                ref_idx -= 1; read_idx -= 1;
            }
        }
        let matches = path2.len() as i32 - 1 - read_idx;
        if matches < min_matching_bases { (-1, -1) } else { (ref_idx, read_idx) }
    }

    /// `bestPrefixMatchLegacy(path1, path2, maxIndex)`
    fn best_prefix_match_legacy(&self, path1: &[u8], path2: &[u8], max_index: usize) -> i32 {
        // getMaxMismatchesLegacy: maxMismatchesInDanglingHead is -1 outside of tests
        let max_mismatches = 1.max(max_index / self.g.kmer_size);
        let mut mismatches = 0;
        let mut last_good_index = -1;
        for index in 0..max_index {
            if path1[index] != path2[index] {
                mismatches += 1;
                if mismatches > max_mismatches { return -1; }
                last_good_index = index as i32;
            }
        }
        last_good_index
    }

    /// `extendDanglingPathAgainstReference(danglingHeadMergeResult, numNodesToExtend, elements)`
    fn extend_dangling_path_against_reference(&mut self, h: &mut DanglingChainMergeHelper, num_nodes_to_extend: usize) -> bool {
        let k = self.g.kmer_size;
        let index_of_last_dangling_node = h.dangling_path.len() - 1;
        let offset_for_ref_end_to_dangling_end: i64 = h.cigar.iter().map(|ce| (if ce.op.consumes_ref() { ce.len as i64 } else { 0 }) - (if ce.op.consumes_read() { ce.len as i64 } else { 0 })).sum();
        let index_of_ref_node_to_use = index_of_last_dangling_node as i64 + offset_for_ref_end_to_dangling_end + num_nodes_to_extend as i64;
        if index_of_ref_node_to_use >= h.reference_path.len() as i64 { return false; }
        let dangling_source = h.dangling_path.remove(index_of_last_dangling_node);
        let ref_source_sequence = self.g.seq(h.reference_path[index_of_ref_node_to_use as usize]);
        let mut sequence_to_extend: Vec<u8> = ref_source_sequence[..num_nodes_to_extend].to_vec();
        sequence_to_extend.extend_from_slice(self.g.seq(dangling_source));
        // clean up the source and edge
        let source_edge = self.get_heaviest_outgoing_edge(dangling_source);
        let mut prev_v = self.g.target(source_edge);
        let source_mult = self.g.mult(source_edge);
        self.g.remove_edge(source_edge);
        // extend the path
        for i in (1..=num_nodes_to_extend).rev() {
            // NOTE: plain BaseGraph.addVertex - these vertices are not tracked in kmerToVertexMap
            let new_v = self.g.add_vertex(&sequence_to_extend[i..i + k]);
            if let Some(new_e) = self.g.add_edge(new_v, prev_v, false, 1) { self.g.set_mult(new_e, source_mult); }
            h.dangling_path.push(new_v);
            prev_v = new_v;
        }
        true
    }

    /// `generateCigarAgainstDownwardsReferencePath(vertex, pruneFactor, minDanglingBranchLength, recoverAll = false, ...)`
    pub fn generate_cigar_against_downwards_reference_path(&self, vertex: VId, prune_factor: i32, min_dangling_branch_length: usize, aligner: &mut SmithWatermanAligner, sw: &SWParameters) -> Option<DanglingChainMergeHelper> {
        self.generate_cigar_against_downwards_reference_path_all(vertex, prune_factor, min_dangling_branch_length, false, aligner, sw)
    }
    /// `generateCigarAgainstDownwardsReferencePath(vertex, pruneFactor, minDanglingBranchLength, recoverAll, aligner, params)`
    pub fn generate_cigar_against_downwards_reference_path_all(&self, vertex: VId, prune_factor: i32, min_dangling_branch_length: usize, recover_all: bool, aligner: &mut SmithWatermanAligner, sw: &SWParameters) -> Option<DanglingChainMergeHelper> {
        let min_tail_path_length = min_dangling_branch_length.max(1); // while heads can be 0, tails absolutely cannot
        // find the lowest common ancestor path between this vertex and the diverging master path if available
        let alt_path = self.find_path_upwards_to_lowest_common_ancestor(vertex, prune_factor, !recover_all)?;
        if self.g.is_ref_source(alt_path[0]) || alt_path.len() < min_tail_path_length + 1 { return None; }
        // now get the reference path from the LCA
        let ref_path = self.get_reference_path(alt_path[0], TraversalDirection::Downwards, Some(self.get_heaviest_incoming_edge(alt_path[1])));
        // create the Smith-Waterman strings to use
        let ref_bases = self.get_bases_for_path(&ref_path, false);
        let alt_bases = self.get_bases_for_path(&alt_path, false);
        // run Smith-Waterman to determine the best alignment (and remove trailing deletions since they aren't interesting)
        let alignment = aligner.align(&ref_bases, &alt_bases, sw, SWOverhangStrategy::LeadingIndel);
        Some(DanglingChainMergeHelper { dangling_path: alt_path, reference_path: ref_path, dangling_path_string: alt_bases, reference_path_string: ref_bases, cigar: remove_trailing_deletions(&alignment.cigar) })
    }

    /// `generateCigarAgainstUpwardsReferencePath(vertex, pruneFactor, minDanglingBranchLength, recoverAll = false, ...)`
    pub fn generate_cigar_against_upwards_reference_path(&self, vertex: VId, prune_factor: i32, min_dangling_branch_length: usize, aligner: &mut SmithWatermanAligner, sw: &SWParameters) -> Option<DanglingChainMergeHelper> {
        self.generate_cigar_against_upwards_reference_path_all(vertex, prune_factor, min_dangling_branch_length, false, aligner, sw)
    }
    /// `generateCigarAgainstUpwardsReferencePath(vertex, pruneFactor, minDanglingBranchLength, recoverAll, aligner, params)`
    pub fn generate_cigar_against_upwards_reference_path_all(&self, vertex: VId, prune_factor: i32, min_dangling_branch_length: usize, recover_all: bool, aligner: &mut SmithWatermanAligner, sw: &SWParameters) -> Option<DanglingChainMergeHelper> {
        // find the highest common descendant path between vertex and the reference source if available
        let alt_path = self.find_path_downwards_to_highest_common_descendant_of_reference(vertex, prune_factor, !recover_all)?;
        if self.g.is_ref_sink(alt_path[0]) || alt_path.len() < min_dangling_branch_length + 1 { return None; }
        // now get the reference path from the LCA
        let ref_path = self.get_reference_path(alt_path[0], TraversalDirection::Upwards, None);
        // create the Smith-Waterman strings to use
        let ref_bases = self.get_bases_for_path(&ref_path, true);
        let alt_bases = self.get_bases_for_path(&alt_path, true);
        let alignment = aligner.align(&ref_bases, &alt_bases, sw, SWOverhangStrategy::LeadingIndel);
        Some(DanglingChainMergeHelper { dangling_path: alt_path, reference_path: ref_path, dangling_path_string: alt_bases, reference_path_string: ref_bases, cigar: remove_trailing_deletions(&alignment.cigar) })
    }

    /// `findPathUpwardsToLowestCommonAncestor(vertex, pruneFactor, giveUpAtBranch)`
    fn find_path_upwards_to_lowest_common_ancestor(&self, vertex: VId, prune_factor: i32, give_up_at_branch: bool) -> Option<Vec<VId>> {
        let g = &self.g;
        if give_up_at_branch {
            self.find_path(vertex, prune_factor,
                |v| g.in_degree(v) != 1 || g.out_degree(v) >= 2,
                |v| g.out_degree(v) > 1,
                |v| g.incoming_edge_of(v).expect("no incoming edge"),
                |e| g.source(e))
        } else {
            self.find_path(vertex, prune_factor,
                |v| self.has_incident_ref_edge(v) || g.in_degree(v) == 0,
                |v| g.out_degree(v) > 1 && self.has_incident_ref_edge(v),
                |v| self.get_heaviest_incoming_edge(v),
                |e| g.source(e))
        }
    }

    /// `hasIncidentRefEdge(v)`: an INCOMING reference edge
    fn has_incident_ref_edge(&self, v: VId) -> bool { self.g.in_edges(v).iter().any(|&e| self.g.is_ref(e)) }

    /// `findPathDownwardsToHighestCommonDescendantOfReference(vertex, pruneFactor, giveUpAtBranch)`
    fn find_path_downwards_to_highest_common_descendant_of_reference(&self, vertex: VId, prune_factor: i32, give_up_at_branch: bool) -> Option<Vec<VId>> {
        let g = &self.g;
        if give_up_at_branch {
            self.find_path(vertex, prune_factor,
                |v| g.is_reference_node(v) || g.out_degree(v) != 1,
                |v| g.is_reference_node(v),
                |v| g.outgoing_edge_of(v).expect("no outgoing edge"),
                |e| g.target(e))
        } else {
            self.find_path(vertex, prune_factor,
                |v| g.is_reference_node(v) || g.out_degree(v) == 0,
                |v| g.is_reference_node(v),
                |v| self.get_heaviest_outgoing_edge(v),
                |e| g.target(e))
        }
    }

    /// `findPath(vertex, pruneFactor, done, returnPath, nextEdge, nextNode)`; the result lists the terminal vertex
    /// first and `vertex` last.
    fn find_path(&self, vertex: VId, prune_factor: i32, done: impl Fn(VId) -> bool, return_path: impl Fn(VId) -> bool, next_edge: impl Fn(VId) -> EId, next_node: impl Fn(EId) -> VId) -> Option<Vec<VId>> {
        // built in reverse (Java uses addFirst); `seen` is path + visitedNodes
        let mut path_rev: Vec<VId> = Vec::new();
        let mut seen = HashSet::<VId, KmerBuildHasher>::default();
        let mut v = vertex;
        while !done(v) {
            let edge = next_edge(v);
            // if it has too low a weight, don't use it (or previous vertexes) for the path
            // (edge.getPruningMultiplicity() < pruneFactor is never true with pruneFactor == 0)
            if prune_factor > 0 && self.pruning_multiplicity(edge) < prune_factor {
                // (the previously visited nodes stay in `seen`, like Java's visitedNodes)
                path_rev.clear();
            } else {
                path_rev.push(v);
                seen.insert(v);
            }
            v = next_node(edge);
            // Check that we aren't stuck in a loop
            if seen.contains(&v) { return None; }
        }
        path_rev.push(v);
        if return_path(v) { path_rev.reverse(); Some(path_rev) } else { None }
    }

    /// `getHeaviestIncomingEdge(v)`: ties resolve to the first edge (`Stream.max` keeps the earlier of equals)
    fn get_heaviest_incoming_edge(&self, v: VId) -> EId {
        let mut best = self.g.in_edges(v)[0];
        for &e in &self.g.in_edges(v)[1..] { if self.g.mult(e) > self.g.mult(best) { best = e; } }
        best
    }
    /// `getHeaviestOutgoingEdge(v)`
    fn get_heaviest_outgoing_edge(&self, v: VId) -> EId {
        let mut best = self.g.out_edges(v)[0];
        for &e in &self.g.out_edges(v)[1..] { if self.g.mult(e) > self.g.mult(best) { best = e; } }
        best
    }

    /// `getReferencePath(start, direction, blacklistedEdge)`
    pub fn get_reference_path(&self, start: VId, direction: TraversalDirection, blacklisted_edge: Option<EId>) -> Vec<VId> {
        if self.linked {
            return match direction {
                TraversalDirection::Downwards => self.linked_reference_path_forward_from_kmer(start, blacklisted_edge),
                TraversalDirection::Upwards => {
                    // getReferencePathBackwardsForKmer
                    match self.reference_path.iter().position(|&v| v == start) {
                        None => vec![start],
                        Some(first) => self.reference_path[..=first].iter().rev().copied().collect(),
                    }
                }
            };
        }
        let mut path = Vec::new();
        let mut v = Some(start);
        while let Some(x) = v {
            path.push(x);
            // Java would spin forever on a cycle here; bail out instead
            if path.len() > self.g.vertex_capacity() + 1 { break; }
            v = match direction {
                TraversalDirection::Downwards => self.g.get_next_reference_vertex(x, true, blacklisted_edge),
                TraversalDirection::Upwards => self.g.get_prev_reference_vertex(x),
            };
        }
        path
    }

    /// `JunctionTreeLinkedDeBruijnGraph.getReferencePathForwardFromKmer(targetKmer, blacklistedEdge)`
    fn linked_reference_path_forward_from_kmer(&self, target: VId, blacklisted_edge: Option<EId>) -> Vec<VId> {
        let last_index_of = |v: VId| self.reference_path.iter().rposition(|&x| x == v);
        let mut extra: Vec<VId> = Vec::with_capacity(2);
        let mut vert = Some(target);
        let mut final_index = last_index_of(target);
        while let (None, Some(v)) = (final_index, vert) {
            // if the current vertex is not a reference vertex but exists, add it to our list of extra bases
            extra.push(v);
            // walk forward while the path is unambiguous
            let mut it = self.g.out_edges(v).iter().copied().filter(|&e| Some(e) != blacklisted_edge);
            vert = match (it.next(), it.next()) { (Some(e), None) => Some(self.g.target(e)), _ => None };
            // defense against loops, kill the attempt if we are stuck in a loop
            if let Some(x) = vert { if extra.contains(&x) { vert = None; } }
            final_index = vert.and_then(last_index_of);
        }
        if let Some(i) = final_index { extra.extend_from_slice(&self.reference_path[i..]); }
        extra
    }

    /// `getBasesForPath(path, expandSource)`
    pub fn get_bases_for_path(&self, path: &[VId], expand_source: bool) -> Vec<u8> {
        let mut out = Vec::with_capacity(path.len() + self.g.kmer_size);
        for &v in path {
            if expand_source && self.g.is_source(v) {
                out.extend(self.g.seq(v).iter().rev());
            } else {
                out.push(self.g.suffix(v));
            }
        }
        out
    }

    /// `toSequenceGraph()`
    pub fn to_sequence_graph(&self) -> Graph { self.to_sequence_graph_marked(false) }

    /// `--graph-output`: the vertices in the kmer map when the graph was built
    pub fn unique_kmer_marks(&self) -> Vec<bool> {
        let g = &self.g;
        (0..g.vertex_capacity() as VId).map(|v| g.contains_vertex(v) && g.seq_len(v) == g.kmer_size && self.kmer_vertex(g.seq(v)) == Some(v)).collect()
    }

    /// [`Self::to_sequence_graph`]; with `mark` the `additionalInfo` of the vertices is carried over (`--graph-output`).
    pub fn to_sequence_graph_marked(&self, mark: bool) -> Graph {
        let g = &self.g;
        let mut sg = Graph::new(g.kmer_size, false);
        let mut map: Vec<VId> = vec![u32::MAX; g.vertex_capacity()];
        for v in g.vertices() {
            map[v as usize] = sg.add_vertex(g.additional_sequence(v, g.is_source(v)));
            if mark { sg.info_plus.push(g.seq_len(v) == g.kmer_size && self.kmer_vertex(g.seq(v)) == Some(v)); }
        }
        for e in g.edges() {
            sg.add_edge(map[g.source(e) as usize], map[g.target(e) as usize], g.is_ref(e), g.mult(e));
        }
        sg
    }
}

/// `AbstractReadThreadingGraph.cigarIsOkayToMerge(cigar, requireFirstElementM, requireLastElementM)`
pub fn cigar_is_okay_to_merge(cigar: &Cigar, require_first_element_m: bool, require_last_element_m: bool) -> bool {
    let n = cigar.len();
    if n == 0 || n > MAX_CIGAR_COMPLEXITY { return false; }
    if require_first_element_m && cigar[0].op != CigarOp::M { return false; }
    if require_last_element_m && cigar[n - 1].op != CigarOp::M { return false; }
    true
}

/// `AbstractReadThreadingGraph.longestSuffixMatch(seq, kmer, seqStart)`
pub fn longest_suffix_match(seq: &[u8], kmer: &[u8], seq_start: i32) -> i32 {
    for len in 1..=kmer.len() as i32 {
        let seq_i = seq_start - len + 1;
        let kmer_i = kmer.len() as i32 - len;
        if seq_i < 0 || seq[seq_i as usize] != kmer[kmer_i as usize] { return len - 1; }
    }
    kmer.len() as i32
}
