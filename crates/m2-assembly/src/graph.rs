//! Directed graph with the observable behaviour of GATK's `BaseGraph` (a JGraphT 1.1.0 `DefaultDirectedGraph`).
//!
//! What matters for reproducing GATK is the *iteration order* of JGraphT:
//! * `vertexSet()` is a `LinkedHashMap` key set  -> insertion order, removals keep the order of the rest;
//! * `edgeSet()` is a `LinkedHashMap` key set    -> insertion order;
//! * `incomingEdgesOf(v)` / `outgoingEdgesOf(v)` are `ArrayUnenforcedSet`s (array lists) -> insertion order,
//!   removal shifts the rest;
//! * no parallel edges: `addEdge(s, t, e)` is a silent no-op (returns false) when an edge `s -> t` exists;
//!   self loops are allowed;
//! * vertices (`MultiDeBruijnVertex`, `SeqVertex`) and edges compare by identity.
//!
//! Vertices and edges live in arenas and ids are never reused, so "insertion order" is simply increasing id
//! among the live entries.

pub type VId = u32;
pub type EId = u32;

/// Small ordered list of edge ids (inline up to 4, as almost every de Bruijn vertex has degree <= 4).
#[derive(Clone, Debug, Default)]
pub struct EdgeList {
    len: u32,
    inl: [u32; 4],
    heap: Vec<u32>,
}

impl EdgeList {
    #[inline]
    pub fn as_slice(&self) -> &[u32] {
        if self.heap.is_empty() { &self.inl[..self.len as usize] } else { &self.heap }
    }
    #[inline]
    pub fn len(&self) -> usize { if self.heap.is_empty() { self.len as usize } else { self.heap.len() } }
    #[inline]
    pub fn is_empty(&self) -> bool { self.len() == 0 }
    #[inline]
    fn push(&mut self, e: u32) {
        if !self.heap.is_empty() {
            self.heap.push(e);
        } else if (self.len as usize) < 4 {
            self.inl[self.len as usize] = e;
            self.len += 1;
        } else {
            self.heap.reserve(8);
            self.heap.extend_from_slice(&self.inl);
            self.heap.push(e);
            self.len = 0;
        }
    }
    fn remove(&mut self, e: u32) {
        if !self.heap.is_empty() {
            if let Some(p) = self.heap.iter().position(|&x| x == e) { self.heap.remove(p); }
            if self.heap.is_empty() { self.len = 0; }
        } else {
            let n = self.len as usize;
            if let Some(p) = self.inl[..n].iter().position(|&x| x == e) {
                self.inl.copy_within(p + 1..n, p);
                self.len -= 1;
            }
        }
    }
    fn clear(&mut self) { self.len = 0; self.heap.clear(); }
}

/// `BaseGraph<V, E>`: vertices carry a byte sequence, edges a multiplicity and an is-reference flag
/// (`BaseEdge`; the per-sample pruning multiplicity of `MultiSampleEdge` is not modelled, see `rt_graph`).
#[derive(Clone, Debug)]
pub struct Graph {
    pub kmer_size: usize,
    /// true for the read threading graph (`MultiDeBruijnVertex`): a non-source vertex only contributes its last
    /// base (`getAdditionalSequence`); false for `SeqGraph`/`SeqVertex` (always the whole sequence).
    pub debruijn: bool,
    arena: Vec<u8>,
    v_off: Vec<u32>,
    v_len: Vec<u32>,
    v_alive: Vec<bool>,
    v_out: Vec<EdgeList>,
    v_in: Vec<EdgeList>,
    n_vertices: usize,
    e_src: Vec<VId>,
    e_dst: Vec<VId>,
    e_mult: Vec<i32>,
    e_ref: Vec<bool>,
    e_alive: Vec<bool>,
    n_edges: usize,
    /// `--graph-output` only: per vertex, whether its `additionalInfo` is `+` (a vertex of the kmer map when the
    /// read threading graph was built); empty otherwise
    pub info_plus: Vec<bool>,
}

impl Graph {
    pub fn new(kmer_size: usize, debruijn: bool) -> Graph {
        assert!(kmer_size > 0, "kmerSize must be > 0 but got {kmer_size}");
        Graph {
            kmer_size, debruijn, arena: Vec::new(), v_off: Vec::new(), v_len: Vec::new(), v_alive: Vec::new(), v_out: Vec::new(), v_in: Vec::new(),
            n_vertices: 0, e_src: Vec::new(), e_dst: Vec::new(), e_mult: Vec::new(), e_ref: Vec::new(), e_alive: Vec::new(), n_edges: 0, info_plus: Vec::new(),
        }
    }

    /// Reset to an empty graph keeping the allocations.
    pub fn reset(&mut self, kmer_size: usize, debruijn: bool) {
        self.kmer_size = kmer_size; self.debruijn = debruijn;
        self.arena.clear(); self.v_off.clear(); self.v_len.clear(); self.v_alive.clear();
        self.v_out.clear(); self.v_in.clear();
        self.n_vertices = 0;
        self.e_src.clear(); self.e_dst.clear(); self.e_mult.clear(); self.e_ref.clear(); self.e_alive.clear(); self.n_edges = 0; self.info_plus.clear();
    }

    pub fn reserve(&mut self, vertices: usize, bytes: usize) {
        self.arena.reserve(bytes);
        self.v_off.reserve(vertices); self.v_len.reserve(vertices); self.v_alive.reserve(vertices);
        self.v_out.reserve(vertices); self.v_in.reserve(vertices);
        self.e_src.reserve(vertices); self.e_dst.reserve(vertices); self.e_mult.reserve(vertices); self.e_ref.reserve(vertices); self.e_alive.reserve(vertices);
    }

    // ---- vertices ----
    /// `addVertex(new Vertex(seq))`
    pub fn add_vertex(&mut self, seq: &[u8]) -> VId {
        let id = self.v_off.len() as VId;
        self.v_off.push(self.arena.len() as u32);
        self.v_len.push(seq.len() as u32);
        self.arena.extend_from_slice(seq);
        self.v_alive.push(true);
        self.v_out.push(EdgeList::default());
        self.v_in.push(EdgeList::default());
        self.n_vertices += 1;
        id
    }
    #[inline] pub fn contains_vertex(&self, v: VId) -> bool { (v as usize) < self.v_alive.len() && self.v_alive[v as usize] }
    #[inline] pub fn vertex_count(&self) -> usize { self.n_vertices }
    /// upper bound (exclusive) of vertex ids ever allocated
    #[inline] pub fn vertex_capacity(&self) -> usize { self.v_alive.len() }
    #[inline] pub fn edge_capacity(&self) -> usize { self.e_alive.len() }
    /// `vertexSet()` in iteration order
    pub fn vertices(&self) -> impl Iterator<Item = VId> + '_ {
        self.v_alive.iter().enumerate().filter(|(_, a)| **a).map(|(i, _)| i as VId)
    }
    #[inline]
    pub fn seq(&self, v: VId) -> &[u8] {
        let o = self.v_off[v as usize] as usize;
        &self.arena[o..o + self.v_len[v as usize] as usize]
    }
    #[inline] pub fn seq_len(&self, v: VId) -> usize { self.v_len[v as usize] as usize }
    /// `MultiDeBruijnVertex.getSuffix()`
    #[inline]
    pub fn suffix(&self, v: VId) -> u8 {
        let o = self.v_off[v as usize] as usize;
        self.arena[o + self.v_len[v as usize] as usize - 1]
    }
    /// `removeVertex(v)`: removes the vertex and all touching edges; false if it was not in the graph.
    pub fn remove_vertex(&mut self, v: VId) -> bool {
        if !self.contains_vertex(v) { return false; }
        let vi = v as usize;
        for k in 0..self.v_in[vi].len() {
            let e = self.v_in[vi].as_slice()[k];
            let s = self.e_src[e as usize];
            if s != v { self.v_out[s as usize].remove(e); }
            self.e_alive[e as usize] = false; self.n_edges -= 1;
        }
        for k in 0..self.v_out[vi].len() {
            let e = self.v_out[vi].as_slice()[k];
            let t = self.e_dst[e as usize];
            if t != v {
                self.v_in[t as usize].remove(e);
                self.e_alive[e as usize] = false; self.n_edges -= 1;
            }
        }
        self.v_in[vi].clear(); self.v_out[vi].clear();
        self.v_alive[vi] = false;
        self.n_vertices -= 1;
        true
    }
    pub fn remove_all_vertices(&mut self, vs: &[VId]) { for &v in vs { self.remove_vertex(v); } }

    // ---- edges ----
    /// `addEdge(source, target, new Edge(isRef, multiplicity))`; `None` (nothing added) if `source -> target` exists.
    pub fn add_edge(&mut self, s: VId, t: VId, is_ref: bool, mult: i32) -> Option<EId> {
        debug_assert!(self.contains_vertex(s) && self.contains_vertex(t), "no such vertex in graph");
        if self.get_edge(s, t).is_some() { return None; }
        let id = self.e_src.len() as EId;
        self.e_src.push(s); self.e_dst.push(t); self.e_mult.push(mult); self.e_ref.push(is_ref); self.e_alive.push(true);
        self.v_out[s as usize].push(id);
        self.v_in[t as usize].push(id);
        self.n_edges += 1;
        Some(id)
    }
    /// `getEdge(source, target)`
    #[inline]
    pub fn get_edge(&self, s: VId, t: VId) -> Option<EId> {
        self.v_out[s as usize].as_slice().iter().copied().find(|&e| self.e_dst[e as usize] == t)
    }
    #[inline] pub fn contains_edge(&self, e: EId) -> bool { (e as usize) < self.e_alive.len() && self.e_alive[e as usize] }
    pub fn remove_edge(&mut self, e: EId) -> bool {
        if !self.contains_edge(e) { return false; }
        let (s, t) = (self.e_src[e as usize], self.e_dst[e as usize]);
        self.v_out[s as usize].remove(e);
        self.v_in[t as usize].remove(e);
        self.e_alive[e as usize] = false;
        self.n_edges -= 1;
        true
    }
    pub fn remove_all_edges(&mut self, es: &[EId]) { for &e in es { self.remove_edge(e); } }
    #[inline] pub fn edge_count(&self) -> usize { self.n_edges }
    /// `edgeSet()` in iteration order
    pub fn edges(&self) -> impl Iterator<Item = EId> + '_ {
        self.e_alive.iter().enumerate().filter(|(_, a)| **a).map(|(i, _)| i as EId)
    }
    #[inline] pub fn source(&self, e: EId) -> VId { self.e_src[e as usize] }
    #[inline] pub fn target(&self, e: EId) -> VId { self.e_dst[e as usize] }
    #[inline] pub fn mult(&self, e: EId) -> i32 { self.e_mult[e as usize] }
    #[inline] pub fn set_mult(&mut self, e: EId, m: i32) { self.e_mult[e as usize] = m; }
    #[inline] pub fn inc_mult(&mut self, e: EId, incr: i32) { self.e_mult[e as usize] += incr; }
    #[inline] pub fn is_ref(&self, e: EId) -> bool { self.e_ref[e as usize] }
    #[inline] pub fn set_is_ref(&mut self, e: EId, r: bool) { self.e_ref[e as usize] = r; }
    #[inline] pub fn out_edges(&self, v: VId) -> &[EId] { self.v_out[v as usize].as_slice() }
    #[inline] pub fn in_edges(&self, v: VId) -> &[EId] { self.v_in[v as usize].as_slice() }
    #[inline] pub fn out_degree(&self, v: VId) -> usize { self.v_out[v as usize].len() }
    #[inline] pub fn in_degree(&self, v: VId) -> usize { self.v_in[v as usize].len() }
    /// `outgoingVerticesOf(v)` (a `LinkedHashSet`; targets are distinct because there are no parallel edges)
    pub fn outgoing_vertices_of(&self, v: VId) -> Vec<VId> { self.out_edges(v).iter().map(|&e| self.e_dst[e as usize]).collect() }
    /// `incomingVerticesOf(v)`
    pub fn incoming_vertices_of(&self, v: VId) -> Vec<VId> { self.in_edges(v).iter().map(|&e| self.e_src[e as usize]).collect() }
    /// `incomingEdgeOf(v)`: the single incoming edge, `None` if there is none (Java throws when there are several)
    pub fn incoming_edge_of(&self, v: VId) -> Option<EId> {
        let es = self.in_edges(v);
        assert!(es.len() <= 1, "Cannot get a single incoming edge for a vertex with multiple incoming edges");
        es.first().copied()
    }
    /// `outgoingEdgeOf(v)`
    pub fn outgoing_edge_of(&self, v: VId) -> Option<EId> {
        let es = self.out_edges(v);
        assert!(es.len() <= 1, "Cannot get a single incoming edge for a vertex with multiple incoming edges");
        es.first().copied()
    }
    /// `addOrUpdateEdge(source, target, e)`
    pub fn add_or_update_edge(&mut self, s: VId, t: VId, is_ref: bool, mult: i32) {
        match self.get_edge(s, t) {
            Some(prev) => { self.e_mult[prev as usize] += mult; self.e_ref[prev as usize] |= is_ref; }
            None => { self.add_edge(s, t, is_ref, mult); }
        }
    }

    // ---- BaseGraph queries ----
    /// `isReferenceNode(v)`
    pub fn is_reference_node(&self, v: VId) -> bool {
        if self.in_edges(v).iter().chain(self.out_edges(v)).any(|&e| self.e_ref[e as usize]) { return true; }
        self.n_vertices == 1
    }
    #[inline] pub fn is_source(&self, v: VId) -> bool { self.in_degree(v) == 0 }
    #[inline] pub fn is_sink(&self, v: VId) -> bool { self.out_degree(v) == 0 }
    /// `getSources()`
    pub fn get_sources(&self) -> Vec<VId> { self.vertices().filter(|&v| self.is_source(v)).collect() }
    /// `getSinks()`
    pub fn get_sinks(&self) -> Vec<VId> { self.vertices().filter(|&v| self.is_sink(v)).collect() }
    /// `isRefSource(v)`
    pub fn is_ref_source(&self, v: VId) -> bool {
        if self.in_edges(v).iter().any(|&e| self.e_ref[e as usize]) { return false; }
        if self.out_edges(v).iter().any(|&e| self.e_ref[e as usize]) { return true; }
        self.n_vertices == 1
    }
    /// `isRefSink(v)`
    pub fn is_ref_sink(&self, v: VId) -> bool {
        if self.out_edges(v).iter().any(|&e| self.e_ref[e as usize]) { return false; }
        if self.in_edges(v).iter().any(|&e| self.e_ref[e as usize]) { return true; }
        self.n_vertices == 1
    }
    /// `getReferenceSourceVertex()`: first vertex (in vertex order) that is a reference source
    pub fn get_reference_source_vertex(&self) -> Option<VId> { self.vertices().find(|&v| self.is_ref_source(v)) }
    /// `getReferenceSinkVertex()`
    pub fn get_reference_sink_vertex(&self) -> Option<VId> { self.vertices().find(|&v| self.is_ref_sink(v)) }
    /// `getNextReferenceVertex(v, allowNonRefPaths, blacklistedEdge)`
    pub fn get_next_reference_vertex(&self, v: VId, allow_non_ref_paths: bool, blacklisted_edge: Option<EId>) -> Option<VId> {
        let out = self.out_edges(v);
        if out.is_empty() { return None; }
        for &e in out { if self.e_ref[e as usize] { return Some(self.e_dst[e as usize]); } }
        if !allow_non_ref_paths { return None; }
        let mut it = out.iter().copied().filter(|&e| Some(e) != blacklisted_edge);
        match (it.next(), it.next()) {
            (Some(e), None) => Some(self.e_dst[e as usize]),
            _ => None,
        }
    }
    /// `getPrevReferenceVertex(v)`
    pub fn get_prev_reference_vertex(&self, v: VId) -> Option<VId> {
        self.in_edges(v).iter().map(|&e| self.e_src[e as usize]).find(|&s| self.is_reference_node(s))
    }
    /// `getAdditionalSequence(v)` / `v.getAdditionalSequence(isSource)`
    #[inline]
    pub fn additional_sequence(&self, v: VId, is_source: bool) -> &[u8] {
        let s = self.seq(v);
        if self.debruijn && !is_source { &s[s.len() - 1..] } else { s }
    }
    /// `getReferenceBytes(from, to, includeStart, includeStop)`
    pub fn get_reference_bytes(&self, from: VId, to: VId, include_start: bool, include_stop: bool) -> Vec<u8> {
        let mut bytes = Vec::new();
        if include_start { bytes.extend_from_slice(self.additional_sequence(from, self.is_source(from))); }
        let mut v = self.get_next_reference_vertex(from, false, None);
        while let Some(x) = v {
            if x == to { break; }
            bytes.extend_from_slice(self.additional_sequence(x, self.is_source(x)));
            v = self.get_next_reference_vertex(x, false, None);
        }
        if include_stop { if let Some(x) = v { if x == to { bytes.extend_from_slice(self.additional_sequence(x, self.is_source(x))); } } }
        bytes
    }

    /// Vertices visited by `BaseGraphIterator(this, start, followIncoming, followOutgoing)` as a membership mask.
    pub fn reachable(&self, start: VId, follow_incoming: bool, follow_outgoing: bool) -> Vec<bool> {
        let mut seen = vec![false; self.v_alive.len()];
        let mut stack = vec![start];
        while let Some(v) = stack.pop() {
            if seen[v as usize] { continue; }
            seen[v as usize] = true;
            if follow_incoming { for &e in self.in_edges(v) { let s = self.e_src[e as usize]; if !seen[s as usize] { stack.push(s); } } }
            if follow_outgoing { for &e in self.out_edges(v) { let t = self.e_dst[e as usize]; if !seen[t as usize] { stack.push(t); } } }
        }
        seen
    }
    /// The vertices `removeVerticesNotConnectedToRefRegardlessOfEdgeDirection()` removes.
    pub fn vertices_not_connected_to_ref_regardless_of_edge_direction(&self) -> Vec<VId> {
        match self.get_reference_source_vertex() {
            Some(r) => { let seen = self.reachable(r, true, true); self.vertices().filter(|&v| !seen[v as usize]).collect() }
            None => self.vertices().collect(),
        }
    }
    /// The vertices `removePathsNotConnectedToRef()` removes (everything not on a path ref source -> ref sink).
    /// Panics like Java if the graph has no reference source or sink.
    pub fn vertices_not_on_paths_connected_to_ref(&self) -> Vec<VId> {
        let (Some(src), Some(snk)) = (self.get_reference_source_vertex(), self.get_reference_sink_vertex()) else {
            panic!("Graph must have ref source and sink vertices");
        };
        let from_source = self.reachable(src, false, true);
        let from_sink = self.reachable(snk, true, false);
        self.vertices().filter(|&v| !(from_source[v as usize] && from_sink[v as usize])).collect()
    }
    /// `BaseGraph.removeSingletonOrphanVertices()` candidates: isolated vertices that are not the reference source.
    pub fn singleton_orphans(&self) -> Vec<VId> {
        self.vertices().filter(|&v| self.in_degree(v) == 0 && self.out_degree(v) == 0 && !self.is_ref_source(v)).collect()
    }

    /// `cleanNonRefPaths()`: removes non-reference edges hanging off (upstream of) the reference source and
    /// (downstream of) the reference sink, then singleton orphans. The Java work set is a `HashSet`; the result is
    /// a closure and does not depend on its iteration order.
    pub fn clean_non_ref_paths(&mut self) {
        let (Some(src), Some(_)) = (self.get_reference_source_vertex(), self.get_reference_sink_vertex()) else { return };
        let mut work: Vec<EId> = self.in_edges(src).to_vec();
        while let Some(e) = work.pop() {
            if !self.contains_edge(e) { continue; }
            if !self.e_ref[e as usize] {
                work.extend_from_slice(self.in_edges(self.e_src[e as usize]));
                self.remove_edge(e);
            }
        }
        if let Some(snk) = self.get_reference_sink_vertex() {
            let mut work: Vec<EId> = self.out_edges(snk).to_vec();
            while let Some(e) = work.pop() {
                if !self.contains_edge(e) { continue; }
                if !self.e_ref[e as usize] {
                    work.extend_from_slice(self.out_edges(self.e_dst[e as usize]));
                    self.remove_edge(e);
                }
            }
        }
        let orphans = self.singleton_orphans();
        self.remove_all_vertices(&orphans);
    }

    /// `hasCycles()` (JGraphT `CycleDetector.detectCycles()`): true iff there is a directed cycle (self loops count).
    pub fn has_cycles(&self) -> bool {
        // iterative three-colour DFS
        let n = self.v_alive.len();
        let mut color = vec![0u8; n];
        let mut stack: Vec<(VId, u32)> = Vec::new();
        for root in 0..n as u32 {
            if !self.v_alive[root as usize] || color[root as usize] != 0 { continue; }
            color[root as usize] = 1;
            stack.push((root, 0));
            while let Some(top) = stack.last_mut() {
                let v = top.0;
                let out = self.v_out[v as usize].as_slice();
                if (top.1 as usize) < out.len() {
                    let t = self.e_dst[out[top.1 as usize] as usize];
                    top.1 += 1;
                    match color[t as usize] {
                        0 => { color[t as usize] = 1; stack.push((t, 0)); }
                        1 => return true,
                        _ => {}
                    }
                } else {
                    color[v as usize] = 2;
                    stack.pop();
                }
            }
        }
        false
    }

    /// `BaseGraph.graphEquals(g1, g2)`: same number of vertices/edges, every vertex sequence of g1 occurs in g2,
    /// and the sets of (source sequence, target sequence) edge labels are equal.
    pub fn graph_equals(g1: &Graph, g2: &Graph) -> bool {
        use std::collections::HashSet;
        if g1.vertex_count() != g2.vertex_count() || g1.edge_count() != g2.edge_count() { return false; }
        let v2: HashSet<&[u8]> = g2.vertices().map(|v| g2.seq(v)).collect();
        if !g1.vertices().all(|v| v2.contains(g1.seq(v))) { return false; }
        let e1: HashSet<(&[u8], &[u8])> = g1.edges().map(|e| (g1.seq(g1.source(e)), g1.seq(g1.target(e)))).collect();
        let e2: HashSet<(&[u8], &[u8])> = g2.edges().map(|e| (g2.seq(g2.source(e)), g2.seq(g2.target(e)))).collect();
        e1 == e2
    }
}

/// `BaseUtils.BASES_COMPARATOR` (signed byte comparison, then length) - identical to slice order for ASCII.
#[inline]
pub fn bases_compare(a: &[u8], b: &[u8]) -> std::cmp::Ordering {
    let n = a.len().min(b.len());
    for i in 0..n {
        let c = (a[i] as i8).cmp(&(b[i] as i8));
        if c != std::cmp::Ordering::Equal { return c; }
    }
    a.len().cmp(&b.len())
}
