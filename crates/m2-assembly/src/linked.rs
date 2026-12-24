//! `--linked-de-bruijn-graph`: `JunctionTreeLinkedDeBruijnGraph` (junction trees threaded over the read threading
//! graph), `JunctionTreeKBestHaplotypeFinder`, `JTBestHaplotype` and the linked-graph branch of
//! `ReadThreadingAssembler.runLocalAssembly` (`assembleGraphsAndExpandKmersGivenHaplotypes`), GATK 4.6.1.0.
//!
//! Java iteration orders that are not defined by GATK itself (`HashMap`s keyed by `MultiSampleEdge`, whose hash is
//! the identity hash) are replaced by insertion order; see NOTES.md ("Linked de Bruijn graph").

use crate::assembler::{find_best_paths_of, pending_sequences, pending_sequences_with_groups, prune_low_weight_chains, AssemblyWorkspace};
use crate::graph::{EId, VId};
use crate::javamath::{java_double_compare, java_log10_int};
use crate::kbest::KBestHaplotype;
use crate::params::*;
use crate::rt_graph::{has_non_unique_kmers, ReadThreadingGraph, SequenceForKmers};
use m2_core::haplotype::Haplotype;
use m2_core::types::{Loc, Read};
use std::cmp::Ordering;
use std::collections::{HashMap, HashSet};

pub const DEFAULT_OUTGOING_JT_EVIDENCE_THRESHOLD_TO_BELEIVE: i32 = 3;
pub const DEFAULT_MINIMUM_WEIGHT_FOR_JT_BRANCH_TO_NOT_BE_PRUNED: i32 = 1;
pub const DEFAULT_MAX_ACCEPTABLE_DECISION_EDGES_WITHOUT_JT_GUIDANCE: i32 = 5;
pub const DEFAULT_MAX_ACCEPTABLE_REPETITIONS_OF_A_KMER_IN_A_PATH: usize = 1;
pub const DEFAULT_MAX_PATHS_TO_CONSIDER_WITHOUT_RESULT: usize = 1000;
pub const DEFAULT_MAX_PATHS_TO_EVER_CONSIDER: usize = 10000;

/// `java.util.PriorityQueue` (binary heap with the JDK's `siftUp` / `siftDown`), so that elements comparing equal
/// leave the queue in the same order as in Java.
pub struct JavaPriorityQueue<T, F: Fn(&T, &T) -> Ordering> { queue: Vec<T>, cmp: F }
impl<T, F: Fn(&T, &T) -> Ordering> JavaPriorityQueue<T, F> {
    pub fn new(cmp: F) -> Self { JavaPriorityQueue { queue: Vec::new(), cmp } }
    pub fn len(&self) -> usize { self.queue.len() }
    pub fn is_empty(&self) -> bool { self.queue.is_empty() }
    /// `iterator()` / `stream()`: the elements in the order of the backing array
    pub fn as_slice(&self) -> &[T] { &self.queue }
    /// `offer(e)`
    pub fn add(&mut self, x: T) {
        self.queue.push(x);
        let mut k = self.queue.len() - 1;
        while k > 0 {
            let parent = (k - 1) >> 1;
            if (self.cmp)(&self.queue[k], &self.queue[parent]) != Ordering::Less { break; }
            self.queue.swap(k, parent);
            k = parent;
        }
    }
    /// `poll()`
    pub fn poll(&mut self) -> Option<T> {
        if self.queue.is_empty() { return None; }
        let result = self.queue.swap_remove(0); // the last element is now at the root
        let n = self.queue.len();
        let mut k = 0;
        let half = n >> 1;
        while k < half {
            let mut child = 2 * k + 1;
            let right = child + 1;
            if right < n && (self.cmp)(&self.queue[child], &self.queue[right]) == Ordering::Greater { child = right; }
            if (self.cmp)(&self.queue[k], &self.queue[child]) != Ordering::Greater { break; }
            self.queue.swap(k, child);
            k = child;
        }
        Some(result)
    }
}

/// `JunctionTreeLinkedDeBruijnGraph.ThreadingNode`
#[derive(Clone, Debug)]
pub struct ThreadingNode {
    /// `childrenNodes` in insertion order (Java: a `HashMap` keyed by identity-hashed edges)
    pub children: Vec<(EId, usize)>,
    /// `prevEdge` (None for a root)
    pub prev_edge: Option<EId>,
    pub count: i32,
}

/// The junction trees of one graph (`readThreadingJunctionTrees` after `pruneJunctionTrees`).
#[derive(Clone, Debug, Default)]
pub struct JunctionTrees {
    pub nodes: Vec<ThreadingNode>,
    /// vertex -> root node, in creation order
    pub roots: Vec<(VId, usize)>,
    root_of: HashMap<VId, usize>,
    /// `SYMBOLIC_END_EDGE`
    pub symbolic_end_edge: EId,
}

impl JunctionTrees {
    fn new_node(&mut self, prev_edge: Option<EId>) -> usize {
        self.nodes.push(ThreadingNode { children: Vec::new(), prev_edge, count: 0 });
        self.nodes.len() - 1
    }
    /// `ThreadingNode.addEdge(edge)`
    fn add_edge(&mut self, node: usize, edge: EId) -> usize {
        let next = match self.nodes[node].children.iter().find(|c| c.0 == edge) {
            Some(c) => c.1,
            None => { let n = self.new_node(Some(edge)); self.nodes[node].children.push((edge, n)); n }
        };
        self.nodes[next].count += 1;
        next
    }
    fn child(&self, node: usize, edge: EId) -> Option<usize> { self.nodes[node].children.iter().find(|c| c.0 == edge).map(|c| c.1) }
    /// `getJunctionTreeForNode(vertex)`: the root of the tree at the vertex, if the tree has any data
    pub fn tree_for(&self, v: VId) -> Option<usize> {
        self.root_of.get(&v).copied().filter(|&r| !self.nodes[r].children.is_empty())
    }
    /// `ThreadingNode.isSymbolicEnd()`
    fn is_symbolic_end(&self, node: usize) -> bool { self.nodes[node].prev_edge == Some(self.symbolic_end_edge) }
    /// `JTBestHaplotype.getTotalOutForBranch(node)`
    fn total_out(&self, node: usize) -> i32 { self.nodes[node].children.iter().map(|c| self.nodes[c.1].count).sum() }
    /// `ThreadingNode.pruneNode(threshold)` on every tree
    fn prune(&mut self, threshold: i32) {
        for i in 0..self.nodes.len() {
            let kept: Vec<(EId, usize)> = self.nodes[i].children.iter().copied().filter(|c| self.nodes[c.1].count >= threshold).collect();
            self.nodes[i].children = kept;
        }
    }
}

/// `extendJunctionThreadingByOne(prevVertex, sequence, kmerStart, nodesHelper, alterTrees)`; `tracked` is the
/// helper's `trackedNodes` (None: `alterTrees == false`).
fn extend_junction_threading_by_one(rt: &ReadThreadingGraph, trees: &mut JunctionTrees, prev: VId, sequence: &[u8], kmer_start: usize, tracked: Option<&mut Vec<usize>>) -> Option<VId> {
    let g = &rt.g;
    let outgoing = g.out_edges(prev);
    let next_base = sequence[kmer_start + g.kmer_size - 1];
    let e = outgoing.iter().copied().find(|&e| g.suffix(g.target(e)) == next_base)?;
    if let Some(tracked) = tracked {
        // addTreeIfNecessary(prevVertex): vertexWarrantsJunctionTree = any outgoing edge leads to a vertex with inDegree > 1
        if outgoing.iter().any(|&o| g.in_degree(g.target(o)) > 1) {
            let root = match trees.root_of.get(&prev) {
                Some(&r) => r,
                None => { let r = trees.new_node(None); trees.root_of.insert(prev, r); trees.roots.push((prev, r)); r }
            };
            trees.nodes[root].count += 1;
            tracked.push(root);
        }
        // if this node has an out-degree > 1, add the edge we took to existing trees
        if outgoing.len() != 1 {
            for n in tracked.iter_mut() { *n = trees.add_edge(*n, e); }
        }
    }
    Some(g.target(e))
}

/// `threadSequenceForJunctionTree(seqForKmers)`
fn thread_sequence_for_junction_tree(rt: &ReadThreadingGraph, trees: &mut JunctionTrees, s: &SequenceForKmers) {
    if s.is_ref { return; }
    let k = rt.g.kmer_size;
    let mut tracked: Vec<usize> = Vec::with_capacity(3);
    // findStartForJunctionThreading: the first kmer of the read that exists on the graph
    let mut start_pos = None;
    let mut i = s.start;
    while i + k < s.stop {
        if rt.kmer_vertex(&s.sequence[i..i + k]).is_some() { start_pos = Some(i); break; }
        i += 1;
    }
    let Some(start_pos) = start_pos else { return };
    let mut last_vertex = rt.kmer_vertex(&s.sequence[start_pos..start_pos + k]).expect("starting vertex");
    let mut has_to_rediscover_kmer = false;
    let mut i = start_pos + 1;
    while i + k <= s.stop {
        let mut vertex = if !has_to_rediscover_kmer {
            extend_junction_threading_by_one(rt, trees, last_vertex, s.sequence, i, Some(&mut tracked))
        } else {
            rt.kmer_vertex(&s.sequence[i..i + k])
        };
        // if we missed the vertex, attempt to recover the path from the graph if there is no ambiguity
        if vertex.is_none() && !has_to_rediscover_kmer {
            let outgoing = rt.g.out_edges(last_vertex);
            let mut tentative = if outgoing.len() == 1 { Some(rt.g.target(outgoing[0])) } else { None };
            // loop over the tentative path until the end of the read, kmerSize bases, or another missing path
            let mut j = i + 1;
            while j + k <= s.stop && j <= i + k {
                let Some(t) = tentative else { break };
                tentative = extend_junction_threading_by_one(rt, trees, t, s.sequence, j, None);
                j += 1;
            }
            if tentative.is_some() { vertex = Some(rt.g.target(outgoing[0])); }
        }
        // if for whatever reason vertex = null, then we have fallen off the corrected graph so we don't update anything
        match vertex {
            Some(v) => { last_vertex = v; has_to_rediscover_kmer = false; }
            None => { tracked.clear(); has_to_rediscover_kmer = true; }
        }
        i += 1;
    }
    // if the last vertex happens to be the ref-stop vertex then append a symbolic node to the junction trees
    if Some(last_vertex) == rt.linked_reference_sink() {
        let e = trees.symbolic_end_edge;
        for n in tracked.iter_mut() { *n = trees.add_edge(*n, e); }
    }
}

/// `postProcessForHaplotypeFinding`: `generateJunctionTrees()` (which adds the symbolic end vertex and edge to the
/// graph) and `pruneJunctionTrees(1)`. `pending` are the sequences the graph was built from.
pub fn generate_junction_trees(rt: &mut ReadThreadingGraph, pending: &[SequenceForKmers]) -> JunctionTrees {
    // (annotateEdgesWithReferenceIndices only feeds a disabled heuristic)
    // adding handle vertex to support symbolic end alleles
    let sink = rt.linked_reference_sink().expect("reference sink");
    let symbolic_end_vertex = rt.g.add_vertex(b"_");
    let symbolic_end_edge = rt.g.add_edge(sink, symbolic_end_vertex, false, 1).expect("symbolic end edge");
    let mut trees = JunctionTrees { symbolic_end_edge, ..Default::default() };
    for s in pending { thread_sequence_for_junction_tree(rt, &mut trees, s); }
    trees.prune(DEFAULT_MINIMUM_WEIGHT_FOR_JT_BRANCH_TO_NOT_BE_PRUNED);
    trees
}

/// `JTBestHaplotype`
#[derive(Clone, Debug)]
struct JtPath {
    first_vertex: VId,
    last_vertex: VId,
    edges: Vec<EId>,
    score: f64,
    /// `junctionTreeManager.visitedTrees` (tree roots)
    visited_trees: HashSet<usize>,
    /// `junctionTreeManager.activeNodes`
    active_nodes: Vec<usize>,
    decision_edges_taken_since_last_junction_tree_evidence: i32,
}

impl JtPath {
    fn new(v: VId) -> Self {
        JtPath { first_vertex: v, last_vertex: v, edges: Vec::new(), score: 0.0, visited_trees: HashSet::new(), active_nodes: Vec::with_capacity(5), decision_edges_taken_since_last_junction_tree_evidence: 0 }
    }
    /// `new JTBestHaplotype<>(previousPath, edgesToExtend, edgePenalty)`
    fn extended(&self, rt: &ReadThreadingGraph, edges_to_extend: &[EId], edge_penalty: f64) -> Self {
        let mut edges = Vec::with_capacity(self.edges.len() + edges_to_extend.len());
        edges.extend_from_slice(&self.edges);
        edges.extend_from_slice(edges_to_extend);
        let mut tmp = self.last_vertex;
        for &e in edges_to_extend {
            assert!(rt.g.source(e) == tmp, "Edges added to path must be contiguous.");
            tmp = rt.g.target(e);
        }
        JtPath { first_vertex: if self.edges.is_empty() { rt.g.source(edges[0]) } else { self.first_vertex }, last_vertex: tmp, edges, score: self.score + edge_penalty,
                 visited_trees: self.visited_trees.clone(), active_nodes: self.active_nodes.clone(),
                 decision_edges_taken_since_last_junction_tree_evidence: if !self.active_nodes.is_empty() { 0 } else { self.decision_edges_taken_since_last_junction_tree_evidence } }
    }
    /// the private constructor used by `getApplicableNextEdgesBasedOnJunctionTrees`
    fn decided(&self, rt: &ReadThreadingGraph, trees: &JunctionTrees, chain: &[EId], edge_multiplicity: i32, total_outgoing_multiplicity: i32, this_path_based_on_jt: bool) -> Self {
        let mut p = self.extended(rt, chain, java_log10_int(edge_multiplicity) - java_log10_int(total_outgoing_multiplicity));
        // junctionTreeManager.traverseEdgeForAllTrees(chain.get(chain.size() - 1))
        let edge_taken = *chain.last().unwrap();
        p.active_nodes = self.active_nodes.iter().filter_map(|&n| trees.child(n, edge_taken)).filter(|&n| !trees.nodes[n].children.is_empty()).collect();
        p.decision_edges_taken_since_last_junction_tree_evidence = if this_path_based_on_jt { 0 } else { self.decision_edges_taken_since_last_junction_tree_evidence + 1 };
        p
    }
    fn vertices<'a>(&'a self, rt: &'a ReadThreadingGraph) -> impl Iterator<Item = VId> + 'a {
        std::iter::once(self.first_vertex).chain(self.edges.iter().map(|&e| rt.g.target(e)))
    }
    fn has_junction_tree_evidence(&self) -> bool { !self.active_nodes.is_empty() }
    /// `addJunctionTree(tree)`
    fn add_junction_tree(&mut self, trees: &JunctionTrees, root: usize) {
        if !self.visited_trees.contains(&root) && !trees.nodes[root].children.is_empty() {
            self.visited_trees.insert(root);
            self.active_nodes.push(root);
            self.decision_edges_taken_since_last_junction_tree_evidence = 0;
        }
    }
    /// `junctionTreeManager.removeEmptyNodesAndReturnIterator()`
    fn remove_empty_nodes(&mut self, trees: &JunctionTrees) { self.active_nodes.retain(|&n| trees.total_out(n) > 0); }
    /// `hasStoppingEvidence(weightThreshold)`
    fn has_stopping_evidence(&mut self, trees: &JunctionTrees, weight_threshold: i32) -> bool {
        self.remove_empty_nodes(trees);
        for &tree in &self.active_nodes {
            let total_out = trees.total_out(tree);
            // are any of these vertexes symbolic stops?
            if trees.nodes[tree].children.iter().any(|c| trees.is_symbolic_end(c.1)) { return true; }
            if total_out >= weight_threshold { return false; }
        }
        // none of our junction trees cover the stop vertex, close it
        true
    }
    /// `getApplicableNextEdgesBasedOnJunctionTrees(chain, outgoingEdges, weightThreshold)`
    fn applicable_next_edges(&mut self, rt: &ReadThreadingGraph, trees: &JunctionTrees, chain: &[EId], outgoing_edges: &[EId], weight_threshold: i32) -> Vec<JtPath> {
        let mut accounted: Vec<EId> = Vec::new();
        let mut output = Vec::new();
        self.remove_empty_nodes(trees);
        let mut chain_copy: Vec<EId> = Vec::with_capacity(chain.len() + 1);
        for &tree in &self.active_nodes {
            let total_out = trees.total_out(tree);
            for &(edge, child) in &trees.nodes[tree].children {
                assert!(outgoing_edges.contains(&edge), "While constructing graph, there was an incongruity between a JunctionTree edge and the edge present on graph traversal");
                // don't add edges to the symbolic end vertex here at all, also don't add the same edge again if we
                // pulled it in from a younger tree
                if !trees.is_symbolic_end(child) && !accounted.contains(&edge) {
                    accounted.push(edge);
                    chain_copy.clear(); chain_copy.extend_from_slice(chain); chain_copy.push(edge);
                    output.push(self.decided(rt, trees, &chain_copy, trees.nodes[child].count, total_out, true));
                }
            }
            // if there isn't enough outgoing evidence, then we poll the next oldest tree for evidence
            if total_out >= weight_threshold { return output; }
        }
        // none of the nodes exceeded our threshold for evidence: base our next path on the edge weights instead
        let total_outgoing_multiplicity: i32 = outgoing_edges.iter().map(|&e| rt.g.mult(e)).sum();
        for &edge in outgoing_edges {
            if !accounted.contains(&edge) && total_outgoing_multiplicity != 0 && rt.g.mult(edge) != 0 {
                // only include ref edges with multiplicity of 1 (i.e. only the ref read spanned it) if there are no
                // other choices at this site (from junction trees or otherwise)
                if (rt.g.is_ref(edge) && rt.g.mult(edge) == 1) && !(accounted.is_empty() && outgoing_edges.len() < 2) { continue; }
                chain_copy.clear(); chain_copy.extend_from_slice(chain); chain_copy.push(edge);
                output.push(self.decided(rt, trees, &chain_copy, rt.g.mult(edge), total_outgoing_multiplicity, false));
            }
        }
        output
    }
}

/// `createMapOfPivotalEdgesInTopologicalOrder()` (a `LinkedHashSet`)
fn pivotal_edges_in_topological_order(rt: &ReadThreadingGraph, source: VId) -> Vec<EId> {
    let g = &rt.g;
    let mut visited = vec![false; g.edge_capacity()];
    // TinyEdgeHelper.score is always 0 (the constructor assigns the field to itself): every comparison is a tie
    let mut edges_to_visit = JavaPriorityQueue::new(|_: &EId, _: &EId| Ordering::Equal);
    let mut output: Vec<EId> = Vec::new();
    let mut in_output = vec![false; g.edge_capacity()];
    for &e in g.out_edges(source) { edges_to_visit.add(e); }
    while let Some(next) = edges_to_visit.poll() {
        let outgoing = g.out_edges(g.target(next));
        // if there are multiple interesting outgoing edges mark them as pivotal; uncovered reference edges do not
        // get added to the output
        if outgoing.len() > 1 {
            for &e in outgoing {
                if !(g.is_ref(e) && g.mult(e) == 1) && !visited[e as usize] && !in_output[e as usize] { in_output[e as usize] = true; output.push(e); }
            }
        }
        for &e in outgoing {
            if !visited[e as usize] { edges_to_visit.add(e); visited[e as usize] = true; }
        }
    }
    output
}

/// `new JunctionTreeKBestHaplotypeFinder<>(graph, source, sink, DEFAULT_OUTGOING_JT_EVIDENCE_THRESHOLD_TO_BELEIVE,
/// experimentalEndRecoveryMode).findBestHaplotypes(maxNumberOfHaplotypes)`
pub fn find_best_haplotypes_jt(rt: &ReadThreadingGraph, trees: &JunctionTrees, source: VId, sink: VId, experimental_end_recovery_mode: bool, max_number_of_haplotypes: usize) -> Vec<KBestHaplotype> {
    let g = &rt.g;
    let threshold = DEFAULT_OUTGOING_JT_EVIDENCE_THRESHOLD_TO_BELEIVE;
    // pre-process step: find pivotal edges so they can be marked off as visited
    let mut unvisited_pivotal_edges: Vec<EId> = if experimental_end_recovery_mode { pivotal_edges_in_topological_order(rt, source) } else { Vec::new() };
    let mut result: Vec<JtPath> = Vec::new();
    // Comparator.comparingDouble(KBestHaplotype::score).reversed()
    let mut queue = JavaPriorityQueue::new(|a: &JtPath, b: &JtPath| java_double_compare(b.score, a.score));
    queue.add(JtPath::new(source));
    let mut chain_cache: HashMap<VId, Vec<EId>> = HashMap::new();

    while result.len() < max_number_of_haplotypes && (!queue.is_empty() || !unvisited_pivotal_edges.is_empty()) {
        // check that we aren't caught in a hopelessly complicated graph for which we can't hope to recover
        if queue.len() > (if result.is_empty() { DEFAULT_MAX_PATHS_TO_CONSIDER_WITHOUT_RESULT } else { DEFAULT_MAX_PATHS_TO_EVER_CONSIDER }) { break; }
        // breakout condition, pop a new path onto the tree from unvisited pivotal edges
        if queue.is_empty() {
            // enqueueNextPivotalEdge
            let first_edge = unvisited_pivotal_edges.remove(0);
            let pivotal_vertex = g.source(first_edge);
            // result.stream().filter(path -> path.containsVertex(pivotalVertex)).max(comparingDouble(score)): the first of equals
            let mut best: Option<&JtPath> = None;
            for p in result.iter().filter(|p| p.vertices(rt).any(|v| v == pivotal_vertex)) {
                best = match best { Some(b) if java_double_compare(b.score, p.score) != Ordering::Less => Some(b), _ => Some(p) };
            }
            if let Some(best) = best {
                // from that best haplotype we choose the last occurrence of the pivotal branch vertex as representative
                let Some(last_incoming) = best.edges.iter().rev().find(|&&e| g.target(e) == pivotal_vertex).copied() else { continue };
                let cut = best.edges.iter().rposition(|&e| e == last_incoming).unwrap();
                let mut edges_before_split: Vec<EId> = best.edges[..=cut].to_vec();
                edges_before_split.push(first_edge);
                // create a new path with the beginning of the best edge stapled to the front
                let mut path_to_add = JtPath::new(best.first_vertex).extended(rt, &edges_before_split, best.score);
                let passed: Vec<usize> = path_to_add.vertices(rt).filter_map(|v| trees.tree_for(v)).collect();
                path_to_add.visited_trees.extend(passed);
                queue.add(path_to_add);
            }
            continue;
        }
        let mut path_to_extend = queue.poll().unwrap();
        // this safeguards against infinite loops and degenerate excessively long paths
        if path_to_extend.decision_edges_taken_since_last_junction_tree_evidence > DEFAULT_MAX_ACCEPTABLE_DECISION_EDGES_WITHOUT_JT_GUIDANCE { continue; }

        // ---- discover where the next interesting node is (or use the cached result) ----
        let mut vertex_to_extend = path_to_extend.last_vertex;
        let chain = chain_cache.entry(vertex_to_extend).or_default();
        if chain.is_empty() {
            // keep going until we reach a fork, a junction tree or the reference sink
            loop {
                let outgoing = g.out_edges(vertex_to_extend);
                if !(outgoing.len() == 1 && trees.tree_for(vertex_to_extend).is_none() && vertex_to_extend != sink) { break; }
                let edge = outgoing[0];
                // defensive check for looping edges
                if chain.contains(&edge) { break; }
                chain.push(edge);
                vertex_to_extend = g.target(edge);
            }
        } else {
            // we have already expanded this part of the graph, use it
            vertex_to_extend = g.target(*chain.last().unwrap());
        }
        let chain: &[EId] = chain;
        let outgoing_edges = g.out_edges(vertex_to_extend);

        // ---- decide what to do at that interesting node ----
        // in the event we have a junction tree on top of a vertex with outDegree > 1, we add this first
        if let Some(root) = trees.tree_for(vertex_to_extend) { path_to_extend.add_junction_tree(trees, root); }
        // if we are at a reference end then we close out the path
        if vertex_to_extend == sink && path_to_extend.has_stopping_evidence(trees, threshold) {
            // (reconcilePathMissingReferenceStartPositions: every path starts at the source)
            let new_path = if chain.is_empty() { path_to_extend.clone() } else { path_to_extend.extended(rt, chain, 0.0) };
            assert!(new_path.first_vertex == source, "tried to merge a haplotype to the output that does not start on the reference source");
            result.push(new_path);
            unvisited_pivotal_edges.retain(|e| !path_to_extend.edges.contains(e));
        }
        // NOTE: even if we are at the reference stop we still want to explore other edges potentially
        if outgoing_edges.len() > 1 {
            let jt_paths = path_to_extend.applicable_next_edges(rt, trees, chain, outgoing_edges, threshold);
            // filter out paths that involve the same kmer too many times without permission from a junction tree
            for path in jt_paths {
                if path.has_junction_tree_evidence() || path.decision_edges_taken_since_last_junction_tree_evidence == 0
                    || path.vertices(rt).filter(|&v| v == path.last_vertex).count() <= DEFAULT_MAX_ACCEPTABLE_REPETITIONS_OF_A_KMER_IN_A_PATH {
                    queue.add(path);
                }
            }
        } else if !outgoing_edges.is_empty() {
            // defensive check, if we see the same vertex
            if !path_to_extend.has_junction_tree_evidence()
                && path_to_extend.vertices(rt).filter(|&v| v == vertex_to_extend).count() > DEFAULT_MAX_ACCEPTABLE_REPETITIONS_OF_A_KMER_IN_A_PATH {
                // do nothing
            } else {
                let mut chain_copy = chain.to_vec();
                chain_copy.push(outgoing_edges[0]);
                queue.add(path_to_extend.extended(rt, &chain_copy, 0.0));
            }
        }
    }
    result.into_iter().map(|p| {
        // Path.getBases()
        let mut bases = g.seq(p.first_vertex).to_vec();
        bases.extend(p.edges.iter().map(|&e| g.suffix(g.target(e))));
        KBestHaplotype { bases, score: p.score }
    }).collect()
}

/// One assembled linked graph: `AssemblyResult` with its discovered haplotypes.
pub struct LinkedResult {
    pub kmer_size: usize,
    pub graph: ReadThreadingGraph,
    pub trees: JunctionTrees,
    /// `getDiscoveredHaplotypes()`
    pub discovered: Vec<Haplotype>,
}

/// `createGraph(...)` + `postProcessForHaplotypeFinding` for the linked graph. `Err(true)`: the result's status is
/// `JUST_ASSEMBLED_REFERENCE` / `FAILED` handling of the caller: `Err(false)` = `null` or `FAILED` (try the next
/// kmer size).
fn create_linked_graph(reads: &[Read], ref_bases: &[u8], kmer_size: usize, allow_low_complexity_graphs: bool, allow_non_unique_kmers_in_ref: bool,
                       params: &AssemblyParams, ws: &mut AssemblyWorkspace) -> Option<(ReadThreadingGraph, JunctionTrees)> {
    let _ = allow_low_complexity_graphs; // JunctionTreeLinkedDeBruijnGraph.isLowQualityGraph() is always false
    // refHaplotype.length() < kmerSize: AssemblyResult.Status.FAILED
    if ref_bases.len() < kmer_size { return None; }
    let ref_seq = SequenceForKmers { sequence: ref_bases, start: 0, stop: ref_bases.len(), is_ref: true };
    if !allow_non_unique_kmers_in_ref && has_non_unique_kmers(&ref_seq, kmer_size, &mut ws.non_unique) { return None; }
    let mut rtgraph = ReadThreadingGraph::new_linked(kmer_size, params.min_base_quality_to_use_in_assembly, params.min_matching_bases_to_dangling_end_recovery);
    let mut pending = Vec::with_capacity(reads.len() + 1);
    pending.push(ref_seq);
    if params.disable_adaptive_pruning {
        let (seqs, sizes) = pending_sequences_with_groups(reads, kmer_size, params.min_base_quality_to_use_in_assembly);
        pending.extend(seqs);
        let mut group_ends = vec![1usize];
        for n in sizes { group_ends.push(group_ends.last().unwrap() + n); }
        rtgraph.track_pruning_multiplicities(params.num_pruning_samples);
        rtgraph.build_by_sample(&pending, &group_ends, &mut ws.non_unique);
    } else {
        pending.extend(pending_sequences(reads, kmer_size, params.min_base_quality_to_use_in_assembly));
        rtgraph.build(&pending, &mut ws.non_unique);
    }
    // (no cycle check for the linked graph: the pruning position relative to it does not matter)
    prune_low_weight_chains(&mut rtgraph, params);
    // ---- getAssemblyResult ----
    let prune_factor = params.prune_factor();
    let recover_all = params.recover_all_dangling_branches;
    rtgraph.recover_dangling_tails_all(prune_factor, params.min_dangling_branch_length, recover_all, &mut ws.aligner, &params.dangling_end_sw_parameters);
    rtgraph.recover_dangling_heads_all(prune_factor, params.min_dangling_branch_length, recover_all, &mut ws.aligner, &params.dangling_end_sw_parameters);
    rtgraph.remove_paths_not_connected_to_ref();
    // check whether recovering dangling ends created cycles
    if recover_all && rtgraph.g.has_cycles() { return None; }
    // (getResultSetForRTGraph: the reference source and sink of the linked graph always exist; sanityCheckGraph
    // holds by construction)
    let trees = generate_junction_trees(&mut rtgraph, &pending);
    drop(pending);
    Some((rtgraph, trees))
}

/// `assembleGraphsAndExpandKmersGivenHaplotypes` with every graph it kept (`nonRefRTGraphs`), for `--graph-output`.
pub fn assemble_linked(corrected_reads: &[Read], ref_haplotype: &Haplotype, active_region_extended_location: Loc, params: &AssemblyParams, ws: &mut AssemblyWorkspace) -> (Vec<Haplotype>, Vec<LinkedResult>) {
    let ref_bases = &ref_haplotype.bases;
    // resultSet.add(refHaplotype)
    let mut result_set: Vec<Haplotype> = vec![ref_haplotype.clone()];
    let mut saved: Vec<LinkedResult> = Vec::new();
    let mut has_adequately_assembled_graph = false;
    // getExpandedKmerList()
    let mut kmers_to_try: Vec<usize> = params.kmer_sizes.clone();
    if !params.dont_increase_kmer_sizes_for_cycles {
        let mut kmer_size = params.kmer_sizes.iter().copied().max().expect("Array size cannot be 0!") + KMER_SIZE_ITERATION_INCREASE;
        for _ in 0..MAX_KMER_ITERATIONS_TO_ATTEMPT { kmers_to_try.push(kmer_size); kmer_size += KMER_SIZE_ITERATION_INCREASE; }
    }
    let add_all = |result_set: &mut Vec<Haplotype>, discovered: &[Haplotype]| {
        for h in discovered { if !result_set.iter().any(|x| x == h) { result_set.push(h.clone()); } }
    };
    for (i, &kmer_size) in kmers_to_try.iter().enumerate() {
        let is_last_cycle = i == kmers_to_try.len() - 1;
        if has_adequately_assembled_graph { continue; }
        let Some((graph, trees)) = create_linked_graph(corrected_reads, ref_bases, kmer_size, is_last_cycle || params.dont_increase_kmer_sizes_for_cycles,
                                                       is_last_cycle || params.allow_non_unique_kmers_in_ref, params, ws) else { continue };
        let (source, sink) = (graph.linked_reference_source().expect("ref source"), graph.linked_reference_sink().expect("ref sink"));
        let k_best = find_best_haplotypes_jt(&graph, &trees, source, sink, !params.disable_artificial_haplotype_recovery, params.max_num_haplotypes_in_population);
        let discovered = find_best_paths_of(std::iter::once((kmer_size, k_best)), ref_haplotype, active_region_extended_location, params, ws);
        // if assembly didn't fail (a degenerate case that occurs for some subset of graphs with difficult loops) we
        // have found our workable kmer size (containsSuspectHaplotypes is never set)
        if !discovered.is_empty() {
            add_all(&mut result_set, &discovered);
            has_adequately_assembled_graph = true;
        }
        saved.push(LinkedResult { kmer_size, graph, trees, discovered });
    }
    // (!hasAdequatelyAssembledGraph: every saved result has no discovered haplotypes, nothing to fall back to)
    (result_set, saved)
}

/// The linked-graph branch of `ReadThreadingAssembler.runLocalAssembly`: the haplotype list of the result set.
pub fn run_local_assembly_linked(corrected_reads: &[Read], ref_haplotype: &Haplotype, active_region_extended_location: Loc, params: &AssemblyParams, ws: &mut AssemblyWorkspace) -> Vec<Haplotype> {
    let (haplotypes, saved) = assemble_linked(corrected_reads, ref_haplotype, active_region_extended_location, params, ws);
    let mut saved = saved;
    if params.graph_output { for r in saved.iter_mut() { r.graph.g.info_plus = r.graph.unique_kmer_marks(); } }
    if params.graph_output { ws.graph_text = Some(crate::dot::print_graphs(saved.iter().map(|r| &r.graph.g), params.prune_factor(), params.debug_graph_transformations)); }
    haplotypes
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn java_priority_queue_order() {
        // all ties: the JDK's siftDown moves the last element to the root and leaves it there
        let mut q = JavaPriorityQueue::new(|a: &i32, b: &i32| (a / 10).cmp(&(b / 10)));
        for x in [1, 3, 5, 7, 9] { q.add(x); }
        let mut out = Vec::new();
        while let Some(x) = q.poll() { out.push(x); }
        assert_eq!(out, vec![1, 9, 7, 5, 3]);
        let mut q = JavaPriorityQueue::new(|a: &i32, b: &i32| a.cmp(b));
        for x in [5, 1, 4, 2, 3] { q.add(x); }
        let mut out = Vec::new();
        while let Some(x) = q.poll() { out.push(x); }
        assert_eq!(out, vec![1, 2, 3, 4, 5]);
    }
}
