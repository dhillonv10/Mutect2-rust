//! `SeqGraph` and its simplification transforms (`zipLinearChains`, `MergeDiamonds`, `MergeTails`,
//! `SplitCommonSuffices` / `CommonSuffixSplitter`, `MergeCommonSuffices` / `SharedSequenceMerger`,
//! `SharedVertexSequenceSplitter`, `VertexBasedTransformer`), GATK 4.6.1.0.
//!
//! A `SeqGraph` is a [`Graph`] with `debruijn == false`. All transforms create vertices/edges in exactly the order
//! the Java code calls `addVertex`/`addEdge`, because later steps iterate `vertexSet()` and the per-vertex edge
//! lists in insertion order.

use crate::graph::{EId, Graph, VId};

const MAX_REASONABLE_SIMPLIFICATION_CYCLES: usize = 100;
/// `MergeTails.MIN_COMMON_SEQUENCE_TO_MERGE_SOURCE_SINK_VERTICES`
const MIN_COMMON_SEQUENCE_TO_MERGE_SOURCE_SINK_VERTICES: usize = 10;

/// `SeqGraph.simplifyGraph()`
pub fn simplify_graph(g: &mut Graph) {
    // start off with one round of zipping of chains for performance reasons
    zip_linear_chains(g);
    let mut prev_graph: Option<Graph> = None;
    let mut i = 0usize;
    loop {
        if i > MAX_REASONABLE_SIMPLIFICATION_CYCLES {
            panic!("Infinite loop detected in simplification routines for kmer graph {}", g.kmer_size);
        }
        let did_some_work = simplify_graph_once(g);
        if !did_some_work { break; }
        // we get five cycles before we start looking for changes in the graph by cloning ourselves and then
        // checking for any changes
        if i > 5 {
            // the previous graph and this graph have the same structure, so the simplification algorithms are
            // looping endlessly between states. Just break and consider ourselves done
            if let Some(p) = &prev_graph { if Graph::graph_equals(p, g) { break; } }
            prev_graph = Some(g.clone());
        }
        i += 1;
    }
}

/// `simplifyGraphOnce(iteration)`
fn simplify_graph_once(g: &mut Graph) -> bool {
    let mut did_some_work = false;
    did_some_work |= transform_until_complete(g, &mut |g, v| merge_diamonds_try(g, v));
    did_some_work |= transform_until_complete(g, &mut |g, v| merge_tails_try(g, v));
    {
        // SplitCommonSuffices keeps its `alreadySplit` set for the whole transformUntilComplete call
        let mut already_split: Vec<bool> = Vec::new();
        did_some_work |= transform_until_complete(g, &mut |g, v| {
            if already_split.len() <= v as usize { already_split.resize(g.vertex_capacity().max(v as usize + 1), false); }
            if already_split[v as usize] { false } else { already_split[v as usize] = true; common_suffix_split(g, v) }
        });
    }
    did_some_work |= transform_until_complete(g, &mut |g, v| shared_sequence_merge(g, v));
    did_some_work |= zip_linear_chains(g);
    did_some_work
}

/// `VertexBasedTransformer.transformUntilComplete()`
fn transform_until_complete(g: &mut Graph, try_to_transform: &mut dyn FnMut(&mut Graph, VId) -> bool) -> bool {
    let mut did_at_least_one_transform = false;
    let mut found_nodes_to_merge = true;
    while found_nodes_to_merge {
        found_nodes_to_merge = false;
        let mut v: VId = 0;
        // a failed tryToTransform never modifies the graph, so walking live ids is the Java vertexSet() iteration
        while (v as usize) < g.vertex_capacity() {
            if g.contains_vertex(v) {
                found_nodes_to_merge = try_to_transform(g, v);
                if found_nodes_to_merge { did_at_least_one_transform = true; break; }
            }
            v += 1;
        }
    }
    did_at_least_one_transform
}

// ------------------------------------------------------------------------------------------------
// zipLinearChains
// ------------------------------------------------------------------------------------------------

/// `SeqGraph.zipLinearChains()`
pub fn zip_linear_chains(g: &mut Graph) -> bool {
    // create the list of start sites [doesn't modify graph yet]
    let zip_starts: Vec<VId> = g.vertices().filter(|&v| is_linear_chain_start(g, v)).collect();
    if zip_starts.is_empty() { return false; }
    // At this point, zipStarts contains all of the vertices in this graph that might start some linear
    // chain of vertices.  We walk through each start, building up the linear chain of vertices and then
    // zipping them up with mergeLinearChain, if possible
    let mut merged_one = false;
    for zip_start in zip_starts {
        let linear_chain = trace_linear_chain(g, zip_start);
        merged_one |= merge_linear_chain_vertex(g, &linear_chain).is_some();
    }
    merged_one
}

/// `isLinearChainStart(source)`
fn is_linear_chain_start(g: &Graph, source: VId) -> bool {
    g.out_degree(source) == 1 && (g.in_degree(source) != 1 || g.out_degree(g.source(g.in_edges(source)[0])) > 1)
}

/// `traceLinearChain(zipStart)`
fn trace_linear_chain(g: &Graph, zip_start: VId) -> Vec<VId> {
    let mut linear_chain = vec![zip_start];
    let mut last_is_ref = g.is_reference_node(zip_start); // remember because this calculation is expensive
    let mut last = zip_start;
    loop {
        if g.out_degree(last) != 1 { break; } // cannot extend a chain from last if last has multiple outgoing branches
        // there can only be one (outgoing edge of last) by contract
        let target = g.target(g.out_edges(last)[0]);
        if g.in_degree(target) != 1 || last == target { break; } // cannot zip up a target that has multiple incoming nodes or that's a cycle to the last node
        let target_is_ref = g.is_reference_node(target);
        if last_is_ref != target_is_ref { break; } // both our isRef states must be equal
        linear_chain.push(target); // extend our chain by one
        // update our last state to be the target state
        last = target;
        last_is_ref = target_is_ref;
    }
    linear_chain
}

/// `mergeLinearChainVertex(linearChain)`
pub fn merge_linear_chain_vertex(g: &mut Graph, linear_chain: &[VId]) -> Option<VId> {
    assert!(!linear_chain.is_empty(), "BUG: cannot have linear chain with 0 elements");
    let first = linear_chain[0];
    let last = linear_chain[linear_chain.len() - 1];
    if first == last { return None; } // only one element in the chain, cannot be extended
    // create the combined vertex, and add it to the graph
    let mut seq = Vec::new();
    for &v in linear_chain { seq.extend_from_slice(g.seq(v)); }
    let added_vertex = g.add_vertex(&seq);
    // update the incoming and outgoing edges to point to the new vertex
    let outs: Vec<EId> = g.out_edges(last).to_vec();
    for e in outs { g.add_edge(added_vertex, g.target(e), g.is_ref(e), g.mult(e)); }
    let ins: Vec<EId> = g.in_edges(first).to_vec();
    for e in ins { g.add_edge(g.source(e), added_vertex, g.is_ref(e), g.mult(e)); }
    g.remove_all_vertices(linear_chain);
    Some(added_vertex)
}

// ------------------------------------------------------------------------------------------------
// MergeDiamonds / MergeTails
// ------------------------------------------------------------------------------------------------

/// `MergeDiamonds.tryToTransform(top)`
fn merge_diamonds_try(g: &mut Graph, top: VId) -> bool {
    let middles = g.outgoing_vertices_of(top);
    if middles.len() <= 1 { return false; } // we can only merge if there's at least two middle nodes
    let mut bottom: Option<VId> = None;
    for &mi in &middles {
        // all nodes must have at least 1 connection
        if g.out_degree(mi) < 1 { return false; }
        // can only have 1 incoming node, the root vertex
        if g.in_degree(mi) != 1 { return false; }
        // make sure that all outgoing vertices of mi go only to the bottom node
        for &e in g.out_edges(mi) {
            let mt = g.target(e);
            match bottom {
                None => bottom = Some(mt),
                Some(b) => if b != mt { return false; },
            }
        }
    }
    let bottom = bottom.expect("diamond without bottom");
    // bottom has some connections coming in from other nodes, don't allow
    if g.in_degree(bottom) != middles.len() { return false; }
    // actually do the merging, returning true if at least 1 base was successfully split
    let splitter = SharedVertexSequenceSplitter::new(g, &middles);
    splitter.meets_min_mergable_sequence_for_either_prefix_or_suffix(1) && splitter.split_and_update(g, Some(top), Some(bottom))
}

/// `MergeTails.tryToTransform(top)`
fn merge_tails_try(g: &mut Graph, top: VId) -> bool {
    let tails = g.outgoing_vertices_of(top);
    if tails.len() <= 1 { return false; }
    for &t in &tails {
        if !g.is_sink(t) || g.in_degree(t) > 1 { return false; }
    }
    let splitter = SharedVertexSequenceSplitter::new(g, &tails);
    splitter.meets_min_mergable_sequence_for_suffix(MIN_COMMON_SEQUENCE_TO_MERGE_SOURCE_SINK_VERTICES) && splitter.split_and_update(g, Some(top), None)
}

// ------------------------------------------------------------------------------------------------
// SharedVertexSequenceSplitter
// ------------------------------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SplitNode { Prefix, Suffix, Mid(usize) }

#[derive(Clone, Copy, Debug)]
struct SplitEdge { src: SplitNode, dst: SplitNode, is_ref: bool, mult: i32 }

/// `SharedVertexSequenceSplitter`
pub struct SharedVertexSequenceSplitter {
    to_splits: Vec<VId>,
    prefix: Vec<u8>,
    suffix: Vec<u8>,
}

impl SharedVertexSequenceSplitter {
    pub fn new(g: &Graph, to_splits: &[VId]) -> Self {
        assert!(to_splits.len() > 1, "Can only split at least 2 vertices");
        let (prefix, suffix) = common_prefix_and_suffix_of_vertices(g, to_splits);
        SharedVertexSequenceSplitter { to_splits: to_splits.to_vec(), prefix, suffix }
    }
    pub fn prefix(&self) -> &[u8] { &self.prefix }
    pub fn suffix(&self) -> &[u8] { &self.suffix }
    pub fn meets_min_mergable_sequence_for_either_prefix_or_suffix(&self, min_common_sequence: usize) -> bool {
        self.meets_min_mergable_sequence_for_prefix(min_common_sequence) || self.meets_min_mergable_sequence_for_suffix(min_common_sequence)
    }
    pub fn meets_min_mergable_sequence_for_prefix(&self, min_common_sequence: usize) -> bool { self.prefix.len() >= min_common_sequence }
    pub fn meets_min_mergable_sequence_for_suffix(&self, min_common_sequence: usize) -> bool { self.suffix.len() >= min_common_sequence }

    /// `splitAndUpdate(top, bottom)` = `split()` + `updateGraph(top, bottom)`
    pub fn split_and_update(&self, outer: &mut Graph, top: Option<VId>, bot: Option<VId>) -> bool {
        // ---- split(): build the split graph (prefix -> [remaining middles] -> suffix) ----
        let mut split_edges: Vec<SplitEdge> = Vec::new();
        let mut new_middles: Vec<Vec<u8>> = Vec::new();
        for &mid in &self.to_splits {
            // processEdgeToRemove: a missing edge becomes a 0-multiplicity edge carrying the vertex's ref-ness
            let (to_ref, to_mult) = match outer.incoming_edge_of(mid) { Some(e) => (outer.is_ref(e), outer.mult(e)), None => (outer.is_reference_node(mid), 0) };
            let (from_ref, from_mult) = match outer.outgoing_edge_of(mid) { Some(e) => (outer.is_ref(e), outer.mult(e)), None => (outer.is_reference_node(mid), 0) };
            let seq = outer.seq(mid);
            let remaining_len = seq.len() as i64 - self.suffix.len() as i64 - self.prefix.len() as i64;
            if remaining_len > 0 {
                let idx = new_middles.len();
                new_middles.push(seq[self.prefix.len()..self.prefix.len() + remaining_len as usize].to_vec());
                // update edge from top -> middle to be top -> without suffix
                split_edges.push(SplitEdge { src: SplitNode::Prefix, dst: SplitNode::Mid(idx), is_ref: to_ref, mult: to_mult });
                split_edges.push(SplitEdge { src: SplitNode::Mid(idx), dst: SplitNode::Suffix, is_ref: from_ref, mult: from_mult });
            } else {
                // this middle node is == the common prefix + suffix: addOrUpdateEdge(prefix, suffix, toMid.copy().add(fromMid))
                let (r, m) = (to_ref || from_ref, to_mult + from_mult);
                match split_edges.iter_mut().find(|e| e.src == SplitNode::Prefix && e.dst == SplitNode::Suffix) {
                    Some(prev) => { prev.mult += m; prev.is_ref |= r; }
                    None => split_edges.push(SplitEdge { src: SplitNode::Prefix, dst: SplitNode::Suffix, is_ref: r, mult: m }),
                }
            }
        }

        // ---- updateGraph(top, bot) ----
        assert!(top.is_some() || bot.is_some(), "Cannot update graph without at least one top or bot vertex, but both were null");
        outer.remove_all_vertices(&self.to_splits);
        let mid_ids: Vec<VId> = new_middles.iter().map(|s| outer.add_vertex(s)).collect();
        let prefix_out: Vec<SplitEdge> = split_edges.iter().copied().filter(|e| e.src == SplitNode::Prefix).collect();
        let suffix_in: Vec<SplitEdge> = split_edges.iter().copied().filter(|e| e.dst == SplitNode::Suffix).collect();
        let has_prefix_suffix_edge = split_edges.iter().any(|e| e.src == SplitNode::Prefix && e.dst == SplitNode::Suffix);
        let has_only_prefix_suffix_edges = has_prefix_suffix_edge && prefix_out.len() == 1;
        let need_prefix_node = !self.prefix.is_empty() || (top.is_none() && !has_only_prefix_suffix_edges);
        let need_suffix_node = !self.suffix.is_empty() || (bot.is_none() && !has_only_prefix_suffix_edges);
        // if prefix / suffix are needed, keep them
        let mut prefix_v: Option<VId> = None;
        let mut suffix_v: Option<VId> = None;
        if need_prefix_node {
            let p = outer.add_vertex(&self.prefix);
            prefix_v = Some(p);
            if let Some(t) = top { outer.add_edge(t, p, prefix_out.iter().any(|e| e.is_ref), 1); } // BaseEdge.makeOREdge(.., 1)
        }
        if need_suffix_node {
            let s = outer.add_vertex(&self.suffix);
            suffix_v = Some(s);
            if let Some(b) = bot { outer.add_edge(s, b, suffix_in.iter().any(|e| e.is_ref), 1); }
        }
        let top_for_connect = if need_prefix_node { prefix_v } else { top };
        let bot_for_connect = if need_suffix_node { suffix_v } else { bot };
        if let Some(tfc) = top_for_connect {
            // addEdgesFromTopNode
            for e in &prefix_out {
                match e.dst {
                    SplitNode::Suffix => { if let Some(bfc) = bot_for_connect { outer.add_edge(tfc, bfc, e.is_ref, e.mult); } } // going straight from prefix -> suffix
                    SplitNode::Mid(i) => { outer.add_edge(tfc, mid_ids[i], e.is_ref, e.mult); }
                    SplitNode::Prefix => unreachable!(),
                }
            }
        }
        if let Some(bfc) = bot_for_connect {
            // addEdgesToBottomNode: the direct prefix -> suffix edge object was already added above (Java's
            // addEdge returns false for an edge instance the graph already contains)
            for e in &suffix_in {
                if let SplitNode::Mid(i) = e.src { outer.add_edge(mid_ids[i], bfc, e.is_ref, e.mult); }
            }
        }
        true
    }
}

/// `SharedVertexSequenceSplitter.commonPrefixAndSuffixOfVertices(middleVertices)`
pub fn common_prefix_and_suffix_of_vertices(g: &Graph, middle_vertices: &[VId]) -> (Vec<u8>, Vec<u8>) {
    let kmers: Vec<&[u8]> = middle_vertices.iter().map(|&v| g.seq(v)).collect();
    let min = kmers.iter().map(|k| k.len()).min().unwrap_or(0);
    let prefix_len = common_maximum_prefix_length(&kmers);
    let suffix_len = common_maximum_suffix_length(&kmers, min - prefix_len);
    let kmer = kmers[0];
    (kmer[..prefix_len].to_vec(), kmer[kmer.len() - suffix_len..].to_vec())
}

/// `GraphUtils.commonMaximumPrefixLength(listOfBytes)`
pub fn common_maximum_prefix_length(list: &[&[u8]]) -> usize {
    let min_length = list.iter().map(|k| k.len()).min().unwrap_or(0);
    for i in 0..min_length {
        let b = list[0][i];
        for other in &list[1..] { if b != other[i] { return i; } }
    }
    min_length
}

/// `GraphUtils.commonMaximumSuffixLength(listOfBytes, minLength)`
pub fn common_maximum_suffix_length(list: &[&[u8]], min_length: usize) -> usize {
    for suffix_len in 0..min_length {
        let b = list[0][list[0].len() - suffix_len - 1];
        for other in &list[1..] { if b != other[other.len() - suffix_len - 1] { return suffix_len; } }
    }
    min_length
}

// ------------------------------------------------------------------------------------------------
// CommonSuffixSplitter
// ------------------------------------------------------------------------------------------------

/// `CommonSuffixSplitter.split(graph, v)`
pub fn common_suffix_split(g: &mut Graph, v: VId) -> bool {
    let to_split = g.incoming_vertices_of(v);
    let Some(suffix) = common_suffix_template(g, v, &to_split) else { return false };
    let mut edges_to_remove: Vec<EId> = Vec::new();
    for &mid in &to_split {
        // create my own copy of the suffix
        let suffix_v = g.add_vertex(&suffix);
        let mid_seq = g.seq(mid);
        let prefix_size = mid_seq.len() as i64 - suffix.len() as i64;
        let prefix_seq: Option<Vec<u8>> = if prefix_size > 0 { Some(mid_seq[..prefix_size as usize].to_vec()) } else { None };
        let out = g.outgoing_edge_of(mid).expect("safeToSplit guarantees exactly one outgoing edge");
        let incoming_target = match prefix_seq {
            None => suffix_v, // this node is entirely explained by suffix
            Some(p) => {
                let prefix_v = g.add_vertex(&p);
                g.add_edge(prefix_v, suffix_v, g.is_ref(out), 1);
                edges_to_remove.push(out);
                prefix_v
            }
        };
        g.add_edge(suffix_v, g.target(out), g.is_ref(out), g.mult(out));
        let ins: Vec<EId> = g.in_edges(mid).to_vec();
        for e in ins {
            g.add_edge(g.source(e), incoming_target, g.is_ref(e), g.mult(e));
            edges_to_remove.push(e);
        }
    }
    g.remove_all_vertices(&to_split);
    g.remove_all_edges(&edges_to_remove);
    true
}

/// `CommonSuffixSplitter.commonSuffix(graph, v, toSplit)`
fn common_suffix_template(g: &Graph, v: VId, to_split: &[VId]) -> Option<Vec<u8>> {
    if to_split.len() < 2 { return None; } // Can only split at least 2 vertices
    if !safe_to_split(g, v, to_split) { return None; }
    let kmers: Vec<&[u8]> = to_split.iter().map(|&x| g.seq(x)).collect();
    let min = kmers.iter().map(|k| k.len()).min().unwrap_or(0);
    let suffix_len = common_maximum_suffix_length(&kmers, min);
    let kmer = kmers[0];
    let suffix = &kmer[kmer.len() - suffix_len..];
    if suffix.is_empty() { return None; }
    // wouldEliminateRefSource
    for &s in to_split {
        if g.is_ref_source(s) {
            if g.seq_len(s) == suffix.len() { return None; }
            break;
        }
    }
    // allVerticesAreTheCommonSuffix
    if to_split.iter().all(|&s| g.seq_len(s) == suffix.len()) { return None; }
    Some(suffix.to_vec())
}

/// `CommonSuffixSplitter.safeToSplit(graph, bot, toMerge)`
fn safe_to_split(g: &Graph, bot: VId, to_merge: &[VId]) -> bool {
    let outgoing_of_bot = g.outgoing_vertices_of(bot);
    for &m in to_merge {
        let outs = g.out_edges(m);
        // m == bot => don't allow self cycles in the graph
        if m == bot || outs.len() != 1 || g.target(outs[0]) != bot { return false; }
        // forbid cycles from bottom -> mid
        if outgoing_of_bot.contains(&m) { return false; }
    }
    true
}

// ------------------------------------------------------------------------------------------------
// SharedSequenceMerger
// ------------------------------------------------------------------------------------------------

/// `SharedSequenceMerger.merge(graph, v)`
pub fn shared_sequence_merge(g: &mut Graph, v: VId) -> bool {
    let prevs = g.incoming_vertices_of(v);
    if !can_merge(g, v, &prevs) { return false; }
    let mut edges_to_remove: Vec<EId> = Vec::new();
    let mut seq = g.seq(prevs[0]).to_vec();
    seq.extend_from_slice(g.seq(v));
    let new_v = g.add_vertex(&seq);
    for &prev in &prevs {
        let ins: Vec<EId> = g.in_edges(prev).to_vec();
        for prev_in in ins {
            g.add_edge(g.source(prev_in), new_v, g.is_ref(prev_in), g.mult(prev_in));
            edges_to_remove.push(prev_in);
        }
    }
    let outs: Vec<EId> = g.out_edges(v).to_vec();
    for e in outs { g.add_edge(new_v, g.target(e), g.is_ref(e), g.mult(e)); }
    g.remove_all_vertices(&prevs);
    g.remove_vertex(v);
    g.remove_all_edges(&edges_to_remove);
    true
}

/// `SharedSequenceMerger.canMerge(graph, v, incomingVertices)`
fn can_merge(g: &Graph, v: VId, incoming_vertices: &[VId]) -> bool {
    if incoming_vertices.is_empty() { return false; }
    let first = incoming_vertices[0];
    for &prev in incoming_vertices {
        if g.seq(prev) != g.seq(first) { return false; } // cannot merge if our sequence isn't the same as the first sequence
        let prev_outs = g.out_edges(prev);
        if prev_outs.len() != 1 { return false; } // prev -> v must be the only edge from prev
        if g.target(prev_outs[0]) != v { return false; } // don't allow cyclic graphs
        if g.in_degree(prev) == 0 { return false; } // cannot merge when any of the incoming nodes are sources
    }
    true
}
