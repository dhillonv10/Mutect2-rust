//! `KBestHaplotypeFinder` / `GraphBasedKBestHaplotypeFinder` / `KBestHaplotype` / `Path` (GATK 4.6.1.0).

use crate::graph::{bases_compare, EId, Graph, VId};
use crate::javamath::{java_double_compare, java_log10_int};
use std::cmp::Ordering;
use std::collections::BinaryHeap;

/// A complete source -> sink path: `KBestHaplotype.getBases()` and `score()`.
///
/// NOTE: Java's `KBestHaplotype.isReference` is never set to true by `GraphBasedKBestHaplotypeFinder` (the field
/// starts false and is only ever and-ed), so every haplotype it yields is flagged non-reference; the caller
/// (`findBestPaths`) recognises the reference by its bases.
#[derive(Clone, Debug)]
pub struct KBestHaplotype {
    pub bases: Vec<u8>,
    pub score: f64,
}

struct QueueEntry { score: f64, bases: Vec<u8>, last_vertex: VId, seq: u64 }
impl QueueEntry {
    /// "greater" = polled first by Java's `K_BEST_HAPLOTYPE_COMPARATOR` priority queue: higher score
    /// (`Double.compare`), then larger bases (`BASES_COMPARATOR.reversed()`). Exact ties (same score and bases)
    /// are polled in arbitrary order by Java; here in insertion order. They spell the same haplotype.
    fn priority_cmp(&self, o: &Self) -> Ordering {
        java_double_compare(self.score, o.score)
            .then_with(|| bases_compare(&self.bases, &o.bases))
            .then_with(|| o.seq.cmp(&self.seq))
    }
}
impl PartialEq for QueueEntry { fn eq(&self, o: &Self) -> bool { self.priority_cmp(o) == Ordering::Equal } }
impl Eq for QueueEntry {}
impl PartialOrd for QueueEntry { fn partial_cmp(&self, o: &Self) -> Option<Ordering> { Some(self.cmp(o)) } }
impl Ord for QueueEntry { fn cmp(&self, o: &Self) -> Ordering { self.priority_cmp(o) } }

/// `KBestHaplotype.computeLogPenaltyScore(edgeMultiplicity, totalOutgoingMultiplicity)`
#[inline]
pub fn compute_log_penalty_score(edge_multiplicity: i32, total_outgoing_multiplicity: i32) -> f64 {
    java_log10_int(edge_multiplicity) - java_log10_int(total_outgoing_multiplicity)
}

/// `new GraphBasedKBestHaplotypeFinder<>(graph, source, sink).findBestHaplotypes(maxNumberOfHaplotypes)`
pub fn find_best_haplotypes(graph: &Graph, source: VId, sink: VId, max_number_of_haplotypes: usize) -> Vec<KBestHaplotype> {
    // KBestHaplotypeFinder constructor: removeCyclesIfNecessary (keepCycles() == false)
    let cleaned;
    let graph = if graph.has_cycles() {
        match remove_cycles_and_vertices_that_dont_lead_to_sinks(graph, source, sink) {
            Some(g) => { cleaned = g; &cleaned }
            // Java throws IllegalStateException here ("could not find any path from the source vertex to the sink
            // vertex after removing cycles"), which would abort GATK; yield no haplotypes instead.
            None => return Vec::new(),
        }
    } else { graph };

    let mut result = Vec::new();
    if !graph.contains_vertex(source) { return result; }
    let mut queue: BinaryHeap<QueueEntry> = BinaryHeap::new();
    let mut seq = 0u64;
    queue.push(QueueEntry { score: 0.0, bases: graph.additional_sequence(source, true).to_vec(), last_vertex: source, seq });
    let mut vertex_counts = vec![0usize; graph.vertex_capacity()];
    while result.len() < max_number_of_haplotypes {
        let Some(path_to_extend) = queue.pop() else { break };
        let vertex_to_extend = path_to_extend.last_vertex;
        if vertex_to_extend == sink {
            result.push(KBestHaplotype { bases: path_to_extend.bases, score: path_to_extend.score });
        } else {
            let count = vertex_counts[vertex_to_extend as usize];
            vertex_counts[vertex_to_extend as usize] += 1;
            if count < max_number_of_haplotypes {
                let outgoing_edges = graph.out_edges(vertex_to_extend);
                let mut total_outgoing_multiplicity = 0i32;
                for &e in outgoing_edges { total_outgoing_multiplicity += graph.mult(e); }
                for &e in outgoing_edges {
                    let target = graph.target(e);
                    let add = graph.additional_sequence(target, false);
                    let mut bases = Vec::with_capacity(path_to_extend.bases.len() + add.len());
                    bases.extend_from_slice(&path_to_extend.bases);
                    bases.extend_from_slice(add);
                    seq += 1;
                    queue.push(QueueEntry { score: path_to_extend.score + compute_log_penalty_score(graph.mult(e), total_outgoing_multiplicity), bases, last_vertex: target, seq });
                }
            }
        }
    }
    result
}

/// `KBestHaplotypeFinder.removeCyclesAndVerticesThatDontLeadToSinks(original, sources, sinks)`; `None` when Java
/// would throw.
fn remove_cycles_and_vertices_that_dont_lead_to_sinks(original: &Graph, source: VId, sink: VId) -> Option<Graph> {
    let mut edges_to_remove: Vec<EId> = Vec::new();
    let mut vertices_to_remove: Vec<VId> = Vec::new();
    let mut parent_vertices = vec![false; original.vertex_capacity()];
    let found_some_path = find_guilty_vertices_and_edges_to_remove_cycles(original, source, sink, &mut edges_to_remove, &mut vertices_to_remove, &mut parent_vertices);
    if !found_some_path { return None; }
    if edges_to_remove.is_empty() && vertices_to_remove.is_empty() { return None; } // "cannot find a way to remove the cycles"
    let mut result = original.clone();
    result.remove_all_edges(&edges_to_remove);
    result.remove_all_vertices(&vertices_to_remove);
    Some(result)
}

/// `findGuiltyVerticesAndEdgesToRemoveCycles`. NOTE (faithful to Java): `parentVertices` is never popped, so it is
/// the set of all vertices visited so far, and every edge into an already visited vertex is dropped - not only
/// back edges.
fn find_guilty_vertices_and_edges_to_remove_cycles(graph: &Graph, current_vertex: VId, sink: VId, edges_to_remove: &mut Vec<EId>, vertices_to_remove: &mut Vec<VId>, parent_vertices: &mut Vec<bool>) -> bool {
    if current_vertex == sink { return true; }
    parent_vertices[current_vertex as usize] = true;
    let mut reaches_sink = false;
    for &edge in graph.out_edges(current_vertex) {
        let child = graph.target(edge);
        if parent_vertices[child as usize] {
            edges_to_remove.push(edge);
        } else {
            let child_reach_sink = find_guilty_vertices_and_edges_to_remove_cycles(graph, child, sink, edges_to_remove, vertices_to_remove, parent_vertices);
            reaches_sink = reaches_sink || child_reach_sink;
        }
    }
    if !reaches_sink { vertices_to_remove.push(current_vertex); }
    reaches_sink
}
