//! `--graph-output`: `ReadThreadingAssembler.printGraphs` / `BaseGraph.printGraph`.
//!
//! GATK names a vertex by its JVM identity hash, so its file is not reproducible between two GATK runs either;
//! here a vertex is named by its index in the graph. Deviations (see NOTES.md): an edge label is the multiplicity
//! alone (GATK prints `multiplicity/pruningMultiplicity` for the edges that are still `MultiSampleEdge`s; the
//! per-sample pruning multiplicity is not modelled), the lines of edges and vertices follow this port's storage
//! order instead of the JGraphT sets, and the junction trees of a linked graph are not drawn.

use crate::graph::Graph;
use std::fmt::Write;

/// `graph.printGraph(graphWriter, false, pruneFactor)`
pub fn print_graph(out: &mut String, g: &Graph, prune_factor: i32) {
    let class = if g.debruijn { "MultiDeBruijnVertex" } else { "SeqVertex" };
    let name = |v| format!("{class}_id_{v}_seq_{}", String::from_utf8_lossy(g.seq(v)));
    for e in g.edges() {
        let edge_string = format!("\t{} -> {} ", name(g.source(e)), name(g.target(e)));
        let m = g.mult(e);
        out.push_str(&edge_string);
        if m > 0 && m < prune_factor { let _ = write!(out, "[style=dotted,color=grey,label=\"{m}\"];"); } else { let _ = write!(out, "[label=\"{m}\"];"); }
        // (GATK ends the line only after the extra statement of a reference edge)
        if g.is_ref(e) { let _ = writeln!(out, "{edge_string} [color=red];"); }
    }
    for v in g.vertices() {
        let info = if g.info_plus.get(v as usize) == Some(&true) { "+" } else { "" };
        let _ = writeln!(out, "\t{} [label=\"{} ({v}) {info}\",shape=box]", name(v), String::from_utf8_lossy(g.additional_sequence(v, g.is_source(v))));
    }
}

/// `printGraphs(graphs)`: the whole file for one region.
pub fn print_graphs<'a>(graphs: impl Iterator<Item = &'a Graph>, prune_factor: i32, debug_graph_transformations: bool) -> String {
    let mut out = String::from("digraph assemblyGraphs {\n");
    for g in graphs {
        // writeFirstGraphWithSizeSmallerThan = 50
        if debug_graph_transformations && g.kmer_size >= 50 { continue; }
        print_graph(&mut out, g, prune_factor);
        if debug_graph_transformations { break; }
    }
    out.push_str("}\n");
    out
}
