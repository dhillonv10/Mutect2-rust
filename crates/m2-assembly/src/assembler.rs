//! `ReadThreadingAssembler` (GATK 4.6.1.0), default Mutect2 configuration: `generateSeqGraph = true`
//! (no linked de Bruijn graph), adaptive chain pruning, `pruneBeforeCycleCounting = true`,
//! `removePathsNotConnectedToRef = true`, `justReturnRawGraph = false`, no read error correction.

use crate::cigar_calc::{calculate_cigar, CigarCalcScratch};
use crate::graph::Graph;
use crate::kbest::find_best_haplotypes;
use crate::params::*;
use crate::pruner::AdaptiveChainPruner;
use crate::rt_graph::{has_non_unique_kmers, NonUniqueScratch, ReadThreadingGraph, SequenceForKmers};
use crate::seq_graph::{simplify_graph, zip_linear_chains};
use m2_core::haplotype::Haplotype;
use m2_core::types::{cigar_ref_len, CigarOp, Loc, Read};
use m2_math::sw::{SWOverhangStrategy, SmithWatermanAligner};
use std::collections::HashSet;

/// `AssemblyResult.Status`
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Status { Failed, JustAssembledReference, AssembledSomeVariation }

/// `AssemblyResult`
pub struct AssemblyResult {
    pub status: Status,
    pub seq_graph: Option<Graph>,
    pub kmer_size: usize,
}

/// Reusable buffers; one per thread.
pub struct AssemblyWorkspace {
    pub aligner: SmithWatermanAligner,
    pub(crate) non_unique: NonUniqueScratch,
    pub(crate) cigar: CigarCalcScratch,
    /// `--graph-output`: the file content for the last assembled region (set by each assembly when asked for)
    pub graph_text: Option<String>,
    /// `--debug-assembly-variants-out`: the variation events of the last assembled region
    pub debug_events: Option<Vec<m2_core::haplotype::Event>>,
}
impl Default for AssemblyWorkspace { fn default() -> Self { Self::new() } }
impl AssemblyWorkspace {
    pub fn new() -> Self { AssemblyWorkspace { aligner: SmithWatermanAligner::new(), non_unique: NonUniqueScratch::default(), cigar: CigarCalcScratch::default(), graph_text: None, debug_events: None } }
}

/// The reads as the read threading graph sees them: the ref-less `pending` map of `AbstractReadThreadingGraph`
/// flattened in its `LinkedHashMap` order, i.e. grouped by sample in order of the first *usable* read segment of
/// each sample (the grouping depends on the kmer size because a sample only gets a key once one of its reads
/// yields a segment of at least kmerSize usable bases).
pub(crate) fn pending_sequences<'a>(reads: &'a [Read], kmer_size: usize, min_qual: u8) -> Vec<SequenceForKmers<'a>> {
    let mut all: Vec<(u16, SequenceForKmers<'a>)> = Vec::with_capacity(reads.len());
    let mut tmp = Vec::new();
    let mut sample_order: Vec<u16> = Vec::new();
    for r in reads {
        tmp.clear();
        ReadThreadingGraph::read_segments(&r.bases, &r.quals, kmer_size, min_qual, &mut tmp);
        if !tmp.is_empty() && !sample_order.contains(&r.sample) { sample_order.push(r.sample); }
        for s in tmp.drain(..) { all.push((r.sample, s)); }
    }
    pending_sequences_by_sample(all, sample_order).0
}

/// The flattened sequences and the number of sequences of each sample's list.
fn pending_sequences_by_sample<'a>(all: Vec<(u16, SequenceForKmers<'a>)>, sample_order: Vec<u16>) -> (Vec<SequenceForKmers<'a>>, Vec<usize>) {
    if sample_order.len() <= 1 { let n = all.len(); return (all.into_iter().map(|(_, s)| s).collect(), if n > 0 { vec![n] } else { vec![] }); }
    let mut out = Vec::with_capacity(all.len());
    let mut sizes = Vec::with_capacity(sample_order.len());
    for smp in sample_order { let before = out.len(); out.extend(all.iter().filter(|(s, _)| *s == smp).map(|(_, s)| *s)); sizes.push(out.len() - before); }
    (out, sizes)
}

/// [`pending_sequences`] plus the per-sample list sizes (for the per-sample pruning multiplicities).
pub(crate) fn pending_sequences_with_groups<'a>(reads: &'a [Read], kmer_size: usize, min_qual: u8) -> (Vec<SequenceForKmers<'a>>, Vec<usize>) {
    let mut all: Vec<(u16, SequenceForKmers<'a>)> = Vec::with_capacity(reads.len());
    let mut tmp = Vec::new();
    let mut sample_order: Vec<u16> = Vec::new();
    for r in reads {
        tmp.clear();
        ReadThreadingGraph::read_segments(&r.bases, &r.quals, kmer_size, min_qual, &mut tmp);
        if !tmp.is_empty() && !sample_order.contains(&r.sample) { sample_order.push(r.sample); }
        for s in tmp.drain(..) { all.push((r.sample, s)); }
    }
    pending_sequences_by_sample(all, sample_order)
}

/// `chainPruner.pruneLowWeightChains(rtgraph)`
pub(crate) fn prune_low_weight_chains(rtgraph: &mut ReadThreadingGraph, params: &AssemblyParams) {
    let prune_factor = params.prune_factor();
    let to_prune = if params.disable_adaptive_pruning {
        // LowWeightChainPruner(pruneFactor).chainsToRemove: chains whose edges all have a pruning multiplicity
        // below pruneFactor and are not reference edges
        let mut edges = Vec::new();
        for chain in crate::pruner::find_all_chains(&rtgraph.g) {
            if chain.edges.iter().all(|&e| rtgraph.pruning_multiplicity(e) < prune_factor && !rtgraph.g.is_ref(e)) { edges.extend(chain.edges); }
        }
        edges
    } else {
        let pruner = AdaptiveChainPruner {
            initial_error_probability: params.initial_error_rate_for_pruning,
            log_odds_threshold: params.pruning_log_odds_threshold,
            seeding_log_odds_threshold: params.pruning_seeding_log_odds_threshold,
            max_unpruned_variants: params.max_unpruned_variants,
        };
        pruner.edges_to_prune(&rtgraph.g)
    };
    rtgraph.g.remove_all_edges(&to_prune);
    rtgraph.remove_singleton_orphan_vertices();
}

/// `ReadThreadingAssembler.createGraph(reads, refHaplotype, kmerSize, allowLowComplexityGraphs, allowNonUniqueKmersInRef, ...)`;
/// `None` when the kmer size is not usable.
pub fn create_graph(reads: &[Read], ref_bases: &[u8], kmer_size: usize, allow_low_complexity_graphs: bool, allow_non_unique_kmers_in_ref: bool,
                    params: &AssemblyParams, ws: &mut AssemblyWorkspace) -> Option<AssemblyResult> {
    if ref_bases.len() < kmer_size {
        // happens in cases where the assembled region is just too small
        return Some(AssemblyResult { status: Status::Failed, seq_graph: None, kmer_size });
    }
    let ref_seq = SequenceForKmers { sequence: ref_bases, start: 0, stop: ref_bases.len(), is_ref: true };
    if !allow_non_unique_kmers_in_ref && has_non_unique_kmers(&ref_seq, kmer_size, &mut ws.non_unique) {
        return None;
    }
    let mut rtgraph = ReadThreadingGraph::new(kmer_size, params.min_base_quality_to_use_in_assembly, params.min_matching_bases_to_dangling_end_recovery);
    // add the reference sequence to the graph, then all of the sequences from the reads
    let prune_factor = params.prune_factor();
    let mut pending = Vec::with_capacity(reads.len() + 1);
    pending.push(ref_seq);
    if params.disable_adaptive_pruning {
        // MultiSampleEdge pruning multiplicities are per sample: the reference is its own (anonymous) sample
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
    drop(pending);

    // pruneBeforeCycleCounting (= !--enable-legacy-graph-cycle-detection): chainPruner.pruneLowWeightChains(rtgraph)
    if !params.enable_legacy_graph_cycle_detection { prune_low_weight_chains(&mut rtgraph, params); }

    // sanity check: make sure there are no cycles in the graph
    if rtgraph.g.has_cycles() { return None; }
    // sanity check: make sure the graph had enough complexity with the given kmer
    if !allow_low_complexity_graphs && rtgraph.is_low_quality_graph() { return None; }

    // ---- getAssemblyResult ----
    if params.enable_legacy_graph_cycle_detection { prune_low_weight_chains(&mut rtgraph, params); }
    // look at all chains in the graph that terminate in a non-ref node (dangling sources and sinks) and see if
    // we can recover them by merging some N bases from the chain back into the reference
    // (recoverDanglingBranches is always true for Mutect2; pruneFactor is 0 when adaptive pruning is on)
    let recover_all = params.recover_all_dangling_branches;
    rtgraph.recover_dangling_tails_all(prune_factor, params.min_dangling_branch_length, recover_all, &mut ws.aligner, &params.dangling_end_sw_parameters);
    rtgraph.recover_dangling_heads_all(prune_factor, params.min_dangling_branch_length, recover_all, &mut ws.aligner, &params.dangling_end_sw_parameters);
    // remove all heading and trailing paths
    rtgraph.remove_paths_not_connected_to_ref();

    let mut seq_graph = rtgraph.to_sequence_graph_marked(params.graph_output);
    // check whether recovering dangling ends created cycles
    let cycles_after_recovery = recover_all && rtgraph.g.has_cycles();
    drop(rtgraph);
    // cleanup graph by removing any non-ref paths upstream of the ref source / downstream of the ref sink
    seq_graph.clean_non_ref_paths();
    let status = cleanup_seq_graph(&mut seq_graph);
    if cycles_after_recovery { return None; }
    Some(AssemblyResult { status, seq_graph: Some(seq_graph), kmer_size })
}

/// `ReadThreadingAssembler.cleanupSeqGraph(seqGraph)`
pub fn cleanup_seq_graph(seq_graph: &mut Graph) -> Status {
    // the very first thing we need to do is zip up the graph, or pruneGraph will be too aggressive
    zip_linear_chains(seq_graph);
    // now go through and prune the graph, removing vertices no longer connected to the reference chain
    let orphans = seq_graph.singleton_orphans();
    seq_graph.remove_all_vertices(&orphans);
    let unconnected = seq_graph.vertices_not_connected_to_ref_regardless_of_edge_direction();
    seq_graph.remove_all_vertices(&unconnected);
    simplify_graph(seq_graph);
    // The graph has degenerated in some way, so the reference source and/or sink cannot be id'd.  Can
    // happen in cases where for example the reference somehow manages to acquire a cycle, or
    // where the entire assembly collapses back into the reference sequence.
    if seq_graph.get_reference_source_vertex().is_none() || seq_graph.get_reference_sink_vertex().is_none() {
        return Status::JustAssembledReference;
    }
    let to_remove = seq_graph.vertices_not_on_paths_connected_to_ref();
    seq_graph.remove_all_vertices(&to_remove);
    assert!(seq_graph.get_sinks().len() <= 1, "Should have eliminated all but the reference sink");
    assert!(seq_graph.get_sources().len() <= 1, "Should have eliminated all but the reference source");
    simplify_graph(seq_graph);
    if seq_graph.vertex_count() == 1 {
        // we've perfectly assembled into a single reference haplotype, add a empty seq vertex to stop
        // the code from blowing up.
        let complete = seq_graph.vertices().next().expect("one vertex");
        let dummy = seq_graph.add_vertex(b"");
        seq_graph.add_edge(complete, dummy, true, 0);
    }
    Status::AssembledSomeVariation
}

/// `ReadThreadingAssembler.assemble(reads, refHaplotype, ...)`
pub fn assemble(reads: &[Read], ref_bases: &[u8], params: &AssemblyParams, ws: &mut AssemblyWorkspace) -> Vec<AssemblyResult> {
    let mut results = Vec::new();
    // first, try using the requested kmer sizes
    for &kmer_size in &params.kmer_sizes {
        if let Some(r) = create_graph(reads, ref_bases, kmer_size, params.dont_increase_kmer_sizes_for_cycles, params.allow_non_unique_kmers_in_ref, params, ws) { results.push(r); }
    }
    // if none of those worked, iterate over larger sizes if allowed to do so
    if results.is_empty() && !params.dont_increase_kmer_sizes_for_cycles {
        let mut kmer_size = params.kmer_sizes.iter().copied().max().expect("Array size cannot be 0!") + KMER_SIZE_ITERATION_INCREASE;
        let mut num_iterations = 1;
        while results.is_empty() && num_iterations <= MAX_KMER_ITERATIONS_TO_ATTEMPT {
            // on the last attempt we will allow low complexity graphs
            let last_attempt = num_iterations == MAX_KMER_ITERATIONS_TO_ATTEMPT;
            if let Some(r) = create_graph(reads, ref_bases, kmer_size, last_attempt, last_attempt, params, ws) { results.push(r); }
            kmer_size += KMER_SIZE_ITERATION_INCREASE;
            num_iterations += 1;
        }
    }
    results
}

/// `ReadThreadingAssembler.runLocalAssembly(...)` reduced to its output on this code path: the haplotype list of
/// the returned `AssemblyResultSet` in `getHaplotypeList()` order.
///
/// `reads` are the finalized reads of the region (soft clips are hard-clipped here, as Java does),
/// `ref_haplotype` the reference haplotype over the padded span (cigar, location and alignment start set).
///
/// Order (Java: `LinkedHashSet returnHaplotypes` + `AssemblyResultSet.replaceAllHaplotypes`): the non-reference
/// haplotypes of the first graph that yields any, in k-best order; then the reference haplotype; then the
/// haplotypes newly found in later graphs. If nothing is found the list is just the reference haplotype.
pub fn run_local_assembly(reads: &[Read], ref_haplotype: &Haplotype, active_region_extended_location: Loc, params: &AssemblyParams, ws: &mut AssemblyWorkspace) -> Vec<Haplotype> {
    // correctedReads = readErrorCorrector == null ? reads : readErrorCorrector.correctReads(reads)
    let pileup_corrected: Vec<Read>;
    let reads: &[Read] = match params.pileup_error_correction_log_odds {
        Some(t) if t != f64::NEG_INFINITY => { pileup_corrected = crate::error_correct::pileup_correct_reads(reads, t); &pileup_corrected }
        _ => reads,
    };
    // correctedReads = reads.map(ReadClipper::hardClipSoftClippedBases)
    let clipped: Vec<Read>;
    let corrected_reads: &[Read] = if reads.iter().any(|r| r.cigar.iter().any(|e| e.op == CigarOp::S)) {
        clipped = reads.iter().map(|r| if r.cigar.iter().any(|e| e.op == CigarOp::S) { m2_core::clipping::hard_clip_soft_clipped_bases(r) } else { r.clone() }).collect();
        &clipped
    } else { reads };

    if params.linked_de_bruijn_graph { return crate::linked::run_local_assembly_linked(corrected_reads, ref_haplotype, active_region_extended_location, params, ws); }
    let ref_bases = &ref_haplotype.bases;
    let mut non_ref_seq_graphs: Vec<Graph> = Vec::new();
    for result in assemble(corrected_reads, ref_bases, params, ws) {
        if result.status == Status::AssembledSomeVariation {
            let g = result.seq_graph.expect("seq graph");
            // do some QC on the graph
            sanity_check_reference_graph(&g, ref_bases);
            // add it to graphs with meaningful non-reference features
            non_ref_seq_graphs.push(g);
        }
    }
    if params.graph_output { ws.graph_text = Some(crate::dot::print_graphs(non_ref_seq_graphs.iter(), params.prune_factor(), params.debug_graph_transformations)); }
    let haps = find_best_paths(&non_ref_seq_graphs, ref_haplotype, active_region_extended_location, params, ws);
    if haps.is_empty() { vec![ref_haplotype.clone()] } else { haps }
}

/// `sanityCheckReferenceGraph(graph, refHaplotype)`
fn sanity_check_reference_graph(g: &Graph, ref_bases: &[u8]) {
    let src = g.get_reference_source_vertex().expect("All reference graphs must have a reference source vertex.");
    let snk = g.get_reference_sink_vertex().expect("All reference graphs must have a reference sink vertex.");
    assert!(g.get_reference_bytes(src, snk, true, true) == ref_bases, "Mismatch between the reference haplotype and the reference assembly graph path.");
}

/// `ReadThreadingAssembler.findBestPaths(graphs, ..., refHaplotype, refLoc, activeRegionWindow, resultSet, ...)`:
/// the final content of `returnHaplotypes`.
pub fn find_best_paths(graphs: &[Graph], ref_haplotype: &Haplotype, active_region_window: Loc, params: &AssemblyParams, ws: &mut AssemblyWorkspace) -> Vec<Haplotype> {
    let lists = graphs.iter().map(|graph| {
        let source = graph.get_reference_source_vertex();
        let sink = graph.get_reference_sink_vertex();
        let (Some(source), Some(sink)) = (source, sink) else { panic!("Both source and sink cannot be null") };
        (graph.kmer_size, find_best_haplotypes(graph, source, sink, params.max_num_haplotypes_in_population))
    });
    find_best_paths_of(lists, ref_haplotype, active_region_window, params, ws)
}

/// [`find_best_paths`] given the k-best haplotypes of every graph: `(kmer size, haplotypes)`.
pub fn find_best_paths_of(lists: impl Iterator<Item = (usize, Vec<crate::kbest::KBestHaplotype>)>, ref_haplotype: &Haplotype, active_region_window: Loc, params: &AssemblyParams, ws: &mut AssemblyWorkspace) -> Vec<Haplotype> {
    // LinkedHashSet<Haplotype>: Haplotype.equals compares bases AND the reference flag
    let mut return_haplotypes: Vec<Haplotype> = Vec::new();
    let mut non_ref_bases: HashSet<Vec<u8>> = HashSet::new();
    let mut has_ref = false;
    let active_region_start = ref_haplotype.alignment_start_hap_wrt_ref;
    let ref_cigar_ref_len = cigar_ref_len(ref_haplotype.cigar.as_ref().expect("ref haplotype cigar"));
    let sw = &params.haplotype_to_reference_sw_parameters;

    for (graph_kmer_size, k_bests) in lists {
        for k_best in k_bests {
            // KBestHaplotype.isReference() is always false, so h is never flagged as reference and
            // refHaplotype.setScore is never reached
            if non_ref_bases.contains(&k_best.bases) { continue; }
            let cigar = match calculate_cigar(&ref_haplotype.bases, &k_best.bases, &mut ws.aligner, sw, SWOverhangStrategy::SoftClip, &mut ws.cigar) {
                None => continue, // couldn't produce a meaningful alignment of haplotype to reference, fail quietly
                Some(c) => c,
            };
            let this_ref_len = cigar_ref_len(&cigar);
            if cigar.is_empty() {
                panic!("Smith-Waterman alignment failure. Cigar is empty but expecting reference length of {ref_cigar_ref_len}");
            } else if cigar.iter().any(|ce| ce.op == CigarOp::N) || this_ref_len < MIN_HAPLOTYPE_REFERENCE_LENGTH {
                // N cigar elements means that a bubble was too divergent from the reference so skip over this path
                continue;
            } else if this_ref_len != ref_cigar_ref_len {
                // the SOFTCLIP strategy can produce a haplotype cigar that matches the beginning of the reference and
                // skips the latter part of the reference
                let with_indel = calculate_cigar(&ref_haplotype.bases, &k_best.bases, &mut ws.aligner, sw, SWOverhangStrategy::Indel, &mut ws.cigar);
                // the SOFTCLIP strategy produces the "wrong" reference length while INDEL produces the right one: drop
                if with_indel.map(|c| cigar_ref_len(&c)) == Some(ref_cigar_ref_len) { continue; }
                panic!("Smith-Waterman alignment failure. Cigar with reference length {this_ref_len} but expecting reference length of {ref_cigar_ref_len}");
            }
            let mut h = Haplotype::new(&k_best.bases, false);
            h.score = k_best.score;
            h.kmer_size = graph_kmer_size as i32;
            h.set_cigar(&cigar);
            h.alignment_start_hap_wrt_ref = active_region_start;
            h.genome_location = Some(active_region_window);
            non_ref_bases.insert(k_best.bases);
            return_haplotypes.push(h);
        }
        // Make sure that the ref haplotype is amongst the return haplotypes and calculate its score as
        // the first returned by any finder.
        // HERE we want to preserve the signal that assembly failed completely so in this case we don't add anything to the empty list
        if !return_haplotypes.is_empty() {
            // tmpRefHaplotype = new Haplotype(refHaplotype.getBases(), false)
            if non_ref_bases.remove(ref_haplotype.bases.as_slice()) {
                let pos = return_haplotypes.iter().position(|h| !h.is_ref && h.bases == ref_haplotype.bases).expect("ref-bases haplotype");
                return_haplotypes.remove(pos);
            }
            if !has_ref {
                return_haplotypes.push(ref_haplotype.clone());
                has_ref = true;
            }
        }
    }
    return_haplotypes
}
