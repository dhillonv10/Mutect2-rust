//! Stage-by-stage comparison of the assembly graph code against GATK 4.6.1.0 on synthetic cases.
//!
//! `tests/data/graph_cases.txt` holds the inputs (`CASE ref nReads` + `bases quals` lines);
//! `tests/data/graph_expected.txt` was produced from them by a small Java program (in the GATK
//! `readthreading` package, source in NOTES.md "Verification") that runs, for kmer sizes 10 and 25 and
//! `minMatchingBasesToDanglingEndRecovery` -1 and 2: ReadThreadingGraph construction, AdaptiveChainPruner, dangling
//! tail / head recovery, removePathsNotConnectedToRef, toSequenceGraph + cleanNonRefPaths, the cleanupSeqGraph
//! steps, GraphBasedKBestHaplotypeFinder (8 best) and CigarUtils.calculateCigar (SOFTCLIP and INDEL) - dumping
//! after every stage the graph in JGraphT iteration order (vertex sequences, then edges as source index, target
//! index, multiplicity, isRef), as an FNV digest for the big graphs and in full for the simplified ones.

use m2_assembly::cigar_calc::{calculate_cigar, CigarCalcScratch};
use m2_assembly::graph::Graph;
use m2_assembly::kbest::find_best_haplotypes;
use m2_assembly::pruner::AdaptiveChainPruner;
use m2_assembly::rt_graph::{NonUniqueScratch, ReadThreadingGraph, SequenceForKmers};
use m2_assembly::seq_graph::{simplify_graph, zip_linear_chains};
use m2_core::types::cigar_to_string;
use m2_math::sw::{SWOverhangStrategy, SmithWatermanAligner, NEW_SW_PARAMETERS, STANDARD_NGS};
use std::fmt::Write;

fn fnv(mut h: u64, s: &str) -> u64 {
    for &x in s.as_bytes() { h ^= x as u64; h = h.wrapping_mul(0x100000001b3); }
    h ^= 0xff;
    h.wrapping_mul(0x100000001b3)
}

fn dump(out: &mut String, tag: &str, g: &Graph, full: bool) {
    let mut idx = vec![usize::MAX; g.vertex_capacity()];
    let mut lines = Vec::new();
    for (i, v) in g.vertices().enumerate() { idx[v as usize] = i; lines.push(format!("V\t{}", std::str::from_utf8(g.seq(v)).unwrap())); }
    for e in g.edges() { lines.push(format!("E\t{}\t{}\t{}\t{}", idx[g.source(e) as usize], idx[g.target(e) as usize], g.mult(e), g.is_ref(e) as u8)); }
    let mut h = 0xcbf29ce484222325u64;
    for l in &lines { h = fnv(h, l); }
    writeln!(out, "G\t{}\t{}\t{}\t{:x}", tag, g.vertex_count(), g.edge_count(), h).unwrap();
    if full { for l in lines { out.push_str(&l); out.push('\n'); } }
}

fn run_case(out: &mut String, reference: &[u8], reads: &[(Vec<u8>, Vec<u8>)], k: usize, min_match: i32, aligner: &mut SmithWatermanAligner) {
    if reference.len() < k { out.push_str("FAILED\n"); return; }
    let mut g = ReadThreadingGraph::new(k, 10, min_match);
    let mut pending = vec![SequenceForKmers { sequence: reference, start: 0, stop: reference.len(), is_ref: true }];
    for (s, q) in reads { ReadThreadingGraph::read_segments(s, q, k, 10, &mut pending); }
    let mut scratch = NonUniqueScratch::default();
    g.build(&pending, &mut scratch);
    dump(out, "built", &g.g, false);
    writeln!(out, "LOWQ\t{}\t{}", g.is_low_quality_graph() as u8, g.non_unique_kmer_count()).unwrap();
    let pruner = AdaptiveChainPruner { initial_error_probability: 0.001, log_odds_threshold: m2_math::mathutils::log10_to_log(1.0),
                                       seeding_log_odds_threshold: m2_math::mathutils::log10_to_log(4.0), max_unpruned_variants: 100 };
    let to_prune = pruner.edges_to_prune(&g.g);
    g.g.remove_all_edges(&to_prune);
    g.remove_singleton_orphan_vertices();
    dump(out, "pruned", &g.g, false);
    writeln!(out, "CYC\t{}\t{}", g.g.has_cycles() as u8, g.is_low_quality_graph() as u8).unwrap();
    if g.g.has_cycles() { return; } // createGraph gives up on this kmer size
    g.recover_dangling_tails(0, 4, aligner, &STANDARD_NGS);
    dump(out, "tails", &g.g, false);
    g.recover_dangling_heads(0, 4, aligner, &STANDARD_NGS);
    dump(out, "heads", &g.g, false);
    g.remove_paths_not_connected_to_ref();
    dump(out, "connected", &g.g, false);
    let mut sg = g.to_sequence_graph();
    sg.clean_non_ref_paths();
    dump(out, "seq", &sg, false);
    zip_linear_chains(&mut sg);
    let orphans = sg.singleton_orphans();
    sg.remove_all_vertices(&orphans);
    let unconnected = sg.vertices_not_connected_to_ref_regardless_of_edge_direction();
    sg.remove_all_vertices(&unconnected);
    dump(out, "zipped", &sg, false);
    simplify_graph(&mut sg);
    dump(out, "simplified", &sg, true);
    if sg.get_reference_source_vertex().is_none() || sg.get_reference_sink_vertex().is_none() { out.push_str("JUSTREF\n"); return; }
    let to_remove = sg.vertices_not_on_paths_connected_to_ref();
    sg.remove_all_vertices(&to_remove);
    simplify_graph(&mut sg);
    if sg.vertex_count() == 1 {
        let complete = sg.vertices().next().unwrap();
        let dummy = sg.add_vertex(b"");
        sg.add_edge(complete, dummy, true, 0);
    }
    dump(out, "final", &sg, true);
    let (src, snk) = (sg.get_reference_source_vertex().unwrap(), sg.get_reference_sink_vertex().unwrap());
    let mut cs = CigarCalcScratch::default();
    for kb in find_best_haplotypes(&sg, src, snk, 8) {
        let c = calculate_cigar(reference, &kb.bases, aligner, &NEW_SW_PARAMETERS, SWOverhangStrategy::SoftClip, &mut cs);
        let ci = calculate_cigar(reference, &kb.bases, aligner, &NEW_SW_PARAMETERS, SWOverhangStrategy::Indel, &mut cs);
        let f = |c: Option<m2_core::types::Cigar>| c.map(|c| cigar_to_string(&c)).unwrap_or_else(|| "null".to_string());
        let score = if kb.score.is_nan() { "NaN".to_string() } else { format!("{:x}", kb.score.to_bits()) };
        writeln!(out, "K\t{}\t{}\t{}\t{}", score, f(c), f(ci), std::str::from_utf8(&kb.bases).unwrap()).unwrap();
    }
}

#[test]
fn graph_stages_match_gatk() {
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/");
    // M2_GRAPH_CASES / M2_GRAPH_EXPECTED: run against another (bigger) fixture pair
    let cases = std::fs::read_to_string(std::env::var("M2_GRAPH_CASES").unwrap_or(format!("{dir}graph_cases.txt"))).unwrap();
    let expected = std::fs::read_to_string(std::env::var("M2_GRAPH_EXPECTED").unwrap_or(format!("{dir}graph_expected.txt"))).unwrap();
    // expected output split per CASE block
    let mut blocks: Vec<&str> = Vec::new();
    let mut start = 0;
    for (pos, _) in expected.match_indices("CASE\t") { if pos > start { blocks.push(&expected[start..pos]); } start = pos; }
    blocks.push(&expected[start..]);

    let mut aligner = SmithWatermanAligner::new();
    let mut lines = cases.lines();
    let (mut case_no, mut block_no, mut bad) = (0usize, 0usize, 0usize);
    while let Some(line) = lines.next() {
        let f: Vec<&str> = line.split('\t').collect();
        assert_eq!(f[0], "CASE");
        let reference = f[1].as_bytes();
        let n: usize = f[2].parse().unwrap();
        let reads: Vec<(Vec<u8>, Vec<u8>)> = (0..n).map(|_| {
            let l = lines.next().unwrap();
            let (s, q) = l.split_once('\t').unwrap();
            (s.as_bytes().to_vec(), q.bytes().map(|b| b - 33).collect())
        }).collect();
        for k in [10usize, 25] {
            for min_match in [-1, 2] {
                let mut out = format!("CASE\t{case_no}\t{k}\t{min_match}\n");
                // where GATK throws (the Java side then prints THROW and the stage) the port must panic at the same stage
                let panicked = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| run_case(&mut out, reference, &reads, k, min_match, &mut aligner))).is_err();
                let ok = if panicked {
                    blocks[block_no].strip_prefix(out.as_str()).is_some_and(|rest| rest.starts_with("THROW") || rest.starts_with("G\tfinal") && rest.contains("THROW\tkbest"))
                } else { out == blocks[block_no] };
                if !ok {
                    bad += 1;
                    if bad <= 3 {
                        let (a, b): (Vec<&str>, Vec<&str>) = (blocks[block_no].lines().collect(), out.lines().collect());
                        let i = a.iter().zip(&b).position(|(x, y)| x != y).unwrap_or(a.len().min(b.len()));
                        eprintln!("case {case_no} k={k} minMatch={min_match}: first difference at line {i}\n  java: {:?}\n  rust: {:?}", a.get(i), b.get(i));
                    }
                }
                block_no += 1;
            }
        }
        case_no += 1;
    }
    assert_eq!(block_no, blocks.len());
    assert_eq!(bad, 0, "{bad} of {block_no} graph cases differ from GATK");
}
