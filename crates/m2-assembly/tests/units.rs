//! Small unit tests of the pieces around the graphs (hand-derived from the GATK sources unless noted).

use m2_assembly::graph::Graph;
use m2_assembly::javamath::{java_double_compare, java_log10_int};
use m2_assembly::kbest::find_best_haplotypes;
use m2_assembly::prep::*;
use m2_assembly::rt_graph::{cigar_is_okay_to_merge, longest_suffix_match};
use m2_assembly::trimmer::*;
use m2_assembly::AssemblyParams;
use m2_core::haplotype::{Event, Haplotype};
use m2_core::types::*;
use std::cmp::Ordering;

fn read(name: &str, flags: u16, start: i64, cigar: &str, len: usize) -> Read {
    Read { name: name.into(), flags, tid: 0, start, mapq: 60, cigar: cigar_from_str(cigar), bases: vec![b'A'; len], quals: vec![30; len], mate_tid: 0, mate_start: start + 50,
           tlen: 150, sample: 0, read_group: 0, base_ins_quals: None, base_del_quals: None, id: 0, _reserved: () }
}

#[test]
fn log10_values_from_java() {
    // Math.log10 bit patterns from Java (HotSpot). Except for 2, 3, 10 and 1000 these are inputs where glibc's
    // log10 is off by one ulp.
    for (n, bits) in [(1, 0u64), (2, 0x3fd34413509f79ff), (3, 0x3fde8927964fd5fd), (10, 0x3ff0000000000000), (1000, 0x4008000000000000),
                      (11, 0x3ff0a98b6050c56f), (229964, 0x40157256f5f7bcb3), (477237, 0x4016b70612e0c08d), (778471, 0x401790a1db9b2779),
                      (971436, 0x4017f31cb4d72191), (1344299, 0x401883946c3cf527), (1621310, 0x4018d6e720f89075), (1848258, 0x4019112a36afae7d),
                      (1981370, 0x40193017beecb89f), (2298634, 0x401972252568ad5b), (2822625, 0x4019cd7807386257)] {
        assert_eq!(java_log10_int(n).to_bits(), bits, "log10({n})");
    }
    assert_eq!(java_log10_int(0), f64::NEG_INFINITY);
    assert!(java_log10_int(-1).is_nan());
    // exact powers of ten
    let mut p = 1i32;
    for e in 0..10 { assert_eq!(java_log10_int(p), e as f64); p = p.saturating_mul(10); }
}

#[test]
fn double_compare_is_javas() {
    assert_eq!(java_double_compare(f64::NAN, f64::INFINITY), Ordering::Greater);
    assert_eq!(java_double_compare(f64::NAN, f64::NAN), Ordering::Equal);
    assert_eq!(java_double_compare(-0.0, 0.0), Ordering::Less);
    assert_eq!(java_double_compare(f64::NEG_INFINITY, -1.0), Ordering::Less);
}

#[test]
fn graph_has_jgrapht_semantics() {
    let mut g = Graph::new(3, false);
    let (a, b, c) = (g.add_vertex(b"A"), g.add_vertex(b"C"), g.add_vertex(b"G"));
    let e1 = g.add_edge(a, b, true, 1).unwrap();
    assert!(g.add_edge(a, b, false, 5).is_none(), "no parallel edges: second addEdge is a no-op");
    assert_eq!(g.mult(e1), 1);
    let e2 = g.add_edge(a, c, false, 2).unwrap();
    let e3 = g.add_edge(c, c, false, 1).unwrap(); // self loops are allowed
    let e4 = g.add_edge(b, c, true, 1).unwrap();
    assert_eq!(g.out_edges(a), &[e1, e2]);
    assert_eq!(g.in_edges(c), &[e2, e3, e4]);
    assert!(g.has_cycles());
    g.remove_edge(e3);
    assert!(!g.has_cycles());
    assert_eq!(g.in_edges(c), &[e2, e4], "removal keeps the order of the rest");
    assert_eq!(g.get_reference_source_vertex(), Some(a));
    assert_eq!(g.get_reference_sink_vertex(), Some(c));
    assert_eq!(g.get_reference_bytes(a, c, true, true), b"ACG");
    g.remove_vertex(b);
    assert_eq!(g.edges().collect::<Vec<_>>(), vec![e2]);
    assert_eq!(g.vertices().collect::<Vec<_>>(), vec![a, c]);
    // ids are never reused: a new vertex iterates last, like a LinkedHashMap insertion
    let d = g.add_vertex(b"T");
    assert_eq!(g.vertices().collect::<Vec<_>>(), vec![a, c, d]);
}

#[test]
fn k_best_scores_and_order() {
    // source -> {x (mult 3), y (mult 1)} -> sink
    let mut g = Graph::new(3, false);
    let (s, x, y, t) = (g.add_vertex(b"AA"), g.add_vertex(b"C"), g.add_vertex(b"G"), g.add_vertex(b"TT"));
    g.add_edge(s, y, false, 1);
    g.add_edge(s, x, true, 3);
    g.add_edge(x, t, true, 3);
    g.add_edge(y, t, false, 1);
    let best = find_best_haplotypes(&g, s, t, 10);
    assert_eq!(best.len(), 2);
    assert_eq!(best[0].bases, b"AACTT");
    assert_eq!(best[0].score, 3f64.log10() - 4f64.log10());
    assert_eq!(best[1].bases, b"AAGTT");
    assert_eq!(best[1].score, 1f64.log10() - 4f64.log10());
    assert_eq!(find_best_haplotypes(&g, s, t, 1).len(), 1);
    // equal scores: the larger base string comes first (BASES_COMPARATOR.reversed())
    let mut g = Graph::new(3, false);
    let (s, x, y, t) = (g.add_vertex(b"AA"), g.add_vertex(b"C"), g.add_vertex(b"G"), g.add_vertex(b"TT"));
    for (a, b) in [(s, x), (s, y), (x, t), (y, t)] { g.add_edge(a, b, false, 2); }
    let best = find_best_haplotypes(&g, s, t, 10);
    assert_eq!(best.iter().map(|k| k.bases.clone()).collect::<Vec<_>>(), vec![b"AAGTT".to_vec(), b"AACTT".to_vec()]);
    // a zero multiplicity edge (the dummy edge added for a single-vertex graph) scores log10(0) - log10(0) = NaN
    let mut g = Graph::new(3, false);
    let (s, t) = (g.add_vertex(b"ACGT"), g.add_vertex(b""));
    g.add_edge(s, t, true, 0);
    let best = find_best_haplotypes(&g, s, t, 10);
    assert!(best.len() == 1 && best[0].score.is_nan() && best[0].bases == b"ACGT");
}

#[test]
fn dangling_end_helpers() {
    // AbstractReadThreadingGraph.longestSuffixMatch / cigarIsOkayToMerge (values from ReadThreadingGraphUnitTest logic)
    assert_eq!(longest_suffix_match(b"ACGTACGT", b"TACGT", 7), 5);
    assert_eq!(longest_suffix_match(b"ACGTACGT", b"GACGT", 7), 4);
    assert_eq!(longest_suffix_match(b"ACGT", b"ACGT", 2), 0);
    assert_eq!(longest_suffix_match(b"ACG", b"TTACG", 2), 3);
    assert!(cigar_is_okay_to_merge(&cigar_from_str("3M2I3M"), true, true));
    assert!(!cigar_is_okay_to_merge(&cigar_from_str("3M2I3M1D"), true, true));
    assert!(!cigar_is_okay_to_merge(&cigar_from_str("1D3M"), true, false));
    assert!(cigar_is_okay_to_merge(&cigar_from_str("1D3M"), false, true));
    assert!(!cigar_is_okay_to_merge(&cigar_from_str("1M1I1M1D1M"), false, false));
}

#[test]
fn tandem_repeats() {
    assert_eq!(find_repeated_substring(b"ACAC"), 2);
    assert_eq!(find_repeated_substring(b"AAAA"), 1);
    assert_eq!(find_repeated_substring(b"ACA"), 3);
    assert_eq!(find_repeated_substring(b"ACGACG"), 3);
    // window starting at position 100: G CACACACA T...; deletion of one CA unit at 100 (G CA -> G)
    let window = b"GCACACACATTT";
    let del = Event::new(0, 100, b"GCA", b"G");
    assert_eq!(get_num_tandem_repeat_units(window, 100, &del), Some((vec![4, 3], b"CA".to_vec())));
    let ins = Event::new(0, 100, b"G", b"GCACA");
    assert_eq!(get_num_tandem_repeat_units(window, 100, &ins), Some((vec![4, 6], b"CA".to_vec())));
    // not a repeat expansion of the context
    assert_eq!(get_num_tandem_repeat_units(window, 100, &Event::new(0, 100, b"G", b"GTT")), None);
    // SNPs are never tandem repeats
    assert_eq!(get_num_tandem_repeat_units(window, 100, &Event::new(0, 101, b"C", b"T")), None);
}

#[test]
fn trimmer_paddings() {
    let params = AssemblyParams::default();
    let mut reference = vec![b'N'; 2000];
    for (i, b) in reference.iter_mut().enumerate() { *b = b"ACGT"[(i * 7 + i / 3) % 4]; }
    reference[999..1012].copy_from_slice(b"GCACACACATTTG"); // position 1000 = G
    let region = Loc::new(0, 950, 1050);
    let padded = Loc::new(0, 850, 1150);
    // no event overlapping the active span -> no variation
    assert_eq!(trim(region, padded, &[Event::new(0, 900, b"A", b"C")], &reference, &params), None);
    // SNP: 20 bases of padding
    let snp = Event::new(0, 1000, b"G", b"T");
    assert_eq!(trim(region, padded, &[snp.clone()], &reference, &params), Some((Loc::new(0, 1000, 1000), Loc::new(0, 980, 1020))));
    // STR deletion: 75 + (4 repeats * 2 bases)
    let del = Event::new(0, 1000, b"GCA", b"G");
    assert_eq!(trim(region, padded, &[del.clone()], &reference, &params), Some((Loc::new(0, 1000, 1002), Loc::new(0, 917, 1085))));
    // non-STR indel: 75; the padded span is clipped to the region's padded span
    let ins = Event::new(0, 1040, b"A", b"AGGGTTCA");
    assert_eq!(trim(region, padded, &[snp, ins], &reference, &params), Some((Loc::new(0, 1000, 1040), Loc::new(0, 965, 1115))));
    let _ = del;
}

#[test]
fn trimmed_haplotypes_collapse_and_sort() {
    let loc = Loc::new(0, 101, 120);
    let refb = b"ACGTACGTACGTACGTACGT";
    let mk = |bases: &[u8], is_ref: bool, cigar: &str, score: f64| {
        let mut h = Haplotype::new(bases, is_ref);
        h.set_cigar(&cigar_from_str(cigar));
        h.genome_location = Some(loc);
        h.alignment_start_hap_wrt_ref = 500;
        h.score = score;
        h.kmer_size = 10;
        h
    };
    let snp_at_end = mk(b"ACGTACGTACGTACGTACGA", false, "20M", -1.0); // differs only outside the trimmed span
    let snp_in = mk(b"ACGTACGTTCGTACGTACGT", false, "20M", -2.0);
    let ins = mk(b"ACGTACGTAAACGTACGTACGT", false, "9M2I11M", -3.0);
    let reference = mk(refb, true, "20M", f64::NAN);
    let haps = vec![snp_at_end, snp_in, reference, ins];
    let out = trim_haplotypes(&haps, Loc::new(0, 105, 116));
    // the first haplotype collapses onto the reference, which wins and is rebuilt as a reference haplotype
    assert_eq!(out.len(), 3);
    assert_eq!(out.iter().map(|h| (h.bases.len(), h.is_ref)).collect::<Vec<_>>(), vec![(12, true), (12, false), (14, false)]);
    assert!(out[0].bases < out[1].bases);
    assert!(out[0].score.is_nan() && out[0].kmer_size == 0 && out[0].alignment_start_hap_wrt_ref == 504);
    assert_eq!(out[1].score, -2.0);
    assert_eq!(out[1].kmer_size, 10);
    assert_eq!(cigar_to_string(out[2].cigar.as_ref().unwrap()), "5M2I7M");
    assert!(out.iter().all(|h| h.genome_location == Some(Loc::new(0, 105, 116))));
}

#[test]
fn read_comparator_and_stubs() {
    let a = read("b", flag::PAIRED, 100, "50M", 50);
    let mut b = read("a", flag::PAIRED | flag::REVERSE, 100, "50M", 50);
    let c = read("a", flag::PAIRED, 100, "50M", 50);
    let d = read("z", flag::PAIRED, 99, "50M", 50);
    // start, then forward strand first, then name
    assert_eq!(read_coordinate_compare(&d, &a), Ordering::Less);
    assert_eq!(read_coordinate_compare(&a, &b), Ordering::Less);
    assert_eq!(read_coordinate_compare(&c, &a), Ordering::Less);
    b.flags = flag::PAIRED;
    b.mapq = 10;
    assert_eq!(read_coordinate_compare(&b, &c), Ordering::Less); // same name and flags: mapping quality
    let mut reads = vec![read("s1", 0, 100, "9M", 9), read("ok", 0, 100, "10M", 10), read("s2", 0, 105, "3M", 3)];
    remove_read_stubs(&mut reads);
    assert_eq!(reads.iter().map(|r| r.name.as_str()).collect::<Vec<_>>(), vec!["ok"]);
}

#[test]
fn unmarked_duplicates() {
    // Mutect2Engine.removeUnmarkedDuplicates: reads with mates on another contig, same sample, same unclipped start
    let far = |name: &str, mate_tid: i32, start: i64| { let mut r = read(name, flag::PAIRED | flag::FIRST, start, "50M", 50); r.mate_tid = mate_tid; r.mate_start = 5000; r };
    // three reads at 100 with mate on contig 3, one with mate on contig 5: the majority mate-contig group keeps its
    // first read; a group that is not a majority is skipped by 0, i.e. removed entirely
    let mut reads = vec![far("a", 3, 100), far("b", 3, 100), far("c", 5, 100), far("d", 3, 100), read("near", flag::PAIRED | flag::FIRST, 100, "50M", 50), far("e", 3, 101)];
    remove_unmarked_duplicates(&mut reads);
    assert_eq!(reads.iter().map(|r| r.name.as_str()).collect::<Vec<_>>(), vec!["a", "near", "e"]);
    // two mate contigs with one read each: neither is a majority (1 > 2 / 2 is false), so Java removes both
    let mut reads = vec![far("a", 3, 100), far("b", 5, 100)];
    remove_unmarked_duplicates(&mut reads);
    assert_eq!(reads.len(), 0);
    // huge fragment on the same contig counts as well
    let huge = |name: &str| { let mut r = read(name, flag::PAIRED | flag::FIRST, 100, "50M", 50); r.tlen = 2_000_000; r };
    let mut reads = vec![huge("a"), huge("b")];
    remove_unmarked_duplicates(&mut reads);
    assert_eq!(reads.iter().map(|r| r.name.as_str()).collect::<Vec<_>>(), vec!["a"]);
}

#[test]
fn overlapping_pair_quals_are_capped() {
    // FragmentUtils.adjustQualsOfOverlappingPairedFragments with halfOfPcrSnvQual = halfOfPcrIndelQual = 20
    let mut r1 = read("p", flag::PAIRED | flag::FIRST | flag::MATE_REVERSE, 100, "10M", 10);
    r1.mate_start = 105;
    r1.quals = vec![30; 10];
    let mut r2 = read("p", flag::PAIRED | flag::SECOND | flag::REVERSE, 105, "10M", 10);
    r2.mate_start = 100;
    r2.quals = vec![15, 35, 35, 35, 35, 35, 35, 35, 35, 35];
    r2.bases[2] = b'C'; // disagreement at reference position 107: left untouched
    let mut reads = vec![r1, r2];
    clean_overlapping_read_pairs(&mut reads, 40, 40);
    assert_eq!(reads[0].quals, vec![30, 30, 30, 30, 30, 20, 20, 30, 20, 20]);
    assert_eq!(reads[1].quals, vec![15, 20, 35, 20, 20, 35, 35, 35, 35, 35]);
    // BI/BD are materialised (default 45) and capped over the overlap
    assert_eq!(reads[0].base_ins_quals.as_deref(), Some(&[45, 45, 45, 45, 45, 20, 20, 20, 20, 20][..]));
    assert_eq!(reads[1].base_del_quals.as_deref(), Some(&[20, 20, 20, 20, 20, 45, 45, 45, 45, 45][..]));
    // idempotent
    let before = reads.clone();
    clean_overlapping_read_pairs(&mut reads, 40, 40);
    assert!(read_equals(&before[0], &reads[0]) && read_equals(&before[1], &reads[1]));
}
