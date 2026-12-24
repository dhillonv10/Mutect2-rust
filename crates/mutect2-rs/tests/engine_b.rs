//! End-to-end checks of the engine features ported last (flow-based likelihoods and `--flow-mode`, DRAGstr
//! PairHMM scores, the Mutect3 dataset, the Dirichlet / pseudo-count arguments of `AllelePseudoDepth`,
//! `CycleSkipStatus`, the pileup-detection bad-read heuristics) against the output of the real GATK 4.6.1.0
//! Mutect2. The expected files are in `tests/data/engb` (commands: `gen.sh.txt` there); the Illumina runs use the
//! 8 kb fixture of `tests/data/graph`, the flow runs an Ultima fixture made from GATK's own test resources.

use rust_htslib::bam::{self, Read};
use std::path::{Path, PathBuf};
use std::process::Command;

fn data(name: &str) -> PathBuf { Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/engb").join(name) }
fn graph(name: &str) -> PathBuf { Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/graph").join(name) }

fn out_dir(test: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("engb_{test}"));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

#[derive(Clone, Copy)]
enum Fixture { Illumina, Flow, FlowTi, FlowKr }

fn run(fixture: Fixture, args: &[&str], out_vcf: &Path, threads: usize) -> (bool, String) {
    let (reference, reads) = match fixture { Fixture::Illumina => (graph("ref.fasta"), graph("wgs.bam")), Fixture::Flow => (data("flow_ref.fasta"), data("flow.bam")),
        Fixture::FlowTi => (data("flow_ref.fasta"), data("flow_ti.bam")), Fixture::FlowKr => (data("flow_ref.fasta"), data("flow_kr.bam")) };
    let o = Command::new(env!("CARGO_BIN_EXE_mutect2-rs"))
        .arg("-R").arg(reference).arg("-I").arg(reads).arg("-O").arg(out_vcf).arg("--threads").arg(threads.to_string()).arg("--quiet")
        .args(args).output().unwrap();
    (o.status.success(), String::from_utf8_lossy(&o.stderr).into_owned())
}

fn records(path: &Path) -> Vec<String> {
    std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display())).lines().filter(|l| !l.starts_with('#')).map(String::from).collect()
}

/// Records and the stats file must be byte-identical to GATK's.
fn assert_same_calls(ours: &Path, name: &str) -> usize {
    let (a, b) = (records(ours), records(&data(&format!("gatk.{name}.vcf"))));
    assert_eq!(a.len(), b.len(), "{name}: number of records");
    for (i, (x, y)) in a.iter().zip(&b).enumerate() { assert_eq!(x, y, "{name}: record {i}"); }
    let stats = PathBuf::from(format!("{}.stats", ours.display()));
    assert_eq!(std::fs::read(stats).unwrap(), std::fs::read(data(&format!("gatk.{name}.vcf.stats"))).unwrap(), "{name}: stats");
    a.len()
}

/// Runs with 1 and 4 threads and compares both with GATK; returns the records.
fn check(fixture: Fixture, name: &str, args: &[&str]) -> Vec<String> {
    let d = out_dir(name);
    for threads in [1, 4] {
        let vcf = d.join(format!("t{threads}.vcf"));
        let (ok, err) = run(fixture, args, &vcf, threads);
        assert!(ok, "{name}: {err}");
        assert!(assert_same_calls(&vcf, name) > 5, "{name}");
    }
    records(&d.join("t1.vcf"))
}

fn base() -> Vec<String> { records(&graph("gatk.base.vcf")) }

/// The Mutect3 dataset and its two tables, byte for byte.
fn assert_same_dataset(ours: &Path, expected: &str) {
    for f in ["ds.txt", "contigs.table", "read-groups.table"] {
        let (a, b) = (std::fs::read_to_string(ours.join(f)).unwrap(), std::fs::read_to_string(data(expected).join(f)).unwrap());
        assert_eq!(a.lines().count(), b.lines().count(), "{expected}/{f}: number of lines");
        for (i, (x, y)) in a.lines().zip(b.lines()).enumerate() { assert_eq!(x, y, "{expected}/{f}: line {}", i + 1); }
        assert!(a == b, "{expected}/{f}");
    }
}

fn dump(path: &Path) -> Vec<String> {
    let mut r = bam::Reader::from_path(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut out = Vec::new();
    for rec in r.records() {
        let rec = rec.unwrap();
        let mut s = format!("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            String::from_utf8_lossy(rec.qname()), rec.flags(), rec.tid(), rec.pos(), rec.mapq(), rec.cigar(), rec.mtid(), rec.mpos(), rec.insert_size(),
            String::from_utf8_lossy(&rec.seq().as_bytes()), rec.qual().iter().map(|q| (q + 33) as char).collect::<String>());
        for item in rec.aux_iter() {
            let (tag, value) = item.unwrap();
            s.push_str(&format!("\t{}:{:?}", String::from_utf8_lossy(tag), value));
        }
        out.push(s);
    }
    out
}

#[test]
fn allele_pseudo_depth_arguments_and_cycle_skip_status() {
    let r = check(Fixture::Illumina, "apd", &["-A", "AllelePseudoDepth", "--dirichlet-prior-pseudo-count", "3", "--dirichlet-keep-prior-in-count", "true",
        "--pseudo-count-weight-decay-rate", "0.5", "-A", "CycleSkipStatus", "--flow-order-for-annotations", "TGCA"]);
    assert!(r.iter().any(|l| l.contains("X_CSS=")) && r.iter().all(|l| l.contains(":DD:")));
}

#[test]
fn dragstr_pair_hmm_scores() {
    let params = data("dragstr-params.txt");
    let r = check(Fixture::Illumina, "dragstr", &["--dragstr-params-path", params.to_str().unwrap(), "--dragstr-het-hom-ratio", "3"]);
    assert_ne!(r, base());
    // without the scores the parameters change nothing
    let vcf = out_dir("dragstr_off").join("a.vcf");
    let (ok, err) = run(Fixture::Illumina, &["--dragstr-params-path", params.to_str().unwrap(), "--dont-use-dragstr-pair-hmm-scores"], &vcf, 2);
    assert!(ok, "{err}");
    assert_eq!(records(&vcf), base());
}

#[test]
fn pileup_detection_bad_reads_and_activity_threshold() {
    const PD: [&str; 4] = ["--pileup-detection", "--pileup-detection-enable-indel-pileup-calling", "--pileup-detection-snp-alt-threshold", "0.05"];
    // the NM tags of the reads decide which pileup events survive
    let bad = check(Fixture::Illumina, "pdbad", &[&PD[..], &["--pileup-detection-bad-read-tolerance", "0.5", "--pileup-detection-edit-distance-read-badness-threshold", "0.03"]].concat());
    assert_ne!(bad, base());
    let vcf = out_dir("pd_plain").join("a.vcf");
    let (ok, err) = run(Fixture::Illumina, &PD, &vcf, 2);
    assert!(ok, "{err}");
    assert_ne!(records(&vcf), bad);
    assert_ne!(records(&vcf), base());
    // Mutect2 never sets the activity score the threshold is compared with: above 0 no pileup event is found
    assert_eq!(check(Fixture::Illumina, "pdthr", &[&PD[..], &["--pileup-detection-active-region-phred-threshold", "2"]].concat()), base());
}

/// `--kmer-size 0`: GATK skips the size (the reference "has a repeated kmer" of length 0) and goes on with the
/// other sizes or the +10 expansions; with `--allow-non-unique-kmers-in-ref` it throws.
#[test]
fn kmer_size_zero() {
    let k0 = check(Fixture::Illumina, "k0", &["--kmer-size", "0"]);
    assert_ne!(k0, base());
    let k0_25 = check(Fixture::Illumina, "k0_25", &["--kmer-size", "0", "--kmer-size", "25"]);
    assert_ne!(k0_25, base());
    assert_ne!(k0_25, k0);
    let vcf = out_dir("k0_allow").join("a.vcf");
    let (ok, err) = run(Fixture::Illumina, &["--kmer-size", "0", "--allow-non-unique-kmers-in-ref"], &vcf, 1);
    assert!(!ok && err.contains("kmerSize must be > 0 but got 0"), "{err}");
}

/// `--pair-hmm-implementation`: the log10-space implementations run and, on this fixture, call as the default
/// does (GATK: the same 52 records for ORIGINAL and EXACT); `tests/log10_pairhmm.rs` checks their values.
#[test]
fn pair_hmm_implementations() {
    for imp in ["ORIGINAL", "EXACT", "LOGLESS_CACHING", "AVX_LOGLESS_CACHING", "FASTEST_AVAILABLE"] {
        let vcf = out_dir(&format!("hmm_{imp}")).join("a.vcf");
        let (ok, err) = run(Fixture::Illumina, &["--pair-hmm-implementation", imp], &vcf, 2);
        assert!(ok, "{imp}: {err}");
        assert_eq!(records(&vcf), base(), "{imp}");
    }
    let vcf = out_dir("hmm_bad").join("a.vcf");
    let (ok, _) = run(Fixture::Illumina, &["--pair-hmm-implementation", "NOPE"], &vcf, 1);
    assert!(!ok);
}

#[test]
fn allele_filtering_and_haplotype_collapsing_on_illumina_reads() {
    let r = check(Fixture::Illumina, "fa", &["--flow-filter-alleles", "--flow-assembly-collapse-hmer-size", "5", "--flow-assembly-collapse-partial-mode"]);
    assert_ne!(r, base());
}

#[test]
fn mutect3_dataset() {
    const BIG: [&str; 4] = ["--mutect3-ref-downsample", "100000", "--mutect3-alt-downsample", "100000"];
    for (name, extra) in [("m3", &[][..]), ("m3train", &["--mutect3-training-mode", "--mutect3-non-artifact-ratio", "2"])] {
        let d = out_dir(name);
        for threads in [1, 4] {
            let dir = d.join(format!("t{threads}"));
            std::fs::create_dir_all(&dir).unwrap();
            let (vcf, ds) = (dir.join("out.vcf"), dir.join("ds.txt"));
            let (ok, err) = run(Fixture::Illumina, &[&["--mutect3-dataset", ds.to_str().unwrap()][..], &BIG, extra].concat(), &vcf, threads);
            assert!(ok, "{name}: {err}");
            assert_same_calls(&vcf, name);
            assert_same_dataset(&dir, name);
        }
    }
    // with the default limits GATK picks the reads at random; here the choice only depends on the site
    let d = out_dir("m3_downsampled");
    let mut datasets = Vec::new();
    for threads in [1, 4] {
        let dir = d.join(format!("t{threads}"));
        std::fs::create_dir_all(&dir).unwrap();
        let (ok, err) = run(Fixture::Illumina, &["--mutect3-dataset", dir.join("ds.txt").to_str().unwrap()], &dir.join("out.vcf"), threads);
        assert!(ok, "{err}");
        datasets.push(std::fs::read_to_string(dir.join("ds.txt")).unwrap());
    }
    assert_eq!(datasets[0], datasets[1]);
    let full = std::fs::read_to_string(data("m3").join("ds.txt")).unwrap();
    let all_reads: std::collections::HashSet<&str> = full.lines().collect();
    assert!(datasets[0].lines().count() < full.lines().count());
    assert!(datasets[0].lines().all(|l| all_reads.contains(l) || l.split(' ').count() == 4), "a downsampled dataset only has reads of the full one");
    // every datum keeps at most 10 ref and 20 alt reads
    let lines: Vec<&str> = datasets[0].lines().collect();
    let (mut i, mut data) = (0, 0);
    while i < lines.len() {
        let n: Vec<usize> = lines[i + 4].split(' ').map(|x| x.parse().unwrap()).collect();
        assert!(n[0] <= 10 && n[1] <= 20 && n[2] == 0 && n[3] == 0, "{}", lines[i + 4]);
        i += 8 + n[0] + n[1];
        data += 1;
    }
    assert_eq!(data, full.lines().filter(|&l| l == "UNLABELED").count());
    // GATK: "No dataset file specified for Mutect3 training data mode."
    let (ok, err) = run(Fixture::Illumina, &["--mutect3-training-mode"], &d.join("x.vcf"), 1);
    assert!(!ok && err.contains("No dataset file specified"), "{err}");
}

#[test]
fn flow_based_likelihood_engines() {
    let pair_hmm = check(Fixture::Flow, "flow_pairhmm", &[]);
    let fb = check(Fixture::Flow, "flow_fb", &["--likelihood-calculation-engine", "FlowBased", "--flow-use-t0-tag"]);
    let hmm = check(Fixture::Flow, "flow_hmm", &["--likelihood-calculation-engine", "FlowBasedHMM", "--keep-boundary-flows"]);
    assert!(pair_hmm != fb && fb != hmm && pair_hmm != hmm);
}

/// The vestigial flow matrix formats (`FlowBasedRead.readVestigialFlowMatrixFromTI / FromKR`). GATK's test resources
/// have no such reads, so `flow_ti.bam` and `flow_kr.bam` are `flow.bam` rewritten by
/// `make_vestigial_flow_bams.py` (`tp` replaced by `ti`, or by the sparse `kr` / `kh` / `kf` / `kd` arrays in
/// synthesis direction); the expected calls are GATK's on those files.
#[test]
fn vestigial_flow_matrix_formats() {
    let tp = records(&data("gatk.flow_fb.vcf"));
    let ti = check(Fixture::FlowTi, "flow_ti_fb", &["--likelihood-calculation-engine", "FlowBased"]);
    let kr = check(Fixture::FlowKr, "flow_kr_fb", &["--likelihood-calculation-engine", "FlowBased"]);
    check(Fixture::FlowTi, "flow_ti_hmm", &["--likelihood-calculation-engine", "FlowBasedHMM"]);
    check(Fixture::FlowKr, "flow_kr_hmm", &["--likelihood-calculation-engine", "FlowBasedHMM"]);
    // the three formats carry different probabilities
    assert!(ti != tp && kr != tp && ti != kr);
}

#[test]
fn flow_mode_advanced_with_bamout_and_ultima_dataset() {
    let d = out_dir("flow_adv");
    for threads in [1, 4] {
        let dir = d.join(format!("t{threads}"));
        std::fs::create_dir_all(&dir).unwrap();
        let (vcf, bamout, ds) = (dir.join("out.vcf"), dir.join("bamout.bam"), dir.join("ds.txt"));
        let (ok, err) = run(Fixture::Flow, &["--flow-mode", "ADVANCED", "--bam-output", bamout.to_str().unwrap(), "--mutect3-dataset", ds.to_str().unwrap(), "--mutect3-dataset-mode", "ULTIMA",
            "--mutect3-ref-downsample", "100000", "--mutect3-alt-downsample", "100000"], &vcf, threads);
        assert!(ok, "{err}");
        assert!(assert_same_calls(&vcf, "flow_adv") > 20);
        // the si and rq tags of the reads are in the dataset
        assert_same_dataset(&dir, "m3ultima");
        let (a, b) = (dump(&bamout), dump(&data("gatk.flow_adv.bamout.bam")));
        assert_eq!(a.len(), b.len(), "bamout records");
        for (i, (x, y)) in a.iter().zip(&b).enumerate() { assert_eq!(x, y, "bamout record {i}"); }
    }
    // an explicit argument wins over the value the mode would set
    let vcf = d.join("override.vcf");
    let (ok, err) = run(Fixture::Flow, &["--flow-mode", "STANDARD", "--likelihood-calculation-engine", "PairHMM", "--flow-filter-alleles", "false", "--min-base-quality-score", "10"], &vcf, 2);
    assert!(ok, "{err}");
    assert_ne!(records(&vcf), records(&data("gatk.flow_adv.vcf")));
}
