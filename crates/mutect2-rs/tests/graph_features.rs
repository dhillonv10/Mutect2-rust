//! End-to-end checks of the advanced assembly / likelihood arguments (`--linked-de-bruijn-graph`,
//! `--pileup-detection`, legacy trimming, read error correction, dynamic read disqualification, the debug
//! outputs, ...) against the output of the real GATK 4.6.1.0 Mutect2 on an 8 kb fixture
//! (`tests/data/graph`: 20:10000001-10008000 of the public NA12878 WGS BAM, shifted to position 1; the GATK
//! commands are in `gen.sh.txt`).

use rust_htslib::bam::{self, Read};
use std::path::{Path, PathBuf};
use std::process::Command;

fn data(name: &str) -> PathBuf { Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/graph").join(name) }

fn out_dir(test: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("graph_{test}"));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn run(args: &[&str], out_vcf: &Path, threads: usize) -> (bool, String) {
    let o = Command::new(env!("CARGO_BIN_EXE_mutect2-rs"))
        .arg("-R").arg(data("ref.fasta")).arg("-I").arg(data("wgs.bam")).arg("-O").arg(out_vcf).arg("--threads").arg(threads.to_string()).arg("--quiet")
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
fn check(name: &str, args: &[&str]) -> Vec<String> {
    let d = out_dir(name);
    for threads in [1, 4] {
        let vcf = d.join(format!("t{threads}.vcf"));
        let (ok, err) = run(args, &vcf, threads);
        assert!(ok, "{name}: {err}");
        assert!(assert_same_calls(&vcf, name) > 5, "{name}");
    }
    records(&d.join("t1.vcf"))
}

fn base() -> Vec<String> { records(&data("gatk.base.vcf")) }

#[test]
fn default_arguments() {
    assert_eq!(check("base", &[]), base());
}

#[test]
fn linked_de_bruijn_graph() {
    // (the fixture is one where the junction tree assembler makes different calls)
    assert_ne!(check("ldbg", &["--linked-de-bruijn-graph"]), base());
}

#[test]
fn pileup_detection() {
    assert_ne!(check("pd", &["--pileup-detection"]), base());
}

#[test]
fn pileup_detection_with_indels_and_bamout() {
    let d = out_dir("pdi");
    for threads in [1, 3] {
        let (vcf, bamout) = (d.join(format!("t{threads}.vcf")), d.join(format!("t{threads}.bam")));
        let (ok, err) = run(&["--pileup-detection", "--pileup-detection-enable-indel-pileup-calling", "--pileup-detection-snp-alt-threshold", "0.05",
            "--pileup-detection-absolute-alt-depth", "1", "--bam-output", bamout.to_str().unwrap(), "-L", "20:1500-6000"], &vcf, threads);
        assert!(ok, "{err}");
        assert!(assert_same_calls(&vcf, "pdi") > 5);
        // the bamout, including the MZ tag GATK leaves on every read it saw in a pileup of the intervals
        let (a, b) = (dump(&bamout), dump(&data("gatk.pdi.bamout.bam")));
        assert_eq!(a.len(), b.len());
        for (i, (x, y)) in a.iter().zip(&b).enumerate() { assert_eq!(x, y, "bamout record {i}"); }
        assert!(a.iter().filter(|r| r.contains("\tMZ:")).count() > 1000);
    }
    // an interval that starts 5 bases before a SNV: the reads that end before the interval are in no pileup of the
    // traversal and stay without MZ
    let (vcf, bamout) = (d.join("edge.vcf"), d.join("edge.bam"));
    let (ok, err) = run(&["--pileup-detection", "-L", "20:1014-1319", "--bam-output", bamout.to_str().unwrap()], &vcf, 2);
    assert!(ok, "{err}");
    assert_same_calls(&vcf, "edge");
    let (a, b) = (dump(&bamout), dump(&data("gatk.edge.bamout.bam")));
    assert_eq!(a, b);
    assert_eq!(a.iter().filter(|r| !r.contains("\tMZ:") && !r.starts_with("HC_")).count(), 2);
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
fn legacy_trimming_and_paddings() {
    assert_ne!(check("trim", &["--enable-legacy-assembly-region-trimming", "--max-extension-into-assembly-region-padding-legacy", "10"]), base());
    assert_ne!(check("pad", &["--padding-around-indels", "20", "--padding-around-snps", "3", "--padding-around-strs", "25"]), base());
}

#[test]
fn read_error_correction_and_soft_clips() {
    assert_ne!(check("ec", &["--error-correction-log-odds", "3.0", "--soft-clip-low-quality-ends", "--override-fragment-softclip-check"]), base());
    check("ecr", &["--error-correct-reads", "--enable-legacy-graph-cycle-detection", "--num-matching-bases-in-dangling-end-to-recover", "3"]);
}

#[test]
fn dynamic_read_disqualification_and_double_precision() {
    assert_ne!(check("dyn", &["--enable-dynamic-read-disqualification-for-genotyping", "--dynamic-read-disqualification-threshold", "0.3", "--native-pair-hmm-use-double-precision"]), base());
}

/// The statements of a dot file without the vertex ids: (edges with label and style, reference edges, vertices).
fn dot_structure(text: &str) -> (Vec<String>, Vec<String>, Vec<String>) {
    let seq = |name: &str| name.split("_seq_").nth(1).unwrap_or_else(|| panic!("vertex name {name}")).to_string();
    let (mut edges, mut red, mut vertices) = (Vec::new(), Vec::new(), Vec::new());
    for st in text.split('\t').skip(1) {
        let st = st.trim_end_matches(['\n', '}']).trim_end();
        if let Some((src, rest)) = st.split_once(" -> ") {
            let (dst, attrs) = rest.split_once(' ').unwrap();
            if attrs.trim() == "[color=red];" { red.push(format!("{} {}", seq(src), seq(dst))); continue; }
            let label: String = attrs.split("label=\"").nth(1).unwrap().chars().take_while(|c| c.is_ascii_digit()).collect();
            edges.push(format!("{} {} {} {}", seq(src), seq(dst), label, attrs.contains("style=dotted")));
        } else {
            let (name, attrs) = st.split_once(' ').unwrap();
            let label = attrs.split('"').nth(1).unwrap();
            let (bases, info) = (label.split(' ').next().unwrap(), label.rsplit(' ').next().unwrap());
            vertices.push(format!("{} {} {}", seq(name), bases, info));
        }
    }
    edges.sort(); red.sort(); vertices.sort();
    (edges, red, vertices)
}

#[test]
fn debug_outputs() {
    let d = out_dir("side");
    let mut dots = Vec::new();
    for threads in [1, 4] {
        let p = |n: &str| d.join(format!("t{threads}.{n}"));
        let (ok, err) = run(&["-L", "20:1-1500", "--pair-hmm-results-file", p("hmm").to_str().unwrap(), "--debug-assembly-variants-out", p("events.vcf").to_str().unwrap(),
            "--graph-output", p("dot").to_str().unwrap(), "--debug-assembly", "--haplotype-debug-histogram-output", p("hist").to_str().unwrap()], &p("vcf"), threads);
        assert!(ok, "{err}");
        assert_same_calls(&p("vcf"), "side");
        // every PairHMM input and result, in region order
        assert!(std::fs::read(p("hmm")).unwrap() == std::fs::read(data("gatk.side.hmm")).unwrap(), "pair HMM results differ");
        assert_eq!(std::fs::read_to_string(p("events.vcf")).unwrap(), std::fs::read_to_string(data("gatk.side.events.vcf")).unwrap());
        // GATK's Mutect2 never writes the histogram
        assert!(!p("hist").exists());
        // the graphs of the last region: same vertices and edges (GATK's vertex ids are JVM identity hashes)
        let ours = std::fs::read_to_string(p("dot")).unwrap();
        let (a, b) = (dot_structure(&ours), dot_structure(&std::fs::read_to_string(data("gatk.side.dot")).unwrap()));
        assert!(a.0.len() > 3 && a.2.len() > 3);
        assert_eq!(a, b);
        dots.push(ours);
    }
    assert_eq!(dots[0], dots[1]);
}

#[test]
fn argument_validation() {
    let d = out_dir("args");
    let (ok, err) = run(&["--linked-de-bruijn-graph", "--disable-artificial-haplotype-recovery"], &d.join("a.vcf"), 1);
    assert!(!ok && err.contains("requires '--linked-de-bruijn-graph' to be set"), "{err}");
    let (ok, err) = run(&["--pileup-detection", "--pileup-detection-bad-read-tolerance", "1.2"], &d.join("b.vcf"), 1);
    assert!(!ok && err.contains("between 0 and 1"), "{err}");
    let (ok, err) = run(&["--flow-mode", "FAST"], &d.join("c.vcf"), 1);
    assert!(!ok && err.contains("bad value"), "{err}");
    // accepted without effect, as in GATK's Mutect2
    let vcf = d.join("d.vcf");
    let (ok, err) = run(&["--use-pdhmm", "--reference-model-deletion-quality", "10", "--alm-path", "x", "--trim-to-haplotype", "false", "--exact-matching",
        "--capture-assembly-failure-bam", "--kmer-length-for-read-error-correction", "20", "--min-observations-for-kmer-to-be-solid", "3", "-debug"], &vcf, 2);
    assert!(ok, "{err}");
    assert_eq!(records(&vcf), base());
}
