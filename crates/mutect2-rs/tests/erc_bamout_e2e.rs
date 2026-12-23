//! End-to-end checks of `-ERC GVCF|BP_RESOLUTION` and `--bam-output` against the output of the real
//! GATK 4.6.1.0 Mutect2 on a small self-contained data set (see `tests/data/mini/README.txt`).

use rust_htslib::bam::{self, record::Aux, Read};
use std::path::{Path, PathBuf};
use std::process::Command;

fn data(name: &str) -> PathBuf { Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/mini").join(name) }

fn out_dir(test: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("erc_bamout_{test}"));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// Runs the binary; returns (success, stderr).
fn run(args: &[&str], out_vcf: &Path, threads: usize) -> (bool, String) {
    let o = Command::new(env!("CARGO_BIN_EXE_mutect2-rs"))
        .arg("-R").arg(data("ref.fasta")).arg("-O").arg(out_vcf).arg("--threads").arg(threads.to_string()).arg("--quiet")
        .args(args).output().unwrap();
    (o.status.success(), String::from_utf8_lossy(&o.stderr).into_owned())
}

fn lines(path: &Path, keep: impl Fn(&str) -> bool) -> Vec<String> {
    std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display())).lines().filter(|l| keep(l)).map(String::from).collect()
}

/// Records must be byte-identical; of the header everything except the command line and the `##contig`
/// lines (GATK copies `assembly=`/`M5` attributes of the sequence dictionary this port does not carry).
fn assert_same_vcf(ours: &Path, gatk: &str) {
    let rec = |l: &str| !l.starts_with('#');
    let (a, b) = (lines(ours, rec), lines(&data(gatk), rec));
    assert_eq!(a.len(), b.len(), "{gatk}: number of records");
    for (i, (x, y)) in a.iter().zip(&b).enumerate() { assert_eq!(x, y, "{gatk}: record {i}"); }
    let head = |l: &str| l.starts_with('#') && !l.contains("CommandLine") && !l.starts_with("##contig");
    assert_eq!(lines(ours, head), lines(&data(gatk), head), "{gatk}: header");
    let stats = PathBuf::from(format!("{}.stats", ours.display()));
    assert_eq!(std::fs::read(stats).unwrap(), std::fs::read(data(&format!("{gatk}.stats"))).unwrap(), "{gatk}: stats");
}

fn aux_text(a: &Aux) -> String {
    match a {
        Aux::Char(c) => format!("A:{}", *c as char),
        Aux::I8(v) => format!("i:{v}"), Aux::U8(v) => format!("i:{v}"), Aux::I16(v) => format!("i:{v}"),
        Aux::U16(v) => format!("i:{v}"), Aux::I32(v) => format!("i:{v}"), Aux::U32(v) => format!("i:{v}"),
        Aux::Float(v) => format!("f:{v}"), Aux::Double(v) => format!("d:{v}"),
        Aux::String(s) => format!("Z:{s}"), Aux::HexByteArray(s) => format!("H:{s}"),
        other => format!("B:{other:?}"),
    }
}

/// Header text and every record decoded to text: all fields plus all tags, in file order.
fn dump(path: &Path) -> (String, Vec<String>) {
    let mut r = bam::Reader::from_path(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let header = String::from_utf8_lossy(r.header().as_bytes()).into_owned();
    let mut out = Vec::new();
    for rec in r.records() {
        let rec = rec.unwrap();
        let mut s = format!("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            String::from_utf8_lossy(rec.qname()), rec.flags(), rec.tid(), rec.pos(), rec.mapq(), rec.cigar(), rec.mtid(), rec.mpos(), rec.insert_size(),
            String::from_utf8_lossy(&rec.seq().as_bytes()), rec.qual().iter().map(|q| (q + 33) as char).collect::<String>());
        for item in rec.aux_iter() {
            let (tag, value) = item.unwrap();
            s.push_str(&format!("\t{}:{}", String::from_utf8_lossy(tag), aux_text(&value)));
        }
        out.push(s);
    }
    (header, out)
}

fn assert_same_bam(ours: &Path, gatk: &str) -> usize {
    let (ha, a) = dump(ours);
    let (hb, b) = dump(&data(gatk));
    assert_eq!(ha, hb, "{gatk}: header");
    assert_eq!(a.len(), b.len(), "{gatk}: number of records");
    for (i, (x, y)) in a.iter().zip(&b).enumerate() { assert_eq!(x, y, "{gatk}: record {i}"); }
    a.len()
}

#[test]
fn gvcf_with_all_haplotypes_bamout() {
    let d = out_dir("gvcf");
    let mut first: Option<(Vec<u8>, Vec<u8>, Vec<u8>)> = None;
    for threads in [1, 4] {
        let (vcf, bamout) = (d.join(format!("t{threads}.vcf")), d.join(format!("t{threads}.bam")));
        let (ok, err) = run(&["-I", data("tumor.bam").to_str().unwrap(), "-ERC", "GVCF", "--bam-output", bamout.to_str().unwrap(),
            "--bam-writer-type", "ALL_POSSIBLE_HAPLOTYPES"], &vcf, threads);
        assert!(ok, "{err}");
        assert_same_vcf(&vcf, "gatk.gvcf.vcf");
        let n = assert_same_bam(&bamout, "gatk.gvcf.bamout.bam");
        assert!(n > 100, "{n}");
        // index next to the BAM (`x.bai`), usable for a region query
        let bai = d.join(format!("t{threads}.bai"));
        let mut indexed = bam::IndexedReader::from_path_and_index(&bamout, &bai).unwrap();
        indexed.fetch(("20", 3000, 3200)).unwrap();
        assert!(indexed.records().count() > 10);
        // nothing depends on the number of threads
        let bytes = (std::fs::read(&vcf).unwrap(), std::fs::read(&bamout).unwrap(), std::fs::read(&bai).unwrap());
        let strip = |v: &[u8]| String::from_utf8_lossy(v).lines().filter(|l| !l.contains("CommandLine")).collect::<Vec<_>>().join("\n");
        match &first {
            None => first = Some(bytes),
            Some(f) => { assert_eq!(strip(&f.0), strip(&bytes.0)); assert!(f.1 == bytes.1 && f.2 == bytes.2, "BAM output depends on --threads"); }
        }
    }
}

#[test]
fn bp_resolution() {
    let d = out_dir("bp");
    let vcf = d.join("bp.vcf");
    let (ok, err) = run(&["-I", data("tumor.bam").to_str().unwrap(), "--emit-ref-confidence", "BP_RESOLUTION", "-L", "20:2000-5000"], &vcf, 2);
    assert!(ok, "{err}");
    assert_same_vcf(&vcf, "gatk.bp.vcf");
}

#[test]
fn tumor_normal_bamout() {
    let d = out_dir("tn");
    let (vcf, bamout) = (d.join("tn.vcf"), d.join("tn.bam"));
    let (ok, err) = run(&["-I", data("tumor.bam").to_str().unwrap(), "-I", data("normal.bam").to_str().unwrap(),
        "-normal", "synthetic.challenge.set1.normal", "-bamout", bamout.to_str().unwrap()], &vcf, 2);
    assert!(ok, "{err}");
    assert_same_vcf(&vcf, "gatk.tn.vcf");
    assert!(assert_same_bam(&bamout, "gatk.tn.bamout.bam") > 20);
    assert!(d.join("tn.bai").exists());
    // the default path (no --bam-output) writes the same VCF
    let plain = d.join("plain.vcf");
    let (ok, err) = run(&["-I", data("tumor.bam").to_str().unwrap(), "-I", data("normal.bam").to_str().unwrap(), "-normal", "synthetic.challenge.set1.normal"], &plain, 2);
    assert!(ok, "{err}");
    assert_same_vcf(&plain, "gatk.tn.vcf");
}

#[test]
fn reference_confidence_needs_a_single_sample() {
    let d = out_dir("err");
    let (ok, err) = run(&["-I", data("tumor.bam").to_str().unwrap(), "-I", data("normal.bam").to_str().unwrap(),
        "-normal", "synthetic.challenge.set1.normal", "-ERC", "GVCF"], &d.join("x.vcf"), 1);
    assert!(!ok);
    assert!(err.contains("readLikelihoods must contain exactly one sample but it contained 2"), "{err}");
}
