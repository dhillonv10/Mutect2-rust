//! `Funcotator` against outputs of GATK 4.6.1.0.
//!
//! Fixture: `tests/data/funcotator`: the PIK3CA region of GRCh37 chr3 moved to the start of a 105 kb contig, with
//! a GENCODE, a VCF, two simple XSV and a locatable XSV data source made from GATK's Funcotator test data, a
//! COSMIC SQLite database made with Python's `sqlite3`, and
//! the files GATK wrote for `in.vcf` (`expected_*`, run with `--add-output-vcf-command-line false`). Every
//! comparison is byte for byte (the MAF files with the date of their header masked as `D`).

use std::path::{Path, PathBuf};
use std::process::Command;

fn fx(name: &str) -> String {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/funcotator").join(name).to_string_lossy().to_string()
}

fn scratch(test: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("mutect2-rs-funcotator-{}-{test}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn funcotate(out: &str, extra: &[&str]) -> std::process::Output {
    funcotate_input("in.vcf", out, extra)
}

fn funcotate_input(input: &str, out: &str, extra: &[&str]) -> std::process::Output {
    let (reference, input, ds) = (fx("ref.fasta"), fx(input), fx("ds"));
    let mut args = vec!["Funcotator", "-R", &reference, "-V", &input, "-O", out, "--data-sources-path", &ds, "--ref-version", "hg19", "--add-output-vcf-command-line", "false"];
    args.extend_from_slice(extra);
    Command::new(env!("CARGO_BIN_EXE_mutect2-rs")).args(&args).output().expect("cannot run mutect2-rs")
}

fn same(test: &str, expected: &str, extra: &[&str]) {
    let d = scratch(test);
    let out = d.join(expected).to_string_lossy().to_string();
    let run = funcotate(&out, extra);
    assert!(run.status.success(), "Funcotator {extra:?} failed: {}", String::from_utf8_lossy(&run.stderr));
    let (mut got, want) = (std::fs::read(&out).unwrap(), std::fs::read(fx(expected)).unwrap());
    if expected.ends_with(".maf") {
        // the one line with the time of the run: "##  Funcotator 4.6.1.0 | Date <yyyymmddThhmmss> | ..."
        let text = String::from_utf8(got).unwrap();
        let at = text.find("| Date ").expect("no date line") + 7;
        let end = at + text[at..].find(" |").unwrap();
        assert_eq!(end - at, 15, "date of the MAF header");
        got = format!("{}D{}", &text[..at], &text[end..]).into_bytes();
    }
    if got != want {
        let (g, w) = (String::from_utf8_lossy(&got), String::from_utf8_lossy(&want));
        let line = g.lines().zip(w.lines()).position(|(a, b)| a != b).unwrap_or(0);
        panic!("{expected} differs from GATK's at line {}:\n got: {}\nwant: {}", line + 1, g.lines().nth(line).unwrap_or(""), w.lines().nth(line).unwrap_or(""));
    }
    let _ = std::fs::remove_dir_all(&d);
}

const ALL: [&str; 21] = [
    "--transcript-selection-mode",
    "ALL",
    "--annotation-default",
    "Center:broad",
    "--annotation-default",
    "Genes_note:zzz",
    "--annotation-override",
    "Regions_Bond:Craig",
    "--annotation-override",
    "other:1",
    "--exclude-field",
    "Gencode_19_gcContent",
    "--remove-filtered-variants",
    "--five-prime-flank-size",
    "3000",
    "--three-prime-flank-size",
    "2000",
    "--output-file-format",
    "VCF",
    "--splice-site-window-size",
    "2",
];

#[test]
fn vcf_canonical() {
    same("canonical", "expected_canonical.vcf", &["--output-file-format", "VCF"]);
}

#[test]
fn vcf_all_transcripts_with_manual_annotations() {
    same("all", "expected_all.vcf", &ALL);
}

/// An annotated VCF that is annotated again with other fields keeps the old `##Funcotator Version` and
/// `##INFO=<ID=FUNCOTATION` header lines next to the new ones (htsjdk keeps header lines that are not equal).
#[test]
fn reannotated_vcf_keeps_the_old_header_lines() {
    let d = scratch("reannotated");
    let out = d.join("out.vcf").to_string_lossy().to_string();
    let args = ["--output-file-format", "VCF", "--reannotate-vcf", "--transcript-selection-mode", "ALL", "--exclude-field", "Gencode_19_gcContent"];
    let run = funcotate_input("expected_canonical.vcf", &out, &args);
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    let (got, want) = (std::fs::read_to_string(&out).unwrap(), std::fs::read_to_string(fx("expected_reannotated.vcf")).unwrap());
    assert_eq!(got.lines().filter(|l| l.starts_with("##INFO=<ID=FUNCOTATION,")).count(), 2);
    assert!(got == want, "expected_reannotated.vcf differs from GATK's");
    let run = funcotate_input("expected_canonical.vcf", &out, &["--output-file-format", "VCF"]);
    assert!(!run.status.success());
    assert!(String::from_utf8_lossy(&run.stderr).contains("has already been annotated!"));
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn maf_canonical() {
    same("maf_canonical", "expected_canonical.maf", &["--output-file-format", "MAF"]);
}

#[test]
fn maf_all_transcripts_with_manual_annotations() {
    let mut args = ALL[..17].to_vec();
    args.extend_from_slice(&["--output-file-format", "MAF"]);
    same("maf_all", "expected_all.maf", &args);
}

#[test]
fn vcf_best_effect_with_transcript_list() {
    same("best", "expected_best.vcf", &["--output-file-format", "VCF", "--transcript-selection-mode", "BEST_EFFECT", "--transcript-list", "ENST00000462255.1"]);
}

#[test]
fn errors_as_gatk() {
    let d = scratch("errors");
    let out = d.join("o.vcf").to_string_lossy().to_string();
    let err = |extra: &[&str]| {
        let run = funcotate(&out, extra);
        assert!(!run.status.success(), "Funcotator {extra:?} should fail");
        String::from_utf8_lossy(&run.stderr).to_string()
    };
    assert!(err(&["--output-file-format", "VCF", "--annotation-default", "a:b:c"]).contains("Argument annotation incorrectly formatted: a:b:c"));
    assert!(err(&["--output-file-format", "SEG"]).contains("FuncotateSegments"));
    // no data source for this reference version
    let (reference, input, ds) = (fx("ref.fasta"), fx("in.vcf"), fx("ds"));
    let run = Command::new(env!("CARGO_BIN_EXE_mutect2-rs")).args(["Funcotator", "-R", &reference, "-V", &input, "-O", &out, "--data-sources-path", &ds, "--ref-version", "hg38", "--output-file-format", "VCF"]).output().unwrap();
    assert!(String::from_utf8_lossy(&run.stderr).contains("Could not find any data sources for given reference: hg38"));
    // a VCF that Funcotator annotated needs --reannotate-vcf
    let annotated = fx("expected_canonical.vcf");
    let run = Command::new(env!("CARGO_BIN_EXE_mutect2-rs")).args(["Funcotator", "-R", &reference, "-V", &annotated, "-O", &out, "--data-sources-path", &ds, "--ref-version", "hg19", "--output-file-format", "VCF"]).output().unwrap();
    assert!(String::from_utf8_lossy(&run.stderr).contains("has already been annotated!"));
    // --custom-variant-classification-order: the messages count the lines that are not empty
    let order = d.join("order.tsv").to_string_lossy().to_string();
    std::fs::write(&order, "SILENT\t0\n\nBOGUS\t1\n").unwrap();
    assert!(err(&["--output-file-format", "VCF", "--custom-variant-classification-order", &order]).contains(":2: invalid/unknown variant classification specified (possible typo): BOGUS"));
    std::fs::write(&order, "SILENT\tx\n").unwrap();
    assert!(err(&["--output-file-format", "VCF", "--custom-variant-classification-order", &order]).contains(":1: severity is not an integer  (x)!"));
    let _ = std::fs::remove_dir_all(&d);
}
