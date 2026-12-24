//! The workflow tools around Mutect2 in the Broad `mutect2.wdl` and mitochondria WDLs (`SplitIntervals`, `MergeVcfs`,
//! ...) against outputs of GATK 4.6.1.0 and its bundled Picard.
//!
//! Fixtures: `crates/m2-tools/tests/data/workflow` (inputs and the files GATK / Picard wrote for them). Every
//! comparison is byte for byte; VCF headers are compared without the command-line lines.

use std::path::{Path, PathBuf};
use std::process::Command;

fn fx(name: &str) -> String { Path::new(env!("CARGO_MANIFEST_DIR")).join("../m2-tools/tests/data").join(name).to_string_lossy().to_string() }

/// A fresh scratch directory for one test.
fn scratch(test: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("mutect2-rs-workflow-{}-{test}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn run(args: &[&str]) {
    let out = Command::new(env!("CARGO_BIN_EXE_mutect2-rs")).args(args).output().expect("cannot run mutect2-rs");
    assert!(out.status.success(), "mutect2-rs {args:?} failed: {}", String::from_utf8_lossy(&out.stderr));
}

#[allow(dead_code)]
fn run_err(args: &[&str]) -> String {
    let out = Command::new(env!("CARGO_BIN_EXE_mutect2-rs")).args(args).output().expect("cannot run mutect2-rs");
    assert!(!out.status.success(), "mutect2-rs {args:?} should fail");
    String::from_utf8_lossy(&out.stderr).to_string()
}

fn p(d: &Path, name: &str) -> String { d.join(name).to_string_lossy().to_string() }

/// VCF text without the command-line header lines
fn vcf_text(path: &str) -> String {
    let bytes = if path.ends_with(".gz") { m2_tools::vcf_index::read_bgzf(Path::new(path)).unwrap() } else { std::fs::read(path).unwrap() };
    String::from_utf8(bytes).unwrap().lines().filter(|l| !l.starts_with("##GATKCommandLine") && !l.starts_with("##Mutect2RsCommandLine")).map(|l| format!("{l}\n")).collect()
}

fn same_vcf(got: &str, expected: &str) {
    let (a, b) = (vcf_text(got), vcf_text(expected));
    if a != b {
        let line = a.lines().zip(b.lines()).position(|(x, y)| x != y).unwrap_or(a.lines().count().min(b.lines().count()));
        panic!("{got} differs from {expected} at line {}:\n got      {:?}\n expected {:?}", line + 1, a.lines().nth(line), b.lines().nth(line));
    }
}

/// A Tribble index without the path of the indexed file and its modification time.
fn idx_body(path: &str) -> Vec<u8> {
    let data = std::fs::read(path).unwrap();
    let end = 12 + data[12..].iter().position(|b| *b == 0).unwrap();
    [&data[..12], &data[end..end + 9], &data[end + 17..]].concat()
}

/// Every file of `expected_dir` was written to `got_dir` with the same bytes, and nothing else.
fn same_dir(got_dir: &Path, expected_dir: &str) {
    let names = |d: &Path| { let mut v: Vec<String> = std::fs::read_dir(d).unwrap().map(|e| e.unwrap().file_name().to_string_lossy().to_string()).collect(); v.sort(); v };
    let expected = names(Path::new(expected_dir));
    assert_eq!(names(got_dir), expected, "files of {expected_dir}");
    for n in expected {
        assert!(std::fs::read(got_dir.join(&n)).unwrap() == std::fs::read(Path::new(expected_dir).join(&n)).unwrap(), "{n} differs from {expected_dir}/{n}");
    }
}

#[test]
fn split_intervals() {
    let d = scratch("split");
    let dict = fx("misc/b37.20.21.dict");
    let five = ["-L", "20:1000000-2000000", "-L", "20:3000000-3100000", "-L", "21:10000000-10300000", "-L", "21:20000000-20000100", "-L", "20:5000000-5000010"];
    let cases: [(&str, Vec<&str>); 6] = [
        ("subdivision", vec!["-L", "20:1000000-2000000", "-L", "21:10000000-10300000", "-L", "20:1999000-2100000", "-scatter", "3"]),
        ("balancing", [&five[..], &["-scatter", "3", "-mode", "BALANCING_WITHOUT_INTERVAL_SUBDIVISION"]].concat()),
        ("overflow", [&five[..], &["-scatter", "3", "-mode", "BALANCING_WITHOUT_INTERVAL_SUBDIVISION_WITH_OVERFLOW"]].concat()),
        ("count", [&five[..], &["-scatter", "2", "-mode", "INTERVAL_COUNT", "-imr", "OVERLAPPING_ONLY", "-ip", "5"]].concat()),
        ("remainder", [&five[..], &["-scatter", "3", "-mode", "INTERVAL_COUNT_WITH_DISTRIBUTED_REMAINDER", "--dont-mix-contigs", "--interval-file-prefix", "part_", "--extension", ".intervals",
                                    "--interval-file-num-digits", "2", "-XL", "20:1500000-1600000"]].concat()),
        ("contigs", vec!["-scatter", "2", "--min-contig-size", "50000000"]),
    ];
    for (name, args) in cases {
        let out = d.join(name);
        let out_s = out.to_string_lossy().to_string();
        run(&[&["SplitIntervals", "-R", &dict, "-O", &out_s, "--quiet"][..], &args[..]].concat());
        same_dir(&out, &fx(&format!("workflow/split/{name}")));
    }
    assert!(run_err(&["SplitIntervals", "-R", &dict, "-O", &p(&d, "zero"), "-scatter", "0"]).contains("scatter-count must be > 0"));
}

#[test]
fn merge_vcfs() {
    let d = scratch("merge");
    let shard = |i: usize| fx(&format!("workflow/merge/shard{i}.vcf"));
    let expected = fx("workflow/merge/expected.vcf");
    // the GATK-jar syntax, as mutect2.wdl writes it
    let out = p(&d, "new.vcf");
    run(&["MergeVcfs", "-I", &shard(3), "-I", &shard(1), "-I", &shard(0), "-I", &shard(2), "-O", &out, "--QUIET", "true"]);
    same_vcf(&out, &expected);
    assert!(idx_body(&format!("{out}.idx")) == idx_body(&format!("{expected}.idx")), "Tribble index of {out}");
    // the picard.jar syntax, as the mitochondria WDL writes it; block-gzipped output with its tabix index; a .list input
    let list = p(&d, "inputs.list");
    std::fs::write(&list, format!("{}\n{}\n", shard(0), shard(2))).unwrap();
    let gz = p(&d, "legacy.vcf.gz");
    run(&["MergeVcfs", &format!("I={}", shard(3)), &format!("I={}", shard(1)), &format!("I={list}"), &format!("O={gz}"), "QUIET=true"]);
    same_vcf(&gz, &expected);
    assert!(Path::new(&format!("{gz}.tbi")).is_file());
    // no index on request
    let plain = p(&d, "noindex.vcf");
    run(&["MergeVcfs", "-I", &shard(1), "-I", &shard(3), "-O", &plain, "--CREATE_INDEX", "false", "--QUIET"]);
    assert!(!Path::new(&format!("{plain}.idx")).exists());
    // samples must agree
    let other = p(&d, "other_samples.vcf");
    std::fs::write(&other, std::fs::read_to_string(shard(0)).unwrap().replace("\tHCC1143_BL", "\tsomeone_else")).unwrap();
    assert!(run_err(&["MergeVcfs", "-I", &shard(1), "-I", &other, "-O", &p(&d, "bad.vcf")]).contains("has sample entries that don't match the other files"));
}
