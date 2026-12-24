//! The DRAGstr tools (`ComposeSTRTableFile`, `CalibrateDragstrModel`) against files written by GATK 4.6.1.0.
//!
//! Fixtures: `crates/m2-tools/tests/data/dragstr` (`gen.sh.txt` there has the GATK commands) and the small BAMs and
//! reference of `tests/data`. Zip files are compared entry by entry (names, order, uncompressed bytes); the
//! `commandLine` annotation lines are left out because they name the program that ran.

use std::path::{Path, PathBuf};
use std::process::Command;

use m2_tools::str_table::{zip_directory, zip_extract};

fn fx(name: &str) -> String { Path::new(env!("CARGO_MANIFEST_DIR")).join("../m2-tools/tests/data/dragstr").join(name).to_string_lossy().to_string() }
fn data(name: &str) -> String { Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(name).to_string_lossy().to_string() }
fn p(d: &Path, name: &str) -> String { d.join(name).to_string_lossy().to_string() }

fn scratch(test: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("mutect2-rs-dragstr-{}-{test}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn run(args: &[&str]) {
    let out = Command::new(env!("CARGO_BIN_EXE_mutect2-rs")).args(args).output().expect("cannot run mutect2-rs");
    assert!(out.status.success(), "mutect2-rs {args:?} failed: {}", String::from_utf8_lossy(&out.stderr));
}

fn run_err(args: &[&str]) -> String {
    let out = Command::new(env!("CARGO_BIN_EXE_mutect2-rs")).args(args).output().expect("cannot run mutect2-rs");
    assert!(!out.status.success(), "mutect2-rs {args:?} should fail");
    String::from_utf8_lossy(&out.stderr).to_string()
}

/// text without the lines that hold a command line
fn no_command_line(text: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    for l in text.split_inclusive(|&b| b == b'\n') {
        if !(l.starts_with(b"# commandLine = ") || l.starts_with(b"##GATKCommandLine") || l.starts_with(b"##Mutect2RsCommandLine")) { out.extend_from_slice(l); }
    }
    out
}

fn text_of(path: &str) -> String { String::from_utf8(no_command_line(&std::fs::read(path).unwrap())).unwrap() }

/// the entries of a zip file: (name, uncompressed bytes), in the order of the central directory
fn zip_entries(path: &str) -> Vec<(String, Vec<u8>)> {
    let mut f = std::fs::File::open(path).unwrap();
    let dir = zip_directory(&mut f).unwrap();
    dir.iter().map(|e| {
        let mut bytes = Vec::new();
        zip_extract(&mut f, e, &mut bytes).unwrap();
        (e.name.clone(), if e.name == "summary.txt" { no_command_line(&bytes) } else { bytes })
    }).collect()
}

fn same_tables(got: &str, expected: &str) {
    let (a, b) = (zip_entries(got), zip_entries(expected));
    assert_eq!(a.iter().map(|e| &e.0).collect::<Vec<_>>(), b.iter().map(|e| &e.0).collect::<Vec<_>>(), "entries of {got}");
    for ((name, x), (_, y)) in a.iter().zip(&b) { assert!(x == y, "{name} of {got} differs from that of {expected}"); }
}

#[test]
fn compose_str_table_file() {
    let d = scratch("compose");
    let fasta = data("mini.fasta");
    let cases: [(&str, Vec<&str>); 3] = [
        ("gatk.default.str.zip", vec![]),
        ("gatk.none.str.zip", vec!["--decimation", "NONE"]),
        // a decimation table from a file, lower limits, intervals (the two abutting ones are one stretch of sites) and the text copy of the sites
        ("gatk.custom.str.zip", vec!["--decimation", "CUSTOM", "--max-period", "4", "--max-repeats", "6", "-L", "20:2001-6000", "-L", "21:1-900", "-L", "21:901-3000",
                                    "--generate-sites-text-output"]),
    ];
    let custom = fx("custom.dt");
    for (expected, extra) in &cases {
        let out = p(&d, expected);
        let mut args = vec!["ComposeSTRTableFile", "--quiet", "-R", &fasta, "-O", &out];
        args.extend(extra.iter().map(|a| if *a == "CUSTOM" { custom.as_str() } else { *a }));
        run(&args);
        same_tables(&out, &fx(expected));
    }
    // the limits of GATK's argument definitions
    for bad in [["--max-period", "21"], ["--max-repeats", "101"], ["--max-period", "0"]] {
        let err = run_err(&["ComposeSTRTableFile", "-R", &fasta, "-O", &p(&d, "bad.zip"), bad[0], bad[1]]);
        assert!(err.contains(bad[0]), "{err}");
    }
    let _ = std::fs::remove_dir_all(d);
}

#[test]
fn calibrate_dragstr_model() {
    let d = scratch("calibrate");
    let fasta = data("mini.fasta");
    let (oa, tumor) = (data("oa.bam"), data("tumor.bam"));
    // the table of the Rust tool, as in a chain without GATK
    let table = p(&d, "none.str.zip");
    run(&["ComposeSTRTableFile", "--quiet", "-R", &fasta, "--decimation", "NONE", "-O", &table]);

    // too few sites: the default parameters
    let out = p(&d, "defaults.txt");
    run(&["CalibrateDragstrModel", "--quiet", "-R", &fasta, "-I", &oa, "-str", &table, "-O", &out]);
    assert_eq!(text_of(&out), text_of(&fx("gatk.oa.defaults.params.txt")));
    assert!(text_of(&out).contains("# estimatedOrDefaults = defaults\n"));

    // the estimation, and the fate of every site
    let (out, sites) = (p(&d, "oa.txt"), p(&d, "oa.sites.txt"));
    run(&["CalibrateDragstrModel", "--quiet", "-R", &fasta, "-I", &oa, "--str-table-path", &table, "--force-estimation", "-O", &out, "--debug-sites-output", &sites]);
    assert_eq!(text_of(&out), text_of(&fx("gatk.oa.params.txt")));
    assert!(std::fs::read(&sites).unwrap() == std::fs::read(fx("gatk.oa.sites.txt")).unwrap(), "{sites} differs");

    // shards in parallel: the kept sites come in the order GATK's fork-join reduction gives them (the dropped
    // ones are written from a hash set in GATK)
    let (out, sites) = (p(&d, "oa.par.txt"), p(&d, "oa.par.sites.txt"));
    run(&["CalibrateDragstrModel", "--quiet", "-R", &fasta, "-I", &oa, "-str", &table, "--force-estimation", "--threads", "2", "--shard-size", "1000", "--down-sample-size", "512",
          "--minimum-depth", "5", "--pileup-padding", "3", "--sampling-min-mq", "30", "-O", &out, "--debug-sites-output", &sites]);
    assert_eq!(text_of(&out), text_of(&fx("gatk.oa.par.params.txt")));
    let kept: String = std::fs::read_to_string(&sites).unwrap().lines().filter(|l| !l.ends_with("downsampled-out")).map(|l| format!("{l}\n")).collect();
    assert!(kept == std::fs::read_to_string(fx("gatk.oa.par.kept.txt")).unwrap(), "{sites} differs");

    // intervals and the grids of the search
    let out = p(&d, "tumor.grids.txt");
    run(&["CalibrateDragstrModel", "--quiet", "-R", &fasta, "-I", &tumor, "-str", &table, "--force-estimation", "-L", "20:1000-9000", "--gp-values", "8:2:40", "--api-values", "1:3:31",
          "--gop-values", "12:.5:48", "--het-to-hom-ratio", "1.5", "--min-loci-count", "20", "--api-mono-threshold", "1", "-O", &out]);
    assert_eq!(text_of(&out), text_of(&fx("gatk.tumor.grids.params.txt")));

    // Mutect2 with the parameters of this chain equals GATK's Mutect2 with the parameters of GATK's chain
    let vcf = p(&d, "oa.dragstr.vcf");
    run(&["-R", &fasta, "-I", &oa, "--dragstr-params-path", &p(&d, "oa.txt"), "--quiet", "--threads", "2", "-O", &vcf]);
    assert_eq!(text_of(&vcf), text_of(&fx("gatk.oa.dragstr.vcf")));
    assert_eq!(std::fs::read(format!("{vcf}.stats")).unwrap(), std::fs::read(fx("gatk.oa.dragstr.vcf.stats")).unwrap());

    let err = run_err(&["CalibrateDragstrModel", "-R", &fasta, "-I", &oa, "-O", &p(&d, "bad.txt")]);
    assert!(err.contains("str-table-path"), "{err}");
    let _ = std::fs::remove_dir_all(d);
}
