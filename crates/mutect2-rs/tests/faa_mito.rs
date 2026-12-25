//! `FilterAlignmentArtifacts`, `NuMTFilterTool`, `MTLowHeteroplasmyFilterTool` and the mitochondria chain against
//! outputs of GATK 4.6.1.0 (`tests/data/faa`, `tests/data/mito`; the `expected_*.body.vcf` files are GATK's
//! output without the `##` header lines). Every comparison is byte for byte.
//!
//! * `faa/`: 124 records of a FilterMutectCalls output (DREAM tumor 4, tumor-only), the reads of the tumor BAM
//!   around them, and `mini20.fasta` = 20:2000001-2300000 of b37 named "20", from which the BWA image is built
//!   (GATK's run used an image GATK built from the same file).
//! * `faa/shift.*`: the 9 records of `in.vcf` inside 20:2001000-2299000 and the reads within 300 bases of them,
//!   moved to the coordinates of `mini20.fasta`, so that the reference bases `--bam-output` needs are in the
//!   repository. `expected_shift*.bam` were written by GATK run through a three-line subclass that closes the
//!   `HaplotypeBAMWriter` (GATK 4.6.1.0 itself never closes it and leaves the file empty).
//! * `mito/`: GATK's large test resource `mutect/mito/mito.bam` with its shifted chrM reference.

use std::path::{Path, PathBuf};
use std::process::Command;

fn data(name: &str) -> String { Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(name).to_string_lossy().to_string() }

fn scratch(test: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("mutect2-rs-faa-{}-{test}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn run(args: &[&str]) {
    let out = Command::new(env!("CARGO_BIN_EXE_mutect2-rs")).args(args).output().expect("cannot run mutect2-rs");
    assert!(out.status.success(), "mutect2-rs {args:?} failed: {}", String::from_utf8_lossy(&out.stderr));
}

fn p(d: &Path, name: &str) -> String { d.join(name).to_string_lossy().to_string() }

/// the lines GATK's and this port's outputs must share: everything but the `##` header
fn body(path: &str) -> String {
    std::fs::read_to_string(path).unwrap().lines().filter(|l| !l.starts_with("##")).map(|l| format!("{l}\n")).collect()
}

fn same_body(got: &str, expected: &str) {
    assert!(body(got) == std::fs::read_to_string(data(expected)).unwrap(), "{got} differs from {expected}");
}

#[cfg(feature = "bwa")]
#[test]
fn filter_alignment_artifacts() {
    let d = scratch("faa");
    let image = p(&d, "mini20.img");
    run(&["BwaMemIndexImageCreator", "-I", &data("faa/mini20.fasta"), "-O", &image]);
    // only the .fai of the b37 reference is read (contig order)
    let common = ["FilterAlignmentArtifacts", "-R", &data("faa/b37.20.21.fasta"), "-V", &data("faa/in.vcf"), "-I", &data("faa/slice.bam"), "--bwa-mem-index-image", &image, "--quiet"].map(|s| s.to_string());
    let with = |extra: &[&str], out: &str| {
        let mut a: Vec<&str> = common.iter().map(|s| s.as_str()).collect();
        a.extend_from_slice(extra);
        a.extend_from_slice(&["-O", out]);
        run(&a);
    };
    // 105 PASS records written, 12 of them get the filter
    let out = p(&d, "default.vcf");
    with(&[], &out);
    same_body(&out, "faa/expected_default.body.vcf");
    let text = std::fs::read_to_string(&out).unwrap();
    assert!(text.contains("##FILTER=<ID=alignment,Description=\"Alignment artifact\">"));
    assert!(text.contains("##INFO=<ID=UNITIGS,Number=.,Type=Integer,Description=\"Sizes of reassembled unitigs\">"));
    assert_eq!(text.lines().filter(|l| !l.starts_with('#') && l.split('\t').nth(6) == Some("alignment")).count(), 12);
    // all 124 records, non-default thresholds and aligner options: 20 filtered
    let out = p(&d, "opts.vcf");
    with(
        &["--dont-skip-filtered-variants", "--indel-start-tolerance", "2", "--max-reasonable-fragment-length", "600", "--min-aligner-score-difference-per-base", "0.3",
          "--min-mismatch-difference-per-base", "0.05", "--drop-ratio", "0.4", "--minimum-seed-length", "17", "--seed-split-factor", "1.0"],
        &out,
    );
    same_body(&out, "faa/expected_opts.body.vcf");
    // -L restricts the variants
    let out = p(&d, "interval.vcf");
    with(&["-L", "20:2000000-2300000"], &out);
    let expected: String = std::fs::read_to_string(data("faa/expected_default.body.vcf")).unwrap().lines()
        .filter(|l| l.starts_with('#') || l.split('\t').nth(1).and_then(|x| x.parse::<i64>().ok()).is_some_and(|x| (2_000_000..=2_300_000).contains(&x)))
        .map(|l| format!("{l}\n")).collect();
    assert_eq!(body(&out), expected);
    let _ = std::fs::remove_dir_all(&d);
}

/// Header lines (without the `@PG` line of the tool that wrote the file) and every record as text, tags included.
#[cfg(feature = "bwa")]
fn bam_dump(path: &str) -> (Vec<String>, Vec<String>) {
    use rust_htslib::bam::{self, record::Aux, Read};
    let mut r = bam::Reader::from_path(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let header: Vec<String> = String::from_utf8_lossy(r.header().as_bytes()).lines()
        .filter(|l| !l.starts_with("@PG\tID:GATK FaaClose") && !l.starts_with("@PG\tID:mutect2-rs FilterAlignmentArtifacts")).map(str::to_string).collect();
    let mut out = Vec::new();
    for rec in r.records() {
        let rec = rec.unwrap();
        let mut s = format!("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            String::from_utf8_lossy(rec.qname()), rec.flags(), rec.tid(), rec.pos(), rec.mapq(), rec.cigar(), rec.mtid(), rec.mpos(), rec.insert_size(),
            String::from_utf8_lossy(&rec.seq().as_bytes()), rec.qual().iter().map(|q| (q + 33) as char).collect::<String>());
        for item in rec.aux_iter() {
            let (tag, value) = item.unwrap();
            let v = match value {
                Aux::Char(c) => format!("A:{}", c as char),
                Aux::I8(v) => format!("i:{v}"), Aux::U8(v) => format!("i:{v}"), Aux::I16(v) => format!("i:{v}"),
                Aux::U16(v) => format!("i:{v}"), Aux::I32(v) => format!("i:{v}"), Aux::U32(v) => format!("i:{v}"),
                Aux::Float(v) => format!("f:{v}"), Aux::String(s) => format!("Z:{s}"),
                other => format!("B:{other:?}"),
            };
            s.push_str(&format!("\t{}:{v}", String::from_utf8_lossy(tag)));
        }
        out.push(s);
    }
    (header, out)
}

#[cfg(feature = "bwa")]
fn same_bam(got: &str, expected: &str, records: usize) {
    let (ha, a) = bam_dump(got);
    let (hb, b) = bam_dump(&data(expected));
    assert_eq!(ha, hb, "{expected}: header");
    assert_eq!(a.len(), records, "{expected}: number of records");
    assert!(a == b, "{expected}: records differ");
}

/// `--bam-output` (re-assembly and PairHMM of the reads of each variant), several `-V` and the read-filter
/// arguments, against GATK.
#[cfg(feature = "bwa")]
#[test]
fn filter_alignment_artifacts_bam_output_inputs_and_read_filters() {
    let d = scratch("faa-bamout");
    let image = p(&d, "mini20.img");
    run(&["BwaMemIndexImageCreator", "-I", &data("faa/mini20.fasta"), "-O", &image]);
    let common = ["FilterAlignmentArtifacts", "-R", &data("faa/mini20.fasta"), "-I", &data("faa/shift.bam"), "--bwa-mem-index-image", &image, "--quiet"].map(|s| s.to_string());
    let with = |extra: &[&str], out: &str, bam: &str| {
        let mut a: Vec<&str> = common.iter().map(|s| s.as_str()).collect();
        a.extend_from_slice(extra);
        a.extend_from_slice(&["-O", out, "--bam-output", bam]);
        run(&a);
    };
    // one input: 220 records (reads and assembled haplotypes)
    let (out, bam) = (p(&d, "one.vcf"), p(&d, "one.bam"));
    with(&["-V", &data("faa/shift.vcf")], &out, &bam);
    same_body(&out, "faa/expected_shift.body.vcf");
    same_bam(&bam, "faa/expected_shift.bam", 220);
    let header = String::from_utf8_lossy(rust_htslib::bam::Read::header(&rust_htslib::bam::Reader::from_path(&bam).unwrap()).as_bytes()).into_owned();
    assert!(header.contains("@PG\tID:mutect2-rs FilterAlignmentArtifacts\t"), "the tool's program record");

    // the same records from two files (even and odd ones): merged by position, header without sample columns
    let text = std::fs::read_to_string(data("faa/shift.vcf")).unwrap();
    let (mut a, mut b) = (String::new(), String::new());
    let mut n = 0;
    for l in text.lines() {
        if l.starts_with('#') {
            a.push_str(l); a.push('\n'); b.push_str(l); b.push('\n');
        } else {
            let t = if n % 2 == 0 { &mut a } else { &mut b };
            t.push_str(l); t.push('\n');
            n += 1;
        }
    }
    let (va, vb) = (p(&d, "a.vcf"), p(&d, "b.vcf"));
    std::fs::write(&va, a).unwrap();
    std::fs::write(&vb, b).unwrap();
    let (out, bam) = (p(&d, "two.vcf"), p(&d, "two.bam"));
    with(&["-V", &va, "-V", &vb], &out, &bam);
    same_body(&out, "faa/expected_shift_two.body.vcf");
    same_bam(&bam, "faa/expected_shift.bam", 220);

    // read filters added, configured and disabled; no program record
    let (out, bam) = (p(&d, "rf.vcf"), p(&d, "rf.bam"));
    with(&["-V", &data("faa/shift.vcf"), "-RF", "ReadStrandFilter", "--keep-reverse-strand-only", "true", "--minimum-mapping-quality", "30", "-DF", "NotDuplicateReadFilter",
           "--add-output-sam-program-record", "false"], &out, &bam);
    same_body(&out, "faa/expected_shift_rf.body.vcf");
    same_bam(&bam, "faa/expected_shift_rf.bam", 95);
    let header = String::from_utf8_lossy(rust_htslib::bam::Read::header(&rust_htslib::bam::Reader::from_path(&bam).unwrap()).as_bytes()).into_owned();
    assert!(!header.contains("@PG\tID:mutect2-rs"));
    let _ = std::fs::remove_dir_all(&d);
}

#[cfg(not(feature = "bwa"))]
#[test]
fn filter_alignment_artifacts_needs_the_bwa_feature() {
    let d = scratch("faa-nobwa");
    std::fs::write(p(&d, "x.img"), b"x").unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_mutect2-rs"))
        .args(["FilterAlignmentArtifacts", "-R", &data("faa/b37.20.21.fasta"), "-V", &data("faa/in.vcf"), "-I", &data("faa/slice.bam"), "--bwa-mem-index-image", &p(&d, "x.img"), "-O", &p(&d, "o.vcf")])
        .output()
        .unwrap();
    assert!(!out.status.success());
    assert!(String::from_utf8_lossy(&out.stderr).contains("built without BWA-MEM support"));
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn numt_filter_tool() {
    let d = scratch("numt");
    for (input, expected) in [("mito/mito_filtered.vcf", "mito/expected_mito_numt.body.vcf"), ("faa/in.vcf", "mito/expected_nuclear_numt.body.vcf")] {
        let out = p(&d, "numt.vcf");
        run(&["NuMTFilterTool", "-V", &data(input), "--autosomal-coverage", "5.5", "--max-numt-autosomal-copies", "1.5", "-O", &out, "--quiet"]);
        same_body(&out, expected);
        assert!(std::fs::read_to_string(&out).unwrap().contains("##FILTER=<ID=possible_numt,"));
    }
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn mt_low_heteroplasmy_filter_tool() {
    let d = scratch("lowhet");
    let out = p(&d, "lowhet.vcf");
    // 32 of 34 records filtered once the single allowed-low-het budget is exceeded
    run(&["MTLowHeteroplasmyFilterTool", "-V", &data("mito/mito_filtered.vcf"), "--max-allowed-low-hets", "0", "-O", &out, "--quiet"]);
    same_body(&out, "mito/expected_mito_lowhet0.body.vcf");
    // --low-het-threshold is ignored, as in GATK
    run(&["MTLowHeteroplasmyFilterTool", "-V", &data("mito/mito_filtered.vcf"), "--max-allowed-low-hets", "0", "--low-het-threshold", "0.5", "-O", &out, "--quiet"]);
    same_body(&out, "mito/expected_mito_lowhet0.body.vcf");
    run(&["MTLowHeteroplasmyFilterTool", "-V", &data("faa/in.vcf"), "-O", &out, "--quiet"]);
    same_body(&out, "mito/expected_nuclear_lowhet.body.vcf");
    run(&["MTLowHeteroplasmyFilterTool", "-V", &data("faa/in.vcf"), "--max-allowed-low-hets", "1000", "-O", &out, "--quiet"]);
    same_body(&out, "mito/expected_nuclear_lowhet_off.body.vcf");
    let _ = std::fs::remove_dir_all(&d);
}

/// Mutect2 --mitochondria-mode -> FilterMutectCalls --mitochondria-mode -> NuMTFilterTool -> MTLowHeteroplasmyFilterTool
/// with the arguments of the GATK mitochondria WDL, on real chrM reads.
#[test]
fn mitochondria_chain() {
    let d = scratch("chain");
    let reference = data("mito/mito_shifted_8000.fasta");
    let (raw, filtered, numt, last) = (p(&d, "1.vcf"), p(&d, "2.vcf"), p(&d, "3.vcf"), p(&d, "4.vcf"));
    run(&["-R", &reference, "-I", &data("mito/mito.bam"), "-L", "chrM", "--mitochondria-mode", "--read-filter", "MateOnSameContigOrNoMappedMateReadFilter", "--read-filter",
          "MateUnmappedAndUnmappedReadFilter", "--annotation", "StrandBiasBySample", "--max-reads-per-alignment-start", "75", "--max-mnp-distance", "0", "-O", &raw, "--quiet"]);
    same_body(&raw, "mito/expected_chain_unfiltered.body.vcf");
    run(&["FilterMutectCalls", "-R", &reference, "-V", &raw, "--mitochondria-mode", "--max-alt-allele-count", "4", "-O", &filtered, "--quiet"]);
    run(&["NuMTFilterTool", "-R", &reference, "-V", &filtered, "--autosomal-coverage", "60", "-O", &numt, "--quiet"]);
    run(&["MTLowHeteroplasmyFilterTool", "-R", &reference, "-V", &numt, "-O", &last, "--quiet"]);
    same_body(&last, "mito/expected_chain.body.vcf");
    let _ = std::fs::remove_dir_all(&d);
}

/// `--add-output-vcf-command-line false`: no `##Mutect2RsCommandLine` line (GATK's two mitochondria tools never write
/// a command-line line, so this is exactly its header).
#[test]
fn mito_tools_without_command_line() {
    let d = scratch("mito_nocl");
    let out = p(&d, "o.vcf");
    for tool in [&["NuMTFilterTool", "--autosomal-coverage", "5.5"][..], &["MTLowHeteroplasmyFilterTool"][..]] {
        let mut args: Vec<&str> = tool.to_vec();
        args.extend(["-V", "IN", "-O", &out, "--quiet"]);
        let input = data("mito/mito_filtered.vcf");
        let args: Vec<&str> = args.iter().map(|a| if *a == "IN" { input.as_str() } else { *a }).collect();
        run(&args);
        assert!(std::fs::read_to_string(&out).unwrap().contains("##Mutect2RsCommandLine=<ID="));
        let mut without = args.clone();
        without.extend(["--add-output-vcf-command-line", "false"]);
        run(&without);
        assert!(!std::fs::read_to_string(&out).unwrap().contains("##Mutect2RsCommandLine=<ID="));
    }
    let _ = std::fs::remove_dir_all(&d);
}
