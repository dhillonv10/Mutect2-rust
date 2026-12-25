//! The tools around Mutect2 (`crates/m2-tools`) against outputs of GATK 4.6.1.0.
//!
//! Fixtures: `crates/m2-tools/tests/data` (expected files and tables written by GATK) and the small BAMs and
//! reference of `tests/data` (see `features.rs`). Every comparison is byte for byte; VCF headers are compared
//! without the command-line lines.

use std::path::{Path, PathBuf};
use std::process::Command;

fn fx(name: &str) -> String { Path::new(env!("CARGO_MANIFEST_DIR")).join("../m2-tools/tests/data").join(name).to_string_lossy().to_string() }
fn bam(name: &str) -> String { Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(name).to_string_lossy().to_string() }

/// A fresh scratch directory for one test.
fn scratch(test: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("mutect2-rs-tools-{}-{test}", std::process::id()));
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

fn same_file(got: &Path, expected: &str) {
    let (a, b) = (std::fs::read(got).unwrap(), std::fs::read(expected).unwrap());
    assert!(a == b, "{} differs from {expected}", got.display());
}

fn p(d: &Path, name: &str) -> String { d.join(name).to_string_lossy().to_string() }

/// VCF text without the command-line header lines
fn vcf_text(path: &str) -> String {
    let bytes = if path.ends_with(".gz") { m2_tools::vcf_index::read_bgzf(Path::new(path)).unwrap() } else { std::fs::read(path).unwrap() };
    String::from_utf8(bytes).unwrap().lines().filter(|l| !l.starts_with("##GATKCommandLine") && !l.starts_with("##Mutect2RsCommandLine")).map(|l| format!("{l}\n")).collect()
}

#[test]
fn get_pileup_summaries() {
    let d = scratch("gps");
    let sites = fx("walkers/sites.vcf");
    let cases: [(&str, Vec<&str>); 6] = [
        // read filters beyond the tool defaults go through the configurable chain (enabled, inverted and disabled filters)
        ("rf.pileups.table", vec!["-I", "tumor.bam", "-I", "normal.bam", "-L", "SITES", "-min-af", "0", "-max-af", "1", "-RF", "OverclippedReadFilter", "--filter-too-short", "60",
                                  "-XRF", "FirstOfPairReadFilter", "-DF", "NotDuplicateReadFilter"]),
        ("oa.pileups.table", vec!["-I", "oa.bam", "-L", "SITES"]),
        // reservoir + leveling downsamplers at about 100x
        ("oa.ds20.pileups.table", vec!["-I", "oa.bam", "-L", "SITES", "--max-depth-per-sample", "20", "-min-af", "0", "-max-af", "1"]),
        ("normal.pileups.table", vec!["-I", "normal.bam", "-L", "SITES", "--minimum-mapping-quality", "30", "-max-af", "0.5"]),
        ("both.pileups.table", vec!["-I", "tumor.bam", "-I", "normal.bam", "-L", "20:1000-9000", "-XL", "20:4000-4500", "-ip", "10", "-min-af", "0", "-max-af", "1", "-DF", "NotDuplicateReadFilter"]),
        ("cram.pileups.table", vec!["-R", "mini.fasta", "-I", "CRAM", "-L", "SITES", "-min-af", "0", "-max-af", "1"]),
    ];
    let cram = fx("walkers/tumor.cram");
    for (expected, args) in cases {
        let out = p(&d, expected);
        let mut a: Vec<String> = vec!["GetPileupSummaries".into(), "--quiet".into(), "-V".into(), sites.clone(), "-O".into(), out.clone()];
        let mut it = args.iter();
        while let Some(&x) = it.next() {
            a.push(match x {
                "SITES" => sites.clone(),
                "CRAM" => cram.clone(),
                x if x.ends_with(".bam") || x.ends_with(".fasta") => bam(x),
                x => x.to_string(),
            });
        }
        run(&a.iter().map(String::as_str).collect::<Vec<_>>());
        same_file(Path::new(&out), &fx(&format!("walkers/{expected}")));
    }
    let _ = std::fs::remove_dir_all(d);
}

#[test]
fn calculate_contamination() {
    let d = scratch("cc");
    // (case, tumor table, matched normal table): real HCC1143 tables, and synthetic tables whose segmentation
    // has several changepoints on several contigs
    for (case, tumor, matched) in [
        ("hcc_t", "hcc_t.pileups.table", None),
        ("hcc_tn", "hcc_t.pileups.table", Some("hcc_n.pileups.table")),
        ("syn_13", "syn_13.table", None),
        ("syn_25", "syn_25.table", None),
        ("syn_25m", "syn_25.table", Some("syn_25.normal.table")),
    ] {
        let (c, s) = (p(&d, &format!("{case}.contamination.table")), p(&d, &format!("{case}.segments.table")));
        let (tumor, matched) = (fx(&format!("contamination/{tumor}")), matched.map(|m| fx(&format!("contamination/{m}"))));
        let mut a = vec!["CalculateContamination", "--quiet", "-I", &tumor, "-O", &c, "--tumor-segmentation", &s];
        if let Some(m) = &matched { a.extend(["-matched", m.as_str()]); }
        run(&a);
        same_file(Path::new(&c), &fx(&format!("contamination/{case}.contamination.table")));
        same_file(Path::new(&s), &fx(&format!("contamination/{case}.segments.table")));
    }
    // GATK 4.6.1.0 ignores the two ratio thresholds; so does the port unless told otherwise
    let (c, tumor) = (p(&d, "ratio.table"), fx("contamination/hcc_t.pileups.table"));
    run(&["CalculateContamination", "--quiet", "-I", &tumor, "-O", &c, "--low-coverage-ratio-threshold", "0.2", "--high-coverage-ratio-threshold", "2.0"]);
    same_file(Path::new(&c), &fx("contamination/hcc_t.contamination.table"));
    let _ = std::fs::remove_dir_all(d);
}

#[test]
fn gather_and_merge_tables() {
    let d = scratch("gather");
    let out = p(&d, "gathered.table");
    run(&["GatherPileupSummaries", "--sequence-dictionary", &fx("misc/b37.20.21.dict"), "-I", &fx("misc/part_c.table"), "-I", &fx("misc/part_empty.table"),
        "-I", &fx("misc/part_a.table"), "-I", &fx("misc/part_b.table"), "-O", &out]);
    same_file(Path::new(&out), &fx("misc/gathered.table"));

    let out = p(&d, "merged.stats");
    run(&["MergeMutectStats", "-stats", &fx("misc/tn_1.vcf.stats"), "-stats", &fx("misc/tn_2.vcf.stats"), "-stats", &fx("misc/tn_3.vcf.stats"), "-stats", &fx("misc/hcc.vcf.stats"), "-O", &out]);
    same_file(Path::new(&out), &fx("misc/merged.stats"));

    let out = p(&d, "nad.gathered.tsv");
    run(&["GatherNormalArtifactData", "-I", &fx("walkers/nad2.tsv"), "-I", &fx("walkers/nad.tsv"), "-O", &out]);
    same_file(Path::new(&out), &fx("walkers/nad.gathered.tsv"));
    let _ = std::fs::remove_dir_all(d);
}

/// The members of an F1R2 archive; the columns of the alt histogram file are in `HashMap` order in GATK, so
/// that table is compared as a set of columns.
fn f1r2_members(path: &str) -> Vec<(String, Vec<String>)> {
    let mut v: Vec<(String, Vec<String>)> = m2_filter::tar::read_tar_gz(Path::new(path)).unwrap().into_iter().map(|(name, bytes)| {
        let text = String::from_utf8(bytes).unwrap();
        let name = name.trim_start_matches("./").to_string();
        if !name.ends_with(".alt_histogram") { return (name, vec![text]); }
        let lines: Vec<&str> = text.lines().collect();
        let h = lines.iter().position(|l| l.starts_with("## HISTOGRAM")).unwrap();
        let rows: Vec<Vec<&str>> = lines[h + 1..].iter().filter(|l| !l.is_empty()).map(|l| l.split('\t').collect()).collect();
        let mut cols: Vec<String> = (0..rows.first().map_or(0, |r| r.len())).map(|c| rows.iter().map(|r| r[c]).collect::<Vec<_>>().join("\t")).collect();
        cols.sort();
        let mut out: Vec<String> = lines[..=h].iter().map(|s| s.to_string()).collect();
        out.extend(cols);
        (name, out)
    }).collect();
    v.sort();
    v
}

#[test]
fn collect_f1r2_counts() {
    let d = scratch("f1r2");
    let out = p(&d, "f1r2.tar.gz");
    run(&["CollectF1R2Counts", "--quiet", "-R", &bam("mini.fasta"), "-I", &bam("oa.bam"), "-O", &out]);
    assert!(f1r2_members(&out) == f1r2_members(&fx("walkers/f1r2.tar.gz")), "f1r2.tar.gz differs");
    let out = p(&d, "f1r2_tn.tar.gz");
    run(&["CollectF1R2Counts", "--quiet", "-R", &bam("mini.fasta"), "-I", &bam("tumor.bam"), "-I", &bam("normal.bam"), "-O", &out,
        "--max-depth-per-sample", "12", "--f1r2-min-bq", "10", "--f1r2-max-depth", "50"]);
    let (got, expected) = (f1r2_members(&out), f1r2_members(&fx("walkers/f1r2_tn.tar.gz")));
    assert_eq!(got.len(), 6);
    assert!(got == expected, "f1r2_tn.tar.gz differs");
    // read-filter arguments as in Mutect2
    let out_rf = p(&d, "f1r2_rf.tar.gz");
    run(&["CollectF1R2Counts", "--quiet", "-R", &bam("mini.fasta"), "-I", &bam("tumor.bam"), "-I", &bam("normal.bam"), "-O", &out_rf,
        "-XRF", "ProperlyPairedReadFilter", "-RF", "FragmentLengthReadFilter", "--max-fragment-length", "100000"]);
    assert!(f1r2_members(&out_rf) == f1r2_members(&fx("walkers/f1r2_rf.tar.gz")), "f1r2_rf.tar.gz differs");
    // the archive feeds LearnReadOrientationModel; its 50 depth bins are fewer than the default --max-depth 200
    let priors = p(&d, "priors.tar.gz");
    run(&["LearnReadOrientationModel", "--quiet", "-I", &out, "-O", &priors]);
    let members = |path: &str| {
        let mut v: Vec<(String, Vec<u8>)> = m2_filter::tar::read_tar_gz(Path::new(path)).unwrap().into_iter().map(|(n, b)| (n.trim_start_matches("./").to_string(), b)).collect();
        v.sort();
        v
    };
    assert_eq!(members(&priors).len(), 2);
    assert!(members(&priors) == members(&fx("walkers/priors_tn.tar.gz")), "priors differ");
    let _ = std::fs::remove_dir_all(d);
}

#[test]
fn get_normal_artifact_data() {
    let d = scratch("nad");
    let normal = "G15512.prenormal.sorted";
    let out = p(&d, "nad.tsv");
    run(&["GetNormalArtifactData", "--quiet", "-R", &bam("mini.fasta"), "-I", &bam("tumor.bam"), "-I", &bam("normal.bam"), "-normal", normal, "-O", &out]);
    same_file(Path::new(&out), &fx("walkers/nad.tsv"));
    let out = p(&d, "nad2.tsv");
    run(&["GetNormalArtifactData", "--quiet", "-R", &bam("mini.fasta"), "-I", &bam("tumor.bam"), "-I", &bam("normal.bam"), "-normal", normal, "-L", "20:1-6000", "--error-prob", "0.02", "-O", &out]);
    same_file(Path::new(&out), &fx("walkers/nad2.tsv"));
    let out = p(&d, "nad_rf.tsv");
    run(&["GetNormalArtifactData", "--quiet", "-R", &bam("mini.fasta"), "-I", &bam("tumor.bam"), "-I", &bam("normal.bam"), "-normal", normal, "-O", &out,
        "-RF", "MateDifferentStrandReadFilter", "--minimum-mapping-quality", "30", "-DF", "NotDuplicateReadFilter", "-RF", "ReadLengthReadFilter", "--min-read-length", "90"]);
    same_file(Path::new(&out), &fx("walkers/nad_rf.tsv"));
    // --max-depth-per-sample: the downsamplers and the tool draw from one generator; with -L / -XL GATK reads one
    // locus ahead, which moves the tool's draw behind the downsampling of the next locus
    for (extra, expected) in [(&["--max-depth-per-sample", "8"][..], "walkers/nad_ds8.tsv"),
                              (&["--max-depth-per-sample", "8", "-L", "20:1-6000", "--error-prob", "0.02"][..], "walkers/nad_ds8_L.tsv"),
                              (&["--max-depth-per-sample", "3", "-XL", "20:2000-3000"][..], "walkers/nad_ds3_XL.tsv")] {
        let out = p(&d, "nad_ds.tsv");
        let mut a = vec!["GetNormalArtifactData", "--quiet", "-R", &bam("mini.fasta"), "-I", &bam("tumor.bam"), "-I", &bam("normal.bam"), "-normal", normal, "-O", &out].into_iter().map(str::to_string).collect::<Vec<_>>();
        a.extend(extra.iter().map(|s| s.to_string()));
        run(&a.iter().map(String::as_str).collect::<Vec<_>>());
        same_file(Path::new(&out), &fx(expected));
    }
    // GATK's messages for a filter that does not exist and for an argument of a filter that is not enabled
    let e = run_err(&["GetNormalArtifactData", "-R", &bam("mini.fasta"), "-I", &bam("tumor.bam"), "-I", &bam("normal.bam"), "-normal", normal, "-O", &out, "-RF", "NoSuchReadFilter"]);
    assert!(e.contains("Unrecognized read filter name: NoSuchReadFilter"), "{e}");
    let e = run_err(&["GetPileupSummaries", "-I", &bam("tumor.bam"), "-V", &fx("walkers/sites.vcf"), "-L", "20", "-O", &out, "--min-read-length", "80"]);
    assert!(e.contains("Argument \"min-read-length\" is only valid when the argument \"ReadLengthReadFilter\" is specified"), "{e}");
    let _ = std::fs::remove_dir_all(d);
}

#[test]
fn create_somatic_panel_of_normals() {
    let d = scratch("pon");
    let cases: [(&str, &str, Vec<&str>); 6] = [
        // only the variants overlapping the traversal intervals
        ("real.pon.L.vcf", "real.merged.vcf", vec!["-L", "20:30500000-32000000", "-XL", "20:31000000-31200000", "-ip", "50", "--min-sample-count", "1"]),
        ("test.pon.vcf", "test.merged.vcf", vec![]),
        ("test.pon.min1.vcf", "test.merged.vcf", vec!["--min-sample-count", "1"]),
        ("real.pon.vcf", "real.merged.vcf", vec![]),
        ("real.pon.min3.vcf", "real.merged.vcf", vec!["--min-sample-count", "3"]),
        ("real.pon.exac.vcf", "real.merged.vcf", vec!["--germline-resource", "GERMLINE", "--max-germline-probability", "0.1", "--min-sample-count", "1"]),
    ];
    let germline = fx("pon/exac.sub.vcf");
    for (expected, input, extra) in cases {
        let (out, input) = (p(&d, expected), fx(&format!("pon/{input}")));
        let mut a = vec!["CreateSomaticPanelOfNormals", "--quiet", "-V", &input, "-O", &out];
        a.extend(extra.iter().map(|&x| if x == "GERMLINE" { germline.as_str() } else { x }));
        run(&a);
        same_file(Path::new(&out), &fx(&format!("pon/{expected}")));
    }
    // block-gzipped output with its index
    let (out, input) = (p(&d, "pon.vcf.gz"), fx("pon/real.merged.vcf"));
    run(&["CreateSomaticPanelOfNormals", "--quiet", "-V", &input, "-O", &out]);
    assert_eq!(vcf_text(&out), vcf_text(&fx("pon/real.pon.vcf")));
    assert!(Path::new(&format!("{out}.tbi")).exists());
    let e = run_err(&["CreateSomaticPanelOfNormals", "-V", "gendb://workspace", "-O", &p(&d, "x.vcf")]);
    assert!(e.contains("GenomicsDB"), "{e}");
    let _ = std::fs::remove_dir_all(d);
}

/// `gendb://` input and GenomicsDBImport. `gendb/ws` was written by GATK 4.6.1.0 GenomicsDBImport from the four
/// single-sample VCFs (`-L 20:1-20000 -L 20:20001-300000 --batch-size 3`: one array, two fragments) and
/// `gendb/pon.gatk.vcf` by GATK CreateSomaticPanelOfNormals from that workspace.
#[test]
fn genomicsdb_workspace_read_and_import_equal_gatk() {
    let d = scratch("gendb");
    let reference = bam("faa/mini20.fasta");
    let expected = vcf_text(&fx("gendb/pon.gatk.vcf"));
    // GATK's workspace
    let out = p(&d, "pon.vcf");
    run(&["CreateSomaticPanelOfNormals", "--quiet", "-V", &format!("gendb://{}", fx("gendb/ws")), "-R", &reference, "-O", &out]);
    assert_eq!(vcf_text(&out), expected);
    let e = run_err(&["CreateSomaticPanelOfNormals", "-V", &format!("gendb://{}", fx("gendb/ws")), "-O", &out]);
    assert!(e.contains("You must provide a reference"), "{e}");
    // a workspace of this port: the same JSON files, the same variants, the same panel
    let ws = p(&d, "ws");
    let mut args: Vec<String> = ["GenomicsDBImport", "--quiet", "--genomicsdb-workspace-path", &ws, "-L", "20:1-20000", "-L", "20:20001-300000", "--batch-size", "3"].iter().map(|s| s.to_string()).collect();
    for v in ["normal_1", "normal_2", "normal_3", "tumor_3"] {
        args.extend(["-V".to_string(), fx(&format!("gendb/{v}.vcf"))]);
    }
    run(&args.iter().map(String::as_str).collect::<Vec<_>>());
    for f in ["callset.json", "vidmap.json"] {
        same_file(&Path::new(&ws).join(f), &fx(&format!("gendb/ws/{f}")));
    }
    let lines = |w: &str| {
        let mut v = Vec::new();
        m2_tools::gendb::for_each_line(Path::new(w), Some(Path::new(&reference)), &mut |l: &str| {
            if !l.starts_with("##GATKCommandLine") && !l.starts_with("##Mutect2RsCommandLine") {
                v.push(l.to_string());
            }
            Ok(())
        })
        .unwrap();
        v
    };
    let (ours, gatk) = (lines(&ws), lines(&fx("gendb/ws")));
    assert!(gatk.len() > 1400 && ours == gatk, "{} and {} lines", ours.len(), gatk.len());
    let out2 = p(&d, "pon2.vcf");
    run(&["CreateSomaticPanelOfNormals", "--quiet", "-V", &format!("gendb://{ws}"), "-R", &reference, "-O", &out2]);
    assert_eq!(vcf_text(&out2), expected);
    // SelectVariants -V gendb://: the export GATK writes (`gendb/export.gatk.vcf`), from either workspace
    let no_reference = |t: String| -> String { t.lines().filter(|l| !l.starts_with("##reference=")).map(|l| format!("{l}\n")).collect() };
    let export = no_reference(vcf_text(&fx("gendb/export.gatk.vcf")));
    for w in [fx("gendb/ws"), ws.clone()] {
        let out3 = p(&d, "export.vcf");
        run(&["SelectVariants", "--quiet", "-V", &format!("gendb://{w}"), "-R", &reference, "-O", &out3]);
        assert!(no_reference(vcf_text(&out3)) == export, "the export of {w} differs");
    }
    let e = run_err(&["SelectVariants", "-V", &format!("gendb://{ws}"), "-R", &reference, "-O", &p(&d, "x.vcf"), "-L", "20"]);
    assert!(e.contains("only the plain export"), "{e}");
    // an existing workspace is not overwritten, and MNPs are refused as by GATK
    let e = run_err(&args.iter().map(String::as_str).collect::<Vec<_>>());
    assert!(e.contains("already exists"), "{e}");
    let mnp = p(&d, "mnp.vcf");
    let text = std::fs::read_to_string(fx("gendb/normal_1.vcf")).unwrap();
    let header: String = text.lines().filter(|l| l.starts_with('#')).map(|l| format!("{l}\n")).collect();
    std::fs::write(&mnp, format!("{header}20\t700\t.\tAC\tGT\t.\t.\tDP=1\tGT\t0/1\n")).unwrap();
    let e = run_err(&["GenomicsDBImport", "--genomicsdb-workspace-path", &p(&d, "ws_mnp"), "-L", "20", "-V", &mnp]);
    assert!(e.contains("does not support GVCFs with MNPs. MNP found at 20:700"), "{e}");
    let _ = std::fs::remove_dir_all(d);
}

#[test]
fn tabix_index_equals_gatk() {
    // GATK's own block-gzipped VCFs, indexed here: the same index as GATK wrote (hcc.vcf.gz has 249 records on two contigs)
    for name in ["plumbing/tn.vcf.gz", "plumbing/tn.filtered.vcf.gz", "plumbing/hcc.vcf.gz"] {
        let got = m2_tools::vcf_index::tabix_index_bytes(Path::new(&fx(name))).unwrap();
        let expected = m2_tools::vcf_index::read_bgzf(Path::new(&fx(&format!("{name}.tbi")))).unwrap();
        assert!(got == expected, "{name}.tbi differs");
    }
}

/// A Tribble index split at the fields that name the indexed file: (bytes before the path, path, file size,
/// time stamp, the rest).
fn idx_parts(d: &[u8]) -> (Vec<u8>, String, i64, i64, Vec<u8>) {
    assert_eq!(&d[..4], b"TIDX");
    let end = 12 + d[12..].iter().position(|&b| b == 0).unwrap();
    let num = |o: usize| i64::from_le_bytes(d[o..o + 8].try_into().unwrap());
    (d[..12].to_vec(), String::from_utf8(d[12..end].to_vec()).unwrap(), num(end + 1), num(end + 9), d[end + 17..].to_vec())
}

/// The `.idx` GATK wrote next to its own uncompressed VCFs (`tribble/`: a sparse Mutect2 output with a linear index,
/// a GVCF with an interval-tree index, an output without records, a NuMTFilterTool output; and the indexes GATK
/// IndexFeatureFile made of two of them). An index names the file's path, size and time stamp, so the files are
/// copied and those three fields are compared with the copy.
#[test]
fn tribble_index_equals_gatk() {
    let d = scratch("tribble");
    let mtime_ms = |path: &str| std::fs::metadata(path).unwrap().modified().unwrap().duration_since(std::time::UNIX_EPOCH).unwrap().as_millis() as i64;
    let check = |got: &[u8], expected_file: &str, copy: &str, kind: u8| {
        let (head, path, size, ts, rest) = idx_parts(got);
        let (ehead, _, esize, _, erest) = idx_parts(&std::fs::read(fx(expected_file)).unwrap());
        assert!(head == ehead && rest == erest && size == esize, "{expected_file} differs");
        assert_eq!(head[4], kind, "{expected_file}: index type");
        assert_eq!(path, format!("file://{copy}"));
        assert_eq!(ts, mtime_ms(copy));
    };
    let b37 = [("20".to_string(), 63025520i64), ("21".to_string(), 48129895)];
    // Mutect2 stores the dictionary of the reference (the header has the contigs of the reads); a variant walker
    // that of its input, which is what the header shows
    for (name, dict, kind) in [("sparse.vcf", Some(&b37[..]), 1), ("blocks.g.vcf", Some(&b37[..]), 2), ("empty.vcf", Some(&b37[..]), 2), ("chrM.vcf", None, 1)] {
        let copy = p(&d, name);
        std::fs::copy(fx(&format!("tribble/{name}")), &copy).unwrap();
        let got = m2_tools::tribble_index::tribble_index_bytes(Path::new(&copy), dict, None).unwrap().unwrap();
        check(&got, &format!("tribble/{name}.idx"), &copy, kind);
    }
    // IndexFeatureFile: no dictionary; a .g.vcf gets a linear index with 128 kb bins
    for name in ["sparse.vcf", "blocks.g.vcf"] {
        let copy = p(&d, name);
        run(&["IndexFeatureFile", "-I", &copy]);
        check(&std::fs::read(format!("{copy}.idx")).unwrap(), &format!("tribble/{name}.IndexFeatureFile.idx"), &copy, 1);
    }
    // written by the tools next to an uncompressed output, unless switched off
    let out = p(&d, "numt.vcf");
    run(&["NuMTFilterTool", "-V", &fx("tribble/chrM.vcf"), "--autosomal-coverage", "5.5", "--max-numt-autosomal-copies", "1.5", "-O", &out, "--quiet"]);
    let (head, path, size, ts, rest) = idx_parts(&std::fs::read(format!("{out}.idx")).unwrap());
    assert_eq!((head[4], path, size, ts), (1, format!("file://{out}"), std::fs::metadata(&out).unwrap().len() as i64, mtime_ms(&out)));
    assert!(rest.starts_with(b"\0\0\0\0\0\x05\0\0\0DICT:chrM\016567\0FEATURE_LENGTH_MEAN\0"), "properties");
    run(&["NuMTFilterTool", "-V", &fx("tribble/chrM.vcf"), "--autosomal-coverage", "5.5", "-O", &p(&d, "noidx.vcf"), "--create-output-variant-index", "false", "--quiet"]);
    assert!(!Path::new(&p(&d, "noidx.vcf.idx")).exists());
    let _ = std::fs::remove_dir_all(d);
}

#[test]
fn output_plumbing() {
    let d = scratch("plumbing");
    let normal = "G15512.prenormal.sorted";
    let common = |out: &str| -> Vec<String> { ["-R", &bam("mini.fasta"), "-I", &bam("tumor.bam"), "-I", &bam("normal.bam"), "-normal", normal, "--quiet", "--threads", "2", "-O", out].iter().map(|s| s.to_string()).collect() };
    let run_m2 = |out: &str, extra: &[&str]| {
        let mut a = common(out);
        a.extend(extra.iter().map(|s| s.to_string()));
        run(&a.iter().map(String::as_str).collect::<Vec<_>>());
    };
    // sites only: the whole file (header with assembly-less contig lines of this fixture, eight columns)
    let out = p(&d, "sites_only.vcf");
    run_m2(&out, &["--sites-only-vcf-output", "--create-output-variant-md5"]);
    assert_eq!(vcf_text(&out), vcf_text(&fx("plumbing/sites_only.vcf")));
    assert_eq!(std::fs::read_to_string(format!("{out}.md5")).unwrap(), m2_tools::vcf_index::md5_hex(&std::fs::read(&out).unwrap()));

    // block-gzipped output: content equal to GATK's, readable index, md5 files
    let (out, bamout) = (p(&d, "tn.vcf.gz"), p(&d, "bamout.bam"));
    run_m2(&out, &["-OVM", "--bam-output", &bamout, "--create-output-bam-md5"]);
    assert_eq!(vcf_text(&out), vcf_text(&fx("plumbing/tn.vcf.gz")));
    let tbi = m2_tools::vcf_index::read_bgzf(Path::new(&format!("{out}.tbi"))).unwrap();
    assert_eq!(&tbi[..4], b"TBI\x01");
    assert_eq!(tbi, m2_tools::vcf_index::tabix_index_bytes(Path::new(&out)).unwrap());
    assert_eq!(std::fs::read_to_string(format!("{out}.md5")).unwrap(), m2_tools::vcf_index::md5_hex(&std::fs::read(&out).unwrap()));
    assert_eq!(std::fs::read_to_string(format!("{bamout}.md5")).unwrap(), m2_tools::vcf_index::md5_hex(&std::fs::read(&bamout).unwrap()));

    // FilterMutectCalls reads and writes block-gzipped VCFs; --create-output-variant-index false
    let filtered = p(&d, "tn.filtered.vcf.gz");
    run(&["FilterMutectCalls", "--quiet", "-R", &bam("mini.fasta"), "-V", &out, "-O", &filtered, "--create-output-variant-index", "false"]);
    assert_eq!(vcf_text(&filtered), vcf_text(&fx("plumbing/tn.filtered.vcf.gz")));
    assert!(!Path::new(&format!("{filtered}.tbi")).exists());
    let _ = std::fs::remove_dir_all(d);
}
