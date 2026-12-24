//! End-to-end tests of the optional Mutect2 features against outputs of GATK 4.6.1.0 on a small fixture.
//!
//! `tests/data`: `mini.fasta` has two contigs cut out of b37 chromosome 20 (`20` = 20:41258001-41268000,
//! `21` = 20:10000001-10007000); `tumor.bam` / `normal.bam` are the reads of DREAM set 3 in the first window,
//! `oa.bam` the NA12878 WGS reads of the second window with synthetic `OA` / `XM` tags (as written by
//! `AddOriginalAlignmentTags`). `expected/<case>.vcf` are the non-`##` lines of the VCF that
//! `gatk Mutect2 -R mini.fasta <args of the case>` writes and `expected/<case>.stats` its `.stats` file.

use std::path::{Path, PathBuf};
use std::process::Command;

fn data() -> PathBuf { Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data") }

/// Runs `mutect2-rs -R mini.fasta <args>` in the fixture directory; returns the non-header lines and the stats.
fn run(case: &str, args: &[&str]) -> (String, String) {
    let out = std::env::temp_dir().join(format!("mutect2-rs-test-{}-{case}.vcf", std::process::id()));
    let status = Command::new(env!("CARGO_BIN_EXE_mutect2-rs"))
        .current_dir(data())
        .args(["-R", "mini.fasta", "--quiet", "--threads", "2", "-O"]).arg(&out).args(args)
        .status().expect("cannot run mutect2-rs");
    assert!(status.success(), "{case}: mutect2-rs failed");
    let vcf = std::fs::read_to_string(&out).unwrap();
    let stats_path = PathBuf::from(format!("{}.stats", out.display()));
    let stats = std::fs::read_to_string(&stats_path).unwrap();
    let _ = std::fs::remove_file(&out);
    let _ = std::fs::remove_file(&stats_path);
    (vcf.lines().filter(|l| !l.starts_with("##")).map(|l| format!("{l}\n")).collect(), stats)
}

fn check(case: &str, args: &[&str]) {
    let (vcf, stats) = run(case, args);
    let expected = std::fs::read_to_string(data().join(format!("expected/{case}.vcf"))).unwrap();
    if vcf != expected {
        for (i, (a, b)) in vcf.lines().zip(expected.lines()).enumerate() {
            assert_eq!(a, b, "{case}: record line {i} differs from GATK");
        }
        panic!("{case}: {} lines, GATK has {}", vcf.lines().count(), expected.lines().count());
    }
    assert_eq!(stats, std::fs::read_to_string(data().join(format!("expected/{case}.stats"))).unwrap(), "{case}: stats differ");
}

const TN: &[&str] = &["-I", "tumor.bam", "-I", "normal.bam", "-normal", "G15512.prenormal.sorted"];
const OA: &[&str] = &["-I", "oa.bam", "-L", "21"];
fn with(base: &[&'static str], extra: &[&'static str]) -> Vec<&'static str> { base.iter().chain(extra).copied().collect() }

#[test]
fn force_calling_tumor_normal() {
    // called and uncalled SNVs, indels, an MNP, multi-allelic records, two records at one position, a long
    // deletion, a monomorphic record, a site without coverage; filtered records are skipped
    check("force_call_tn", &with(TN, &["--alleles", "alleles.vcf"]));
}

#[test]
fn force_calling_filtered_alleles_tumor_only() {
    check("force_call_filtered_to", &["-I", "tumor.bam", "--alleles", "alleles.vcf", "--force-call-filtered-alleles"]);
}

#[test]
fn mitochondria_mode_with_original_alignment_tags() {
    let (vcf, _) = run("mito_oa_ocm", &with(OA, &["--mitochondria-mode"]));
    assert!(vcf.contains(";OCM=28;"), "the fixture has records with OCM > 0");
    check("mito_oa", &with(OA, &["--mitochondria-mode"]));
}

#[test]
fn assembly_arguments() {
    check("flags_assembly", &with(OA, &["--disable-adaptive-pruning", "--min-pruning", "3", "--kmer-size", "15", "--kmer-size", "31", "--min-base-quality-score", "15",
        "--min-dangling-branch-length", "2", "--max-num-haplotypes-in-population", "16", "--dont-use-soft-clipped-bases"]));
}

#[test]
fn likelihood_and_genotyping_arguments() {
    check("flags_likelihood", &with(OA, &["--pcr-indel-model", "AGGRESSIVE", "--base-quality-score-threshold", "22", "--pair-hmm-gap-continuation-penalty", "8",
        "--phred-scaled-global-read-mismapping-rate", "35", "--independent-mates", "--tumor-lod-to-emit", "4", "--max-mnp-distance", "3",
        "-DF", "NotDuplicateReadFilter", "--minimum-mapping-quality", "30"]));
}

#[test]
fn interval_and_active_region_arguments() {
    check("flags_regions", &["-I", "oa.bam", "-L", "21:500-3000", "-L", "21:3400-6500", "-XL", "21:2000-2300", "--interval-padding", "100",
        "--assembly-region-padding", "60", "--max-assembly-region-size", "150", "--min-assembly-region-size", "30", "--active-probability-threshold", "0.01",
        "--initial-tumor-lod", "3", "--max-reads-per-alignment-start", "10", "--downsampling-stride", "2", "--max-suspicious-reads-per-alignment-start", "3",
        "--pcr-snv-qual", "30", "--pcr-indel-qual", "20", "--af-of-alleles-not-in-resource", "0.001"]);
}

#[test]
fn tumor_normal_arguments() {
    check("flags_tn", &with(TN, &["--normal-lod", "0.5", "--tumor-lod-to-emit", "1", "--initial-tumor-lod", "0.5", "--recover-all-dangling-branches",
        "--pruning-lod-threshold", "1.0", "--adaptive-pruning-initial-error-rate", "0.01", "--genotype-germline-sites", "--annotation", "OriginalAlignment"]));
}

#[test]
fn all_annotations() {
    // every annotation GATK has, tumor-normal and tumor-only
    check("ann_all_tn", &with(TN, &["--enable-all-annotations"]));
    check("ann_all_oa", &with(OA, &["--enable-all-annotations"]));
}

#[test]
fn annotation_groups_without_the_defaults() {
    // without StrandBiasBySample: AS_FS / AS_SOR are emitted, AD is the rounded effective count
    check("ann_groups_tn", &with(TN, &["--disable-tool-default-annotations", "-G", "StandardAnnotation", "-G", "AS_StandardAnnotation", "-A", "AllelePseudoDepth",
        "-A", "AssemblyComplexity", "-A", "BaseQualityHistogram"]));
}

#[test]
fn read_filter_chain() {
    check("rf_chain_tn", &with(TN, &["-RF", "ProperlyPairedReadFilter", "-RF", "FragmentLengthReadFilter", "--max-fragment-length", "450", "-XRF", "ReadStrandFilter",
        "--keep-reverse-strand-only", "true", "-DF", "NotDuplicateReadFilter", "-RF", "OverclippedReadFilter", "--filter-too-short", "60",
        "-RF", "MateOnSameContigOrNoMappedMateReadFilter"]));
    check("rf_only_tn", &with(TN, &["--disable-tool-default-read-filters", "-RF", "MappedReadFilter", "-RF", "MappingQualityReadFilter", "--minimum-mapping-quality", "30",
        "-RF", "NotDuplicateReadFilter", "-RF", "GoodCigarReadFilter"]));
}

#[test]
fn read_filters_on_tags() {
    check("rf_tags_oa", &with(OA, &["-RF", "ReadTagValueFilter", "--read-filter-tag", "XM", "--read-filter-tag-comp", "20.5", "--read-filter-tag-op", "GREATER",
        "-RF", "JexlExpressionReadTagValueFilter", "--read-filter-expression", "RG != '20GAV.1' && XM >= 21", "-RF", "SoftClippedReadFilter",
        "--max-soft-clipped-ratio", "0.2", "-RF", "ReadGroupBlackListReadFilter", "--read-group-black-list", "ID:20GAV.2", "-DF", "MappingQualityReadFilter"]));
}

#[test]
fn engine_interval_arguments() {
    // --arguments_file (-L literal + -L VCF file, INTERSECTION, padding, OVERLAPPING_ONLY), -XL, accepted no-ops
    check("eng_rules_oa", &["-I", "oa.bam", "--arguments_file", "engine.args", "-XL", "21:2470", "--tumor-sample", "x", "--lenient",
        "--disable-sequence-dictionary-validation", "--sequence-dictionary", "mini.dict"]);
    // abutting intervals kept apart, chr:start+, unmapped
    check("eng_abut_oa", &["-I", "oa.bam", "-L", "21:1-2470", "-L", "21:2471-4300", "-L", "21:6000+", "-L", "unmapped", "-imr", "OVERLAPPING_ONLY"]);
}

#[test]
fn sharded_output_without_command_line() {
    let dir = std::env::temp_dir().join(format!("mutect2-rs-shard-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let out = dir.join("out.vcf");
    let status = Command::new(env!("CARGO_BIN_EXE_mutect2-rs")).current_dir(data())
        .args(["-R", "mini.fasta", "--quiet", "-I", "oa.bam", "-L", "21", "--max-variants-per-shard", "20", "--add-output-vcf-command-line", "false", "-O"]).arg(&out)
        .status().unwrap();
    assert!(status.success());
    assert!(!out.exists(), "ShardingVCFWriter leaves no unsharded file");
    let mut records = 0;
    for i in 0.. {
        let shard = dir.join(format!("out.shard_{i:05}.vcf.gz"));
        if !shard.exists() { assert!(i >= 3, "46 records in shards of 20"); break; }
        assert!(dir.join(format!("out.shard_{i:05}.vcf.gz.tbi")).exists());
        let text = String::from_utf8(Command::new("gzip").arg("-dc").arg(&shard).output().unwrap().stdout).unwrap();
        assert!(text.starts_with("##fileformat=VCF") && !text.contains("CommandLine") && !text.contains("##source="));
        let n = text.lines().filter(|l| !l.starts_with('#')).count();
        assert!(n <= 20 && n > 0);
        records += n;
    }
    assert_eq!(records, 46);
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn unsupported_arguments_are_rejected() {
    // (every argument of GATK's Mutect2 is ported or accepted; what is left to reject are bad values and names)
    for bad in [&["--mutect3-dataset-mode", "x"][..], &["--no-such-argument"], &["--flow-mode", "FAST"]] {
        let out = Command::new(env!("CARGO_BIN_EXE_mutect2-rs")).current_dir(data())
            .args(["-R", "mini.fasta", "-I", "tumor.bam", "-O", "/dev/null"]).args(bad).output().unwrap();
        assert!(!out.status.success(), "{bad:?} must fail");
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(err.contains("bad value") || err.contains("unknown argument"), "{bad:?}: {err}");
    }
}
