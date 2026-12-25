//! Argument handling shared by the companion tools (everything but Mutect2, which has its own parser in `cli.rs`).

use crate::Res;

/// Every argument name the companion-tool parsers match on, with the dashes they are written with there
/// (one spelling per name: a name matched with both spellings is listed once; the test below keeps the list complete).
const KNOWN: &[&str] = &[
    "--QUIET", "--add-output-sam-program-record", "--add-output-vcf-command-line", "--ambig-filter-bases", "--ambig-filter-frac",
    "--api-mono-threshold", "--api-values", "--apply-coverage-ratio-thresholds", "--arguments_file", "--autosomal-coverage", "--bam-output",
    "--black-listed-lanes", "--bwa-index-prefix", "--bwa-mem-index-image", "--cloud-index-prefetch-buffer", "--cloud-prefetch-buffer",
    "--combine-variants-distance", "--contamination-estimate", "--contamination-table", "--convergence-threshold", "--create-output-bam-index",
    "--create-output-bam-md5", "--create-output-variant-index", "--create-output-variant-md5", "--debug-sites-output", "--decimation",
    "--disable-bam-index-caching", "--disable-read-filter", "--disable-sequence-dictionary-validation", "--disable-tool-default-read-filters",
    "--distance-on-haplotype", "--dont-require-soft-clips-both-ends", "--dont-skip-filtered-variants", "--down-sample-size", "--drop-ratio",
    "--error-prob", "--exclude-intervals", "--f-score-beta", "--f1r2-max-depth", "--f1r2-median-mq", "--f1r2-min-bq", "--false-discovery-rate",
    "--filter-too-short", "--filtering-stats", "--force-estimation", "--gatk-config-file", "--gcs-max-retries", "--gcs-project-for-requester-pays",
    "--generate-sites-text-output", "--germline-resource", "--gop-values", "--gp-values", "--help", "--het-to-hom-ratio",
    "--high-coverage-ratio-threshold", "--ignore-variants-starting-outside-interval", "--indel-start-tolerance", "--initial-threshold", "--input",
    "--interval-exclusion-padding", "--interval-merging-rule", "--interval-padding", "--interval-set-rule", "--intervals", "--inverted-read-filter",
    "--keep-intervals", "--keep-read-group", "--keep-reverse-strand-only", "--kmer-size", "--lenient", "--library", "--log-artifact-prior",
    "--log-indel-prior", "--log-snv-prior", "--long-indel-length", "--low-coverage-ratio-threshold", "--low-het-threshold", "--matched-normal",
    "--mate-too-distant-length", "--max-allowed-low-hets", "--max-alt-allele-count", "--max-clipped-bases", "--max-depth", "--max-depth-per-sample",
    "--max-distance", "--max-events-in-haplotype", "--max-events-in-region", "--max-fragment-length", "--max-germline-probability",
    "--max-median-fragment-length-difference", "--max-n-ratio", "--max-numt-autosomal-copies", "--max-period", "--max-read-length",
    "--max-reasonable-fragment-length", "--max-repeats", "--max-soft-clipped-leading-trailing-ratio", "--max-soft-clipped-ratio",
    "--max-variants-per-shard", "--maximum-mapping-quality", "--maximum-population-allele-frequency", "--microbial-mode",
    "--min-aligner-score-difference-per-base", "--min-allele-fraction", "--min-fragment-length", "--min-loci-count", "--min-median-base-quality",
    "--min-median-mapping-quality", "--min-median-read-position", "--min-mismatch-difference-per-base", "--min-read-length", "--min-reads-per-strand",
    "--min-sample-count", "--min-seed-length", "--min-slippage-length", "--minimum-depth", "--minimum-mapping-quality",
    "--minimum-population-allele-frequency", "--minimum-seed-length", "--mitochondria-mode", "--normal-p-value-threshold", "--normal-sample",
    "--num-em-iterations", "--num-regular-contigs", "--orientation-bias-artifact-priors", "--output", "--parallel", "--pcr-slippage-rate",
    "--pileup-padding", "--platform-filter-name", "--quiet", "--read-filter", "--read-filter-expression", "--read-filter-max-hmer", "--read-filter-tag",
    "--read-filter-tag-comp", "--read-filter-tag-op", "--read-group-black-list", "--read-index", "--read-name", "--read-validation-stringency",
    "--ref-padding", "--reference", "--reference-sequence-buffer-size", "--sample", "--sampling-min-mq", "--seconds-between-progress-updates",
    "--seed-split-factor", "--sequence-dictionary", "--shard-size", "--showHidden", "--sites-only-vcf-output", "--smith-waterman", "--split-factor",
    "--stats", "--str-table-path", "--threads", "--threshold-strategy", "--tmp-dir", "--tumor-segmentation", "--unique-alt-read-count",
    "--use-jdk-deflater", "--use-jdk-inflater", "--variant", "--variant-output-filtering", "--verbosity", "--version", "-CIPB", "-CPB", "-DBIC", "-DF",
    "-I", "-Infinity", "-L", "-LE", "-O", "-OBI", "-OBM", "-OVI", "-OVM", "-R", "-RF", "-V", "-VS", "-XL", "-XRF", "-bamout", "-encode", "--use-url-encoding", "-gcs-retries", "-h",
    "-imr", "-index", "-inf", "-ip", "-isr", "-ixp", "-jdk-deflater", "-jdk-inflater", "-matched", "-max-af", "-md", "-min-af", "-normal", "-ob-priors",
    "-segments", "-str", "-unique",
    // GenomicsDBImport
    "--merge-input-intervals", "--overwrite-existing-genomicsdb-workspace", "--genomicsdb-shared-posixfs-optimizations", "--consolidate", "--validate-sample-name-map", "--bypass-feature-reader", "--genomicsdb-use-gcs-hdfs-connector", "--genomicsdb-workspace-path", "--sample-name-map", "--reader-threads", "--max-num-intervals-to-import-in-parallel", "--genomicsdb-vcf-buffer-size", "--genomicsdb-segment-size", "--batch-size", "--genomicsdb-update-workspace-path", "--merge-contigs-into-num-partitions", "--header", "--avoid-nio", "--output-interval-list-to-file",
];

/// GATK (Barclay) takes every argument name with one or two dashes (`--R`, `-variant`, `--stats`); the parsers
/// of the companion tools match one spelling. Rewrites the other spelling to the one they know.
pub fn normalize_dashes(argv: Vec<String>) -> Vec<String> {
    argv.into_iter().map(|tok| {
        if !tok.starts_with('-') || KNOWN.contains(&tok.as_str()) { return tok; }
        let bare = tok.trim_start_matches('-');
        if tok.len() - bare.len() > 2 || bare.is_empty() { return tok; }
        match KNOWN.iter().find(|k| k.trim_start_matches('-') == bare) { Some(k) => k.to_string(), None => tok }
    }).collect()
}

/// The arguments of the running tool (after the tool name), in the spelling the parsers know.
pub fn argv() -> Vec<String> {
    normalize_dashes(crate::argv::args().skip(2).collect())
}

/// Engine arguments without effect on the tools of `tools_cmd.rs`: (name, takes a value). Booleans take an optional
/// `true` / `false`.
const NO_EFFECT: &[(&str, bool)] = &[
    ("--gatk-config-file", true), ("--gcs-max-retries", true), ("-gcs-retries", true), ("--gcs-project-for-requester-pays", true),
    ("--QUIET", false), ("--tmp-dir", true), ("--use-jdk-deflater", false), ("-jdk-deflater", false), ("--use-jdk-inflater", false), ("-jdk-inflater", false),
    ("--verbosity", true), ("--showHidden", false),
    ("--add-output-sam-program-record", false), ("--add-output-vcf-command-line", false), ("--cloud-index-prefetch-buffer", true), ("-CIPB", true),
    ("--cloud-prefetch-buffer", true), ("-CPB", true), ("--create-output-bam-index", false), ("-OBI", false), ("--create-output-bam-md5", false), ("-OBM", false),
    ("--create-output-variant-index", false), ("-OVI", false), ("--create-output-variant-md5", false), ("-OVM", false),
    ("--disable-bam-index-caching", false), ("-DBIC", false), ("--disable-sequence-dictionary-validation", false),
    ("--lenient", false), ("-LE", false), ("--read-validation-stringency", true), ("-VS", true), ("--seconds-between-progress-updates", true),
];

/// Expands `--arguments_file` and drops the engine arguments that change nothing in the tools of `tools_cmd.rs`.
pub fn drop_engine_args(argv: &[String]) -> Res<Vec<String>> {
    let argv = normalize_dashes(crate::cli::expand_arguments_files(argv.to_vec())?);
    let mut out = Vec::with_capacity(argv.len());
    let mut it = argv.into_iter().peekable();
    while let Some(k) = it.next() {
        let bare = k.trim_start_matches('-');
        match NO_EFFECT.iter().find(|x| x.0.trim_start_matches('-') == bare && k.len() - bare.len() <= 2 && k.starts_with('-')) {
            Some(&(_, true)) => { it.next().ok_or_else(|| format!("missing value for {k}"))?; }
            Some(_) => { if it.peek().is_some_and(|v| matches!(v.to_ascii_lowercase().as_str(), "true" | "false" | "t" | "f")) { it.next(); } }
            None => out.push(k),
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every `"-x"` / `"--xyz"` literal of the companion-tool parsers is in `KNOWN`.
    #[test]
    fn known_names_are_complete() {
        for src in [include_str!("tools_cmd.rs"), include_str!("filter_cmd.rs"), include_str!("faa_cmd.rs")] {
            for lit in src.split('"').skip(1).step_by(2) {
                let bare = lit.trim_start_matches('-');
                let is_name = lit.starts_with('-') && lit.len() - bare.len() <= 2 && bare.chars().next().is_some_and(|c| c.is_ascii_alphabetic()) && bare.chars().all(|c| c.is_ascii_alphanumeric() || c == '-' || c == '_');
                assert!(!is_name || KNOWN.iter().any(|k| k.trim_start_matches('-') == bare), "{lit} is missing from KNOWN in tool_args.rs");
            }
        }
    }

    #[test]
    fn either_number_of_dashes() {
        let v = |a: &[&str]| normalize_dashes(a.iter().map(|s| s.to_string()).collect());
        assert_eq!(v(&["--R", "x.fa", "-variant", "a.vcf", "--stats", "s", "-5", "--no-such"]), ["-R", "x.fa", "--variant", "a.vcf", "--stats", "s", "-5", "--no-such"]);
        assert_eq!(drop_engine_args(&["-I".into(), "a".into(), "-verbosity".into(), "INFO".into(), "--QUIET".into(), "false".into(), "--tmp-dir".into(), "/t".into()]).unwrap(), ["-I", "a"]);
    }
}
