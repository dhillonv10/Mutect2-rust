//! `mutect2-rs FilterMutectCalls ...` and `mutect2-rs LearnReadOrientationModel ...`
//! (argument parsing only; the ports live in the `m2-filter` crate).

use m2_filter::engine::{run_filter_mutect_calls, FilterArgs, RefSource, Strategy};
use std::path::PathBuf;

type Res<T> = Result<T, Box<dyn std::error::Error>>;

const FILTER_USAGE: &str = "mutect2-rs FilterMutectCalls - port of GATK FilterMutectCalls\n\n\
usage: mutect2-rs FilterMutectCalls -R ref.fasta -V unfiltered.vcf -O filtered.vcf [options]\n\n\
  -R, --reference FILE                     indexed FASTA (only read when orientation priors are given)\n\
  -V, --variant FILE                       unfiltered Mutect2 VCF (plain or .gz)\n\
  -O, --output FILE                        filtered VCF (.gz for gzip)\n\
  --stats FILE                             Mutect2 stats file (default: <variant>.stats)\n\
  --sites-only-vcf-output, --create-output-variant-index BOOL (.tbi of a .vcf.gz), --create-output-variant-md5\n\
  --filtering-stats FILE                   output stats table (default: <output>.filteringStats.tsv)\n\
  --contamination-table FILE               CalculateContamination table (repeatable)\n\
  --tumor-segmentation FILE                CalculateContamination segmentation (repeatable)\n\
  -ob-priors, --orientation-bias-artifact-priors FILE   LearnReadOrientationModel tar.gz (repeatable)\n\
  --mitochondria-mode | --microbial-mode\n\
  --threshold-strategy CONSTANT|FALSE_DISCOVERY_RATE|OPTIMAL_F_SCORE   (default OPTIMAL_F_SCORE)\n\
  --f-score-beta X (1.0)  --false-discovery-rate X (0.05)  --initial-threshold X (0.1)\n\
  --max-events-in-region N (3)  --max-events-in-haplotype N (2)  --max-alt-allele-count N (1)\n\
  --unique-alt-read-count N (0)  --min-median-mapping-quality N (30)  --min-median-base-quality N (20)\n\
  --max-median-fragment-length-difference N (10000)  --min-median-read-position N (1)\n\
  --max-n-ratio X (Infinity)  --min-reads-per-strand N (0)  --min-allele-fraction X (0)\n\
  --contamination-estimate X (0)  --log-snv-prior X  --log-indel-prior X  --log-artifact-prior X\n\
  --normal-p-value-threshold X (0.001)  --min-slippage-length N (8)  --pcr-slippage-rate X (0.1)\n\
  --distance-on-haplotype N (100)  --long-indel-length N (5)\n\
  --quiet\n";

fn num<T: std::str::FromStr>(k: &str, v: String) -> Res<T> {
    // Java accepts "Infinity"/"NaN" spellings for doubles
    let s = match v.as_str() {
        "Infinity" | "+Infinity" => "inf".to_string(),
        "-Infinity" => "-inf".to_string(),
        _ => v.clone(),
    };
    s.parse::<T>().map_err(|_| format!("bad value '{v}' for {k}").into())
}

/// Runs the subcommand named by the first argument, if it is one of this module's tools.
pub fn dispatch() -> Option<Res<()>> {
    let argv: Vec<String> = std::env::args().skip(2).collect();
    match std::env::args().nth(1).as_deref() {
        Some("FilterMutectCalls") => Some(filter_mutect_calls(&argv)),
        Some("LearnReadOrientationModel") => Some(learn_read_orientation_model(&argv)),
        _ => None,
    }
}

/// `mutect2-rs FilterMutectCalls <args>`
pub fn filter_mutect_calls(argv: &[String]) -> Res<()> {
    let mut a = FilterArgs::default();
    let (mut reference, mut variant, mut output, mut stats, mut filtering_stats) = (None::<String>, None::<String>, None::<String>, None::<String>, None::<String>);
    let mut quiet = false;
    let mut it = argv.iter().cloned();
    while let Some(k) = it.next() {
        let mut val = || it.next().ok_or_else(|| format!("missing value for {k}"));
        match k.as_str() {
            "-R" | "--reference" => reference = Some(val()?),
            "-V" | "--variant" => variant = Some(val()?),
            "-O" | "--output" => output = Some(val()?),
            "-stats" | "--stats" => stats = Some(val()?),
            "--filtering-stats" => filtering_stats = Some(val()?),
            "--contamination-table" => a.contamination_tables.push(PathBuf::from(val()?)),
            "--tumor-segmentation" => a.tumor_segmentation_tables.push(PathBuf::from(val()?)),
            "-ob-priors" | "--orientation-bias-artifact-priors" => a.read_orientation_prior_tar_gzs.push(PathBuf::from(val()?)),
            "--mitochondria-mode" => a.mitochondria = true,
            "--microbial-mode" => a.microbial = true,
            "--threshold-strategy" => {
                a.threshold_strategy = match val()?.as_str() {
                    "CONSTANT" => Strategy::Constant,
                    "FALSE_DISCOVERY_RATE" => Strategy::FalseDiscoveryRate,
                    "OPTIMAL_F_SCORE" => Strategy::OptimalFScore,
                    o => return Err(format!("unknown threshold strategy {o}").into()),
                }
            }
            "--f-score-beta" => a.f_score_beta = num(&k, val()?)?,
            "--false-discovery-rate" => a.max_false_discovery_rate = num(&k, val()?)?,
            "--initial-threshold" => a.initial_posterior_threshold = num(&k, val()?)?,
            "--max-events-in-region" => a.max_events_in_region = num(&k, val()?)?,
            "--max-events-in-haplotype" => a.max_events_in_haplotype = num(&k, val()?)?,
            "--max-alt-allele-count" => a.num_alt_alleles_threshold = num(&k, val()?)?,
            "-unique" | "--unique-alt-read-count" => a.unique_alt_read_count = num(&k, val()?)?,
            "--min-median-mapping-quality" => a.min_median_mapping_quality = num(&k, val()?)?,
            "--min-median-base-quality" => a.min_median_base_quality = num(&k, val()?)?,
            "--max-median-fragment-length-difference" => a.max_median_fragment_length_difference = num(&k, val()?)?,
            "--min-median-read-position" => a.min_median_read_position = num(&k, val()?)?,
            "--max-n-ratio" => a.n_ratio = num(&k, val()?)?,
            "--min-reads-per-strand" => a.min_reads_on_each_strand = num(&k, val()?)?,
            "--min-allele-fraction" => a.min_af = num(&k, val()?)?,
            "--contamination-estimate" => a.contamination_estimate = num(&k, val()?)?,
            "--log-snv-prior" => a.log_snv_prior = Some(num(&k, val()?)?),
            "--log-indel-prior" => a.log_indel_prior = Some(num(&k, val()?)?),
            "--log-artifact-prior" => a.initial_log_prior_of_variant_versus_artifact = num(&k, val()?)?,
            "--normal-p-value-threshold" => a.normal_pileup_p_value_threshold = num(&k, val()?)?,
            "--min-slippage-length" => a.min_slippage_length = num(&k, val()?)?,
            "--pcr-slippage-rate" => a.slippage_rate = num(&k, val()?)?,
            "--distance-on-haplotype" => a.max_distance_to_filtered_call_on_same_haplotype = num(&k, val()?)?,
            "--long-indel-length" => a.long_indel_length = num(&k, val()?)?,
            // [tools] acted on by out_cmd.rs
            "--sites-only-vcf-output" | "--create-output-variant-index" | "-OVI" | "--create-output-variant-md5" | "-OVM" => {
                if it.clone().next().is_some_and(|v| matches!(v.to_ascii_lowercase().as_str(), "true" | "false" | "t" | "f")) {
                    it.next();
                }
            }
            "--quiet" => quiet = true,
            "-h" | "--help" => {
                print!("{FILTER_USAGE}");
                return Ok(());
            }
            o => return Err(format!("unknown argument {o}\n\n{FILTER_USAGE}").into()),
        }
    }
    let variant = variant.ok_or_else(|| format!("-V is required\n\n{FILTER_USAGE}"))?;
    let output = output.ok_or_else(|| format!("-O is required\n\n{FILTER_USAGE}"))?;
    if a.f_score_beta < 0.0 || a.max_false_discovery_rate < 0.0 {
        return Err("--f-score-beta and --false-discovery-rate must be non-negative".into());
    }
    let t0 = std::time::Instant::now();

    let stats_path = PathBuf::from(stats.unwrap_or_else(|| format!("{variant}.stats")));
    if !stats_path.exists() {
        return Err(format!("Mutect stats table {} not found.  When Mutect2 outputs a file calls.vcf it also creates a calls.vcf.stats file.", stats_path.display()).into());
    }
    let callable = m2_filter::tables::read_callable_sites(&stats_path).map_err(|e| e.to_string())?;
    let input = m2_filter::vcf::read_vcf(std::path::Path::new(&variant)).map_err(|e| e.to_string())?;

    let mut reference_handle = match (&reference, a.read_orientation_prior_tar_gzs.is_empty()) {
        (Some(r), false) => Some(m2_core::reference::Reference::open(r)?),
        (None, false) => return Err("-R is required with --orientation-bias-artifact-priors".into()),
        _ => None,
    };
    let cmdline = format!("##Mutect2RsCommandLine=<ID=FilterMutectCalls,Version=\"{}\",CommandLine=\"{}\">", env!("CARGO_PKG_VERSION"), std::env::args().collect::<Vec<_>>().join(" ").replace('"', "'"));
    let stats_out = PathBuf::from(filtering_stats.unwrap_or_else(|| format!("{output}.filteringStats.tsv")));
    let summary = run_filter_mutect_calls(&input, &a, callable, reference_handle.as_mut().map(|r| r as &mut dyn RefSource), &[cmdline], std::path::Path::new(&output), &stats_out).map_err(|e| e.to_string())?;
    let out_opts = crate::out_cmd::OutOpts::from_env();
    if out_opts.sites_only {
        crate::out_cmd::make_sites_only(&output)?;
    }
    out_opts.finish_vcf(&output)?;
    if !quiet {
        for w in &summary.warnings {
            eprintln!("mutect2-rs: warning: {w}");
        }
        eprintln!("[{:8.2}s] FilterMutectCalls: {} records, {} PASS, threshold {:.3} -> {output}", t0.elapsed().as_secs_f64(), summary.records, summary.passing, summary.threshold);
    }
    Ok(())
}

const LEARN_USAGE: &str = "mutect2-rs LearnReadOrientationModel - port of GATK LearnReadOrientationModel\n\n\
usage: mutect2-rs LearnReadOrientationModel -I f1r2.tar.gz [-I ...] -O artifact-priors.tar.gz [options]\n\n\
  -I, --input FILE               tar.gz written by Mutect2 --f1r2-tar-gz / CollectF1R2Counts (repeatable)\n\
  -O, --output FILE              tar.gz of artifact prior tables (for FilterMutectCalls -ob-priors)\n\
  --convergence-threshold X      (1e-4)\n\
  --num-em-iterations N          (20)\n\
  --max-depth N                  (200)\n\
  --quiet\n";

/// `mutect2-rs LearnReadOrientationModel <args>`
pub fn learn_read_orientation_model(argv: &[String]) -> Res<()> {
    let mut p = m2_filter::learn::LearnParams::default();
    let mut inputs: Vec<PathBuf> = Vec::new();
    let mut output = None::<String>;
    let mut quiet = false;
    let mut it = argv.iter().cloned();
    while let Some(k) = it.next() {
        let mut val = || it.next().ok_or_else(|| format!("missing value for {k}"));
        match k.as_str() {
            "-I" | "--input" => inputs.push(PathBuf::from(val()?)),
            "-O" | "--output" => output = Some(val()?),
            "--convergence-threshold" => p.convergence_threshold = num(&k, val()?)?,
            "--num-em-iterations" => p.max_em_iterations = num(&k, val()?)?,
            "--max-depth" => p.max_depth = num(&k, val()?)?,
            "--quiet" => quiet = true,
            "-h" | "--help" => {
                print!("{LEARN_USAGE}");
                return Ok(());
            }
            o => return Err(format!("unknown argument {o}\n\n{LEARN_USAGE}").into()),
        }
    }
    let output = output.ok_or_else(|| format!("-O is required\n\n{LEARN_USAGE}"))?;
    if inputs.is_empty() {
        return Err(format!("-I is required\n\n{LEARN_USAGE}").into());
    }
    let t0 = std::time::Instant::now();
    let log = m2_filter::learn::run_learn_read_orientation_model(&inputs, std::path::Path::new(&output), &p).map_err(|e| e.to_string())?;
    if !quiet {
        for l in &log {
            eprintln!("{l}");
        }
        eprintln!("[{:8.2}s] LearnReadOrientationModel -> {output}", t0.elapsed().as_secs_f64());
    }
    Ok(())
}
