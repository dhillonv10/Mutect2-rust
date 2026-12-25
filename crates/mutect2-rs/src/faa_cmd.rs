//! `mutect2-rs FilterAlignmentArtifacts ...` and `mutect2-rs BwaMemIndexImageCreator ...` (argument parsing
//! only; the ports live in the `m2-realign` and `m2-bwa` crates).

use m2_realign::{run_filter_alignment_artifacts, FaaArgs};
use std::path::{Path, PathBuf};

type Res<T> = Result<T, Box<dyn std::error::Error>>;

fn num<T: std::str::FromStr>(k: &str, v: String) -> Res<T> {
    v.parse::<T>().map_err(|_| format!("bad value '{v}' for {k}").into())
}

/// Runs the subcommand named by the first argument, if it is one of this module's tools.
pub fn dispatch() -> Option<Res<()>> {
    let argv: Vec<String> = crate::tool_args::argv();
    match crate::argv::args().nth(1).as_deref() {
        Some("FilterAlignmentArtifacts") => Some(filter_alignment_artifacts(&argv)),
        Some("BwaMemIndexImageCreator") => Some(bwa_mem_index_image_creator(&argv)),
        Some("NuMTFilterTool") => Some(mito_tool(&argv, true)),
        Some("MTLowHeteroplasmyFilterTool") => Some(mito_tool(&argv, false)),
        _ => None,
    }
}

const FAA_USAGE: &str = "mutect2-rs FilterAlignmentArtifacts - port of GATK FilterAlignmentArtifacts\n\n\
usage: mutect2-rs FilterAlignmentArtifacts -R ref.fasta -V filtered.vcf -I tumor.bam --bwa-mem-index-image ref.img -O out.vcf [options]\n\n\
  -R, --reference FILE                     indexed FASTA the reads are aligned to\n\
  -V, --variant FILE                       VCF (FilterMutectCalls output; plain or .gz; repeatable: the files are merged by position\n\
                                           and, as in GATK, the output header then has no sample columns)\n\
  -I, --input FILE                         BAM/CRAM Mutect2 was run on (repeatable)\n\
  -index, --bwa-mem-index-image FILE       BWA-MEM index image (BwaMemIndexImageCreator)\n\
  -O, --output FILE                        output VCF (.gz for block gzip)\n\
  -bamout, --bam-output FILE               the reads supporting each variant realigned to their best assembled haplotype, and the\n\
                                           haplotypes (GATK 4.6.1.0 leaves this file empty because it never closes it)\n\
  --add-output-sam-program-record BOOL     @PG record of this tool in the --bam-output header (true)\n\
  -L, --intervals X  -XL, --exclude-intervals X  -ip, --interval-padding N  -ixp, --interval-exclusion-padding N\n\
  -isr, --interval-set-rule UNION|INTERSECTION  -imr, --interval-merging-rule ALL|OVERLAPPING_ONLY\n\
                                           only variants overlapping these intervals\n\
  --ignore-variants-starting-outside-interval\n\
  --dont-skip-filtered-variants            also realign (and write) variants that are already filtered\n\
  --indel-start-tolerance N (5)\n\
  --max-reasonable-fragment-length N (100000)\n\
  --min-aligner-score-difference-per-base X (0.2)\n\
  --min-mismatch-difference-per-base X (0.02)\n\
  --num-regular-contigs N (250000)\n\
  --minimum-seed-length N (14)  --drop-ratio X (0.2)  --seed-split-factor X (0.5)\n\
  --combine-variants-distance N (1000)  --max-distance N (10000)\n\
  -RF, --read-filter NAME  -XRF, --inverted-read-filter NAME  -DF, --disable-read-filter NAME\n\
  --disable-tool-default-read-filters  and the arguments of the read filters, as in Mutect2 (mutect2-rs --help)\n\
  --kmer-size N, --ref-padding N, --smith-waterman X   accepted without effect, as in GATK\n\
  --quiet\n";

/// `--add-output-sam-program-record [true|false]` (an engine argument the other tools drop; here it decides the
/// `@PG` record of the `--bam-output` header). Returns the value and the remaining arguments.
fn take_program_record_flag(argv: Vec<String>) -> (bool, Vec<String>) {
    let mut on = true;
    let mut out = Vec::with_capacity(argv.len());
    let mut it = argv.into_iter().peekable();
    while let Some(k) = it.next() {
        if k == "--add-output-sam-program-record" || k == "-add-output-sam-program-record" {
            on = match it.peek().map(|v| v.to_ascii_lowercase()) {
                Some(v) if matches!(v.as_str(), "true" | "false" | "t" | "f") => {
                    it.next();
                    v.starts_with('t')
                }
                _ => true,
            };
        } else {
            out.push(k);
        }
    }
    (on, out)
}

/// Drops `--sites-only-vcf-output [BOOL]` (read by `OutOpts::from_env`; the other output arguments are engine
/// arguments that `drop_engine_args` removes).
fn drop_output_args(argv: &[String]) -> Vec<String> {
    let mut out = Vec::with_capacity(argv.len());
    let mut it = argv.iter().peekable();
    while let Some(k) = it.next() {
        if k == "--sites-only-vcf-output" || k == "-sites-only-vcf-output" {
            if it.peek().is_some_and(|v| matches!(v.to_ascii_lowercase().as_str(), "true" | "false" | "t" | "f")) {
                it.next();
            }
        } else {
            out.push(k.clone());
        }
    }
    out
}

/// After the VCF of a variant walker is closed: `--sites-only-vcf-output`, the index and the md5 file. The Tribble
/// index of an uncompressed output stores the dictionary of the driving variants (the `##contig` lines), else the
/// reference's (`VariantWalkerBase.getBestAvailableSequenceDictionary`).
fn finish_output(out_opts: &crate::out_cmd::OutOpts, output: &str, reference: Option<&str>) -> Res<()> {
    if out_opts.sites_only {
        crate::out_cmd::make_sites_only(output)?;
    }
    out_opts.finish_vcf_with_dict(output, None, crate::out_cmd::best_available_dictionary(None, reference).as_deref())
}

/// `mutect2-rs FilterAlignmentArtifacts <args>`
pub fn filter_alignment_artifacts(argv: &[String]) -> Res<()> {
    let mut a = FaaArgs::default();
    let (mut reference, mut output, mut image, mut bam_output) = (None::<String>, None::<String>, None::<String>, None::<String>);
    let mut variants: Vec<String> = Vec::new();
    let mut inputs: Vec<PathBuf> = Vec::new();
    let (mut interval_specs, mut exclude_specs): (Vec<String>, Vec<String>) = (Vec::new(), Vec::new());
    let (mut interval_padding, mut interval_exclusion_padding) = (0i64, 0i64);
    let mut interval_rules = m2_tools::intervals::IntervalRules::default();
    let mut quiet = false;
    let out_opts = crate::out_cmd::OutOpts::from_env();
    let (program_record, argv) = take_program_record_flag(crate::cli::expand_arguments_files(argv.to_vec())?);
    let argv = drop_output_args(&crate::tool_args::drop_engine_args(&argv)?);
    let (rf, argv) = m2_active::read_filters::ToolReadFilters::extract(&argv, Default::default())?;
    let mut it = argv.iter().cloned();
    while let Some(k) = it.next() {
        let mut val = || it.next().ok_or_else(|| format!("missing value for {k}"));
        match k.as_str() {
            "-R" | "--reference" => reference = Some(val()?),
            "-V" | "--variant" => variants.push(val()?),
            "-O" | "--output" => output = Some(val()?),
            "-I" | "--input" => inputs.push(PathBuf::from(val()?)),
            "-index" | "--bwa-mem-index-image" => image = Some(val()?),
            "-bamout" | "--bam-output" => bam_output = Some(val()?),
            "-L" | "--intervals" => interval_specs.push(val()?),
            "-XL" | "--exclude-intervals" => exclude_specs.push(val()?),
            "-ip" | "--interval-padding" => interval_padding = num(&k, val()?)?,
            "-ixp" | "--interval-exclusion-padding" => interval_exclusion_padding = num(&k, val()?)?,
            "-isr" | "--interval-set-rule" | "-imr" | "--interval-merging-rule" => {
                interval_rules.parse_arg(&k, &mut val).map_err(|e| e.to_string())?;
            }
            "--ignore-variants-starting-outside-interval" => a.ignore_variants_starting_outside_interval = true,
            "--dont-skip-filtered-variants" => a.dont_skip_filtered_variants = true,
            "--indel-start-tolerance" => a.indel_start_tolerance = num(&k, val()?)?,
            "--max-reasonable-fragment-length" => a.max_reasonable_fragment_length = num(&k, val()?)?,
            "--min-aligner-score-difference-per-base" => a.min_aligner_score_difference_per_base = num(&k, val()?)?,
            "--min-mismatch-difference-per-base" => a.min_mismatch_difference_per_base = num(&k, val()?)?,
            "--num-regular-contigs" => a.num_regular_contigs = num(&k, val()?)?,
            "--minimum-seed-length" | "-min-seed-length" | "--min-seed-length" => a.min_seed_length = num(&k, val()?)?,
            "--drop-ratio" | "-drop-ratio" => a.drop_ratio = num(&k, val()?)?,
            "--seed-split-factor" | "-split-factor" | "--split-factor" => a.split_factor = num(&k, val()?)?,
            "--combine-variants-distance" => a.distance_to_combine_variants = num(&k, val()?)?,
            "--max-distance" => a.max_combined_distance = num(&k, val()?)?,
            "--kmer-size" | "--ref-padding" => {
                let _: i32 = num(&k, val()?)?;
            }
            "--smith-waterman" => {
                let v = val()?;
                if !matches!(v.as_str(), "FASTEST_AVAILABLE" | "AVX_ENABLED" | "JAVA") {
                    return Err(format!("bad value '{v}' for {k} (FASTEST_AVAILABLE, AVX_ENABLED, JAVA)").into());
                }
            }
            "--quiet" => quiet = true,
            "-h" | "--help" => {
                print!("{FAA_USAGE}");
                return Ok(());
            }
            o => return Err(format!("unknown argument {o}\n\n{FAA_USAGE}").into()),
        }
    }
    let reference = reference.ok_or_else(|| format!("-R is required\n\n{FAA_USAGE}"))?;
    if variants.is_empty() {
        return Err(format!("-V is required\n\n{FAA_USAGE}").into());
    }
    let output = output.ok_or_else(|| format!("-O is required\n\n{FAA_USAGE}"))?;
    let image = image.ok_or_else(|| format!("--bwa-mem-index-image is required\n\n{FAA_USAGE}"))?;
    if inputs.is_empty() {
        return Err(format!("-I is required\n\n{FAA_USAGE}").into());
    }
    let t0 = std::time::Instant::now();
    let ref_dict = m2_core::reference::seq_dict_from_fai(format!("{reference}.fai")).map_err(|e| format!("{reference}.fai: {e}"))?;
    let (mut reader, header) = m2_active::bam_input::MergedBamReader::open_with_reference(&inputs, Some(Path::new(&reference))).map_err(|e| e.0)?;
    if !interval_specs.is_empty() || !exclude_specs.is_empty() {
        a.intervals = m2_tools::intervals::resolve_with(&interval_specs, &exclude_specs, interval_padding, interval_exclusion_padding, &header, interval_rules).map_err(|e| e.to_string())?;
    }
    // the tool default filters are Mutect2's (makeStandardMutect2ReadFilters)
    let mut params = m2_active::Params::default();
    let mut chain = None;
    if rf.given {
        params.min_mapping_quality = rf.args.min_mapping_quality;
        params.max_mapping_quality = rf.args.max_mapping_quality.unwrap_or(i32::MAX);
        if !rf.only_mapping_quality {
            let c = std::sync::Arc::new(rf.chain(&m2_active::read_filters::TOOL_DEFAULT_FILTERS, &mut |s| m2_tools::intervals::resolve(s, &[], 0, 0, &header).map_err(|e| e.to_string()))?);
            params.read_filter_chain = Some(c.clone());
            chain = Some(c);
        }
    }
    let _ = &chain;
    let mut vcfs = Vec::with_capacity(variants.len());
    for v in &variants {
        vcfs.push(m2_filter::vcf::read_vcf(Path::new(v)).map_err(|e| e.to_string())?);
    }
    let index = m2_bwa::BwaMemIndex::open(&image)?;
    let command_line = std::env::args().collect::<Vec<_>>().join(" ");
    let cmdline = format!("##Mutect2RsCommandLine=<ID=FilterAlignmentArtifacts,Version=\"{}\",CommandLine=\"{}\">", env!("CARGO_PKG_VERSION"), command_line.replace('"', "'"));
    let mut bamout = match &bam_output {
        Some(path) => {
            let bams: Vec<String> = inputs.iter().map(|p| p.to_string_lossy().to_string()).collect();
            let tool = m2_bamout::header::ToolProgramRecord { name: "mutect2-rs FilterAlignmentArtifacts".to_string(), version: env!("CARGO_PKG_VERSION").to_string(), command_line: command_line.clone() };
            Some(m2_realign::bamout::FaaBamout::create(path, &bams, &header, &reference, program_record.then_some(&tool)).map_err(|e| e.to_string())?)
        }
        None => None,
    };
    // --add-output-vcf-command-line false: neither the command line nor ##source, as in GATK
    let with_command_line = crate::out_cmd::OutOpts::from_env().vcf_command_line;
    a.source_line = with_command_line;
    let extra: Vec<String> = if with_command_line { vec![cmdline] } else { Vec::new() };
    let summary = run_filter_alignment_artifacts(&vcfs, &mut reader, &header, &params, &ref_dict.names, &index, &a, &extra, Path::new(&output), bamout.as_mut()).map_err(|e| e.to_string())?;
    let bam_records = match bamout {
        Some(b) => Some(b.finish().map_err(|e| e.to_string())?),
        None => None,
    };
    finish_output(&out_opts, &output, Some(&reference))?;
    out_opts.finish_bam(bam_output.as_ref())?;
    if !quiet {
        eprintln!(
            "[{:8.2}s] FilterAlignmentArtifacts: {} input records, {} written, {} marked '{}' -> {output}",
            t0.elapsed().as_secs_f64(),
            summary.input_records,
            summary.output_records,
            summary.artifacts,
            m2_realign::ALIGNMENT_ARTIFACT_FILTER_NAME
        );
        if let (Some(n), Some(p)) = (bam_records, &bam_output) {
            eprintln!("             {n} records -> {p}");
        }
    }
    Ok(())
}

const IMG_USAGE: &str = "mutect2-rs BwaMemIndexImageCreator - port of GATK BwaMemIndexImageCreator\n\n\
usage: mutect2-rs BwaMemIndexImageCreator -I ref.fasta [-O ref.fasta.img]\n\n\
  -I, --input FILE     reference FASTA (plain or gzip)\n\
  -O, --output FILE    index image (default: <input>.img)\n\
  --bwa-index-prefix P build the image from existing `bwa index` files P.{amb,ann,bwt,pac,sa} instead (not a GATK argument)\n";

/// `mutect2-rs BwaMemIndexImageCreator <args>`
pub fn bwa_mem_index_image_creator(argv: &[String]) -> Res<()> {
    let (mut input, mut output, mut prefix) = (None::<String>, None::<String>, None::<String>);
    let mut it = argv.iter().cloned();
    while let Some(k) = it.next() {
        let mut val = || it.next().ok_or_else(|| format!("missing value for {k}"));
        match k.as_str() {
            "-I" | "--input" => input = Some(val()?),
            "-O" | "--output" => output = Some(val()?),
            "--bwa-index-prefix" => prefix = Some(val()?),
            "-h" | "--help" => {
                print!("{IMG_USAGE}");
                return Ok(());
            }
            o => return Err(format!("unknown argument {o}\n\n{IMG_USAGE}").into()),
        }
    }
    if let Some(p) = prefix {
        let out = output.ok_or("-O is required with --bwa-index-prefix")?;
        m2_bwa::create_index_image_from_index_files(&p, &out)?;
        return Ok(());
    }
    let input = input.ok_or_else(|| format!("-I is required\n\n{IMG_USAGE}"))?;
    let output = output.unwrap_or_else(|| format!("{input}.img"));
    m2_bwa::create_index_image_from_fasta(&input, &output, m2_bwa::IndexAlgorithm::Auto)?;
    Ok(())
}

const NUMT_USAGE: &str = "mutect2-rs NuMTFilterTool - port of GATK NuMTFilterTool\n\n\
usage: mutect2-rs NuMTFilterTool -V filtered.vcf -O out.vcf --autosomal-coverage X [options]\n\n\
  -V, --variant FILE                 VCF (plain or .gz)\n\
  -O, --output FILE                  output VCF\n\
  -R, --reference FILE               accepted for command-line compatibility (not read)\n\
  --autosomal-coverage X (0)         median autosomal coverage; 0 disables the filter\n\
  --max-numt-autosomal-copies X (4)  expected maximum number of NuMT copies in the autosome\n\
  --quiet\n";

const LOW_HET_USAGE: &str = "mutect2-rs MTLowHeteroplasmyFilterTool - port of GATK MTLowHeteroplasmyFilterTool\n\n\
usage: mutect2-rs MTLowHeteroplasmyFilterTool -V filtered.vcf -O out.vcf [options]\n\n\
  -V, --variant FILE                 VCF (plain or .gz)\n\
  -O, --output FILE                  output VCF\n\
  -R, --reference FILE               accepted for command-line compatibility (not read)\n\
  --max-allowed-low-hets N (3)       unfiltered low-heteroplasmy sites tolerated before all are filtered\n\
  --low-het-threshold X              accepted and ignored, as in GATK 4.6.1.0 (the field is a compile-time\n\
                                     constant there: the threshold is always 0.1)\n\
  --quiet\n";

/// `mutect2-rs NuMTFilterTool <args>` / `mutect2-rs MTLowHeteroplasmyFilterTool <args>`
pub fn mito_tool(argv: &[String], numt: bool) -> Res<()> {
    let (name, usage) = if numt { ("NuMTFilterTool", NUMT_USAGE) } else { ("MTLowHeteroplasmyFilterTool", LOW_HET_USAGE) };
    let (mut variant, mut output) = (None::<String>, None::<String>);
    let (mut coverage, mut copies, mut max_low_hets) = (0.0f64, 4.0f64, 3i64);
    let mut quiet = false;
    let mut reference = None::<String>;
    let out_opts = crate::out_cmd::OutOpts::from_env();
    let argv = drop_output_args(&crate::tool_args::drop_engine_args(argv)?);
    let mut it = argv.iter().cloned();
    while let Some(k) = it.next() {
        let mut val = || it.next().ok_or_else(|| format!("missing value for {k}"));
        match k.as_str() {
            "-V" | "--variant" => variant = Some(val()?),
            "-O" | "--output" => output = Some(val()?),
            "-R" | "--reference" => reference = Some(val()?),
            "--autosomal-coverage" if numt => coverage = num(&k, val()?)?,
            "--max-numt-autosomal-copies" if numt => copies = num(&k, val()?)?,
            "--max-allowed-low-hets" if !numt => max_low_hets = num(&k, val()?)?,
            "--low-het-threshold" if !numt => {
                let _: f64 = num(&k, val()?)?;
            }
            "--quiet" => quiet = true,
            "-h" | "--help" => {
                print!("{usage}");
                return Ok(());
            }
            o => return Err(format!("unknown argument {o}\n\n{usage}").into()),
        }
    }
    let variant = variant.ok_or_else(|| format!("-V is required\n\n{usage}"))?;
    let output = output.ok_or_else(|| format!("-O is required\n\n{usage}"))?;
    let input = m2_filter::vcf::read_vcf(Path::new(&variant)).map_err(|e| e.to_string())?;
    let cmdline = format!("##Mutect2RsCommandLine=<ID={name},Version=\"{}\",CommandLine=\"{}\">", env!("CARGO_PKG_VERSION"), std::env::args().collect::<Vec<_>>().join(" ").replace('"', "'"));
    // GATK's two tools write no command-line line at all: --add-output-vcf-command-line false gives exactly its header
    let extra: Vec<String> = if crate::out_cmd::OutOpts::from_env().vcf_command_line { vec![cmdline] } else { Vec::new() };
    let summary = if numt {
        m2_mito::run_numt_filter(&input, coverage, copies, &extra, Path::new(&output))
    } else {
        m2_mito::run_low_heteroplasmy_filter(&input, max_low_hets, &extra, Path::new(&output))
    }
    .map_err(|e| e.to_string())?;
    finish_output(&out_opts, &output, reference.as_deref())?;
    if !quiet {
        let what = if numt { "alt depth cutoff" } else { "unfiltered low-heteroplasmy sites" };
        eprintln!("{name}: {} records, {} site-filtered, {what} {} -> {output}", summary.records, summary.filtered, summary.statistic);
    }
    Ok(())
}
