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
    let argv: Vec<String> = std::env::args().skip(2).collect();
    match std::env::args().nth(1).as_deref() {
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
  -V, --variant FILE                       VCF (FilterMutectCalls output; plain or .gz)\n\
  -I, --input FILE                         BAM/CRAM Mutect2 was run on (repeatable)\n\
  -index, --bwa-mem-index-image FILE       BWA-MEM index image (BwaMemIndexImageCreator)\n\
  -O, --output FILE                        output VCF (.gz for block gzip)\n\
  -L, --intervals STR                      only variants overlapping these intervals (repeatable)\n\
  --ignore-variants-starting-outside-interval\n\
  --dont-skip-filtered-variants            also realign (and write) variants that are already filtered\n\
  --indel-start-tolerance N (5)\n\
  --max-reasonable-fragment-length N (100000)\n\
  --min-aligner-score-difference-per-base X (0.2)\n\
  --min-mismatch-difference-per-base X (0.02)\n\
  --num-regular-contigs N (250000)\n\
  --minimum-seed-length N (14)  --drop-ratio X (0.2)  --seed-split-factor X (0.5)\n\
  --combine-variants-distance N (1000)  --max-distance N (10000)\n\
  --kmer-size N                            accepted and ignored, as in GATK (the argument is never read)\n\
  --quiet\n";

/// `mutect2-rs FilterAlignmentArtifacts <args>`
pub fn filter_alignment_artifacts(argv: &[String]) -> Res<()> {
    let mut a = FaaArgs::default();
    let (mut reference, mut variant, mut output, mut image) = (None::<String>, None::<String>, None::<String>, None::<String>);
    let mut inputs: Vec<PathBuf> = Vec::new();
    let mut interval_specs: Vec<String> = Vec::new();
    let mut quiet = false;
    let mut it = argv.iter().cloned();
    while let Some(k) = it.next() {
        let mut val = || it.next().ok_or_else(|| format!("missing value for {k}"));
        match k.as_str() {
            "-R" | "--reference" => reference = Some(val()?),
            "-V" | "--variant" => variant = Some(val()?),
            "-O" | "--output" => output = Some(val()?),
            "-I" | "--input" => inputs.push(PathBuf::from(val()?)),
            "-index" | "--bwa-mem-index-image" => image = Some(val()?),
            "-L" | "--intervals" => interval_specs.push(val()?),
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
            "--kmer-size" => {
                let _: i32 = num(&k, val()?)?;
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
    let variant = variant.ok_or_else(|| format!("-V is required\n\n{FAA_USAGE}"))?;
    let output = output.ok_or_else(|| format!("-O is required\n\n{FAA_USAGE}"))?;
    let image = image.ok_or_else(|| format!("--bwa-mem-index-image is required\n\n{FAA_USAGE}"))?;
    if inputs.is_empty() {
        return Err(format!("-I is required\n\n{FAA_USAGE}").into());
    }
    let t0 = std::time::Instant::now();
    let ref_dict = m2_core::reference::seq_dict_from_fai(format!("{reference}.fai")).map_err(|e| format!("{reference}.fai: {e}"))?;
    let (mut reader, header) = m2_active::bam_input::MergedBamReader::open_with_reference(&inputs, Some(Path::new(&reference))).map_err(|e| e.0)?;
    for s in &interval_specs {
        a.intervals.push(header.parse_interval(s).map_err(|e| e.0)?);
    }
    let input = m2_filter::vcf::read_vcf(Path::new(&variant)).map_err(|e| e.to_string())?;
    let index = m2_bwa::BwaMemIndex::open(&image)?;
    let cmdline = format!("##Mutect2RsCommandLine=<ID=FilterAlignmentArtifacts,Version=\"{}\",CommandLine=\"{}\">", env!("CARGO_PKG_VERSION"), std::env::args().collect::<Vec<_>>().join(" ").replace('"', "'"));
    let params = m2_active::Params::default();
    let summary = run_filter_alignment_artifacts(&input, &mut reader, &header, &params, &ref_dict.names, &index, &a, &[cmdline], Path::new(&output)).map_err(|e| e.to_string())?;
    if !quiet {
        eprintln!(
            "[{:8.2}s] FilterAlignmentArtifacts: {} input records, {} written, {} marked '{}' -> {output}",
            t0.elapsed().as_secs_f64(),
            summary.input_records,
            summary.output_records,
            summary.artifacts,
            m2_realign::ALIGNMENT_ARTIFACT_FILTER_NAME
        );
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
    let mut it = argv.iter().cloned();
    while let Some(k) = it.next() {
        let mut val = || it.next().ok_or_else(|| format!("missing value for {k}"));
        match k.as_str() {
            "-V" | "--variant" => variant = Some(val()?),
            "-O" | "--output" => output = Some(val()?),
            "-R" | "--reference" => {
                val()?;
            }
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
    let summary = if numt {
        m2_mito::run_numt_filter(&input, coverage, copies, &[cmdline], Path::new(&output))
    } else {
        m2_mito::run_low_heteroplasmy_filter(&input, max_low_hets, &[cmdline], Path::new(&output))
    }
    .map_err(|e| e.to_string())?;
    if !quiet {
        let what = if numt { "alt depth cutoff" } else { "unfiltered low-heteroplasmy sites" };
        eprintln!("{name}: {} records, {} site-filtered, {what} {} -> {output}", summary.records, summary.filtered, summary.statistic);
    }
    Ok(())
}
