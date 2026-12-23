//! Subcommands for the companion tools of the somatic workflow (argument parsing only; the ports live in the
//! `m2-tools` crate): `GetPileupSummaries`, `GatherPileupSummaries`, `CalculateContamination`,
//! `MergeMutectStats`, `CollectF1R2Counts`, `CreateSomaticPanelOfNormals`, `IndexFeatureFile`.

use std::path::PathBuf;

type Res<T> = Result<T, Box<dyn std::error::Error>>;

fn num<T: std::str::FromStr>(k: &str, v: String) -> Res<T> {
    let s = match v.as_str() {
        "Infinity" | "+Infinity" => "inf".to_string(),
        "-Infinity" => "-inf".to_string(),
        _ => v.clone(),
    };
    s.parse::<T>().map_err(|_| format!("bad value '{v}' for {k}").into())
}

fn boxed(e: Box<dyn std::error::Error + Send + Sync>) -> Box<dyn std::error::Error> {
    e.to_string().into()
}

/// Runs the subcommand named by the first argument, if it is one of this module's tools.
pub fn dispatch() -> Option<Res<()>> {
    let argv: Vec<String> = std::env::args().skip(2).collect();
    match std::env::args().nth(1).as_deref() {
        Some("CalculateContamination") => Some(calculate_contamination(&argv)),
        Some("GatherPileupSummaries") => Some(gather_pileup_summaries(&argv)),
        Some("GetPileupSummaries") => Some(get_pileup_summaries(&argv)),
        _ => None,
    }
}

const CONTAMINATION_USAGE: &str = "mutect2-rs CalculateContamination - port of GATK CalculateContamination\n\n\
usage: mutect2-rs CalculateContamination -I tumor.pileups.table [-matched normal.pileups.table] -O contamination.table [options]\n\n\
  -I, --input FILE                         GetPileupSummaries table of the sample\n\
  -matched, --matched-normal FILE          GetPileupSummaries table of the matched normal\n\
  -O, --output FILE                        contamination table\n\
  -segments, --tumor-segmentation FILE     output table of minor-allele-fraction segments\n\
  --low-coverage-ratio-threshold X         minimum coverage relative to the median (0.5)\n\
  --high-coverage-ratio-threshold X        maximum coverage relative to the mean (3.0)\n\
                                           GATK 4.6.1.0 accepts these two arguments but always uses the defaults\n\
                                           (the fields are compile-time constants); so does this port, unless\n\
  --apply-coverage-ratio-thresholds        is given (not a GATK argument)\n\
  --quiet\n";

/// `mutect2-rs CalculateContamination <args>`
pub fn calculate_contamination(argv: &[String]) -> Res<()> {
    let (mut input, mut matched, mut output, mut segments) = (None::<String>, None::<String>, None::<String>, None::<String>);
    let (mut low, mut high) = (0.5f64, 3.0f64);
    let mut quiet = false;
    let mut apply_thresholds = false;
    let mut it = argv.iter().cloned();
    while let Some(k) = it.next() {
        let mut val = || it.next().ok_or_else(|| format!("missing value for {k}"));
        match k.as_str() {
            "--apply-coverage-ratio-thresholds" => apply_thresholds = true,
            "-I" | "--input" => input = Some(val()?),
            "-matched" | "--matched-normal" => matched = Some(val()?),
            "-O" | "--output" => output = Some(val()?),
            "-segments" | "--tumor-segmentation" => segments = Some(val()?),
            "--low-coverage-ratio-threshold" => low = num(&k, val()?)?,
            "--high-coverage-ratio-threshold" => high = num(&k, val()?)?,
            "--quiet" => quiet = true,
            "-h" | "--help" => {
                print!("{CONTAMINATION_USAGE}");
                return Ok(());
            }
            o => return Err(format!("unknown argument {o}\n\n{CONTAMINATION_USAGE}").into()),
        }
    }
    if (low != 0.5 || high != 3.0) && !apply_thresholds {
        // `private final double lowCoverageRatioThreshold = DEFAULT_...;` is a constant variable: javac inlines the
        // default where the field is read, so the values given on the command line never reach the computation
        if !quiet {
            eprintln!("mutect2-rs: warning: GATK 4.6.1.0 ignores --low-coverage-ratio-threshold / --high-coverage-ratio-threshold (it always uses 0.5 and 3.0); doing the same. Add --apply-coverage-ratio-thresholds to use the given values.");
        }
        low = 0.5;
        high = 3.0;
    }
    let a = m2_tools::contamination::ContaminationArgs {
        input: PathBuf::from(input.ok_or_else(|| format!("-I is required\n\n{CONTAMINATION_USAGE}"))?),
        matched: matched.map(PathBuf::from),
        output: PathBuf::from(output.ok_or_else(|| format!("-O is required\n\n{CONTAMINATION_USAGE}"))?),
        tumor_segmentation: segments.map(PathBuf::from),
        low_coverage_ratio_threshold: low,
        high_coverage_ratio_threshold: high,
    };
    let t0 = std::time::Instant::now();
    let out = m2_tools::contamination::run_calculate_contamination(&a).map_err(boxed)?;
    if !quiet {
        eprintln!("[{:8.2}s] CalculateContamination: sample {} contamination {} error {} -> {}", t0.elapsed().as_secs_f64(), out.sample, out.contamination, out.error, a.output.display());
    }
    Ok(())
}

const GATHER_USAGE: &str = "mutect2-rs GatherPileupSummaries - port of GATK GatherPileupSummaries\n\n\
usage: mutect2-rs GatherPileupSummaries --sequence-dictionary ref.dict -I a.table [-I b.table ...] -O out.table\n\n\
  --sequence-dictionary FILE    .dict, .fai or FASTA with .dict/.fai next to it (orders the scattered tables)\n\
  -I FILE                       GetPileupSummaries table (repeatable)\n\
  -O FILE                       merged table\n";

/// Contig names of a `.dict` (SAM header), a `.fai`, or a FASTA that has one of the two next to it.
pub(crate) fn contig_names(path: &str) -> Res<Vec<String>> {
    let p = std::path::Path::new(path);
    let read = |q: &std::path::Path| std::fs::read_to_string(q).map_err(|e| format!("{}: {e}", q.display()));
    let from_dict = |text: &str| -> Vec<String> {
        text.lines().filter(|l| l.starts_with("@SQ")).filter_map(|l| l.split('\t').find_map(|f| f.strip_prefix("SN:")).map(str::to_string)).collect()
    };
    let from_fai = |text: &str| -> Vec<String> { text.lines().filter_map(|l| l.split('\t').next()).filter(|s| !s.is_empty()).map(str::to_string).collect() };
    if path.ends_with(".dict") {
        return Ok(from_dict(&read(p)?));
    }
    if path.ends_with(".fai") {
        return Ok(from_fai(&read(p)?));
    }
    let dict = p.with_extension("dict");
    if dict.is_file() {
        return Ok(from_dict(&read(&dict)?));
    }
    let fai = PathBuf::from(format!("{path}.fai"));
    if fai.is_file() {
        return Ok(from_fai(&read(&fai)?));
    }
    Err(format!("{path}: no sequence dictionary (.dict) or FASTA index (.fai) found").into())
}

/// `mutect2-rs GatherPileupSummaries <args>`
pub fn gather_pileup_summaries(argv: &[String]) -> Res<()> {
    let (mut dict, mut output) = (None::<String>, None::<String>);
    let mut inputs: Vec<PathBuf> = Vec::new();
    let mut it = argv.iter().cloned();
    while let Some(k) = it.next() {
        let mut val = || it.next().ok_or_else(|| format!("missing value for {k}"));
        match k.as_str() {
            "--sequence-dictionary" | "-sequence-dictionary" => dict = Some(val()?),
            "-I" | "--I" | "--input" => inputs.push(PathBuf::from(val()?)),
            "-O" | "--O" | "--output" => output = Some(val()?),
            "--quiet" => {}
            "-h" | "--help" => {
                print!("{GATHER_USAGE}");
                return Ok(());
            }
            o => return Err(format!("unknown argument {o}\n\n{GATHER_USAGE}").into()),
        }
    }
    let dict = dict.ok_or_else(|| format!("--sequence-dictionary is required\n\n{GATHER_USAGE}"))?;
    let output = output.ok_or_else(|| format!("-O is required\n\n{GATHER_USAGE}"))?;
    if inputs.is_empty() {
        return Err(format!("-I is required\n\n{GATHER_USAGE}").into());
    }
    m2_tools::pileup_summary::gather_pileup_summaries(&inputs, &contig_names(&dict)?, std::path::Path::new(&output)).map_err(boxed)
}

const GPS_USAGE: &str = "mutect2-rs GetPileupSummaries - port of GATK GetPileupSummaries\n\n\
usage: mutect2-rs GetPileupSummaries -I sample.bam -V common_biallelic.vcf.gz -L common_biallelic.vcf.gz -O pileups.table [options]\n\n\
  -I, --input FILE                         BAM or CRAM (repeatable)\n\
  -R, --reference FILE                     FASTA (needed for CRAM)\n\
  -V, --variant FILE                       VCF of common biallelic SNPs with an AF INFO field\n\
  -L, --intervals X                        interval, interval file or VCF (repeatable, required)\n\
  -XL, --exclude-intervals X               (repeatable)\n\
  -ip, --interval-padding N  -ixp, --interval-exclusion-padding N\n\
  -O, --output FILE                        the output table\n\
  -min-af, --minimum-population-allele-frequency X   (0.01)\n\
  -max-af, --maximum-population-allele-frequency X   (0.2)\n\
  --minimum-mapping-quality N (50)         --maximum-mapping-quality N\n\
  --max-depth-per-sample N                 downsample each sample to N reads per locus (0 = off)\n\
  -DF, --disable-read-filter NAME          one of the tool's default read filters (repeatable)\n\
  --disable-tool-default-read-filters\n\
  --quiet\n";

/// `mutect2-rs GetPileupSummaries <args>`
pub fn get_pileup_summaries(argv: &[String]) -> Res<()> {
    use m2_tools::get_pileup_summaries::{run_get_pileup_summaries, GpsArgs, FILTER_NAMES};
    let mut a = GpsArgs::default();
    let (mut variants, mut output) = (None::<String>, None::<String>);
    let mut quiet = false;
    let mut it = argv.iter().cloned();
    while let Some(k) = it.next() {
        let mut val = || it.next().ok_or_else(|| format!("missing value for {k}"));
        match k.as_str() {
            "-I" | "--input" => a.inputs.push(PathBuf::from(val()?)),
            "-R" | "--reference" => a.reference = Some(PathBuf::from(val()?)),
            "-V" | "--variant" => variants = Some(val()?),
            "-L" | "--intervals" => a.intervals.push(val()?),
            "-XL" | "--exclude-intervals" => a.exclude_intervals.push(val()?),
            "-ip" | "--interval-padding" => a.interval_padding = num(&k, val()?)?,
            "-ixp" | "--interval-exclusion-padding" => a.interval_exclusion_padding = num(&k, val()?)?,
            "-O" | "--output" => output = Some(val()?),
            "-min-af" | "--minimum-population-allele-frequency" => a.min_af = num(&k, val()?)?,
            "-max-af" | "--maximum-population-allele-frequency" => a.max_af = num(&k, val()?)?,
            "--minimum-mapping-quality" => a.min_mapping_quality = num(&k, val()?)?,
            "--maximum-mapping-quality" => a.max_mapping_quality = Some(num(&k, val()?)?),
            "--max-depth-per-sample" | "-max-depth-per-sample" => a.max_depth_per_sample = num(&k, val()?)?,
            "-DF" | "--disable-read-filter" => {
                let name = val()?;
                let i = FILTER_NAMES.iter().position(|n| *n == name).ok_or_else(|| format!("{name} is not one of the default read filters of GetPileupSummaries ({})", FILTER_NAMES.join(", ")))?;
                a.disabled_filters |= 1 << i;
            }
            "--disable-tool-default-read-filters" => a.disabled_filters = (1 << FILTER_NAMES.len()) - 1,
            "--quiet" => quiet = true,
            "-h" | "--help" => {
                print!("{GPS_USAGE}");
                return Ok(());
            }
            o => return Err(format!("unknown argument {o}\n\n{GPS_USAGE}").into()),
        }
    }
    a.variants = PathBuf::from(variants.ok_or_else(|| format!("-V is required\n\n{GPS_USAGE}"))?);
    a.output = PathBuf::from(output.ok_or_else(|| format!("-O is required\n\n{GPS_USAGE}"))?);
    if a.inputs.is_empty() {
        return Err(format!("-I is required\n\n{GPS_USAGE}").into());
    }
    let t0 = std::time::Instant::now();
    let s = run_get_pileup_summaries(&a).map_err(boxed)?;
    if !quiet {
        for w in &s.warnings {
            eprintln!("mutect2-rs: warning: {w}");
        }
        eprintln!("{}", s.filter_summary());
        eprintln!("[{:8.2}s] GetPileupSummaries: sample {}, {} sites -> {}", t0.elapsed().as_secs_f64(), s.sample, s.records, a.output.display());
    }
    Ok(())
}
