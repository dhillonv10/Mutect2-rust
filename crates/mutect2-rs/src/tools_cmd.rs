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

const TOOLS: &[&str] = &["CalculateContamination", "GatherPileupSummaries", "GetPileupSummaries", "CollectF1R2Counts", "GetNormalArtifactData", "GatherNormalArtifactData", "MergeMutectStats", "CreateSomaticPanelOfNormals", "IndexFeatureFile"];

/// Runs the subcommand named by the first argument, if it is one of this module's tools.
pub fn dispatch() -> Option<Res<()>> {
    let argv = match crate::tool_args::drop_engine_args(&crate::argv::args().skip(2).collect::<Vec<_>>()) { Ok(a) => a, Err(e) => return crate::argv::args().nth(1).filter(|t| TOOLS.contains(&t.as_str())).map(|_| Err(e)) };
    match crate::argv::args().nth(1).as_deref() {
        Some("CalculateContamination") => Some(calculate_contamination(&argv)),
        Some("GatherPileupSummaries") => Some(gather_pileup_summaries(&argv)),
        Some("GetPileupSummaries") => Some(get_pileup_summaries(&argv)),
        Some("CollectF1R2Counts") => Some(collect_f1r2_counts(&argv)),
        Some("GetNormalArtifactData") => Some(get_normal_artifact_data(&argv)),
        Some("GatherNormalArtifactData") => Some(gather_normal_artifact_data(&argv)),
        Some("MergeMutectStats") => Some(merge_mutect_stats(&argv)),
        Some("CreateSomaticPanelOfNormals") => Some(create_somatic_panel_of_normals(&argv)),
        Some("IndexFeatureFile") => Some(index_feature_file(&argv)),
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
  -RF, --read-filter NAME  -XRF, --inverted-read-filter NAME  -DF, --disable-read-filter NAME\n\
  --disable-tool-default-read-filters      and the arguments of the read filters, as in GATK (the filters: mutect2-rs --help)\n\
  --quiet\n";

/// `mutect2-rs GetPileupSummaries <args>`
pub fn get_pileup_summaries(argv: &[String]) -> Res<()> {
    use m2_tools::get_pileup_summaries::{run_get_pileup_summaries, GpsArgs, FILTER_NAMES};
    let mut a = GpsArgs::default();
    let (mut variants, mut output) = (None::<String>, None::<String>);
    let mut quiet = false;
    let base = m2_active::read_filters::ReadFilterArgs { min_mapping_quality: a.min_mapping_quality, ..Default::default() };
    let (rf, argv) = m2_active::read_filters::ToolReadFilters::extract(argv, base)?;
    if rf.given {
        // switching default filters off and the mapping-quality bounds stay on the tool's own filter path
        let plain = rf.args.enabled.is_empty() && rf.args.inverted.is_empty() && rf.args.dependent_given.iter().all(|d| d.1 == "MappingQualityReadFilter")
            && rf.args.disabled.iter().enumerate().all(|(i, d)| FILTER_NAMES.contains(&d.as_str()) && !rf.args.disabled[..i].contains(d));
        if plain {
            a.min_mapping_quality = rf.args.min_mapping_quality;
            a.max_mapping_quality = rf.args.max_mapping_quality;
            for d in &rf.args.disabled { a.disabled_filters |= 1 << FILTER_NAMES.iter().position(|n| n == d).unwrap(); }
            if rf.args.disable_tool_default { a.disabled_filters = (1 << FILTER_NAMES.len()) - 1; }
        } else {
            a.read_filters = Some(rf);
        }
    }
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
            "-isr" | "--interval-set-rule" | "-imr" | "--interval-merging-rule" => { a.interval_rules.parse_arg(&k, &mut val).map_err(boxed)?; }
            "-O" | "--output" => output = Some(val()?),
            "-min-af" | "--minimum-population-allele-frequency" => a.min_af = num(&k, val()?)?,
            "-max-af" | "--maximum-population-allele-frequency" => a.max_af = num(&k, val()?)?,
            "--max-depth-per-sample" | "-max-depth-per-sample" => a.max_depth_per_sample = num(&k, val()?)?,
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

/// Consumes the arguments shared by the locus walkers; false if `k` is not one of them.
fn walker_arg(w: &mut m2_tools::walkers::WalkerInputs, reference: &mut Option<String>, k: &str, val: &mut dyn FnMut() -> Result<String, String>) -> Res<bool> {
    match k {
        "-I" | "--input" => w.inputs.push(PathBuf::from(val()?)),
        "-R" | "--reference" => *reference = Some(val()?),
        "-L" | "--intervals" => w.intervals.push(val()?),
        "-XL" | "--exclude-intervals" => w.exclude_intervals.push(val()?),
        "-ip" | "--interval-padding" => w.interval_padding = num(k, val()?)?,
        "-ixp" | "--interval-exclusion-padding" => w.interval_exclusion_padding = num(k, val()?)?,
        "--max-depth-per-sample" | "-max-depth-per-sample" => w.max_depth_per_sample = num(k, val()?)?,
        "-isr" | "--interval-set-rule" | "-imr" | "--interval-merging-rule" => { w.interval_rules.parse_arg(k, val).map_err(boxed)?; }
        _ => return Ok(false),
    }
    Ok(true)
}

const WALKER_ARGS: &str = "  -I, --input FILE              BAM or CRAM (repeatable)\n\
  -R, --reference FILE          indexed FASTA\n\
  -L, --intervals X  -XL, --exclude-intervals X  -ip, --interval-padding N  -ixp, --interval-exclusion-padding N\n\
  -isr, --interval-set-rule UNION|INTERSECTION  -imr, --interval-merging-rule ALL|OVERLAPPING_ONLY\n\
  --max-depth-per-sample N      downsample each sample to N reads per locus (0 = off)\n\
  -RF, --read-filter NAME  -XRF, --inverted-read-filter NAME  -DF, --disable-read-filter NAME\n\
  --disable-tool-default-read-filters  and the arguments of the read filters, as in Mutect2 (mutect2-rs --help)\n";

/// `mutect2-rs CollectF1R2Counts <args>`
pub fn collect_f1r2_counts(argv: &[String]) -> Res<()> {
    let usage = format!("mutect2-rs CollectF1R2Counts - port of GATK CollectF1R2Counts\n\nusage: mutect2-rs CollectF1R2Counts -R ref.fasta -I tumor.bam -O f1r2.tar.gz [options]\n\n{WALKER_ARGS}\
  -O, --output FILE             output .tar.gz (input of LearnReadOrientationModel)\n\
  --f1r2-median-mq N (50)  --f1r2-min-bq N (20)  --f1r2-max-depth N (200)\n  --quiet\n");
    let mut w = m2_tools::walkers::WalkerInputs::default();
    let mut p = m2_active::F1r2Params::default();
    let (mut reference, mut output) = (None::<String>, None::<String>);
    let mut quiet = false;
    let (rf, argv) = m2_active::read_filters::ToolReadFilters::extract(argv, Default::default())?;
    if rf.given {
        w.read_filters = Some(rf);
    }
    let mut it = argv.iter().cloned();
    while let Some(k) = it.next() {
        let mut val = || it.next().ok_or_else(|| format!("missing value for {k}"));
        if walker_arg(&mut w, &mut reference, &k, &mut val)? {
            continue;
        }
        match k.as_str() {
            "-O" | "--output" => output = Some(val()?),
            "--f1r2-median-mq" => p.min_median_map_qual = num(&k, val()?)?,
            "--f1r2-min-bq" => p.min_base_quality = num(&k, val()?)?,
            "--f1r2-max-depth" => p.max_depth = num(&k, val()?)?,
            "--quiet" => quiet = true,
            "-h" | "--help" => {
                print!("{usage}");
                return Ok(());
            }
            o => return Err(format!("unknown argument {o}\n\n{usage}").into()),
        }
    }
    w.reference = PathBuf::from(reference.ok_or_else(|| format!("-R is required\n\n{usage}"))?);
    let output = output.ok_or_else(|| format!("-O is required\n\n{usage}"))?;
    if w.inputs.is_empty() {
        return Err(format!("-I is required\n\n{usage}").into());
    }
    let t0 = std::time::Instant::now();
    let counts = m2_tools::walkers::run_collect_f1r2_counts(&w, &p, std::path::Path::new(&output)).map_err(boxed)?;
    if !quiet {
        eprintln!("{}", counts.summary());
        eprintln!("[{:8.2}s] CollectF1R2Counts -> {output}", t0.elapsed().as_secs_f64());
    }
    Ok(())
}

/// `mutect2-rs GetNormalArtifactData <args>`
pub fn get_normal_artifact_data(argv: &[String]) -> Res<()> {
    let usage = format!("mutect2-rs GetNormalArtifactData - port of GATK GetNormalArtifactData\n\nusage: mutect2-rs GetNormalArtifactData -R ref.fasta -I tumor.bam -I normal.bam -normal NORMAL_SAMPLE -O table.tsv [options]\n\n{WALKER_ARGS}\
  -normal, --normal-sample NAME sample name of the normal (repeatable)\n\
  --error-prob X                error probability for p-values (0.001)\n\
  -O, --output FILE             the output table\n  --quiet\n");
    let mut w = m2_tools::walkers::WalkerInputs::default();
    let (mut reference, mut output) = (None::<String>, None::<String>);
    let mut normals: Vec<String> = Vec::new();
    let mut error_prob = 0.001f64;
    let mut quiet = false;
    let (rf, argv) = m2_active::read_filters::ToolReadFilters::extract(argv, Default::default())?;
    if rf.given {
        w.read_filters = Some(rf);
    }
    let mut it = argv.iter().cloned();
    while let Some(k) = it.next() {
        let mut val = || it.next().ok_or_else(|| format!("missing value for {k}"));
        if walker_arg(&mut w, &mut reference, &k, &mut val)? {
            continue;
        }
        match k.as_str() {
            "-O" | "--output" => output = Some(val()?),
            "-normal" | "--normal-sample" => normals.push(val()?),
            "--error-prob" => error_prob = num(&k, val()?)?,
            "--quiet" => quiet = true,
            "-h" | "--help" => {
                print!("{usage}");
                return Ok(());
            }
            o => return Err(format!("unknown argument {o}\n\n{usage}").into()),
        }
    }
    w.reference = PathBuf::from(reference.ok_or_else(|| format!("-R is required\n\n{usage}"))?);
    let output = output.ok_or_else(|| format!("-O is required\n\n{usage}"))?;
    if w.inputs.is_empty() || normals.is_empty() {
        return Err(format!("-I and -normal are required\n\n{usage}").into());
    }
    let t0 = std::time::Instant::now();
    let (n, counts) = m2_tools::walkers::run_get_normal_artifact_data(&w, &normals, error_prob, std::path::Path::new(&output)).map_err(boxed)?;
    if !quiet {
        eprintln!("{}", counts.summary());
        eprintln!("[{:8.2}s] GetNormalArtifactData: {n} records -> {output}", t0.elapsed().as_secs_f64());
    }
    Ok(())
}

/// `-I`/`-O` style arguments of the gather tools: (inputs, output)
fn inputs_and_output(argv: &[String], input_keys: &[&str], usage: &str) -> Res<(Vec<PathBuf>, String)> {
    let mut inputs = Vec::new();
    let mut output = None::<String>;
    let mut it = argv.iter().cloned();
    while let Some(k) = it.next() {
        let mut val = || it.next().ok_or_else(|| format!("missing value for {k}"));
        match k.as_str() {
            "-O" | "--output" => output = Some(val()?),
            "--quiet" => {}
            "-h" | "--help" => {
                print!("{usage}");
                std::process::exit(0);
            }
            o if input_keys.contains(&o) => inputs.push(PathBuf::from(val()?)),
            o => return Err(format!("unknown argument {o}\n\n{usage}").into()),
        }
    }
    let output = output.ok_or_else(|| format!("-O is required\n\n{usage}"))?;
    if inputs.is_empty() {
        return Err(format!("{} is required\n\n{usage}", input_keys[0]).into());
    }
    Ok((inputs, output))
}

/// `mutect2-rs GatherNormalArtifactData <args>`
pub fn gather_normal_artifact_data(argv: &[String]) -> Res<()> {
    let usage = "mutect2-rs GatherNormalArtifactData - port of GATK GatherNormalArtifactData\n\nusage: mutect2-rs GatherNormalArtifactData -I a.tsv [-I b.tsv ...] -O out.tsv\n";
    let (inputs, output) = inputs_and_output(argv, &["-I", "--input"], usage)?;
    m2_tools::walkers::gather_normal_artifact_data(&inputs, std::path::Path::new(&output)).map_err(boxed)
}

/// `mutect2-rs MergeMutectStats <args>`
pub fn merge_mutect_stats(argv: &[String]) -> Res<()> {
    let usage = "mutect2-rs MergeMutectStats - port of GATK MergeMutectStats\n\nusage: mutect2-rs MergeMutectStats -stats a.vcf.stats [-stats b.vcf.stats ...] -O merged.stats\n";
    let (inputs, output) = inputs_and_output(argv, &["-stats", "--stats"], usage)?;
    m2_tools::walkers::merge_mutect_stats(&inputs, std::path::Path::new(&output)).map_err(boxed)
}

/// `mutect2-rs CreateSomaticPanelOfNormals <args>`
pub fn create_somatic_panel_of_normals(argv: &[String]) -> Res<()> {
    let usage = "mutect2-rs CreateSomaticPanelOfNormals - port of GATK CreateSomaticPanelOfNormals\n\n\
usage: mutect2-rs CreateSomaticPanelOfNormals -V normals.vcf -O pon.vcf[.gz] [options]\n\n\
  -V, --variant FILE                 multi-sample VCF of the normals, each called by Mutect2 with --max-mnp-distance 0\n\
                                     (GenomicsDB workspaces are not read: export one with SelectVariants -V gendb://...)\n\
  -O, --output FILE                  the panel of normals (.vcf, or .vcf.gz with a .tbi index)\n\
  --min-sample-count N               samples that must have the variant (2)\n\
  --germline-resource FILE           population VCF with AF, to keep germline variants out of the panel\n\
  --max-germline-probability X       skip genotypes with a germline probability above this (0.5)\n\
  -L, --intervals X  -XL, --exclude-intervals X  -ip N  -ixp N  -isr RULE  -imr RULE\n\
                                     only the variants overlapping the intervals are read\n\
  -R, --reference FILE               its dictionary is used for -L when the VCF header has no contig lines\n\
  --create-output-variant-index BOOL (true)   --create-output-variant-md5 BOOL (false)\n\
  --quiet\n";
    let mut a = m2_tools::pon::PonArgs::default();
    let (mut variants, mut output) = (None::<String>, None::<String>);
    let (mut quiet, mut index, mut md5) = (false, true, false);
    let mut it = argv.iter().cloned();
    while let Some(k) = it.next() {
        let mut val = || it.next().ok_or_else(|| format!("missing value for {k}"));
        match k.as_str() {
            "-V" | "--variant" => {
                if variants.is_some() {
                    return Err("CreateSomaticPanelOfNormals takes one -V (a multi-sample VCF)".into());
                }
                variants = Some(val()?)
            }
            "-O" | "--output" => output = Some(val()?),
            "-R" | "--reference" => a.reference = Some(PathBuf::from(val()?)),
            "-L" | "--intervals" => a.intervals.push(val()?),
            "-XL" | "--exclude-intervals" => a.exclude_intervals.push(val()?),
            "-ip" | "--interval-padding" => a.interval_padding = num(&k, val()?)?,
            "-ixp" | "--interval-exclusion-padding" => a.interval_exclusion_padding = num(&k, val()?)?,
            "-isr" | "--interval-set-rule" | "-imr" | "--interval-merging-rule" => { a.interval_rules.parse_arg(&k, &mut val).map_err(boxed)?; }
            "--min-sample-count" => a.min_sample_count = num(&k, val()?)?,
            "--germline-resource" => a.germline_resource = Some(PathBuf::from(val()?)),
            "--max-germline-probability" => a.max_germline_probability = num(&k, val()?)?,
            "--create-output-variant-index" | "-OVI" => index = boolean(&k, val()?)?,
            "--create-output-variant-md5" | "-OVM" => md5 = boolean(&k, val()?)?,
            "--quiet" => quiet = true,
            "-h" | "--help" => {
                print!("{usage}");
                return Ok(());
            }
            o => return Err(format!("unknown argument {o}\n\n{usage}").into()),
        }
    }
    a.variants = PathBuf::from(variants.ok_or_else(|| format!("-V is required\n\n{usage}"))?);
    a.output = PathBuf::from(output.ok_or_else(|| format!("-O is required\n\n{usage}"))?);
    let (n_read, n_written) = m2_tools::pon::run_create_somatic_panel_of_normals(&a).map_err(boxed)?;
    m2_tools::vcf_index::finish_vcf_output(&a.output, index, md5).map_err(boxed)?;
    if !quiet {
        eprintln!("CreateSomaticPanelOfNormals: {n_read} variants read, {n_written} written to {}", a.output.display());
    }
    Ok(())
}

fn boolean(k: &str, v: String) -> Res<bool> {
    match v.as_str() {
        "true" | "TRUE" | "True" | "T" => Ok(true),
        "false" | "FALSE" | "False" | "F" => Ok(false),
        _ => Err(format!("{k}: '{v}' is not a boolean").into()),
    }
}

/// `mutect2-rs IndexFeatureFile -I x.vcf.gz`: the tabix index of a block-gzipped VCF.
pub fn index_feature_file(argv: &[String]) -> Res<()> {
    let usage = "mutect2-rs IndexFeatureFile - index of a VCF (GATK IndexFeatureFile): a tabix index for a block-gzipped file,\na Tribble index (.idx) for an uncompressed one\n\nusage: mutect2-rs IndexFeatureFile -I calls.vcf.gz [-O calls.vcf.gz.tbi]\n       mutect2-rs IndexFeatureFile -I calls.vcf [-O calls.vcf.idx]\n";
    let (mut input, mut output) = (None::<String>, None::<String>);
    let mut it = argv.iter().cloned();
    while let Some(k) = it.next() {
        let mut val = || it.next().ok_or_else(|| format!("missing value for {k}"));
        match k.as_str() {
            "-I" | "--input" => input = Some(val()?),
            "-O" | "--output" => output = Some(val()?),
            "--quiet" => {}
            "-h" | "--help" => {
                print!("{usage}");
                return Ok(());
            }
            o => return Err(format!("unknown argument {o}\n\n{usage}").into()),
        }
    }
    let input = input.ok_or_else(|| format!("-I is required\n\n{usage}"))?;
    let path = std::path::Path::new(&input);
    if !m2_tools::vcf_index::is_block_compressed_name(path) {
        let bytes = m2_tools::tribble_index::index_feature_file_bytes(path).map_err(boxed)?;
        let out = output.unwrap_or_else(|| format!("{input}.idx"));
        std::fs::write(&out, bytes).map_err(|e| format!("{out}: {e}"))?;
        return Ok(());
    }
    let made = m2_tools::vcf_index::write_tabix_index(path).map_err(boxed)?;
    if let Some(o) = output {
        if std::path::Path::new(&o) != made {
            std::fs::rename(&made, &o)?;
        }
    }
    Ok(())
}
