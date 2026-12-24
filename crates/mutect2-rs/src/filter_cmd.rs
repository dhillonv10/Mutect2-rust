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
  -L, --intervals X  -XL, --exclude-intervals X  -ip, --interval-padding N  -ixp, --interval-exclusion-padding N\n\
  -isr, --interval-set-rule UNION|INTERSECTION  -imr, --interval-merging-rule ALL|OVERLAPPING_ONLY\n\
                                           only the records overlapping the intervals are filtered and written\n\
  --variant-output-filtering STARTS_IN|ENDS_IN|OVERLAPS|CONTAINED|ANYWHERE   (with intervals; default ANYWHERE)\n\
  --max-variants-per-shard N               write <output base>.shard_NNNNN.vcf.gz files of at most N records\n\
  --arguments_file FILE, --version\n\
  --quiet\n\
Accepted without effect, as in GATK (this tool reads no reads): -I, --read-filter and the other read-filter\n\
arguments, --sequence-dictionary, --disable-sequence-dictionary-validation, --lenient, --QUIET, --verbosity,\n\
--tmp-dir, --gatk-config-file, --gcs-*, --cloud-*, --use-jdk-*, --read-index, --read-validation-stringency, ...\n";

fn num<T: std::str::FromStr>(k: &str, v: String) -> Res<T> {
    // Java accepts "Infinity"/"NaN" spellings for doubles
    let s = match v.as_str() {
        "Infinity" | "+Infinity" => "inf".to_string(),
        "-Infinity" => "-inf".to_string(),
        _ => v.clone(),
    };
    s.parse::<T>().map_err(|_| format!("bad value '{v}' for {k}").into())
}

/// GATK engine arguments that every tool accepts and that change nothing in these two tools: (name, takes a value).
/// Booleans take an optional `true` / `false`. FilterMutectCalls reads no reads, so `-I`, the read-filter plugin
/// arguments and the htsjdk / cloud options are accepted and unused, as in GATK.
const ENGINE_NO_EFFECT: &[(&str, bool)] = &[
    ("--arguments_file", true), ("--gatk-config-file", true), ("--gcs-max-retries", true), ("-gcs-retries", true), ("--gcs-project-for-requester-pays", true),
    ("--QUIET", false), ("--tmp-dir", true), ("--use-jdk-deflater", false), ("-jdk-deflater", false), ("--use-jdk-inflater", false), ("-jdk-inflater", false),
    ("--verbosity", true), ("-verbosity", true), ("--showHidden", false),
];
const WALKER_NO_EFFECT: &[(&str, bool)] = &[
    ("--add-output-sam-program-record", false), ("--cloud-index-prefetch-buffer", true), ("-CIPB", true),
    ("--cloud-prefetch-buffer", true), ("-CPB", true), ("--create-output-bam-index", false), ("-OBI", false), ("--create-output-bam-md5", false), ("-OBM", false),
    ("--disable-bam-index-caching", false), ("-DBIC", false), ("--disable-sequence-dictionary-validation", false), ("--input", true), ("-I", true),
    ("--lenient", false), ("-LE", false), ("--read-index", true), ("--read-validation-stringency", true), ("-VS", true),
    ("--seconds-between-progress-updates", true), ("--sequence-dictionary", true),
    // the read-filter plugin (no reads are read)
    ("--read-filter", true), ("-RF", true), ("--disable-read-filter", true), ("-DF", true), ("--inverted-read-filter", true), ("-XRF", true),
    ("--disable-tool-default-read-filters", false), ("--ambig-filter-bases", true), ("--ambig-filter-frac", true), ("--max-clipped-bases", true),
    ("--read-filter-max-hmer", true), ("--max-fragment-length", true), ("--min-fragment-length", true), ("--keep-intervals", true), ("--read-filter-expression", true),
    ("--library", true), ("--maximum-mapping-quality", true), ("--minimum-mapping-quality", true), ("--mate-too-distant-length", true),
    ("--dont-require-soft-clips-both-ends", false), ("--filter-too-short", true), ("--platform-filter-name", true), ("--black-listed-lanes", true),
    ("--read-group-black-list", true), ("--keep-read-group", true), ("--max-read-length", true), ("--min-read-length", true), ("--read-name", true),
    ("--keep-reverse-strand-only", false), ("--read-filter-tag", true), ("--read-filter-tag-comp", true), ("--read-filter-tag-op", true), ("--sample", true),
    ("--max-soft-clipped-leading-trailing-ratio", true), ("--max-soft-clipped-ratio", true),
];

/// Expands `--arguments_file`, answers `--version` and drops the engine arguments without effect.
pub(crate) fn engine_args(argv: &[String], walker: bool) -> Res<Vec<String>> {
    let argv = crate::cli::expand_arguments_files(argv.to_vec())?;
    let mut out = Vec::with_capacity(argv.len());
    let mut it = argv.into_iter().peekable();
    while let Some(k) = it.next() {
        if k == "--version" { println!("mutect2-rs {} (Rust port of GATK 4.6.1.0)", env!("CARGO_PKG_VERSION")); std::process::exit(0) }
        let (name, inline) = match k.split_once('=') { Some((n, _)) if n.starts_with('-') => (n.to_string(), true), _ => (k.clone(), false) };
        let hit = ENGINE_NO_EFFECT.iter().chain(if walker { WALKER_NO_EFFECT.iter() } else { [].iter() }).find(|x| x.0 == name);
        match hit {
            Some(&(_, takes_value)) => {
                if inline { continue; }
                if takes_value {
                    let v = it.next().ok_or_else(|| format!("missing value for {k}"))?;
                    if matches!(name.as_str(), "--read-filter" | "-RF" | "--disable-read-filter" | "-DF" | "--inverted-read-filter" | "-XRF") && !m2_active::read_filters::ALL_FILTERS.contains(&v.as_str()) {
                        return Err(format!("A USER ERROR has occurred: Unrecognized read filter name: {v}").into());
                    }
                } else if it.peek().is_some_and(|v| matches!(v.to_ascii_lowercase().as_str(), "true" | "false" | "t" | "f")) { it.next(); }
            }
            None => out.push(k),
        }
    }
    Ok(out)
}

/// `-L` / `-XL` / padding / rules and `--variant-output-filtering` of a VariantWalker.
#[derive(Default)]
pub(crate) struct VariantIntervals {
    pub(crate) include: Vec<String>,
    pub(crate) exclude: Vec<String>,
    pub(crate) padding: i64,
    pub(crate) exclusion_padding: i64,
    pub(crate) rules: crate::intervals::IntervalRules,
    pub(crate) output_mode: Option<String>,
}

impl VariantIntervals {
    pub(crate) fn given(&self) -> bool { !self.include.is_empty() || !self.exclude.is_empty() }

    /// Takes the argument if it is one of the interval arguments of a VariantWalker.
    pub(crate) fn parse_arg(&mut self, k: &str, val: &mut dyn FnMut() -> Result<String, String>) -> Res<bool> {
        match k {
            "-L" | "--intervals" => self.include.push(val()?),
            "-XL" | "--exclude-intervals" => self.exclude.push(val()?),
            "-ip" | "--interval-padding" => self.padding = num(k, val()?)?,
            "-ixp" | "--interval-exclusion-padding" => self.exclusion_padding = num(k, val()?)?,
            "-isr" | "--interval-set-rule" => self.rules.intersection = match val()?.as_str() { "UNION" => false, "INTERSECTION" => true, o => return Err(format!("bad value '{o}' for --interval-set-rule (UNION, INTERSECTION)").into()) },
            "-imr" | "--interval-merging-rule" => self.rules.overlapping_only = match val()?.as_str() { "ALL" => false, "OVERLAPPING_ONLY" => true, o => return Err(format!("bad value '{o}' for --interval-merging-rule (ALL, OVERLAPPING_ONLY)").into()) },
            "--variant-output-filtering" => self.output_mode = Some(val()?),
            _ => return Ok(false),
        }
        Ok(true)
    }

    /// Keeps the records GATK traverses: those overlapping a traversal interval (`FeatureDataSource` queries).
    /// Returns the predicate of `--variant-output-filtering` (`IntervalFilteringVcfWriter`: applied to the written
    /// records only, after both passes), if a mode other than ANYWHERE is set. The dictionary is the one of
    /// the VCF header, else the reference's (`VariantWalkerBase.getBestAvailableSequenceDictionary`).
    pub(crate) fn apply(&self, input: &mut m2_filter::vcf::VcfFile, reference: Option<&str>) -> Res<Option<Box<dyn Fn(&str, i64, i64) -> bool>>> {
        let (traversed, output_filter) = self.select(input, reference)?;
        if let Some(keep) = traversed {
            let mut it = keep.into_iter();
            input.records.retain(|_| it.next().unwrap_or(false));
        }
        Ok(output_filter)
    }

    /// [`Self::apply`] without changing the input: which records are traversed (`None`: all of them), and the
    /// predicate of `--variant-output-filtering`.
    #[allow(clippy::type_complexity)]
    pub(crate) fn select(&self, input: &m2_filter::vcf::VcfFile, reference: Option<&str>) -> Res<(Option<Vec<bool>>, Option<Box<dyn Fn(&str, i64, i64) -> bool>>)> {
        if !self.given() {
            if self.output_mode.as_deref().is_some_and(|m| m != "ANYWHERE") {
                return Err("A USER ERROR has occurred: Argument -L or -XL was missing: Intervals are required if --variant-output-filtering was specified or if the tool uses interval filtering.".into());
            }
            return Ok((None, None));
        }
        let mut dict = m2_active::SeqDict { names: Vec::new(), lengths: Vec::new() };
        // VariantWalkerBase.getBestAvailableSequenceDictionary: the driving VCF's own dictionary (its ##contig
        // lines) wins; the reference is used only when the header has none.
        for l in input.header.meta_lines.iter().filter(|l| l.starts_with("##contig=<")) {
            let field = |k: &str| l.split(['<', ',', '>']).find_map(|f| f.strip_prefix(k));
            if let (Some(n), Some(len)) = (field("ID="), field("length=").and_then(|x| x.parse::<i64>().ok())) { dict.names.push(n.to_string()); dict.lengths.push(len); }
        }
        if let (true, Some(r)) = (dict.names.is_empty(), reference) {
            let fai = std::fs::read_to_string(format!("{r}.fai")).map_err(|e| format!("{r}.fai: {e}"))?;
            for l in fai.lines() { let f: Vec<&str> = l.split('\t').collect(); if f.len() >= 2 { dict.names.push(f[0].to_string()); dict.lengths.push(f[1].parse()?); } }
        }
        if dict.names.is_empty() && reference.is_none() {
            // no dictionary anywhere: GATK takes the contigs of the VCF's index (their lengths are not known)
            for r in &input.records {
                if dict.names.last() != Some(&r.contig) && !dict.names.contains(&r.contig) { dict.names.push(r.contig.clone()); dict.lengths.push(i32::MAX as i64); }
            }
        }
        if dict.names.is_empty() { return Err("A USER ERROR has occurred: We require a sequence dictionary from a reference, a source of reads, or a source of variants to process intervals.  Since reference and reads files generally contain sequence dictionaries, this error most commonly occurs for VariantWalkers that do not require a reference or reads.  You can fix the problem by passing a reference file with a sequence dictionary via the -R argument or you can run the tool UpdateVCFSequenceDictionary on your vcf.".into()); }
        let header = m2_active::MergedHeader::from_headers(&[("@HD\tVN:1.6\n".to_string(), dict)]).map_err(|e| e.to_string())?;
        let resolved = crate::intervals::resolve_with(&self.include, &self.exclude, self.padding, self.exclusion_padding, &header, self.rules)?;
        let mut locs = resolved.locs;
        if !resolved.nothing && locs.is_empty() { return Ok((None, None)); }
        locs.sort();
        let dict = header.seq_dict.clone();
        let traversed: Vec<bool> = input.records.iter().map(|r| {
            let Some(tid) = dict.tid(&r.contig) else { return false };
            let (start, end) = (r.pos, m2_tools::vcfio::record_end(r.pos, r.reference(), &r.cols[7]));
            locs.iter().any(|l| l.tid == tid && l.start <= end && start <= l.end)
        }).collect();
        let mode = self.output_mode.clone().unwrap_or_else(|| "ANYWHERE".to_string());
        if mode == "ANYWHERE" { return Ok((Some(traversed), None)); }
        Ok((Some(traversed), Some(Box::new(move |contig: &str, start: i64, end: i64| {
            let Some(tid) = dict.tid(contig) else { return false };
            let over = |s: i64, e: i64| locs.iter().any(|l| l.tid == tid && l.start <= e && s <= l.end);
            match mode.as_str() {
                "STARTS_IN" => over(start, start),
                "ENDS_IN" => over(end, end),
                "CONTAINED" => locs.iter().any(|l| l.tid == tid && l.start <= start && end <= l.end),
                _ => over(start, end),
            }
        }))))
    }
}

/// The reference of the orientation-bias filter: a plain FASTA through `m2_core`, a bgzip-compressed one
/// (`.fai` + `.gzi`) through the reader of the caller.
enum AnyReference { Plain(m2_core::reference::Reference), Compressed(m2_active::reference::Reference) }

impl AnyReference {
    fn open(path: &str) -> Res<AnyReference> {
        // a remote reference goes through the reader that knows range requests
        if m2_core::remote::is_remote(path) { return Ok(AnyReference::Compressed(m2_active::reference::Reference::open(path)?)); }
        let mut magic = [0u8; 2];
        let n = std::io::Read::read(&mut std::fs::File::open(path).map_err(|e| format!("{path}: {e}"))?, &mut magic)?;
        Ok(if n == 2 && magic == [0x1f, 0x8b] { AnyReference::Compressed(m2_active::reference::Reference::open(path)?) } else { AnyReference::Plain(m2_core::reference::Reference::open(path)?) })
    }
}

impl m2_filter::engine::RefSource for AnyReference {
    fn fetch(&mut self, contig: &str, start: i64, end: i64) -> Option<Vec<u8>> {
        match self {
            AnyReference::Plain(r) => r.fetch(contig, start, end),
            AnyReference::Compressed(r) => {
                let tid = r.dict().tid(contig)?;
                let seq = r.contig(tid).ok()?;
                let (s, e) = ((start.max(1) - 1) as usize, (end.max(0) as usize).min(seq.len()));
                Some(if s < e { seq[s..e].to_vec() } else { Vec::new() })
            }
        }
    }
    fn contig_len(&self, contig: &str) -> Option<i64> {
        match self { AnyReference::Plain(r) => m2_filter::engine::RefSource::contig_len(r, contig), AnyReference::Compressed(r) => r.contig_len(contig) }
    }
}

/// Runs the subcommand named by the first argument, if it is one of this module's tools.
pub fn dispatch() -> Option<Res<()>> {
    let argv: Vec<String> = crate::tool_args::argv();
    match crate::argv::args().nth(1).as_deref() {
        Some("FilterMutectCalls") => Some(filter_mutect_calls(&argv)),
        Some("LearnReadOrientationModel") => Some(learn_read_orientation_model(&argv)),
        _ => None,
    }
}

/// `mutect2-rs FilterMutectCalls <args>`
/// `GATKTool.validateSequenceDictionaries` for the reference and the driving VCF
/// (`SequenceDictionaryUtils.validateDictionaries` without the superset and ordering checks): an error when the two
/// have no contig in common or a common contig has two lengths. A VCF header without contig lengths is not checked.
fn validate_reference_dictionary(reference: &str, meta_lines: &[String]) -> Res<()> {
    let Ok(fai) = std::fs::read_to_string(format!("{reference}.fai")) else { return Ok(()) };
    let refs: Vec<(&str, i64)> = fai.lines().filter_map(|l| { let mut f = l.split('\t'); Some((f.next()?, f.next()?.parse().ok()?)) }).collect();
    let features: Vec<(&str, i64)> = meta_lines.iter().filter(|l| l.starts_with("##contig=<")).filter_map(|l| {
        let field = |k: &str| l.split(['<', ',', '>']).find_map(|f| f.strip_prefix(k));
        Some((field("ID=")?, field("length=")?.parse().ok()?))
    }).collect();
    if refs.is_empty() || features.is_empty() { return Ok(()); }
    let lists = || {
        let names = |v: &[(&str, i64)]| v.iter().map(|x| x.0).collect::<Vec<_>>().join(", ");
        format!("  reference contigs = [{}]\n  features contigs = [{}]", names(&refs), names(&features))
    };
    let common: Vec<((&str, i64), i64)> = refs.iter().filter_map(|r| features.iter().find(|f| f.0 == r.0).map(|f| (*r, f.1))).collect();
    if common.is_empty() {
        return Err(format!("A USER ERROR has occurred: Input files reference and features have incompatible contigs: No overlapping contigs found.\n{}", lists()).into());
    }
    if let Some(((name, ref_len), len)) = common.iter().find(|(r, len)| r.1 != *len) {
        return Err(format!("A USER ERROR has occurred: Input files reference and features have incompatible contigs: Found contigs with the same name but different lengths:\n  contig reference = {name} / {ref_len}\n  contig features = {name} / {len}.\n{}", lists()).into());
    }
    Ok(())
}

pub fn filter_mutect_calls(argv: &[String]) -> Res<()> {
    // --disable-sequence-dictionary-validation [true|false] (dropped with the other engine arguments below)
    let expanded = crate::cli::expand_arguments_files(argv.to_vec())?;
    let skip_dictionary_validation = expanded.iter().enumerate().rev().find(|(_, a)| a.split('=').next() == Some("--disable-sequence-dictionary-validation")).is_some_and(|(i, a)| {
        let value = a.split_once('=').map(|x| x.1.to_string()).or_else(|| expanded.get(i + 1).cloned()).unwrap_or_default().to_ascii_lowercase();
        !matches!(value.as_str(), "false" | "f")
    });
    let argv = &engine_args(argv, true)?[..];
    let mut ivs = VariantIntervals::default();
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
            // Barclay flags take an optional explicit value (`--mitochondria-mode true`, as GATK's own tests pass it)
            "--mitochondria-mode" | "--microbial-mode" => {
                let v = match it.clone().next().map(|v| v.to_ascii_lowercase()).as_deref() {
                    Some("true") | Some("t") => { it.next(); true }
                    Some("false") | Some("f") => { it.next(); false }
                    _ => true,
                };
                if k == "--mitochondria-mode" { a.mitochondria = v } else { a.microbial = v }
            }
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
            "--max-variants-per-shard" => { let _: usize = num(&k, val()?)?; } // acted on by out_cmd.rs
            "--add-output-vcf-command-line" => { if it.clone().next().is_some_and(|v| matches!(v.to_ascii_lowercase().as_str(), "true" | "false" | "t" | "f")) { it.next(); } }
            // [tools] acted on by out_cmd.rs
            "--sites-only-vcf-output" | "--create-output-variant-index" | "-OVI" | "--create-output-variant-md5" | "-OVM" => {
                if it.clone().next().is_some_and(|v| matches!(v.to_ascii_lowercase().as_str(), "true" | "false" | "t" | "f")) {
                    it.next();
                }
            }
            "-L" | "--intervals" => ivs.include.push(val()?),
            "-XL" | "--exclude-intervals" => ivs.exclude.push(val()?),
            "-ip" | "--interval-padding" => ivs.padding = num(&k, val()?)?,
            "-ixp" | "--interval-exclusion-padding" => ivs.exclusion_padding = num(&k, val()?)?,
            "-isr" | "--interval-set-rule" => ivs.rules.intersection = match val()?.as_str() { "UNION" => false, "INTERSECTION" => true, o => return Err(format!("unknown interval set rule {o}").into()) },
            "-imr" | "--interval-merging-rule" => ivs.rules.overlapping_only = match val()?.as_str() { "ALL" => false, "OVERLAPPING_ONLY" => true, o => return Err(format!("unknown interval merging rule {o}").into()) },
            "--variant-output-filtering" => {
                let m = val()?;
                if !["STARTS_IN", "ENDS_IN", "OVERLAPS", "CONTAINED", "ANYWHERE"].contains(&m.as_str()) { return Err(format!("unknown --variant-output-filtering mode {m}").into()); }
                ivs.output_mode = Some(m);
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
    let mut input = m2_filter::vcf::read_vcf(std::path::Path::new(&variant)).map_err(|e| e.to_string())?;
    if let (Some(r), false) = (&reference, skip_dictionary_validation) { validate_reference_dictionary(r, &input.header.meta_lines)?; }
    let output_filter = ivs.apply(&mut input, reference.as_deref())?;

    let mut reference_handle = match (&reference, a.read_orientation_prior_tar_gzs.is_empty()) {
        (Some(r), false) => Some(AnyReference::open(r)?),
        (None, false) => return Err("-R is required with --orientation-bias-artifact-priors".into()),
        _ => None,
    };
    let cmdline = format!("##Mutect2RsCommandLine=<ID=FilterMutectCalls,Version=\"{}\",CommandLine=\"{}\">", env!("CARGO_PKG_VERSION"), std::env::args().collect::<Vec<_>>().join(" ").replace('"', "'"));
    if !crate::out_cmd::OutOpts::from_env().vcf_command_line { m2_filter::engine::OMIT_SOURCE_LINE.store(true, std::sync::atomic::Ordering::Relaxed); }
    let stats_out = PathBuf::from(filtering_stats.unwrap_or_else(|| format!("{output}.filteringStats.tsv")));
    let summary = run_filter_mutect_calls(&input, &a, callable, reference_handle.as_mut().map(|r| r as &mut dyn RefSource), if crate::out_cmd::OutOpts::from_env().vcf_command_line { std::slice::from_ref(&cmdline) } else { &[] }, std::path::Path::new(&output), &stats_out).map_err(|e| e.to_string())?;
    if let Some(keep) = output_filter {
        // IntervalFilteringVcfWriter: drop the written records the mode does not let through
        use std::io::{BufRead, Write};
        let tmp = format!("{output}.unfiltered.tmp");
        std::fs::rename(&output, &tmp)?;
        {
            let r = m2_tools::vcfio::open_text(std::path::Path::new(&tmp)).map_err(|e| e.to_string())?;
            let mut w = m2_tools::vcf_index::create_vcf(std::path::Path::new(&output), false)?;
            for line in r.lines() {
                let line = line?;
                let ok = line.starts_with('#') || {
                    let f: Vec<&str> = line.splitn(9, '\t').collect();
                    let start: i64 = f[1].parse()?;
                    keep(f[0], start, m2_tools::vcfio::record_end(start, f[3], f[7]))
                };
                if ok { writeln!(w, "{line}")?; }
            }
            w.flush()?;
        }
        std::fs::remove_file(&tmp)?;
    }
    let out_opts = crate::out_cmd::OutOpts::from_env();
    if out_opts.sites_only {
        crate::out_cmd::make_sites_only(&output)?;
    }
    out_opts.finish_vcf_with_dict(&output, None, crate::out_cmd::best_available_dictionary(None, reference.as_deref()).as_deref())?;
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
  --arguments_file FILE, --version\n\
  --quiet\n\
Accepted without effect: --QUIET, --verbosity, --tmp-dir, --gatk-config-file, --gcs-*, --use-jdk-*, --showHidden\n";

/// `mutect2-rs LearnReadOrientationModel <args>`
pub fn learn_read_orientation_model(argv: &[String]) -> Res<()> {
    let argv = &engine_args(argv, false)?[..];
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
