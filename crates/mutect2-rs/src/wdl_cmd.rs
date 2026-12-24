//! Subcommands for the workflow steps around Mutect2 in the Broad `mutect2.wdl` and mitochondria WDLs (argument
//! parsing only; the ports live in `m2-tools`): `SplitIntervals`, `MergeVcfs`, `GatherBamFiles`, `SortSam`,
//! `BuildBamIndex`, `LiftoverVcf`, `VariantFiltration`, `LeftAlignAndTrimVariants`, `SelectVariants`.

use std::path::{Path, PathBuf};

type Res<T> = Result<T, Box<dyn std::error::Error>>;

fn num<T: std::str::FromStr>(k: &str, v: String) -> Res<T> {
    v.parse::<T>().map_err(|_| format!("bad value '{v}' for {k}").into())
}

fn boxed(e: Box<dyn std::error::Error + Send + Sync>) -> Box<dyn std::error::Error> {
    e.to_string().into()
}

/// Runs the subcommand named by the first argument, if it is one of this module's tools.
pub fn dispatch() -> Option<Res<()>> {
    let tool = crate::argv::args().nth(1)?;
    let run: fn(&[String]) -> Res<()> = match tool.as_str() {
        "SplitIntervals" => split_intervals,
        "MergeVcfs" => return Some(merge_vcfs(&crate::argv::args().skip(2).collect::<Vec<_>>())),
        _ => return None,
    };
    Some(crate::tool_args::drop_engine_args(&crate::argv::args().skip(2).collect::<Vec<_>>()).and_then(|argv| run(&argv)))
}

// ------------------------------------------------------------------------------------------------------------
// Picard command lines
// ------------------------------------------------------------------------------------------------------------

/// Arguments every Picard tool takes: (name, short name, is a flag). `CREATE_INDEX` and `CREATE_MD5_FILE` are
/// read by the tools that write an index or md5; the others change nothing here.
const PICARD_COMMON: &[(&str, &str, bool)] = &[
    ("TMP_DIR", "", false), ("VERBOSITY", "", false), ("QUIET", "", true), ("VALIDATION_STRINGENCY", "", false), ("COMPRESSION_LEVEL", "", false),
    ("MAX_RECORDS_IN_RAM", "", false), ("CREATE_INDEX", "", true), ("CREATE_MD5_FILE", "", true), ("REFERENCE_SEQUENCE", "R", false),
    ("GA4GH_CLIENT_SECRETS", "", false), ("USE_JDK_DEFLATER", "use_jdk_deflater", true), ("USE_JDK_INFLATER", "use_jdk_inflater", true), ("showHidden", "", true),
];

/// A Picard command line as (argument name, value) pairs. Both syntaxes are taken: `NAME=value` (picard.jar's
/// legacy parser, as the mitochondria WDL writes it) and `-NAME value` / `--NAME value` (the parser of the Picard
/// tools bundled with GATK); short names are replaced by the full ones. `tool`: (name, short name, is a flag).
fn picard_args(argv: &[String], tool: &[(&str, &str, bool)]) -> Res<Vec<(String, String)>> {
    let argv = crate::cli::expand_arguments_files(argv.to_vec())?;
    let lookup = |name: &str| tool.iter().chain(PICARD_COMMON.iter()).find(|(long, short, _)| *long == name || (!short.is_empty() && *short == name)).copied();
    let mut out = Vec::new();
    let mut it = argv.into_iter().peekable();
    while let Some(tok) = it.next() {
        if matches!(tok.as_str(), "-h" | "--help" | "-H") {
            out.push(("help".to_string(), String::new()));
            continue;
        }
        if let Some(name) = tok.strip_prefix("--").or_else(|| tok.strip_prefix('-')) {
            let Some((long, _, flag)) = lookup(name) else { return Err(format!("A USER ERROR has occurred: {name} is not a recognized option").into()) };
            let value = if flag {
                match it.next_if(|v| matches!(v.to_ascii_lowercase().as_str(), "true" | "false" | "t" | "f")) {
                    Some(v) => if v.to_ascii_lowercase().starts_with('t') { "true" } else { "false" }.to_string(),
                    None => "true".to_string(),
                }
            } else {
                it.next().ok_or_else(|| format!("A USER ERROR has occurred: Missing argument value for {name}"))?
            };
            out.push((long.to_string(), value));
        } else if let Some((name, value)) = tok.split_once('=') {
            let Some((long, _, _)) = lookup(name) else { return Err(format!("A USER ERROR has occurred: {name} is not a recognized option").into()) };
            out.push((long.to_string(), value.to_string()));
        } else {
            return Err(format!("A USER ERROR has occurred: Invalid argument '{tok}'.").into());
        }
    }
    Ok(out)
}

fn picard_bool(k: &str, v: &str) -> Res<bool> {
    match v.to_ascii_lowercase().as_str() {
        "true" | "t" => Ok(true),
        "false" | "f" => Ok(false),
        _ => Err(format!("bad value '{v}' for {k} (true, false)").into()),
    }
}

const PICARD_COMMON_USAGE: &str = "  TMP_DIR, VERBOSITY, QUIET, VALIDATION_STRINGENCY, COMPRESSION_LEVEL, MAX_RECORDS_IN_RAM, USE_JDK_DEFLATER,\n\
  USE_JDK_INFLATER, GA4GH_CLIENT_SECRETS   accepted without effect (also CREATE_MD5_FILE for VCF outputs, as in Picard)\n\
arguments are written NAME=value (picard.jar) or -NAME value / --NAME value (the Picard tools in the GATK jar)\n";

const MERGE_VCFS_USAGE: &str = "mutect2-rs MergeVcfs - port of Picard MergeVcfs\n\n\
usage: mutect2-rs MergeVcfs I=a.vcf I=b.vcf O=merged.vcf      (or -I a.vcf -I b.vcf -O merged.vcf)\n\n\
  INPUT, I=FILE                      sorted VCF (plain or .gz), or a .list file of them; repeatable\n\
  OUTPUT, O=FILE                     merged VCF (.gz for block gzip)\n\
  SEQUENCE_DICTIONARY, D=FILE        .dict for inputs without ##contig lines\n\
  COMMENT, CO=TEXT                   ##MergeVcfs.comment header line; repeatable\n\
  CREATE_INDEX=BOOL                  .idx / .tbi of the output (true)\n";

/// `mutect2-rs MergeVcfs <args>`
pub fn merge_vcfs(argv: &[String]) -> Res<()> {
    use m2_tools::merge_vcfs::{run_merge_vcfs, MergeArgs};
    let mut a = MergeArgs { create_index: true, ..Default::default() };
    let mut output = None::<String>;
    let mut quiet = false;
    for (k, v) in picard_args(argv, &[("INPUT", "I", false), ("OUTPUT", "O", false), ("SEQUENCE_DICTIONARY", "D", false), ("COMMENT", "CO", false)])? {
        match k.as_str() {
            "INPUT" => a.inputs.push(v),
            "OUTPUT" => output = Some(v),
            "SEQUENCE_DICTIONARY" => a.sequence_dictionary = Some(PathBuf::from(v)),
            "COMMENT" => a.comments.push(v),
            "CREATE_INDEX" => a.create_index = picard_bool(&k, &v)?,
            // CREATE_MD5_FILE: Picard writes no md5 for a VCF
            "QUIET" => quiet = picard_bool(&k, &v)?,
            "help" => {
                print!("{MERGE_VCFS_USAGE}{PICARD_COMMON_USAGE}");
                return Ok(());
            }
            _ => {}
        }
    }
    if a.inputs.is_empty() {
        return Err(format!("A USER ERROR has occurred: Argument INPUT was missing: Argument 'INPUT' is required\n\n{MERGE_VCFS_USAGE}").into());
    }
    a.output = PathBuf::from(output.ok_or_else(|| format!("A USER ERROR has occurred: Argument OUTPUT was missing: Argument 'OUTPUT' is required\n\n{MERGE_VCFS_USAGE}"))?);
    let n = run_merge_vcfs(&a).map_err(boxed)?;
    if !quiet {
        eprintln!("MergeVcfs: {} inputs, {n} records -> {}", a.inputs.len(), a.output.display());
    }
    Ok(())
}

/// The `@SQ` lines and the dictionary of a reference: its `.dict`, as GATK requires one next to the FASTA.
fn reference_dictionary(reference: &str) -> Res<(Vec<String>, m2_active::SeqDict)> {
    let dict_path = if reference.ends_with(".dict") {
        PathBuf::from(reference)
    } else {
        m2_tools::calibrate_dragstr::dictionary_path_of(Path::new(reference)).ok_or_else(|| format!("A USER ERROR has occurred: Fasta dict file for reference {reference} does not exist. Please see http://gatkforums.broadinstitute.org/discussion/1601/how-can-i-prepare-a-fasta-file-to-use-as-reference for help creating it."))?
    };
    let text = std::fs::read_to_string(&dict_path).map_err(|e| format!("{}: {e}", dict_path.display()))?;
    let mut dict = m2_active::SeqDict { names: Vec::new(), lengths: Vec::new() };
    let mut lines = Vec::new();
    for l in text.lines().filter(|l| l.starts_with("@SQ")) {
        let field = |k: &str| l.split('\t').find_map(|f| f.strip_prefix(k));
        let (Some(n), Some(len)) = (field("SN:"), field("LN:").and_then(|x| x.parse::<i64>().ok())) else { return Err(format!("{}: @SQ line without SN and LN", dict_path.display()).into()) };
        dict.names.push(n.to_string());
        dict.lengths.push(len);
        lines.push(l.to_string());
    }
    if lines.is_empty() {
        return Err(format!("{}: no @SQ lines", dict_path.display()).into());
    }
    Ok((lines, dict))
}

/// `-L`, `-XL`, `-ip`, `-ixp`, `-isr`, `-imr`
#[derive(Default)]
struct IntervalArgs {
    include: Vec<String>,
    exclude: Vec<String>,
    padding: i64,
    exclusion_padding: i64,
    rules: m2_tools::intervals::IntervalRules,
}

impl IntervalArgs {
    /// Takes the argument if it is an interval argument.
    fn parse(&mut self, k: &str, val: &mut dyn FnMut() -> Result<String, String>) -> Res<bool> {
        match k {
            "-L" | "--intervals" => self.include.push(val()?),
            "-XL" | "--exclude-intervals" => self.exclude.push(val()?),
            "-ip" | "--interval-padding" => self.padding = num(k, val()?)?,
            "-ixp" | "--interval-exclusion-padding" => self.exclusion_padding = num(k, val()?)?,
            _ => return self.rules.parse_arg(k, val).map_err(boxed),
        }
        Ok(true)
    }

    fn given(&self) -> bool {
        !self.include.is_empty() || !self.exclude.is_empty()
    }

    fn resolve(&self, dict: &m2_active::SeqDict) -> Res<Vec<m2_core::Loc>> {
        let header = m2_active::MergedHeader::from_headers(&[("@HD\tVN:1.6\n".to_string(), dict.clone())]).map_err(|e| e.to_string())?;
        m2_tools::intervals::resolve_with(&self.include, &self.exclude, self.padding, self.exclusion_padding, &header, self.rules).map_err(boxed)
    }
}

const SPLIT_INTERVALS_USAGE: &str = "mutect2-rs SplitIntervals - port of GATK SplitIntervals\n\n\
usage: mutect2-rs SplitIntervals -R ref.fasta [-L intervals] -scatter N -O dir [options]\n\n\
  -R, --reference FILE               FASTA with its .dict (or the .dict itself); the dictionary is written to every list\n\
  -O, --output DIR                   directory of the interval lists (created if missing)\n\
  -scatter, --scatter-count N        number of lists (1)\n\
  -mode, --subdivision-mode MODE     INTERVAL_SUBDIVISION (default), BALANCING_WITHOUT_INTERVAL_SUBDIVISION,\n\
                                     BALANCING_WITHOUT_INTERVAL_SUBDIVISION_WITH_OVERFLOW, INTERVAL_COUNT,\n\
                                     INTERVAL_COUNT_WITH_DISTRIBUTED_REMAINDER\n\
  --dont-mix-contigs                 split lists with intervals of several contigs\n\
  --min-contig-size N                without -L: only contigs of at least this length (0)\n\
  --interval-file-prefix S           (empty)\n\
  --extension S                      (-scattered.interval_list)\n\
  --interval-file-num-digits N       (4)\n\
  -L, --intervals X  -XL, --exclude-intervals X  -ip, --interval-padding N  -ixp, --interval-exclusion-padding N\n\
  -isr, --interval-set-rule UNION|INTERSECTION  -imr, --interval-merging-rule ALL|OVERLAPPING_ONLY\n\
  --quiet\n";

/// `mutect2-rs SplitIntervals <args>`
pub fn split_intervals(argv: &[String]) -> Res<()> {
    use m2_tools::split_intervals::{write_interval_lists, Iv, ScatterMode, SplitArgs};
    let mut a = SplitArgs::default();
    let (mut reference, mut output) = (None::<String>, None::<String>);
    let mut iv = IntervalArgs::default();
    let mut min_contig_size = 0i64;
    let mut quiet = false;
    let mut it = argv.iter().cloned().peekable();
    while let Some(k) = it.next() {
        let missing = format!("missing value for {k}");
        let mut val = || it.next().ok_or_else(|| missing.clone());
        if iv.parse(&k, &mut val)? {
            continue;
        }
        match k.as_str() {
            "-R" | "--reference" | "--sequence-dictionary" => reference = Some(val()?),
            "-O" | "--output" => output = Some(val()?),
            "-scatter" | "--scatter-count" => a.scatter_count = num(&k, val()?)?,
            "-mode" | "--subdivision-mode" => {
                let v = val()?;
                a.mode = ScatterMode::parse(&v).ok_or_else(|| format!("bad value '{v}' for --subdivision-mode ({})", ScatterMode::NAMES.join(", ")))?;
            }
            "--min-contig-size" => min_contig_size = num(&k, val()?)?,
            "--interval-file-prefix" => a.prefix = val()?,
            "--extension" => a.extension = val()?,
            "--interval-file-num-digits" => {
                a.num_digits = num(&k, val()?)?;
                if a.num_digits < 1 {
                    return Err("A USER ERROR has occurred: Argument --interval-file-num-digits has a bad value: it must be at least 1".into());
                }
            }
            "--dont-mix-contigs" => a.dont_mix_contigs = !matches!(it.next_if(|v| matches!(v.as_str(), "true" | "false")).as_deref(), Some("false")),
            "--quiet" => quiet = true,
            "-h" | "--help" => {
                print!("{SPLIT_INTERVALS_USAGE}");
                return Ok(());
            }
            o => return Err(format!("unknown argument {o}\n\n{SPLIT_INTERVALS_USAGE}").into()),
        }
    }
    let reference = reference.ok_or("A USER ERROR has occurred: We require a sequence dictionary from a reference, a source of reads, or a source of variants to process intervals.")?;
    a.output_dir = PathBuf::from(output.ok_or_else(|| format!("-O is required\n\n{SPLIT_INTERVALS_USAGE}"))?);
    let (sq_lines, dict) = reference_dictionary(&reference)?;
    let intervals: Vec<Iv> = if iv.given() {
        iv.resolve(&dict)?.iter().map(|l| Iv { tid: l.tid as usize, start: l.start, end: l.end }).collect()
    } else {
        dict.lengths.iter().enumerate().filter(|(_, len)| **len >= min_contig_size).map(|(tid, len)| Iv { tid, start: 1, end: *len }).collect()
    };
    let files = write_interval_lists(&a, &intervals, &sq_lines, &dict.names).map_err(boxed)?;
    if !quiet {
        eprintln!("SplitIntervals: {} intervals -> {} lists in {}", intervals.len(), files.len(), a.output_dir.display());
    }
    Ok(())
}
