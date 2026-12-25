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
        "VariantFiltration" => return Some(variant_filtration(&crate::argv::args().skip(2).collect::<Vec<_>>())),
        "Funcotator" => return Some(funcotator(&crate::argv::args().skip(2).collect::<Vec<_>>())),
        "LeftAlignAndTrimVariants" => return Some(left_align_and_trim(&crate::argv::args().skip(2).collect::<Vec<_>>())),
        "SelectVariants" => return Some(select_variants(&crate::argv::args().skip(2).collect::<Vec<_>>())),
        "MergeVcfs" => return Some(merge_vcfs(&crate::argv::args().skip(2).collect::<Vec<_>>())),
        "LiftoverVcf" => return Some(liftover_vcf(&crate::argv::args().skip(2).collect::<Vec<_>>())),
        "GatherBamFiles" => return Some(gather_bam_files(&crate::argv::args().skip(2).collect::<Vec<_>>())),
        "SortSam" => return Some(sort_sam(&crate::argv::args().skip(2).collect::<Vec<_>>())),
        "BuildBamIndex" => return Some(build_bam_index(&crate::argv::args().skip(2).collect::<Vec<_>>())),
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

const LIFTOVER_VCF_USAGE: &str = "mutect2-rs LiftoverVcf - port of Picard LiftoverVcf\n\n\
usage: mutect2-rs LiftoverVcf I=in.vcf O=lifted.vcf CHAIN=a_to_b.chain REJECT=rejected.vcf R=b.fasta\n\n\
  INPUT, I=FILE                      VCF to lift (plain or .gz)\n\
  OUTPUT, O=FILE                     lifted VCF, sorted by the dictionary of the reference, with its .idx / .tbi\n\
  CHAIN, C=FILE                      UCSC chain file from the build of the input to the build of the reference\n\
  REJECT=FILE                        the records that cannot be lifted, in the coordinates of the input; FILTER is the\n\
                                     reason (NoTarget, IndelStraddlesMultipleIntervals, MismatchedRefAllele, CannotLiftOver)\n\
  REFERENCE_SEQUENCE, R=FILE         FASTA of the target build, with its .dict\n\
  LIFTOVER_MIN_MATCH=X               fraction of a variant's reference span one chain must cover (1.0)\n\
  RECOVER_SWAPPED_REF_ALT=BOOL       swap REF and ALT of a biallelic SNP whose ALT is the new reference base (false);\n\
                                     TAGS_TO_REVERSE (AF) become 1-x, TAGS_TO_DROP (MAX_AF) are removed; values given\n\
                                     for the two lists are added to these defaults, `null` empties a list\n\
  WRITE_ORIGINAL_POSITION=BOOL       OriginalContig / OriginalStart INFO fields (false)\n\
  WRITE_ORIGINAL_ALLELES=BOOL        OriginalAlleles INFO field where the alleles changed (false)\n\
  WARN_ON_MISSING_CONTIG, WMC=BOOL   reject, not fail, a record lifted to a contig the reference lacks (false)\n\
  ALLOW_MISSING_FIELDS_IN_HEADER=BOOL   write INFO / FILTER / FORMAT keys without header lines (false)\n\
  DISABLE_SORT=BOOL                  write in input order, without an index (false)\n\
  LOG_FAILED_INTERVALS, LFI          accepted without effect\n\
Records on the reverse strand of a chain are reverse complemented and their indels left-aligned, as in Picard.\n";

/// `mutect2-rs LiftoverVcf <args>`
pub fn liftover_vcf(argv: &[String]) -> Res<()> {
    use m2_tools::liftover_vcf::{run_liftover_vcf, LiftArgs};
    let mut a = LiftArgs::default();
    let (mut input, mut output, mut chain, mut reject, mut reference) = (None::<String>, None::<String>, None::<String>, None::<String>, None::<String>);
    let (mut quiet, mut create_index) = (false, false);
    const TOOL: &[(&str, &str, bool)] = &[
        ("INPUT", "I", false), ("OUTPUT", "O", false), ("CHAIN", "C", false), ("REJECT", "", false), ("WARN_ON_MISSING_CONTIG", "WMC", true), ("LOG_FAILED_INTERVALS", "LFI", true),
        ("WRITE_ORIGINAL_POSITION", "", true), ("WRITE_ORIGINAL_ALLELES", "", true), ("LIFTOVER_MIN_MATCH", "", false), ("ALLOW_MISSING_FIELDS_IN_HEADER", "", true),
        ("RECOVER_SWAPPED_REF_ALT", "", true), ("TAGS_TO_REVERSE", "", false), ("TAGS_TO_DROP", "", false), ("DISABLE_SORT", "", true),
    ];
    for (k, v) in picard_args(argv, TOOL)? {
        // a collection argument: values are added to the default, `null` empties the list
        let collect = |list: &mut Vec<String>, v: String| if v == "null" { list.clear() } else { list.push(v) };
        match k.as_str() {
            "INPUT" => input = Some(v),
            "OUTPUT" => output = Some(v),
            "CHAIN" => chain = Some(v),
            "REJECT" => reject = Some(v),
            "REFERENCE_SEQUENCE" => reference = Some(v),
            "WARN_ON_MISSING_CONTIG" => a.warn_on_missing_contig = picard_bool(&k, &v)?,
            "WRITE_ORIGINAL_POSITION" => a.write_original_position = picard_bool(&k, &v)?,
            "WRITE_ORIGINAL_ALLELES" => a.write_original_alleles = picard_bool(&k, &v)?,
            "LIFTOVER_MIN_MATCH" => a.min_match = num(&k, v)?,
            "ALLOW_MISSING_FIELDS_IN_HEADER" => a.allow_missing_fields_in_header = picard_bool(&k, &v)?,
            "RECOVER_SWAPPED_REF_ALT" => a.recover_swapped_ref_alt = picard_bool(&k, &v)?,
            "TAGS_TO_REVERSE" => collect(&mut a.tags_to_reverse, v),
            "TAGS_TO_DROP" => collect(&mut a.tags_to_drop, v),
            "DISABLE_SORT" => a.disable_sort = picard_bool(&k, &v)?,
            "CREATE_INDEX" => create_index = picard_bool(&k, &v)?,
            "QUIET" => quiet = picard_bool(&k, &v)?,
            "help" => {
                print!("{LIFTOVER_VCF_USAGE}{PICARD_COMMON_USAGE}");
                return Ok(());
            }
            _ => {}
        }
    }
    let required = |v: Option<String>, name: &str| v.ok_or_else(|| format!("A USER ERROR has occurred: Argument {name} was missing: Argument '{name}' is required\n\n{LIFTOVER_VCF_USAGE}"));
    a.input = required(input, "INPUT")?;
    a.output = PathBuf::from(required(output, "OUTPUT")?);
    a.chain = PathBuf::from(required(chain, "CHAIN")?);
    a.reject = PathBuf::from(required(reject, "REJECT")?);
    a.reference = PathBuf::from(required(reference, "REFERENCE_SEQUENCE")?);
    if create_index && a.disable_sort {
        return Err("CREATE_INDEX=true and DISABLE_SORT=true are mutually exclusive.".into());
    }
    let s = run_liftover_vcf(&a).map_err(boxed)?;
    if !quiet {
        let failed = s.failed_liftover + s.failed_allele_check;
        eprintln!("LiftoverVcf: {} variants, {} lifted -> {}; {} failed to lift over, {} had a mismatching reference allele -> {}", s.total, s.lifted(), a.output.display(), s.failed_liftover, s.failed_allele_check, a.reject.display());
        if !a.recover_swapped_ref_alt && s.swapped_ref_alt > 0 {
            eprintln!("LiftoverVcf: {} variants with a swapped REF/ALT were identified, but were not recovered (RECOVER_SWAPPED_REF_ALT)", s.swapped_ref_alt);
        }
        let _ = failed;
    }
    Ok(())
}

const SAM_TOOLS_NOTE: &str = "BAM files only (SAM and CRAM are not ported). Records are not validated: VALIDATION_STRINGENCY is accepted,\n\
and where Picard with its default STRICT stops at an invalid record, this port goes on as with LENIENT.\n";

const GATHER_BAM_FILES_USAGE: &str = "mutect2-rs GatherBamFiles - port of Picard GatherBamFiles (block copying)\n\n\
usage: mutect2-rs GatherBamFiles I=a.bam I=b.bam O=gathered.bam\n\n\
  INPUT, I=FILE                      BAM files in the order of their records, or a text file listing them; repeatable\n\
  OUTPUT, O=FILE                     the first file followed by the records of the others (header of the first file)\n\
  CREATE_INDEX=BOOL                  also x.bai (false)       CREATE_MD5_FILE=BOOL   also x.bam.md5 (false)\n";

/// `mutect2-rs GatherBamFiles <args>`
pub fn gather_bam_files(argv: &[String]) -> Res<()> {
    let (mut inputs, mut output, mut index, mut md5, mut quiet) = (Vec::new(), None::<String>, false, false, false);
    for (k, v) in picard_args(argv, &[("INPUT", "I", false), ("OUTPUT", "O", false)])? {
        match k.as_str() {
            "INPUT" => inputs.push(v),
            "OUTPUT" => output = Some(v),
            "CREATE_INDEX" => index = picard_bool(&k, &v)?,
            "CREATE_MD5_FILE" => md5 = picard_bool(&k, &v)?,
            "QUIET" => quiet = picard_bool(&k, &v)?,
            "help" => {
                print!("{GATHER_BAM_FILES_USAGE}{SAM_TOOLS_NOTE}{PICARD_COMMON_USAGE}");
                return Ok(());
            }
            _ => {}
        }
    }
    if inputs.is_empty() {
        return Err(format!("A USER ERROR has occurred: Argument INPUT was missing: Argument 'INPUT' is required\n\n{GATHER_BAM_FILES_USAGE}").into());
    }
    let output = output.ok_or_else(|| format!("A USER ERROR has occurred: Argument OUTPUT was missing: Argument 'OUTPUT' is required\n\n{GATHER_BAM_FILES_USAGE}"))?;
    let n = m2_tools::sam_tools::run_gather_bam_files(&inputs, Path::new(&output), index, md5).map_err(boxed)?;
    if !quiet {
        eprintln!("GatherBamFiles: {n} files -> {output}");
    }
    Ok(())
}

const SORT_SAM_USAGE: &str = "mutect2-rs SortSam - port of Picard SortSam\n\n\
usage: mutect2-rs SortSam I=in.bam O=sorted.bam SORT_ORDER=coordinate\n\n\
  INPUT, I=FILE                      BAM file\n\
  OUTPUT, O=FILE                     sorted BAM; records that compare equal keep their input order\n\
  SORT_ORDER, SO=ORDER               coordinate or queryname (duplicate is not ported)\n\
  CREATE_INDEX=BOOL                  also x.bai, for coordinate order (false)\n\
  CREATE_MD5_FILE=BOOL               also x.bam.md5 (false)\n\
The records are sorted in memory (Picard spills to disk after MAX_RECORDS_IN_RAM records).\n";

/// `mutect2-rs SortSam <args>`
pub fn sort_sam(argv: &[String]) -> Res<()> {
    use m2_tools::sam_tools::SortOrder;
    let (mut input, mut output, mut order, mut index, mut md5, mut quiet) = (None::<String>, None::<String>, None::<SortOrder>, false, false, false);
    for (k, v) in picard_args(argv, &[("INPUT", "I", false), ("OUTPUT", "O", false), ("SORT_ORDER", "SO", false)])? {
        match k.as_str() {
            "INPUT" => input = Some(v),
            "OUTPUT" => output = Some(v),
            "SORT_ORDER" => {
                order = Some(match v.as_str() {
                    "coordinate" => SortOrder::Coordinate,
                    "queryname" => SortOrder::Queryname,
                    "duplicate" => return Err("SORT_ORDER duplicate is not ported (coordinate, queryname)".into()),
                    o => return Err(format!("A USER ERROR has occurred: Argument SORT_ORDER has a bad value: {o} (queryname, coordinate, duplicate)").into()),
                })
            }
            "CREATE_INDEX" => index = picard_bool(&k, &v)?,
            "CREATE_MD5_FILE" => md5 = picard_bool(&k, &v)?,
            "QUIET" => quiet = picard_bool(&k, &v)?,
            "help" => {
                print!("{SORT_SAM_USAGE}{SAM_TOOLS_NOTE}{PICARD_COMMON_USAGE}");
                return Ok(());
            }
            _ => {}
        }
    }
    let required = |name: &str| format!("A USER ERROR has occurred: Argument {name} was missing: Argument '{name}' is required\n\n{SORT_SAM_USAGE}");
    let (input, output) = (input.ok_or_else(|| required("INPUT"))?, output.ok_or_else(|| required("OUTPUT"))?);
    let order = order.ok_or_else(|| required("SORT_ORDER"))?;
    let n = m2_tools::sam_tools::run_sort_sam(Path::new(&input), Path::new(&output), order, index, md5).map_err(boxed)?;
    if !quiet {
        eprintln!("SortSam: {n} records in {} order -> {output}", order.name());
    }
    Ok(())
}

const BUILD_BAM_INDEX_USAGE: &str = "mutect2-rs BuildBamIndex - port of Picard BuildBamIndex\n\n\
usage: mutect2-rs BuildBamIndex I=sorted.bam [O=sorted.bai]\n\n\
  INPUT, I=FILE                      coordinate-sorted BAM (its header must say SO:coordinate)\n\
  OUTPUT, O=FILE                     the index; default, as in Picard: x.bai for x.bam, in the working directory\n";

/// `mutect2-rs BuildBamIndex <args>`
pub fn build_bam_index(argv: &[String]) -> Res<()> {
    let (mut input, mut output, mut quiet) = (None::<String>, None::<String>, false);
    for (k, v) in picard_args(argv, &[("INPUT", "I", false), ("OUTPUT", "O", false)])? {
        match k.as_str() {
            "INPUT" => input = Some(v),
            "OUTPUT" => output = Some(v),
            "QUIET" => quiet = picard_bool(&k, &v)?,
            "help" => {
                print!("{BUILD_BAM_INDEX_USAGE}{SAM_TOOLS_NOTE}{PICARD_COMMON_USAGE}");
                return Ok(());
            }
            _ => {}
        }
    }
    let input = input.ok_or_else(|| format!("A USER ERROR has occurred: Argument INPUT was missing: Argument 'INPUT' is required\n\n{BUILD_BAM_INDEX_USAGE}"))?;
    let out = m2_tools::sam_tools::run_build_bam_index(Path::new(&input), output.as_deref().map(Path::new)).map_err(boxed)?;
    if !quiet {
        eprintln!("BuildBamIndex: {input} -> {}", out.display());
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

// ------------------------------------------------------------------------------------------------------------
// GATK variant walkers
// ------------------------------------------------------------------------------------------------------------

/// The arguments of a tool, one name at a time. GATK takes a name with one or two dashes; names are matched without
/// them.
struct Args {
    it: std::iter::Peekable<std::vec::IntoIter<String>>,
    name: String,
}

impl Args {
    fn new(argv: Vec<String>) -> Args {
        Args { it: argv.into_iter().peekable(), name: String::new() }
    }
    /// The next argument name without its dashes; `Err` for a token that is not an argument name.
    fn next_name(&mut self) -> Option<Res<String>> {
        let tok = self.it.next()?;
        let bare = tok.trim_start_matches('-');
        if !tok.starts_with('-') || tok.len() - bare.len() > 2 || bare.is_empty() {
            return Some(Err(format!("A USER ERROR has occurred: Invalid argument '{tok}'.").into()));
        }
        let bare = bare.to_string();
        self.name = tok;
        Some(Ok(bare))
    }
    fn val(&mut self) -> Result<String, String> {
        self.it.next().ok_or_else(|| format!("missing value for {}", self.name))
    }
    fn num<T: std::str::FromStr>(&mut self) -> Res<T> {
        let v = self.val()?;
        v.parse::<T>().map_err(|_| format!("bad value '{v}' for {}", self.name).into())
    }
    /// A flag: an optional `true` / `false` follows.
    fn flag(&mut self) -> bool {
        match self.it.next_if(|v| matches!(v.to_ascii_lowercase().as_str(), "true" | "false" | "t" | "f")) {
            Some(v) => v.to_ascii_lowercase().starts_with('t'),
            None => true,
        }
    }
}

/// What every VariantWalker of this module takes: `-V`, `-O`, `-R`, the interval arguments.
#[derive(Default)]
struct Walker {
    variant: Option<String>,
    output: Option<String>,
    reference: Option<String>,
    ivs: crate::filter_cmd::VariantIntervals,
    quiet: bool,
}

impl Walker {
    /// Takes the argument if it is one of the walker's.
    fn parse(&mut self, name: &str, args: &mut Args) -> Res<bool> {
        match name {
            "V" | "variant" => self.variant = Some(args.val()?),
            "O" | "output" => self.output = Some(args.val()?),
            "R" | "reference" => self.reference = Some(args.val()?),
            "quiet" => self.quiet = true,
            "L" | "intervals" | "XL" | "exclude-intervals" | "ip" | "interval-padding" | "ixp" | "interval-exclusion-padding" | "isr" | "interval-set-rule" | "imr" | "interval-merging-rule"
            | "variant-output-filtering" => {
                let k = if name.len() <= 3 { format!("-{name}") } else { format!("--{name}") };
                let mut val = || args.val();
                self.ivs.parse_arg(&k, &mut val)?;
            }
            _ => return Ok(false),
        }
        Ok(true)
    }

    /// The input VCF and which of its records are traversed (`-L`).
    #[allow(clippy::type_complexity)]
    fn read(&self, usage: &str) -> Res<(m2_filter::vcf::VcfFile, Option<Vec<bool>>, Option<Box<dyn Fn(&str, i64, i64) -> bool>>)> {
        let variant = self.variant.as_ref().ok_or_else(|| format!("A USER ERROR has occurred: Argument variant was missing: Argument 'variant' is required\n\n{usage}"))?;
        if self.output.is_none() {
            return Err(format!("A USER ERROR has occurred: Argument output was missing: Argument 'output' is required\n\n{usage}").into());
        }
        if !Path::new(variant).is_file() {
            return Err(format!("A USER ERROR has occurred: Couldn't read file {variant}. Error was: It doesn't exist.").into());
        }
        let input = m2_filter::vcf::read_vcf(Path::new(variant)).map_err(|e| e.to_string())?;
        let (traversed, output_filter) = self.ivs.select(&input, self.reference.as_deref())?;
        Ok((input, traversed, output_filter))
    }

    /// After the output VCF is closed: `--variant-output-filtering`, `--sites-only-vcf-output`, index and md5.
    fn finish(&self, output_filter: Option<Box<dyn Fn(&str, i64, i64) -> bool>>) -> Res<()> {
        let output = self.output.as_ref().unwrap();
        if let Some(keep) = output_filter {
            use std::io::{BufRead, Write};
            let tmp = format!("{output}.unfiltered.tmp");
            std::fs::rename(output, &tmp)?;
            {
                let r = m2_tools::vcfio::open_text(Path::new(&tmp)).map_err(|e| e.to_string())?;
                let mut w = m2_tools::vcf_index::create_vcf(Path::new(output), false)?;
                for line in r.lines() {
                    let line = line?;
                    let ok = line.starts_with('#') || {
                        let f: Vec<&str> = line.splitn(9, '\t').collect();
                        let start: i64 = f[1].parse()?;
                        keep(f[0], start, m2_tools::vcfio::record_end(start, f[3], f[7]))
                    };
                    if ok {
                        writeln!(w, "{line}")?;
                    }
                }
                w.flush()?;
            }
            std::fs::remove_file(&tmp)?;
        }
        let out_opts = crate::out_cmd::OutOpts::from_env();
        if out_opts.sites_only {
            crate::out_cmd::make_sites_only(output)?;
        }
        out_opts.finish_vcf_with_dict(output, None, crate::out_cmd::best_available_dictionary(None, self.reference.as_deref()).as_deref())
    }
}

/// `GATKTool.getDefaultToolVCFHeaderLines`: the command line and `##source`, unless `--add-output-vcf-command-line false`.
fn tool_header_lines(tool: &str) -> Vec<String> {
    if !crate::out_cmd::OutOpts::from_env().vcf_command_line {
        return Vec::new();
    }
    vec![
        format!("##Mutect2RsCommandLine=<ID={tool},Version=\"{}\",CommandLine=\"{}\">", env!("CARGO_PKG_VERSION"), std::env::args().collect::<Vec<_>>().join(" ").replace('"', "'")),
        format!("##source={tool}"),
    ]
}

/// The arguments of a walker without the engine and output arguments that are read elsewhere or change nothing.
fn walker_args(argv: &[String]) -> Res<Args> {
    let argv = crate::filter_cmd::engine_args(argv, true)?;
    let mut out = Vec::with_capacity(argv.len());
    let mut it = argv.into_iter().peekable();
    while let Some(k) = it.next() {
        let bare = k.trim_start_matches('-');
        let dashed = k.starts_with('-') && k.len() - bare.len() <= 2;
        if dashed && matches!(bare, "sites-only-vcf-output" | "create-output-variant-index" | "OVI" | "create-output-variant-md5" | "OVM" | "add-output-vcf-command-line" | "disable-sequence-dictionary-validation" | "lenient" | "LE") {
            it.next_if(|v| matches!(v.to_ascii_lowercase().as_str(), "true" | "false" | "t" | "f"));
        } else if dashed && matches!(bare, "verbosity" | "tmp-dir" | "max-variants-per-shard" | "seconds-between-progress-updates" | "gcs-project-for-requester-pays" | "gatk-config-file" | "sequence-dictionary") {
            it.next();
        } else if dashed && bare == "QUIET" {
            it.next_if(|v| matches!(v.to_ascii_lowercase().as_str(), "true" | "false" | "t" | "f"));
        } else {
            out.push(k);
        }
    }
    Ok(Args::new(out))
}

const WALKER_USAGE: &str = "  -V, --variant FILE                 input VCF (plain or .gz)\n\
  -O, --output FILE                  output VCF (.gz for block gzip; .idx / .tbi index as GATK writes it)\n\
  -R, --reference FILE               its dictionary is used for -L when the VCF header has no contig lines\n\
  -L, --intervals X  -XL, --exclude-intervals X  -ip N  -ixp N  -isr RULE  -imr RULE\n\
                                     only the variants overlapping the intervals are read\n\
  --variant-output-filtering MODE    STARTS_IN, ENDS_IN, OVERLAPS, CONTAINED, ANYWHERE\n\
  --sites-only-vcf-output, --create-output-variant-index BOOL, --create-output-variant-md5,\n\
  --add-output-vcf-command-line BOOL, --arguments_file FILE, --quiet\n";

const VARIANT_FILTRATION_USAGE: &str = "mutect2-rs VariantFiltration - port of GATK VariantFiltration\n\n\
usage: mutect2-rs VariantFiltration -V in.vcf -O out.vcf [--filter-name N --filter-expression E ...] [--mask FILE --mask-name N]\n\n\
  -filter, --filter-expression E     JEXL expression on the variant; one --filter-name per expression\n\
  --filter-name NAME                 the filter a matching variant gets\n\
  -G-filter, --genotype-filter-expression E   JEXL expression on a genotype (FORMAT keys, isHet, ...)\n\
  -G-filter-name, --genotype-filter-name NAME the FT value a matching genotype gets\n\
  -mask, --mask FILE                 BED or VCF; variants overlapping a mask record get --mask-name\n\
  --mask-name NAME (Mask)  --mask-extension N (0)  --mask-description TEXT  --filter-not-in-mask\n\
  -cluster, --cluster-size N (3)  -window, --cluster-window-size N (0: off)   the SnpCluster filter\n\
  --apply-allele-specific-filters    the mask (and the expressions) per alternate allele: AS_FilterStatus is\n\
                                     updated and a filter every allele got becomes a site filter\n\
  --invalidate-previous-filters      drop the filters of the input\n\
  -invfilter, --invert-filter-expression  -invG-filter, --invert-genotype-filter-expression\n\
  --missing-values-evaluate-as-failing    an expression on a missing value filters (default: it does not)\n\
  --set-filtered-genotype-to-no-call      ./. for filtered genotypes; AC, AN, AF are recomputed\n\
JEXL: INFO keys, CHROM POS TYPE QUAL N_ALLELES FILTER homRefCount hetCount homVarCount, filter names; for genotypes\n\
FORMAT keys, GT GQ FT isHom isHomRef isHet isHomVar isCalled isNoCall isMixed isAvailable isPassFT; literals;\n\
== != < <= > >= (eq ne lt le gt ge), + - * / % (div mod), && || ! (and or not), parentheses, X[i] / X.i,\n\
and methods of vc, g and vc.getGenotype(sample): isSNP isIndel isMNP isMixed isSymbolic isBiallelic isVariant\n\
isFiltered isNotFiltered isSimpleInsertion isSimpleDeletion isComplexIndel getStart getEnd getContig getID hasID\n\
getNAlleles getNSamples getType getPhredScaledQual getAttribute hasAttribute getAttributeAsInt/Double/String\n\
getHomRefCount getHetCount getHomVarCount getNoCallCount getCalledChrCount; getDP getGQ getAD getPL hasDP hasGQ\n\
hasAD hasPL isHet isHom isHomRef isHomVar isCalled isNoCall isMixed isFiltered isPhased getPloidy getType\n\
getFilters getSampleName getGenotypeString getAnyAttribute getExtendedAttribute hasAnyAttribute.\n\
Not supported (an error names the construct): =~ and !~, the ternary operator, empty() / size(), bitwise\n\
operators, ALLELES, any other method.\n";

/// `mutect2-rs VariantFiltration <args>`
pub fn variant_filtration(argv: &[String]) -> Res<()> {
    use m2_tools::variant_filtration::{run_variant_filtration, VfArgs};
    let mut a = VfArgs::default();
    let mut w = Walker::default();
    let (mut names, mut exprs, mut g_names, mut g_exprs) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut args = walker_args(argv)?;
    while let Some(name) = args.next_name() {
        let name = name?;
        if w.parse(&name, &mut args)? {
            continue;
        }
        match name.as_str() {
            "filter" | "filter-expression" => exprs.push(args.val()?),
            "filter-name" => names.push(args.val()?),
            "G-filter" | "genotype-filter-expression" => g_exprs.push(args.val()?),
            "G-filter-name" | "genotype-filter-name" => g_names.push(args.val()?),
            "mask" => a.mask = Some(PathBuf::from(args.val()?)),
            "mask-name" => a.mask_name = args.val()?,
            "mask-extension" => a.mask_extension = args.num()?,
            "mask-description" => a.mask_description = Some(args.val()?),
            "filter-not-in-mask" => a.filter_not_in_mask = args.flag(),
            "cluster" | "cluster-size" => a.cluster_size = args.num()?,
            "window" | "cluster-window-size" => a.cluster_window = args.num()?,
            "missing-values-evaluate-as-failing" => a.missing_values_evaluate_as_failing = args.flag(),
            "invalidate-previous-filters" => a.invalidate_previous_filters = args.flag(),
            "invfilter" | "invert-filter-expression" => a.invert_filter_expression = args.flag(),
            "invG-filter" | "invert-genotype-filter-expression" => a.invert_genotype_filter_expression = args.flag(),
            "set-filtered-genotype-to-no-call" => a.set_filtered_genotype_to_no_call = args.flag(),
            "apply-allele-specific-filters" => a.apply_allele_specific_filters = args.flag(),
            "h" | "help" => {
                print!("{VARIANT_FILTRATION_USAGE}{WALKER_USAGE}");
                return Ok(());
            }
            o => return Err(format!("A USER ERROR has occurred: {o} is not a recognized option\n\n{VARIANT_FILTRATION_USAGE}{WALKER_USAGE}").into()),
        }
    }
    let pairs = |names: Vec<String>, exprs: Vec<String>| -> Res<Vec<(String, String)>> {
        if names.len() != exprs.len() {
            return Err(format!("java.lang.IllegalArgumentException: Inconsistent number of provided filter names and expressions: names=[{}] exps=[{}]", names.join(", "), exprs.join(", ")).into());
        }
        Ok(names.into_iter().zip(exprs).collect())
    };
    a.filters = pairs(names, exprs)?;
    a.genotype_filters = pairs(g_names, g_exprs)?;
    a.tool_header_lines = tool_header_lines("VariantFiltration");
    let (input, traversed, output_filter) = w.read(VARIANT_FILTRATION_USAGE)?;
    let output = w.output.clone().unwrap();
    let summary = run_variant_filtration(&input, &|i| traversed.as_ref().is_none_or(|t| t[i]), &a, Path::new(&output)).map_err(boxed)?;
    w.finish(output_filter)?;
    if !w.quiet {
        eprintln!("VariantFiltration: {} records, {} filtered -> {output}", summary.records, summary.filtered);
    }
    Ok(())
}

const FUNCOTATOR_USAGE: &str = "mutect2-rs Funcotator - port of GATK Funcotator\n\n\
usage: mutect2-rs Funcotator -R ref.fasta -V in.vcf -O out.vcf --output-file-format VCF --ref-version hg19|hg38 --data-sources-path DIR\n\n\
  --data-sources-path DIR            unpacked data sources directory (repeatable): one sub-directory per source, each\n\
                                     with <ref-version>/<name>.config; GENCODE (required), VCF, simpleXSV, locatableXSV\n\
  --ref-version V                    the sub-directory of each data source to use (hg19, hg38, ...)\n\
  --output-file-format VCF|MAF       VCF: a FUNCOTATION INFO field; MAF: one line per allele and transcript\n\
  --transcript-selection-mode M      CANONICAL (default), BEST_EFFECT, ALL\n\
  --transcript-list X                transcript ids to prefer (repeatable), or one file with an id per line\n\
  --annotation-default K:V  --annotation-override K:V  --exclude-field K     (repeatable)\n\
  --remove-filtered-variants         skip the variants with a filter\n\
  --five-prime-flank-size N (5000)  --three-prime-flank-size N (0)  --splice-site-window-size N (2)\n\
  --prefer-mane-transcripts          MANE_Plus_Clinical, then MANE_Select, before the basic transcripts\n\
  --custom-variant-classification-order TSV   lines of VARIANT_CLASSIFICATION<tab>severity (lower sorts first)\n\
  --reannotate-vcf                   annotate a VCF that Funcotator already annotated\n\
  --force-b37-to-hg19-reference-contig-conversion\n\
  --disable-sequence-dictionary-validation   accept a VCF without contig header lines\n\
Not ported: COSMIC (sqlite) data sources, Ensembl GTFs, data sources in a tar.gz or a bucket, segment files.\n";

/// `mutect2-rs Funcotator <args>`
pub fn funcotator(argv: &[String]) -> Res<()> {
    use m2_funco::engine::{run, FuncoArgs, OutputFormat};
    let mut a = FuncoArgs::default();
    let mut w = Walker::default();
    a.disable_sequence_dictionary_validation = {
        let at = argv.iter().position(|k| k.starts_with('-') && k.trim_start_matches('-') == "disable-sequence-dictionary-validation");
        at.is_some_and(|i| !argv.get(i + 1).is_some_and(|v| matches!(v.to_ascii_lowercase().as_str(), "false" | "f")))
    };
    let mut format: Option<String> = None;
    let mut args = walker_args(argv)?;
    while let Some(name) = args.next_name() {
        let name = name?;
        if w.parse(&name, &mut args)? {
            continue;
        }
        match name.as_str() {
            "ref-version" => a.ref_version = args.val()?,
            "data-sources-path" => a.data_sources.push(args.val()?),
            "output-file-format" => format = Some(args.val()?),
            "transcript-selection-mode" => {
                let v = args.val()?;
                a.mode = m2_funco::gencode::Mode::parse(&v).ok_or_else(|| format!("A USER ERROR has occurred: Argument transcript-selection-mode has a bad value: {v}. '{v}' is not a valid value for TranscriptSelectionMode. Allowed values are [BEST_EFFECT, CANONICAL, ALL]"))?;
            }
            "transcript-list" => a.transcript_list.push(args.val()?),
            "annotation-default" => a.annotation_defaults.push(args.val()?),
            "annotation-override" => a.annotation_overrides.push(args.val()?),
            "exclude-field" => a.exclude_fields.push(args.val()?),
            "remove-filtered-variants" => a.remove_filtered_variants = args.flag(),
            "five-prime-flank-size" => a.five_prime_flank = args.num()?,
            "three-prime-flank-size" => a.three_prime_flank = args.num()?,
            "splice-site-window-size" => a.splice_site_window = args.num()?,
            "prefer-mane-transcripts" => a.prefer_mane = args.flag(),
            "custom-variant-classification-order" => a.custom_variant_classification_order = Some(args.val()?),
            "reannotate-vcf" => a.reannotate_vcf = args.flag(),
            "force-b37-to-hg19-reference-contig-conversion" => a.force_b37_to_hg19 = args.flag(),
            "lookahead-cache-bp" | "min-num-bases-for-segment-funcotation" => {
                args.val()?;
            }
            "h" | "help" => {
                print!("{FUNCOTATOR_USAGE}{WALKER_USAGE}");
                return Ok(());
            }
            o => return Err(format!("A USER ERROR has occurred: {o} is not a recognized option\n\n{FUNCOTATOR_USAGE}{WALKER_USAGE}").into()),
        }
    }
    let missing = |n: &str| format!("A USER ERROR has occurred: Argument {n} was missing: Argument '{n}' is required\n\n{FUNCOTATOR_USAGE}{WALKER_USAGE}");
    a.output_format = match format.as_deref() {
        Some("VCF") => OutputFormat::Vcf,
        Some("MAF") => OutputFormat::Maf,
        Some("SEG") => return Err("A USER ERROR has occurred: This tool does not support segment annotation.  Please see `FuncotateSegments`.".into()),
        Some(v) => return Err(format!("A USER ERROR has occurred: Argument output-file-format has a bad value: {v}. '{v}' is not a valid value for OutputFormatType. Allowed values are [VCF, MAF, SEG]").into()),
        None => return Err(missing("output-file-format").into()),
    };
    if a.ref_version.is_empty() {
        return Err(missing("ref-version").into());
    }
    if a.data_sources.is_empty() {
        return Err(missing("data-sources-path").into());
    }
    a.reference = PathBuf::from(w.reference.clone().ok_or_else(|| missing("reference"))?);
    a.tool_header_lines = tool_header_lines("Funcotator");
    let (input, traversed, output_filter) = w.read(FUNCOTATOR_USAGE)?;
    a.variant_path = w.variant.clone().unwrap();
    let output = w.output.clone().unwrap();
    let summary = run(&input, &|i| traversed.as_ref().is_none_or(|t| t[i]), &a, Path::new(&output)).map_err(|e| e.to_string())?;
    if a.output_format == OutputFormat::Vcf {
        w.finish(output_filter)?;
    }
    if !w.quiet {
        eprintln!("Funcotator: {} variants, {} annotated -> {output}", summary.records, summary.written);
    }
    Ok(())
}

const LEFT_ALIGN_USAGE: &str = "mutect2-rs LeftAlignAndTrimVariants - port of GATK LeftAlignAndTrimVariants\n\n\
usage: mutect2-rs LeftAlignAndTrimVariants -R ref.fasta -V in.vcf -O out.vcf [--split-multi-allelics] [--dont-trim-alleles]\n\n\
  --split-multi-allelics             one record per alternate allele; records with FORMAT/AF (Mutect2) keep their\n\
                                     per-allele INFO and FORMAT values and get the filters of AS_FilterStatus,\n\
                                     other records keep AC / AF / AN only and get their genotypes subset\n\
  -no-trim, --dont-trim-alleles      do not trim the bases common to all alleles\n\
  --keep-original-ac                 AC_Orig, AF_Orig, AN_Orig for the split records without FORMAT/AF\n\
  --max-indel-length N (200)         longer indels are written as they are\n\
  --max-leading-bases N (1000)       how far to the left an indel may move\n\
Not ported: splitting records with PL and a ploidy above 2, or with the SAC annotation (an error says so).\n";

/// `mutect2-rs LeftAlignAndTrimVariants <args>`
pub fn left_align_and_trim(argv: &[String]) -> Res<()> {
    use m2_tools::left_align::{run_left_align, LaArgs};
    let mut a = LaArgs::default();
    let mut w = Walker::default();
    let mut args = walker_args(argv)?;
    while let Some(name) = args.next_name() {
        let name = name?;
        if w.parse(&name, &mut args)? {
            continue;
        }
        match name.as_str() {
            "split-multi-allelics" => a.split_multi_allelics = args.flag(),
            "no-trim" | "dont-trim-alleles" => a.dont_trim_alleles = args.flag(),
            "keep-original-ac" => a.keep_original_ac = args.flag(),
            "max-indel-length" => a.max_indel_length = args.num()?,
            "max-leading-bases" => a.max_leading_bases = args.num()?,
            "suppress-reference-path" => a.suppress_reference_path = args.flag(),
            "h" | "help" => {
                print!("{LEFT_ALIGN_USAGE}{WALKER_USAGE}");
                return Ok(());
            }
            o => return Err(format!("A USER ERROR has occurred: {o} is not a recognized option\n\n{LEFT_ALIGN_USAGE}{WALKER_USAGE}").into()),
        }
    }
    a.tool_header_lines = tool_header_lines("LeftAlignAndTrimVariants");
    let reference = w.reference.clone().ok_or_else(|| format!("A USER ERROR has occurred: Argument reference was missing: Argument 'reference' is required\n\n{LEFT_ALIGN_USAGE}"))?;
    let mut reference = m2_active::reference::Reference::open(&reference).map_err(|e| e.to_string())?;
    let (input, traversed, output_filter) = w.read(LEFT_ALIGN_USAGE)?;
    let output = w.output.clone().unwrap();
    let summary = run_left_align(&input, &|i| traversed.as_ref().is_none_or(|t| t[i]), &mut reference, &a, Path::new(&output)).map_err(boxed)?;
    w.finish(output_filter)?;
    if !w.quiet {
        eprintln!("LeftAlignAndTrimVariants: {} records read, {} written, {} realigned or trimmed -> {output}", summary.records_in, summary.records_out, summary.realigned);
    }
    Ok(())
}

const SELECT_VARIANTS_USAGE: &str = "mutect2-rs SelectVariants - port of GATK SelectVariants\n\n\
usage: mutect2-rs SelectVariants -V in.vcf -O out.vcf [-select EXPR ...] [-sn SAMPLE ...] [--exclude-filtered] ...\n\n\
  -select, --select EXPR             JEXL expression on the variant (see VariantFiltration --help); a record is kept\n\
                                     if any expression matches\n\
  -select-genotype, --select-genotype-expressions EXPR   kept if the expression matches for any genotype\n\
  -invert-select                     keep the records no expression matches\n\
  -jexl-first, --apply-jexl-filters-first   apply the expressions before the samples are subset\n\
  -sn, --sample-name NAME            keep this sample (repeat; a file ending in .args holds one name per line)\n\
  -se, --sample-expressions REGEX    keep the samples the expression matches\n\
  -xl-sn, --exclude-sample-name NAME  -xl-se, --exclude-sample-expressions REGEX\n\
  --allow-nonoverlapping-command-line-samples\n\
  -select-type, --select-type-to-include TYPE   NO_VARIATION, SNP, MNP, INDEL, SYMBOLIC, MIXED (repeat)\n\
  -xl-select-type, --select-type-to-exclude TYPE   --ignore-non-ref-in-types\n\
  -restrict-alleles-to, --restrict-alleles-to ALL|BIALLELIC|MULTIALLELIC\n\
  --exclude-filtered  --exclude-non-variants  --remove-unused-alternates  --preserve-alleles\n\
  --keep-original-ac  --keep-original-dp  --set-filtered-gt-to-nocall\n\
  -ids, --keep-ids ID   -xl-ids, --exclude-ids ID   (repeat, or a .args file)\n\
  --max-indel-size N  --min-indel-size N\n\
  --max-filtered-genotypes N  --min-filtered-genotypes N  --max-fraction-filtered-genotypes X\n\
  --min-fraction-filtered-genotypes X  --max-nocall-number N  --max-nocall-fraction X\n\
  -fraction, --select-random-fraction X   a random subset, the one GATK selects (same generator and seed)\n\
  -DA, --drop-info-annotation KEY   -DGA, --drop-genotype-annotation KEY\n\
  --fail-on-unsorted-genotype\n\
  With -sn the AC, AN, AF and DP of the records are recomputed for the samples kept; alleles no sample carries\n\
  are removed with --remove-unused-alternates (PLs, GQ and AD follow; ploidy 1 and 2).\n\
Not ported: --concordance, --discordance, --mendelian-violation (and -ped), --remove-fraction-genotypes (GATK\n\
draws from an unseeded generator), --fully-decode. A GenomicsDB workspace (-V gendb://DIR, with -R) is exported\n\
as it is: no selection arguments or intervals with it.\n";

/// The values of a collection argument: a value that names a `.args` file stands for its lines.
fn expand_args_file(value: String) -> Res<Vec<String>> {
    if value.ends_with(".args") && Path::new(&value).is_file() {
        Ok(std::fs::read_to_string(&value)?.lines().map(str::trim).filter(|l| !l.is_empty() && !l.starts_with('#')).map(str::to_string).collect())
    } else {
        Ok(vec![value])
    }
}

/// `mutect2-rs SelectVariants <args>`
pub fn select_variants(argv: &[String]) -> Res<()> {
    use m2_tools::select_variants::{run_select_variants, AlleleRestriction, SvArgs};
    let mut a = SvArgs::default();
    let mut w = Walker::default();
    let mut selection_args = 0usize;
    let mut args = walker_args(argv)?;
    while let Some(name) = args.next_name() {
        let name = name?;
        if w.parse(&name, &mut args)? {
            continue;
        }
        selection_args += !matches!(name.as_str(), "h" | "help") as usize;
        match name.as_str() {
            "select" => a.select.push(args.val()?),
            "select-genotype" | "select-genotype-expressions" => a.select_genotype.push(args.val()?),
            "jexl-first" | "apply-jexl-filters-first" => a.apply_jexl_first = args.flag(),
            "invert-select" | "invertSelect" => a.invert_select = args.flag(),
            "sn" | "sample-name" => a.sample_names.extend(expand_args_file(args.val()?)?),
            "se" | "sample-expressions" => a.sample_expressions.extend(expand_args_file(args.val()?)?),
            "xl-sn" | "exclude-sample-name" => a.exclude_sample_names.extend(expand_args_file(args.val()?)?),
            "xl-se" | "exclude-sample-expressions" => a.exclude_sample_expressions.extend(expand_args_file(args.val()?)?),
            "allow-nonoverlapping-command-line-samples" => a.allow_nonoverlapping_samples = args.flag(),
            "exclude-non-variants" => a.exclude_non_variants = args.flag(),
            "exclude-filtered" => a.exclude_filtered = args.flag(),
            "preserve-alleles" => a.preserve_alleles = args.flag(),
            "remove-unused-alternates" => a.remove_unused_alternates = args.flag(),
            "restrict-alleles-to" => {
                a.restrict_alleles_to = match args.val()?.as_str() {
                    "ALL" => AlleleRestriction::All,
                    "BIALLELIC" => AlleleRestriction::Biallelic,
                    "MULTIALLELIC" => AlleleRestriction::Multiallelic,
                    o => return Err(format!("A USER ERROR has occurred: Argument restrict-alleles-to has a bad value: {o} (ALL, BIALLELIC, MULTIALLELIC)").into()),
                }
            }
            "keep-original-ac" => a.keep_original_ac = args.flag(),
            "keep-original-dp" => a.keep_original_dp = args.flag(),
            "fraction" | "select-random-fraction" => a.fraction_to_keep = args.num()?,
            "select-type" | "select-type-to-include" => a.types_to_include.push(args.val()?),
            "xl-select-type" | "select-type-to-exclude" => a.types_to_exclude.push(args.val()?),
            "ignore-non-ref-in-types" => a.ignore_non_ref_in_types = args.flag(),
            "ids" | "keep-ids" => a.keep_ids.extend(expand_args_file(args.val()?)?),
            "xl-ids" | "exclude-ids" => a.exclude_ids.extend(expand_args_file(args.val()?)?),
            "max-indel-size" => a.max_indel_size = args.num()?,
            "min-indel-size" => a.min_indel_size = args.num()?,
            "max-filtered-genotypes" => a.max_filtered_genotypes = args.num()?,
            "min-filtered-genotypes" => a.min_filtered_genotypes = args.num()?,
            "max-fraction-filtered-genotypes" => a.max_fraction_filtered_genotypes = args.num()?,
            "min-fraction-filtered-genotypes" => a.min_fraction_filtered_genotypes = args.num()?,
            "max-nocall-number" => a.max_nocall_number = args.num()?,
            "max-nocall-fraction" => a.max_nocall_fraction = args.num()?,
            "set-filtered-gt-to-nocall" => a.set_filtered_gt_to_nocall = args.flag(),
            "DA" | "drop-info-annotation" => a.drop_info_annotations.push(args.val()?),
            "DGA" | "drop-genotype-annotation" => a.drop_genotype_annotations.push(args.val()?),
            "suppress-reference-path" => a.suppress_reference_path = args.flag(),
            "fail-on-unsorted-genotype" => a.fail_on_unsorted_genotype = args.flag(),
            "conc" | "concordance" | "disc" | "discordance" | "mendelian-violation" | "invert-mendelian-violation" | "mendelian-violation-qual-threshold" | "ped" | "pedigree" | "remove-fraction-genotypes"
            | "fully-decode" => return Err(format!("{} is not ported (see `mutect2-rs SelectVariants --help`)", args.name).into()),
            "h" | "help" => {
                print!("{SELECT_VARIANTS_USAGE}{WALKER_USAGE}");
                return Ok(());
            }
            o => return Err(format!("A USER ERROR has occurred: {o} is not a recognized option\n\n{SELECT_VARIANTS_USAGE}{WALKER_USAGE}").into()),
        }
    }
    a.tool_header_lines = tool_header_lines("SelectVariants");
    let reference = match &w.reference {
        Some(r) => Some(m2_active::reference::Reference::open(r).map_err(|e| e.to_string())?),
        None => None,
    };
    if let Some(workspace) = w.variant.as_deref().and_then(|v| m2_tools::gendb::workspace_of(Path::new(v))) {
        // A GenomicsDB workspace: the plain export only.  The records GATK reads from the workspace are written as
        // they are (their genotypes are no-calls, so SelectVariants adds nothing to them) under the header
        // SelectVariants writes for the workspace's header.
        if selection_args > 0 || w.ivs.given() {
            return Err("SelectVariants -V gendb://: only the plain export (-V, -R, -O) is ported; select from the exported VCF instead".into());
        }
        let output = w.output.clone().ok_or("A USER ERROR has occurred: Argument output was missing: Argument 'output' is required")?;
        let (header_only, header_out) = (format!("{output}.gendb_header.tmp.vcf"), format!("{output}.gendb_header_out.tmp.vcf"));
        let mut header = String::new();
        let mut records: Vec<String> = Vec::new();
        m2_tools::gendb::for_each_line(&workspace, w.reference.as_deref().map(Path::new), &mut |l: &str| {
            if l.starts_with('#') {
                header.push_str(l);
                header.push('\n');
            } else {
                records.push(l.to_string());
            }
            Ok(())
        })
        .map_err(boxed)?;
        std::fs::write(&header_only, &header)?;
        let result = (|| -> Res<()> {
            use std::io::Write;
            let input = m2_filter::vcf::read_vcf(Path::new(&header_only)).map_err(|e| e.to_string())?;
            run_select_variants(&input, &|_| true, reference.as_ref(), &a, Path::new(&header_out)).map_err(boxed)?;
            let text = String::from_utf8(if header_out.ends_with(".gz") { m2_tools::vcf_index::read_bgzf(Path::new(&header_out)).map_err(boxed)? } else { std::fs::read(&header_out)? })?;
            let mut out = m2_tools::vcf_index::create_vcf(Path::new(&output), false)?;
            out.write_all(text.as_bytes())?;
            for r in &records {
                writeln!(out, "{r}")?;
            }
            out.flush()?;
            Ok(())
        })();
        for f in [header_only.clone(), header_out.clone(), format!("{header_out}.idx")] {
            let _ = std::fs::remove_file(f);
        }
        result?;
        w.finish(None)?;
        if !w.quiet {
            eprintln!("SelectVariants: {} records exported from {} -> {output}", records.len(), workspace.display());
        }
        return Ok(());
    }
    let (input, traversed, output_filter) = w.read(SELECT_VARIANTS_USAGE)?;
    let output = w.output.clone().unwrap();
    let summary = run_select_variants(&input, &|i| traversed.as_ref().is_none_or(|t| t[i]), reference.as_ref(), &a, Path::new(&output)).map_err(boxed)?;
    w.finish(output_filter)?;
    if !w.quiet {
        eprintln!("SelectVariants: {} records read, {} selected -> {output}", summary.records_in, summary.records_out);
    }
    Ok(())
}
