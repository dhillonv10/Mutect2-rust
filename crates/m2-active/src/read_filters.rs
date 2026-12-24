//! The configurable read-filter chain: every read filter GATK 4.6.1.0 offers under Mutect2 (`--read-filter`,
//! `--inverted-read-filter`, `--disable-read-filter`, `--disable-tool-default-read-filters`), resolved like
//! `GATKReadFilterPluginDescriptor` and counted like `CountingReadFilter`.
//!
//! The default filter set does not go through this module (see `filters.rs`, which rejects reads on flags and MAPQ
//! before they are decoded); a chain is only built when the command line changes the filter set.

use crate::bam_input::RecordExtra;
use crate::filters;
use crate::header::MergedHeader;
use crate::local_util::{is_unmapped, mate_is_unmapped};
use m2_core::types::*;
use std::collections::HashMap;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Mutex, OnceLock, RwLock};

/// The tool default filters of Mutect2 in order (`Mutect2Engine.makeStandardMutect2ReadFilters`).
pub const TOOL_DEFAULT_FILTERS: [&str; 12] = filters::FILTER_NAMES;

/// Every read filter name GATK accepts for `--read-filter` under Mutect2.
pub const ALL_FILTERS: [&str; 56] = [
    "AlignmentAgreesWithHeaderReadFilter", "AllowAllReadsReadFilter", "AmbiguousBaseReadFilter", "CigarContainsNoNOperator", "ExcessiveEndClippedReadFilter",
    "FirstOfPairReadFilter", "FlowBasedTPAttributeSymetricReadFilter", "FlowBasedTPAttributeValidReadFilter", "FragmentLengthReadFilter", "GoodCigarReadFilter",
    "HasReadGroupReadFilter", "HmerQualitySymetricReadFilter", "IntervalOverlapReadFilter", "JexlExpressionReadTagValueFilter", "LibraryReadFilter", "MappedReadFilter",
    "MappingQualityAvailableReadFilter", "MappingQualityNotZeroReadFilter", "MappingQualityReadFilter", "MatchingBasesAndQualsReadFilter", "MateDifferentStrandReadFilter",
    "MateDistantReadFilter", "MateOnSameContigOrNoMappedMateReadFilter", "MateUnmappedAndUnmappedReadFilter", "MetricsReadFilter", "NonChimericOriginalAlignmentReadFilter",
    "NonZeroFragmentLengthReadFilter", "NonZeroReferenceLengthAlignmentReadFilter", "NotDuplicateReadFilter", "NotOpticalDuplicateReadFilter", "NotProperlyPairedReadFilter",
    "NotSecondaryAlignmentReadFilter", "NotSupplementaryAlignmentReadFilter", "OverclippedReadFilter", "PairedReadFilter", "PassesVendorQualityCheckReadFilter",
    "PlatformReadFilter", "PlatformUnitReadFilter", "PrimaryLineReadFilter", "ProperlyPairedReadFilter", "ReadGroupBlackListReadFilter", "ReadGroupHasFlowOrderReadFilter",
    "ReadGroupReadFilter", "ReadLengthEqualsCigarLengthReadFilter", "ReadLengthReadFilter", "ReadNameReadFilter", "ReadStrandFilter", "ReadTagValueFilter", "SampleReadFilter",
    "SecondOfPairReadFilter", "SeqIsStoredReadFilter", "SoftClippedReadFilter", "ValidAlignmentEndReadFilter", "ValidAlignmentStartReadFilter", "WellformedFlowBasedReadFilter",
    "WellformedReadFilter",
];

/// `ReadTagValueFilter.Operator`
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TagOp { Less, LessOrEqual, Greater, GreaterOrEqual, Equal, NotEqual }

impl TagOp {
    pub fn parse(s: &str) -> Option<TagOp> {
        Some(match s { "LESS" => TagOp::Less, "LESS_OR_EQUAL" => TagOp::LessOrEqual, "GREATER" => TagOp::Greater, "GREATER_OR_EQUAL" => TagOp::GreaterOrEqual,
                       "EQUAL" => TagOp::Equal, "NOT_EQUAL" => TagOp::NotEqual, _ => return None })
    }
}

/// The read-filter arguments of the command line (`ReadFilterArgumentDefinitions` and the arguments of the filters).
#[derive(Clone, Debug)]
pub struct ReadFilterArgs {
    /// `--read-filter` / `-RF`, in command-line order
    pub enabled: Vec<String>,
    /// `--inverted-read-filter` / `-XRF`
    pub inverted: Vec<String>,
    /// `--disable-read-filter` / `-DF`
    pub disabled: Vec<String>,
    /// `--disable-tool-default-read-filters`
    pub disable_tool_default: bool,
    /// `--minimum-mapping-quality` (Mutect2: 20) / `--maximum-mapping-quality`
    pub min_mapping_quality: i32,
    pub max_mapping_quality: Option<i32>,
    /// `--min-read-length` (Mutect2: 30) / `--max-read-length`
    pub min_read_length: i32,
    pub max_read_length: i32,
    pub ambig_filter_bases: Option<i32>,
    pub ambig_filter_frac: f64,
    pub max_clipped_bases: i32,
    pub read_filter_max_hmer: i32,
    pub max_fragment_length: i32,
    pub min_fragment_length: i32,
    /// `--keep-intervals`, already parsed and merged
    pub keep_intervals: Vec<Loc>,
    pub read_filter_expressions: Vec<String>,
    pub library: Vec<String>,
    pub mate_too_distant_length: i32,
    pub dont_require_soft_clips_both_ends: bool,
    pub filter_too_short: i32,
    pub platform_filter_name: Vec<String>,
    pub black_listed_lanes: Vec<String>,
    pub read_group_black_list: Vec<String>,
    pub keep_read_group: Option<String>,
    pub read_name: Vec<String>,
    pub keep_reverse_strand_only: Option<bool>,
    pub read_filter_tag: Option<String>,
    pub read_filter_tag_comp: f32,
    pub read_filter_tag_op: TagOp,
    pub sample: Vec<String>,
    pub max_soft_clipped_leading_trailing_ratio: Option<f64>,
    pub max_soft_clipped_ratio: Option<f64>,
    /// filter arguments given on the command line: `(argument, owning filter)`
    pub dependent_given: Vec<(&'static str, &'static str)>,
}

impl Default for ReadFilterArgs {
    fn default() -> Self {
        ReadFilterArgs { enabled: vec![], inverted: vec![], disabled: vec![], disable_tool_default: false, min_mapping_quality: 20, max_mapping_quality: None, min_read_length: 30,
                         max_read_length: i32::MAX, ambig_filter_bases: None, ambig_filter_frac: 0.05, max_clipped_bases: 1000, read_filter_max_hmer: 12, max_fragment_length: 1_000_000,
                         min_fragment_length: 0, keep_intervals: vec![], read_filter_expressions: vec![], library: vec![], mate_too_distant_length: 1000,
                         dont_require_soft_clips_both_ends: false, filter_too_short: 30, platform_filter_name: vec![], black_listed_lanes: vec![], read_group_black_list: vec![],
                         keep_read_group: None, read_name: vec![], keep_reverse_strand_only: None, read_filter_tag: None, read_filter_tag_comp: 0.0, read_filter_tag_op: TagOp::Equal,
                         sample: vec![], max_soft_clipped_leading_trailing_ratio: None, max_soft_clipped_ratio: None, dependent_given: vec![] }
    }
}

impl ReadFilterArgs {
    /// Does the command line leave the filter SET at the tool default (so that the fast default path applies)?
    pub fn is_default_set(&self) -> bool {
        !self.disable_tool_default && self.inverted.is_empty() && self.disabled.is_empty() && self.enabled.iter().all(|e| TOOL_DEFAULT_FILTERS.contains(&e.as_str()))
    }
}

/// The read-filter arguments of a tool other than Mutect2 (the locus walkers), taken out of its command line.
/// (Mutect2 parses the same arguments in its own argument table, `mutect2-rs/src/cli.rs`.)
#[derive(Clone, Debug)]
pub struct ToolReadFilters {
    pub args: ReadFilterArgs,
    /// `--keep-intervals`, as given (resolved against the reads' dictionary by [`ToolReadFilters::chain`])
    pub keep_intervals: Vec<String>,
    /// was any read-filter argument given?
    pub given: bool,
    /// were only `--minimum-mapping-quality` / `--maximum-mapping-quality` given (the tools have a fast path for it)?
    pub only_mapping_quality: bool,
}

impl ToolReadFilters {
    /// Splits `argv` into the read-filter arguments and the rest. `base` holds the tool's defaults
    /// (e.g. the minimum mapping quality of its `MappingQualityReadFilter`).
    pub fn extract(argv: &[String], base: ReadFilterArgs) -> Result<(ToolReadFilters, Vec<String>), String> {
        let mut t = ToolReadFilters { args: base, keep_intervals: Vec::new(), given: false, only_mapping_quality: true };
        let mut rest = Vec::new();
        let mut i = 0;
        fn num<T: std::str::FromStr>(k: &str, v: &str) -> Result<T, String> { v.parse::<T>().map_err(|_| format!("bad value '{v}' for {k}")) }
        while i < argv.len() {
            let k = argv[i].as_str();
            let long: &'static str = match k {
                "-RF" | "--read-filter" => "read-filter",
                "-XRF" | "--inverted-read-filter" => "inverted-read-filter",
                "-DF" | "--disable-read-filter" => "disable-read-filter",
                _ => match k.strip_prefix("--").and_then(|l| TOOL_FILTER_ARGS.iter().find(|a| a.0 == l)) { Some(a) => a.0, None => { rest.push(argv[i].clone()); i += 1; continue; } },
            };
            let owner = TOOL_FILTER_ARGS.iter().find(|a| a.0 == long).map(|a| a.1).unwrap_or("");
            let is_flag = matches!(long, "disable-tool-default-read-filters" | "dont-require-soft-clips-both-ends" | "keep-reverse-strand-only");
            // a flag takes an optional boolean; everything else one value
            let v: String = if is_flag {
                match argv.get(i + 1).map(|s| s.to_ascii_lowercase()) { Some(b) if matches!(b.as_str(), "true" | "false" | "t" | "f") => { i += 1; b } _ => "true".to_string() }
            } else {
                i += 1;
                argv.get(i).cloned().ok_or_else(|| format!("missing value for {k}"))?
            };
            i += 1;
            let (v, a) = (v.as_str(), &mut t.args);
            let flag = v.starts_with('t');
            t.given = true;
            if !matches!(long, "minimum-mapping-quality" | "maximum-mapping-quality") { t.only_mapping_quality = false; }
            match long {
                "read-filter" => a.enabled.push(v.to_string()),
                "inverted-read-filter" => a.inverted.push(v.to_string()),
                "disable-read-filter" => a.disabled.push(v.to_string()),
                "disable-tool-default-read-filters" => a.disable_tool_default = flag,
                "minimum-mapping-quality" => a.min_mapping_quality = num(k, v)?,
                "maximum-mapping-quality" => a.max_mapping_quality = Some(num(k, v)?),
                "min-read-length" => a.min_read_length = num(k, v)?,
                "max-read-length" => a.max_read_length = num(k, v)?,
                "ambig-filter-bases" => a.ambig_filter_bases = Some(num(k, v)?),
                "ambig-filter-frac" => a.ambig_filter_frac = num(k, v)?,
                "max-clipped-bases" => a.max_clipped_bases = num(k, v)?,
                "read-filter-max-hmer" => a.read_filter_max_hmer = num(k, v)?,
                "max-fragment-length" => a.max_fragment_length = num(k, v)?,
                "min-fragment-length" => a.min_fragment_length = num(k, v)?,
                "keep-intervals" => t.keep_intervals.push(v.to_string()),
                "read-filter-expression" => a.read_filter_expressions.push(v.to_string()),
                "library" => a.library.push(v.to_string()),
                "mate-too-distant-length" => a.mate_too_distant_length = num(k, v)?,
                "dont-require-soft-clips-both-ends" => a.dont_require_soft_clips_both_ends = flag,
                "filter-too-short" => a.filter_too_short = num(k, v)?,
                "platform-filter-name" => a.platform_filter_name.push(v.to_string()),
                "black-listed-lanes" => a.black_listed_lanes.push(v.to_string()),
                "read-group-black-list" => a.read_group_black_list.push(v.to_string()),
                "keep-read-group" => a.keep_read_group = Some(v.to_string()),
                "read-name" => a.read_name.push(v.to_string()),
                "keep-reverse-strand-only" => a.keep_reverse_strand_only = Some(flag),
                "read-filter-tag" => a.read_filter_tag = Some(v.to_string()),
                "read-filter-tag-comp" => a.read_filter_tag_comp = num(k, v)?,
                "read-filter-tag-op" => a.read_filter_tag_op = TagOp::parse(v).ok_or_else(|| format!("bad value '{v}' for {k} (LESS, LESS_OR_EQUAL, GREATER, GREATER_OR_EQUAL, EQUAL, NOT_EQUAL)"))?,
                "sample" => a.sample.push(v.to_string()),
                "max-soft-clipped-leading-trailing-ratio" => a.max_soft_clipped_leading_trailing_ratio = Some(num(k, v)?),
                "max-soft-clipped-ratio" => a.max_soft_clipped_ratio = Some(num(k, v)?),
                _ => unreachable!(),
            }
            if !owner.is_empty() { a.dependent_given.push((long, owner)); }
        }
        Ok((t, rest))
    }

    /// The filter chain of a tool with the default filters `defaults`; `resolve_intervals` turns the
    /// `--keep-intervals` strings into locations of the reads' dictionary. Tags the filters read are captured from here on.
    pub fn chain(&self, defaults: &[&str], resolve_intervals: &mut dyn FnMut(&[String]) -> Result<Vec<Loc>, String>) -> Result<ReadFilterChain, String> {
        let mut a = self.args.clone();
        if !self.keep_intervals.is_empty() { a.keep_intervals = resolve_intervals(&self.keep_intervals)?; }
        let chain = ReadFilterChain::resolve_for(&a, defaults).map_err(|e| format!("A USER ERROR has occurred: {e}"))?;
        aux::set_wanted(&chain.wanted_tags());
        Ok(chain)
    }
}

/// `(argument, owning read filter)` of the read-filter arguments with a long name only ("" = the plugin's own arguments)
const TOOL_FILTER_ARGS: [(&str, &str); 31] = [
    ("disable-tool-default-read-filters", ""), ("minimum-mapping-quality", "MappingQualityReadFilter"), ("maximum-mapping-quality", "MappingQualityReadFilter"),
    ("min-read-length", "ReadLengthReadFilter"), ("max-read-length", "ReadLengthReadFilter"), ("ambig-filter-bases", "AmbiguousBaseReadFilter"),
    ("ambig-filter-frac", "AmbiguousBaseReadFilter"), ("max-clipped-bases", "ExcessiveEndClippedReadFilter"), ("read-filter-max-hmer", "FlowBasedTPAttributeValidReadFilter"),
    ("max-fragment-length", "FragmentLengthReadFilter"), ("min-fragment-length", "FragmentLengthReadFilter"), ("keep-intervals", "IntervalOverlapReadFilter"),
    ("read-filter-expression", "JexlExpressionReadTagValueFilter"), ("library", "LibraryReadFilter"), ("mate-too-distant-length", "MateDistantReadFilter"),
    ("dont-require-soft-clips-both-ends", "OverclippedReadFilter"), ("filter-too-short", "OverclippedReadFilter"), ("platform-filter-name", "PlatformReadFilter"),
    ("black-listed-lanes", "PlatformUnitReadFilter"), ("read-group-black-list", "ReadGroupBlackListReadFilter"), ("keep-read-group", "ReadGroupReadFilter"),
    ("read-name", "ReadNameReadFilter"), ("keep-reverse-strand-only", "ReadStrandFilter"), ("read-filter-tag", "ReadTagValueFilter"),
    ("read-filter-tag-comp", "ReadTagValueFilter"), ("read-filter-tag-op", "ReadTagValueFilter"), ("sample", "SampleReadFilter"),
    ("max-soft-clipped-leading-trailing-ratio", "SoftClippedReadFilter"), ("max-soft-clipped-ratio", "SoftClippedReadFilter"),
    ("read-filter", ""), ("inverted-read-filter", ""),
];

#[derive(Clone, Debug)]
enum Kind {
    AlignmentAgreesWithHeader, AllowAll, AmbiguousBase { max_bases: Option<i32>, frac: f64 }, CigarContainsNoN, ExcessiveEndClipped(i32), FirstOfPair,
    FlowTpSymmetric, FlowTpValid(i32), FragmentLength { min: i32, max: i32 }, GoodCigar, HasReadGroup, HmerQualitySymmetric, IntervalOverlap(Vec<Loc>),
    Jexl(Vec<jexl::Expr>), Library(Vec<String>), Mapped, MappingQualityAvailable, MappingQualityNotZero, MappingQuality { min: i32, max: Option<i32> },
    MatchingBasesAndQuals, MateDifferentStrand, MateDistant(i32), MateOnSameContigOrNoMappedMate, MateUnmappedAndUnmapped, Metrics, NonChimericOriginalAlignment,
    NonZeroFragmentLength, NonZeroReferenceLength, NotDuplicate, NotOpticalDuplicate, NotProperlyPaired, NotSecondary, NotSupplementary,
    Overclipped { min_aligned: i32, one_end: bool }, Paired, PassesVendorQualityCheck, Platform(Vec<String>), PlatformUnit(Vec<String>), PrimaryLine, ProperlyPaired,
    ReadGroupBlackList(Vec<(String, Vec<String>)>), ReadGroupHasFlowOrder, ReadGroup(Option<String>), ReadLengthEqualsCigarLength, ReadLength { min: i32, max: i32 },
    ReadName(Vec<String>), ReadStrand(bool), ReadTagValue { tag: [u8; 2], comp: f32, op: TagOp }, Sample(Vec<String>), SecondOfPair, SeqIsStored,
    SoftClipped { ratio: Option<f64>, lead_trail: Option<f64> }, ValidAlignmentEnd, ValidAlignmentStart, WellformedFlowBased(i32), Wellformed,
}

#[derive(Clone, Debug)]
struct Filter { name: String, kind: Kind, inverted: bool }

/// A resolved filter list (`GATKReadFilterPluginDescriptor.getResolvedInstances`), applied in order.
#[derive(Clone, Debug)]
pub struct ReadFilterChain {
    filters: Vec<Filter>,
    /// warnings GATK logs while resolving
    pub warnings: Vec<String>,
}

fn user_error(msg: &str) -> ! {
    eprintln!("mutect2-rs: A USER ERROR has occurred: {msg}");
    std::process::exit(2)
}

fn tag2(s: &str) -> Result<[u8; 2], String> {
    let b = s.as_bytes();
    if b.len() != 2 { return Err(format!("Read attribute {s} invalid: attribute names must be non-null two-character Strings matching the pattern /[A-Za-z][A-Za-z0-9]/")); }
    Ok([b[0], b[1]])
}

impl ReadFilterChain {
    /// `GATKReadFilterPluginDescriptor.validateAndResolvePlugins` + `getResolvedInstances`. Errors carry GATK's message.
    pub fn resolve(a: &ReadFilterArgs) -> Result<ReadFilterChain, String> { Self::resolve_for(a, &TOOL_DEFAULT_FILTERS) }

    /// [`ReadFilterChain::resolve`] for a tool whose default filters (`getDefaultReadFilters`) are `defaults`, in order.
    pub fn resolve_for(a: &ReadFilterArgs, defaults: &[&str]) -> Result<ReadFilterChain, String> {
        let exists = |s: &str| !s.is_empty() && ALL_FILTERS.contains(&s);
        let is_default = |s: &str| defaults.contains(&s);
        let dups = |v: &[String]| -> Vec<String> {
            let mut d: Vec<String> = Vec::new();
            for (i, x) in v.iter().enumerate() { if v[..i].contains(x) && !d.contains(x) { d.push(x.clone()); } }
            d
        };
        let d = dups(&a.enabled);
        if !d.is_empty() { return Err(format!("The read filter(s) are enabled more than once: {}", d.join(", "))); }
        let d = dups(&a.disabled);
        if !d.is_empty() { return Err(format!("The read filter(s) are disabled more than once: {}", d.join(", "))); }
        let both: Vec<&str> = a.enabled.iter().chain(a.inverted.iter()).filter(|e| a.disabled.contains(e)).map(|s| s.as_str()).collect();
        if !both.is_empty() { return Err(format!("The read filter(s): {} are both enabled and disabled", both.join(", "))); }
        if a.enabled.iter().any(|e| a.inverted.contains(e)) { return Err("The read filter(s):  are both enabled and inverted".to_string()); }
        let mut warnings = Vec::new();
        for s in &a.disabled {
            if !exists(s) { return Err(format!("Disabled filter ({s}) does not exist")); }
            if !is_default(s) { warnings.push(format!("Disabled filter ({s}) is not enabled by this tool")); }
        }
        for s in &a.enabled { if is_default(s) { warnings.push(format!("Redundant enabled filter ({s}) is enabled for this tool by default")); } }
        let redundant_inv: Vec<&str> = a.inverted.iter().filter(|s| is_default(s)).map(|s| s.as_str()).collect();
        if !a.disable_tool_default && !redundant_inv.is_empty() {
            return Err(format!("The read filter(s): [{}] exist as tool default filters and were inverted, disable tool default read filters in order to use this filter", redundant_inv.join(", ")));
        }
        for s in a.enabled.iter().chain(a.inverted.iter()) { if !exists(s) { return Err(format!("Unrecognized read filter name: {s}")); } }
        // Barclay: arguments of a filter are only valid if the filter is a tool default or was asked for
        for &(arg, owner) in &a.dependent_given {
            let asked = is_default(owner) || a.enabled.iter().chain(a.inverted.iter()).any(|e| e == owner);
            if !asked { return Err(format!("Argument \"{arg}\" is only valid when the argument \"{owner}\" is specified")); }
            if a.disabled.iter().any(|d| d == owner) {
                let message = format!("Values were supplied for ({owner}) that is also disabled");
                if is_default(owner) { warnings.push(message); } else { return Err(message); }
            }
        }

        let mut filters: Vec<Filter> = Vec::new();
        if !a.disable_tool_default {
            for &n in defaults { if !a.disabled.iter().any(|d| d == n) { filters.push(Filter { name: n.to_string(), kind: Self::make(n, a)?, inverted: false }); } }
        }
        for n in &a.enabled {
            if filters.iter().any(|f| !f.inverted && &f.name == n) { continue; } // redundant
            filters.push(Filter { name: n.clone(), kind: Self::make(n, a)?, inverted: false });
        }
        for n in &a.inverted { filters.push(Filter { name: n.clone(), kind: Self::make(n, a)?, inverted: true }); }
        Ok(ReadFilterChain { filters, warnings })
    }

    fn make(name: &str, a: &ReadFilterArgs) -> Result<Kind, String> {
        let required = |arg: &str| format!("Argument {arg} was missing: Argument '{arg}' is required");
        Ok(match name {
            "AlignmentAgreesWithHeaderReadFilter" => Kind::AlignmentAgreesWithHeader,
            "AllowAllReadsReadFilter" => Kind::AllowAll,
            "AmbiguousBaseReadFilter" => {
                if a.ambig_filter_bases.is_some() && a.dependent_given.iter().any(|d| d.0 == "ambig-filter-frac") {
                    return Err("Argument 'ambig-filter-bases' cannot be used in conjunction with argument(s) ambig-filter-frac".to_string());
                }
                Kind::AmbiguousBase { max_bases: a.ambig_filter_bases, frac: a.ambig_filter_frac }
            }
            "CigarContainsNoNOperator" => Kind::CigarContainsNoN,
            "ExcessiveEndClippedReadFilter" => Kind::ExcessiveEndClipped(a.max_clipped_bases),
            "FirstOfPairReadFilter" => Kind::FirstOfPair,
            "FlowBasedTPAttributeSymetricReadFilter" => Kind::FlowTpSymmetric,
            "FlowBasedTPAttributeValidReadFilter" => Kind::FlowTpValid(a.read_filter_max_hmer),
            "FragmentLengthReadFilter" => Kind::FragmentLength { min: a.min_fragment_length, max: a.max_fragment_length },
            "GoodCigarReadFilter" => Kind::GoodCigar,
            "HasReadGroupReadFilter" => Kind::HasReadGroup,
            "HmerQualitySymetricReadFilter" => Kind::HmerQualitySymmetric,
            "IntervalOverlapReadFilter" => { if a.keep_intervals.is_empty() { return Err(required("keep-intervals")); } Kind::IntervalOverlap(a.keep_intervals.clone()) }
            "JexlExpressionReadTagValueFilter" => {
                if a.read_filter_expressions.is_empty() { return Err(required("read-filter-expression")); }
                Kind::Jexl(a.read_filter_expressions.iter().map(|e| jexl::parse(e)).collect::<Result<Vec<_>, _>>()?)
            }
            "LibraryReadFilter" => { if a.library.is_empty() { return Err(required("library")); } Kind::Library(a.library.clone()) }
            "MappedReadFilter" => Kind::Mapped,
            "MappingQualityAvailableReadFilter" => Kind::MappingQualityAvailable,
            "MappingQualityNotZeroReadFilter" => Kind::MappingQualityNotZero,
            "MappingQualityReadFilter" => Kind::MappingQuality { min: a.min_mapping_quality, max: a.max_mapping_quality },
            "MatchingBasesAndQualsReadFilter" => Kind::MatchingBasesAndQuals,
            "MateDifferentStrandReadFilter" => Kind::MateDifferentStrand,
            "MateDistantReadFilter" => Kind::MateDistant(a.mate_too_distant_length),
            "MateOnSameContigOrNoMappedMateReadFilter" => Kind::MateOnSameContigOrNoMappedMate,
            "MateUnmappedAndUnmappedReadFilter" => Kind::MateUnmappedAndUnmapped,
            "MetricsReadFilter" => Kind::Metrics,
            "NonChimericOriginalAlignmentReadFilter" => Kind::NonChimericOriginalAlignment,
            "NonZeroFragmentLengthReadFilter" => Kind::NonZeroFragmentLength,
            "NonZeroReferenceLengthAlignmentReadFilter" => Kind::NonZeroReferenceLength,
            "NotDuplicateReadFilter" => Kind::NotDuplicate,
            "NotOpticalDuplicateReadFilter" => Kind::NotOpticalDuplicate,
            "NotProperlyPairedReadFilter" => Kind::NotProperlyPaired,
            "NotSecondaryAlignmentReadFilter" => Kind::NotSecondary,
            "NotSupplementaryAlignmentReadFilter" => Kind::NotSupplementary,
            "OverclippedReadFilter" => Kind::Overclipped { min_aligned: a.filter_too_short, one_end: a.dont_require_soft_clips_both_ends },
            "PairedReadFilter" => Kind::Paired,
            "PassesVendorQualityCheckReadFilter" => Kind::PassesVendorQualityCheck,
            "PlatformReadFilter" => { if a.platform_filter_name.is_empty() { return Err(required("platform-filter-name")); } Kind::Platform(a.platform_filter_name.clone()) }
            "PlatformUnitReadFilter" => { if a.black_listed_lanes.is_empty() { return Err(required("black-listed-lanes")); } Kind::PlatformUnit(a.black_listed_lanes.clone()) }
            "PrimaryLineReadFilter" => Kind::PrimaryLine,
            "ProperlyPairedReadFilter" => Kind::ProperlyPaired,
            "ReadGroupBlackListReadFilter" => {
                if a.read_group_black_list.is_empty() { return Err(required("read-group-black-list")); }
                let mut m: Vec<(String, Vec<String>)> = Vec::new();
                for f in &a.read_group_black_list {
                    let Some((k, v)) = f.split_once(':') else { return Err(format!("Invalid read group filter: {f}, format is <TAG>:<SUBSTRING>")) };
                    if k.len() != 2 { return Err(format!("Tag is not two characters: {f}, format is <TAG>:<SUBSTRING>")); }
                    match m.iter_mut().find(|e| e.0 == k) { Some(e) => e.1.push(v.to_string()), None => m.push((k.to_string(), vec![v.to_string()])) }
                }
                Kind::ReadGroupBlackList(m)
            }
            "ReadGroupHasFlowOrderReadFilter" => Kind::ReadGroupHasFlowOrder,
            "ReadGroupReadFilter" => { if a.keep_read_group.is_none() { return Err(required("keep-read-group")); } Kind::ReadGroup(a.keep_read_group.clone()) }
            "ReadLengthEqualsCigarLengthReadFilter" => Kind::ReadLengthEqualsCigarLength,
            "ReadLengthReadFilter" => Kind::ReadLength { min: a.min_read_length, max: a.max_read_length },
            "ReadNameReadFilter" => { if a.read_name.is_empty() { return Err(required("read-name")); } Kind::ReadName(a.read_name.clone()) }
            "ReadStrandFilter" => match a.keep_reverse_strand_only { Some(b) => Kind::ReadStrand(b), None => return Err(required("keep-reverse-strand-only")) },
            "ReadTagValueFilter" => match &a.read_filter_tag {
                Some(t) => Kind::ReadTagValue { tag: tag2(t)?, comp: a.read_filter_tag_comp, op: a.read_filter_tag_op },
                None => return Err(required("read-filter-tag")),
            },
            "SampleReadFilter" => { if a.sample.is_empty() { return Err(required("sample")); } Kind::Sample(a.sample.clone()) }
            "SecondOfPairReadFilter" => Kind::SecondOfPair,
            "SeqIsStoredReadFilter" => Kind::SeqIsStored,
            "SoftClippedReadFilter" => {
                if a.max_soft_clipped_ratio.is_some() && a.max_soft_clipped_leading_trailing_ratio.is_some() {
                    return Err("Argument 'max-soft-clipped-ratio' cannot be used in conjunction with argument(s) max-soft-clipped-leading-trailing-ratio".to_string());
                }
                if a.max_soft_clipped_ratio.is_none() && a.max_soft_clipped_leading_trailing_ratio.is_none() {
                    return Err("Must provide one of the following arguments: max-soft-clipped-ratio,max-soft-clipped-leading-trailing-ratio".to_string());
                }
                Kind::SoftClipped { ratio: a.max_soft_clipped_ratio, lead_trail: a.max_soft_clipped_leading_trailing_ratio }
            }
            "ValidAlignmentEndReadFilter" => Kind::ValidAlignmentEnd,
            "ValidAlignmentStartReadFilter" => Kind::ValidAlignmentStart,
            "WellformedFlowBasedReadFilter" => Kind::WellformedFlowBased(a.read_filter_max_hmer),
            "WellformedReadFilter" => Kind::Wellformed,
            _ => return Err(format!("Unrecognized read filter name: {name}")),
        })
    }

    pub fn len(&self) -> usize { self.filters.len() }
    pub fn is_empty(&self) -> bool { self.filters.is_empty() }
    /// Names as GATK prints them (`NOT X` for an inverted filter).
    pub fn names(&self) -> Vec<String> { self.filters.iter().map(|f| if f.inverted { format!("NOT {}", f.name) } else { f.name.clone() }).collect() }
    pub fn has(&self, name: &str) -> bool { self.filters.iter().any(|f| !f.inverted && f.name == name) }

    /// The read tags the chain looks at (to be registered with [`aux::set_wanted`] before reads are loaded).
    pub fn wanted_tags(&self) -> Vec<[u8; 2]> {
        let mut v: Vec<[u8; 2]> = Vec::new();
        for f in &self.filters {
            match &f.kind {
                Kind::NotOpticalDuplicate => v.push(*b"OD"),
                Kind::PlatformUnit(_) => v.push(*b"PU"),
                Kind::ReadTagValue { tag, .. } => v.push(*tag),
                Kind::FlowTpSymmetric | Kind::FlowTpValid(_) | Kind::WellformedFlowBased(_) => v.push(*b"tp"),
                Kind::Jexl(es) => for e in es { e.identifiers(&mut v); },
                _ => {}
            }
        }
        v.sort();
        v.dedup();
        v
    }

    /// Index of the first filter that rejects the read (`CountingAndReadFilter` short circuit), `None` if it passes.
    pub fn first_failing(&self, r: &Read, extra: &RecordExtra, header: &MergedHeader) -> Option<usize> {
        let tags = if aux::wanted() { aux::take(r) } else { Vec::new() };
        self.filters.iter().position(|f| test(&f.kind, r, extra, header, &tags) == f.inverted)
    }

    /// The summary GATK logs after the traversal (`CountingReadFilter.getSummaryLine()`); `counts[i]` = reads
    /// rejected by filter `i`.
    pub fn summary(&self, counts: &[u64]) -> String {
        let names = self.names();
        let c = |i: usize| counts.get(i).copied().unwrap_or(0);
        if names.is_empty() { return "0 read(s) filtered by: AllowAllReadsReadFilter \n".to_string(); }
        if names.len() == 1 { return format!("{} read(s) filtered by: {} \n", c(0), names[0]); }
        // (an inverted filter is a plain `ReadFilterNegate` leaf, so GATK always prints the flat all-AND form)
        (0..names.len()).map(|i| format!("{} read(s) filtered by: {} \n", c(i), names[i])).collect()
    }
}

fn rg_attr<'a>(r: &Read, header: &'a MergedHeader, key: &str) -> Option<&'a str> {
    let rg = header.read_groups.get(r.read_group as usize)?;
    if key == "SM" { return rg.sample.as_deref(); }
    rg.attributes.iter().find(|a| a.0 == key).map(|a| a.1.as_str())
}

fn hmer_test(r: &Read, values: Option<&[u8]>, test_hmer: impl Fn(&[u8], usize, usize) -> bool) -> bool {
    let Some(values) = values else { return false };
    let start_hard = r.cigar.first().is_some_and(|e| e.op == CigarOp::H);
    let end_hard = r.cigar.last().is_some_and(|e| e.op == CigarOp::H);
    let b = &r.bases;
    let mut ofs = 0;
    while ofs < b.len() {
        let mut len = 1;
        while ofs + len < b.len() && b[ofs + len] == b[ofs] { len += 1; }
        let (first, last) = (ofs == 0, ofs + len == b.len());
        if !((first && start_hard) || (last && end_hard)) {
            if ofs + len > values.len() { user_error("flow read filter: the values array is shorter than the read"); }
            if !test_hmer(values, ofs, len) { return false; }
        }
        ofs += len;
    }
    true
}

fn is_palindrome(v: &[u8], ofs: usize, len: usize) -> bool { (0..len / 2).all(|i| v[ofs + i] == v[ofs + len - 1 - i]) }

fn tp_valid(r: &Read, tags: &[([u8; 2], aux::AuxVal)], max_hmer: i32) -> bool {
    hmer_test(r, aux::bytes(tags, b"tp").as_deref(), |v, ofs, len| (0..len).all(|i| { let t = v[ofs + i] as i8 as i32 + len as i32; (0..=max_hmer).contains(&t) }))
}

fn test(k: &Kind, r: &Read, extra: &RecordExtra, header: &MergedHeader, tags: &[([u8; 2], aux::AuxVal)]) -> bool {
    let unmapped = is_unmapped(r);
    let mq = r.mapq as i32;
    match k {
        Kind::AlignmentAgreesWithHeader => unmapped || (r.tid >= 0 && (r.tid as usize) < header.seq_dict.names.len() && r.start <= header.seq_dict.len(r.tid)),
        Kind::AllowAll => true,
        Kind::AmbiguousBase { max_bases, frac } => {
            let max_n = max_bases.unwrap_or((r.bases.len() as f64 * frac) as i32);
            let n = r.bases.iter().filter(|b| !matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T' | b'*')).count() as i32;
            n <= max_n
        }
        Kind::CigarContainsNoN => !r.cigar.iter().any(|e| e.op == CigarOp::N),
        Kind::ExcessiveEndClipped(max) => {
            let lead: i64 = r.cigar.iter().take_while(|e| e.op.is_clipping()).map(|e| e.len as i64).sum();
            let trail: i64 = r.cigar.iter().rev().take_while(|e| e.op.is_clipping()).map(|e| e.len as i64).sum();
            lead <= *max as i64 && trail <= *max as i64
        }
        Kind::FirstOfPair => r.is_first_of_pair(),
        Kind::FlowTpSymmetric => hmer_test(r, aux::bytes(tags, b"tp").as_deref(), is_palindrome),
        Kind::FlowTpValid(m) => tp_valid(r, tags, *m),
        Kind::FragmentLength { min, max } => !r.is_paired() || ((r.tlen as i64).abs() <= *max as i64 && (r.tlen as i64).abs() >= *min as i64),
        Kind::GoodCigar => filters::cigar_is_good(&r.cigar),
        Kind::HasReadGroup => extra.has_read_group,
        Kind::HmerQualitySymmetric => hmer_test(r, Some(&r.quals), is_palindrome),
        Kind::IntervalOverlap(ivs) => r.tid >= 0 && { let (s, e) = (r.start, r.end().max(r.start)); ivs.iter().any(|iv| iv.tid == r.tid && iv.start <= e && iv.end >= s) },
        Kind::Jexl(es) => es.iter().all(|e| e.eval(tags).unwrap_or_else(|m| user_error(&format!("JEXL read filter expression: {m} (the read has no such tag; GATK fails the same way)"))) == jexl::Val::Bool(true)),
        Kind::Library(keep) => rg_attr(r, header, "LB").is_some_and(|l| keep.iter().any(|k| k == l)),
        Kind::Mapped => !unmapped,
        Kind::MappingQualityAvailable => mq != 255,
        Kind::MappingQualityNotZero => mq != 0,
        Kind::MappingQuality { min, max } => mq >= *min && max.is_none_or(|m| mq <= m),
        Kind::MatchingBasesAndQuals => r.bases.len() == r.quals.len(),
        Kind::MateDifferentStrand => r.is_paired() && !unmapped && !mate_is_unmapped(r) && r.mate_is_reverse() != r.is_reverse(),
        Kind::MateDistant(d) => r.is_paired() && !unmapped && !mate_is_unmapped(r) && ((r.start - r.mate_start).abs() >= *d as i64 || r.tid != r.mate_tid),
        Kind::MateOnSameContigOrNoMappedMate => !r.is_paired() || mate_is_unmapped(r) || (!unmapped && r.tid == r.mate_tid),
        Kind::MateUnmappedAndUnmapped => !(unmapped || (r.is_paired() && mate_is_unmapped(r))),
        Kind::Metrics => !r.fails_vendor_qc() && !unmapped && !r.is_secondary() && !r.is_supplementary(),
        Kind::NonChimericOriginalAlignment => extra.non_chimeric_original_alignment,
        Kind::NonZeroFragmentLength => r.tlen != 0,
        Kind::NonZeroReferenceLength => r.cigar.iter().any(|e| e.op.consumes_ref() && e.len > 0),
        Kind::NotDuplicate => !r.is_duplicate(),
        Kind::NotOpticalDuplicate => match aux::get(tags, b"OD") {
            None => true,
            Some(aux::AuxVal::Int(i)) => *i == 0,
            Some(v) => match v.to_java_string().parse::<i32>() { Ok(i) => i == 0, Err(_) => user_error("Attribute OD not of (or convertible to) type integer") },
        },
        Kind::NotProperlyPaired => r.is_paired() && !r.is_proper_pair(),
        Kind::NotSecondary => !r.is_secondary(),
        Kind::NotSupplementary => !r.is_supplementary(),
        Kind::Overclipped { min_aligned, one_end } => {
            let (mut aligned, mut blocks) = (0i64, 0);
            let mut prev: Option<CigarOp> = None;
            for e in r.cigar.iter() {
                if e.op == CigarOp::S { if prev != Some(CigarOp::S) { blocks += 1; } } else if e.op.consumes_read() { aligned += e.len as i64; }
                prev = Some(e.op);
            }
            aligned >= *min_aligned as i64 || blocks < if *one_end { 1 } else { 2 }
        }
        Kind::Paired => r.is_paired(),
        Kind::PassesVendorQualityCheck => !r.fails_vendor_qc(),
        Kind::Platform(names) => rg_attr(r, header, "PL").is_some_and(|p| { let p = p.to_uppercase(); names.iter().any(|n| p.contains(&n.to_uppercase())) }),
        Kind::PlatformUnit(black) => {
            let pu = aux::get(tags, b"PU").map(|v| v.to_java_string()).or_else(|| rg_attr(r, header, "PU").map(|s| s.to_string()));
            pu.is_none_or(|p| !black.contains(&p))
        }
        Kind::PrimaryLine => !r.is_secondary() && !r.is_supplementary(),
        Kind::ProperlyPaired => r.is_proper_pair(),
        Kind::ReadGroupBlackList(entries) => {
            let Some(rg) = header.read_groups.get(r.read_group as usize) else { return true };
            !entries.iter().any(|(k, vals)| {
                let attr = if k == "ID" || k == "RG" { Some(rg.id.as_str()) } else { rg_attr(r, header, k) };
                attr.is_some_and(|a| vals.iter().any(|v| v == a))
            })
        }
        Kind::ReadGroupHasFlowOrder => extra.has_read_group && rg_attr(r, header, "FO").is_some(),
        Kind::ReadGroup(keep) => match header.read_groups.get(r.read_group as usize) {
            Some(rg) => keep.as_deref() == Some(rg.id.as_str()),
            None => { if !extra.has_read_group { user_error("ReadGroupReadFilter: read without a read group (java.lang.NullPointerException in GATK)"); } false }
        },
        Kind::ReadLengthEqualsCigarLength => unmapped || r.bases.len() == cigar_read_len(&r.cigar),
        Kind::ReadLength { min, max } => r.bases.len() as i64 >= *min as i64 && r.bases.len() as i64 <= *max as i64,
        Kind::ReadName(names) => names.iter().any(|n| *n == r.name),
        Kind::ReadStrand(rev) => r.is_reverse() == *rev,
        Kind::ReadTagValue { tag, comp, op } => match aux::get(tags, tag) {
            None => false,
            Some(v) => {
                let t: f32 = match v {
                    aux::AuxVal::Float(f) => *f,
                    other => match other.to_java_string().trim().parse::<f32>() {
                        Ok(f) => f,
                        Err(_) => user_error(&format!("Attribute {} not of (or convertible to) type integer", String::from_utf8_lossy(tag))),
                    },
                };
                // Float.equals: bitwise (NaN == NaN, 0.0 != -0.0)
                let eq = (t.is_nan() && comp.is_nan()) || t.to_bits() == comp.to_bits();
                match op { TagOp::Less => t < *comp, TagOp::LessOrEqual => t <= *comp, TagOp::Greater => t > *comp, TagOp::GreaterOrEqual => t >= *comp, TagOp::Equal => eq, TagOp::NotEqual => !eq }
            }
        },
        Kind::Sample(keep) => rg_attr(r, header, "SM").is_some_and(|s| keep.iter().any(|k| k == s)),
        Kind::SecondOfPair => r.is_second_of_pair(),
        Kind::SeqIsStored => !r.bases.is_empty(),
        Kind::SoftClipped { ratio, lead_trail } => {
            let total: i64 = r.cigar.iter().map(|e| e.len as i64).sum();
            if let Some(max) = ratio {
                let soft: i64 = r.cigar.iter().filter(|e| e.op == CigarOp::S).map(|e| e.len as i64).sum();
                (if total != 0 { soft as f64 / total as f64 } else { 0.0 }) <= *max
            } else {
                let max = lead_trail.unwrap();
                if r.cigar.is_empty() { return true; }
                let last = r.cigar.len() - 1;
                let soft = (if r.cigar[0].op == CigarOp::S { r.cigar[0].len as i64 } else { 0 }) + (if last != 0 && r.cigar[last].op == CigarOp::S { r.cigar[last].len as i64 } else { 0 });
                (if total != 0 { soft as f64 / total as f64 } else { 0.0 }) <= max
            }
        }
        Kind::ValidAlignmentEnd => unmapped || (r.end() - r.start + 1) >= 0,
        Kind::ValidAlignmentStart => unmapped || r.start > 0,
        Kind::WellformedFlowBased(m) => {
            filters::is_wellformed(r, extra, header) && extra.has_read_group && rg_attr(r, header, "FO").is_some() && hmer_test(r, Some(&r.quals), is_palindrome)
                && tp_valid(r, tags, *m) && hmer_test(r, aux::bytes(tags, b"tp").as_deref(), is_palindrome)
        }
        Kind::Wellformed => filters::is_wellformed(r, extra, header),
    }
}

/// Read tags for the filters that need them. `m2_core::Read` carries no tags, so the loader records the tags a
/// chain asked for in a side table (only when a chain registered tags; the default path pays one atomic load per
/// decoded read).
pub mod aux {
    use super::*;
    use rust_htslib::bam::{self, record::Aux};

    /// A tag value as htsjdk types it.
    #[derive(Clone, Debug, PartialEq)]
    pub enum AuxVal { Int(i64), Float(f32), Char(u8), Str(String), Bytes(Vec<u8>), OtherArray }

    impl AuxVal {
        /// `GATKRead.getAttributeAsString`
        pub fn to_java_string(&self) -> String {
            match self {
                AuxVal::Int(i) => i.to_string(),
                AuxVal::Float(f) => java_float_to_string(*f),
                AuxVal::Char(c) => (*c as char).to_string(),
                AuxVal::Str(s) => s.clone(),
                AuxVal::Bytes(b) => String::from_utf8_lossy(b).into_owned(),
                AuxVal::OtherArray => "[array]".to_string(),
            }
        }
    }

    /// `Float.toString` for the common cases (plain decimal notation between 1e-3 and 1e7).
    pub fn java_float_to_string(f: f32) -> String {
        if f.is_nan() { return "NaN".into(); }
        if f.is_infinite() { return if f > 0.0 { "Infinity".into() } else { "-Infinity".into() }; }
        let a = f.abs();
        if a != 0.0 && !(1e-3..1e7).contains(&a) {
            let s = format!("{:e}", f); // d.ddde[-]x -> d.dddE[-]x
            let (m, e) = s.split_once('e').unwrap();
            return format!("{}E{}", if m.contains('.') { m.to_string() } else { format!("{m}.0") }, e);
        }
        let s = format!("{}", f);
        if s.contains('.') { s } else { format!("{s}.0") }
    }

    static ACTIVE: AtomicBool = AtomicBool::new(false);
    static WANTED: RwLock<Vec<[u8; 2]>> = RwLock::new(Vec::new());
    type Key = (String, u16, i32, i64);
    /// per key the tags of the records with that name, flags and position, in reading order (a file can hold the
    /// same record twice)
    type Table = HashMap<Key, std::collections::VecDeque<Vec<([u8; 2], AuxVal)>>>;
    fn table() -> &'static Mutex<Table> {
        static T: OnceLock<Mutex<Table>> = OnceLock::new();
        T.get_or_init(|| Mutex::new(HashMap::new()))
    }

    /// Register the tags to record for every read decoded from now on (empty = stop recording).
    pub fn set_wanted(tags: &[[u8; 2]]) {
        *WANTED.write().unwrap() = tags.to_vec();
        ACTIVE.store(!tags.is_empty(), Ordering::Release);
    }
    #[inline] pub fn wanted() -> bool { ACTIVE.load(Ordering::Relaxed) }

    /// Called by the loader for a decoded record.
    pub fn capture(rec: &bam::Record, read: &Read) {
        let wanted = WANTED.read().unwrap();
        let mut v: Vec<([u8; 2], AuxVal)> = Vec::new();
        for item in rec.aux_iter() {
            let Ok((tag, value)) = item else { break };
            if tag.len() != 2 || !wanted.iter().any(|w| w == tag) { continue; }
            let val = match value {
                Aux::I8(x) => AuxVal::Int(x as i64), Aux::U8(x) => AuxVal::Int(x as i64), Aux::I16(x) => AuxVal::Int(x as i64), Aux::U16(x) => AuxVal::Int(x as i64),
                Aux::I32(x) => AuxVal::Int(x as i64), Aux::U32(x) => AuxVal::Int(x as i64), Aux::Float(x) => AuxVal::Float(x), Aux::Double(x) => AuxVal::Float(x as f32),
                Aux::Char(c) => AuxVal::Char(c), Aux::String(s) => AuxVal::Str(s.to_string()), Aux::HexByteArray(s) => AuxVal::Str(s.to_string()),
                Aux::ArrayI8(a) => AuxVal::Bytes(a.iter().map(|x| x as u8).collect()), Aux::ArrayU8(a) => AuxVal::Bytes(a.iter().collect()),
                _ => AuxVal::OtherArray,
            };
            v.push(([tag[0], tag[1]], val));
        }
        table().lock().unwrap().entry((read.name.clone(), read.flags, read.tid, read.start)).or_default().push_back(v);
    }

    /// The recorded tags of a read (removed from the table: every read is filtered once).
    pub fn take(read: &Read) -> Vec<([u8; 2], AuxVal)> {
        let mut t = table().lock().unwrap();
        let key = (read.name.clone(), read.flags, read.tid, read.start);
        let Some(q) = t.get_mut(&key) else { return Vec::new() };
        let tags = q.pop_front().unwrap_or_default();
        if q.is_empty() { t.remove(&key); }
        tags
    }

    pub fn get<'a>(tags: &'a [([u8; 2], AuxVal)], tag: &[u8; 2]) -> Option<&'a AuxVal> { tags.iter().find(|t| &t.0 == tag).map(|t| &t.1) }

    /// `GATKRead.getAttributeAsByteArray`
    pub fn bytes(tags: &[([u8; 2], AuxVal)], tag: &[u8; 2]) -> Option<Vec<u8>> {
        match get(tags, tag)? {
            AuxVal::Bytes(b) => Some(b.clone()),
            AuxVal::Str(s) => Some(s.as_bytes().to_vec()),
            _ => user_error(&format!("Attribute {} not of (or convertible to) type byte array", String::from_utf8_lossy(tag))),
        }
    }
}

/// The subset of JEXL 2 that `JexlExpressionReadTagValueFilter` expressions realistically use: tag names (their
/// value is the tag as a String, or null when absent), integer / decimal / string / boolean / null literals,
/// comparisons (`== != < <= > >=`, also `eq ne lt le gt ge`), `=~` / `!~` against a list-free regular expression is
/// NOT supported, `&& || !` (also `and or not`), parentheses, and `empty(x)` / `size(x)` are not supported.
pub mod jexl {
    use super::aux::AuxVal;

    #[derive(Clone, Debug, PartialEq)]
    pub enum Val { Null, Bool(bool), Int(i64), Num(f64), Str(String) }

    #[derive(Clone, Debug)]
    pub enum Expr { Lit(Val), Var(String), Not(Box<Expr>), And(Box<Expr>, Box<Expr>), Or(Box<Expr>, Box<Expr>), Cmp(&'static str, Box<Expr>, Box<Expr>) }

    #[derive(Clone, Debug, PartialEq)]
    enum Tok { Id(String), Lit(Val), Op(&'static str), LP, RP }

    fn lex(s: &str) -> Result<Vec<Tok>, String> {
        let b: Vec<char> = s.chars().collect();
        let mut i = 0;
        let mut out = Vec::new();
        while i < b.len() {
            let c = b[i];
            if c.is_whitespace() { i += 1; continue; }
            if c == '(' { out.push(Tok::LP); i += 1; continue; }
            if c == ')' { out.push(Tok::RP); i += 1; continue; }
            if c == '\'' || c == '"' {
                let mut j = i + 1;
                let mut t = String::new();
                while j < b.len() && b[j] != c { if b[j] == '\\' && j + 1 < b.len() { j += 1; } t.push(b[j]); j += 1; }
                if j >= b.len() { return Err(format!("unterminated string in JEXL expression: {s}")); }
                out.push(Tok::Lit(Val::Str(t)));
                i = j + 1;
                continue;
            }
            if c.is_ascii_digit() || (c == '.' && i + 1 < b.len() && b[i + 1].is_ascii_digit()) {
                let mut j = i;
                while j < b.len() && (b[j].is_ascii_digit() || b[j] == '.' || b[j] == 'e' || b[j] == 'E' || ((b[j] == '-' || b[j] == '+') && (b[j - 1] == 'e' || b[j - 1] == 'E'))) { j += 1; }
                let t: String = b[i..j].iter().collect();
                out.push(Tok::Lit(if let Ok(v) = t.parse::<i64>() { Val::Int(v) } else { Val::Num(t.parse::<f64>().map_err(|_| format!("bad number {t} in JEXL expression: {s}"))?) }));
                i = j;
                continue;
            }
            if c.is_alphabetic() || c == '_' {
                let mut j = i;
                while j < b.len() && (b[j].is_alphanumeric() || b[j] == '_') { j += 1; }
                let t: String = b[i..j].iter().collect();
                out.push(match t.as_str() {
                    "true" => Tok::Lit(Val::Bool(true)), "false" => Tok::Lit(Val::Bool(false)), "null" => Tok::Lit(Val::Null),
                    "and" => Tok::Op("&&"), "or" => Tok::Op("||"), "not" => Tok::Op("!"), "eq" => Tok::Op("=="), "ne" => Tok::Op("!="), "lt" => Tok::Op("<"), "le" => Tok::Op("<="),
                    "gt" => Tok::Op(">"), "ge" => Tok::Op(">="),
                    _ => Tok::Id(t),
                });
                i = j;
                continue;
            }
            let two: String = b[i..(i + 2).min(b.len())].iter().collect();
            let op = match two.as_str() { "==" => Some("=="), "!=" => Some("!="), "<=" => Some("<="), ">=" => Some(">="), "&&" => Some("&&"), "||" => Some("||"), _ => None };
            if let Some(op) = op { out.push(Tok::Op(op)); i += 2; continue; }
            match c { '<' => out.push(Tok::Op("<")), '>' => out.push(Tok::Op(">")), '!' => out.push(Tok::Op("!")),
                      _ => return Err(format!("unsupported token '{c}' in JEXL expression: {s} (supported: tag names, literals, comparisons, && || !, parentheses)")) }
            i += 1;
        }
        Ok(out)
    }

    struct P { t: Vec<Tok>, i: usize }
    impl P {
        fn peek(&self) -> Option<&Tok> { self.t.get(self.i) }
        fn or(&mut self) -> Result<Expr, String> {
            let mut l = self.and()?;
            while self.peek() == Some(&Tok::Op("||")) { self.i += 1; l = Expr::Or(Box::new(l), Box::new(self.and()?)); }
            Ok(l)
        }
        fn and(&mut self) -> Result<Expr, String> {
            let mut l = self.cmp()?;
            while self.peek() == Some(&Tok::Op("&&")) { self.i += 1; l = Expr::And(Box::new(l), Box::new(self.cmp()?)); }
            Ok(l)
        }
        fn cmp(&mut self) -> Result<Expr, String> {
            let l = self.unary()?;
            if let Some(Tok::Op(op)) = self.peek() {
                let op = *op;
                if matches!(op, "==" | "!=" | "<" | "<=" | ">" | ">=") { self.i += 1; return Ok(Expr::Cmp(op, Box::new(l), Box::new(self.unary()?))); }
            }
            Ok(l)
        }
        fn unary(&mut self) -> Result<Expr, String> {
            match self.t.get(self.i).cloned() {
                Some(Tok::Op("!")) => { self.i += 1; Ok(Expr::Not(Box::new(self.unary()?))) }
                Some(Tok::LP) => { self.i += 1; let e = self.or()?; if self.peek() != Some(&Tok::RP) { return Err("missing ) in JEXL expression".into()); } self.i += 1; Ok(e) }
                Some(Tok::Lit(v)) => { self.i += 1; Ok(Expr::Lit(v)) }
                Some(Tok::Id(s)) => { self.i += 1; Ok(Expr::Var(s)) }
                _ => Err("unexpected end or token in JEXL expression".into()),
            }
        }
    }

    pub fn parse(s: &str) -> Result<Expr, String> {
        let mut p = P { t: lex(s)?, i: 0 };
        let e = p.or()?;
        if p.i != p.t.len() { return Err(format!("unsupported JEXL expression: {s}")); }
        Ok(e)
    }

    fn floating(v: &Val) -> bool { match v { Val::Num(_) => true, Val::Str(s) => s.contains('.') || s.contains('e') || s.contains('E'), _ => false } }
    fn to_f64(v: &Val) -> Option<f64> { match v { Val::Null => Some(0.0), Val::Bool(_) => None, Val::Int(i) => Some(*i as f64), Val::Num(d) => Some(*d), Val::Str(s) => if s.is_empty() { Some(0.0) } else { s.parse().ok() } } }
    fn to_i64(v: &Val) -> Option<i64> { match v { Val::Null => Some(0), Val::Bool(b) => Some(*b as i64), Val::Int(i) => Some(*i), Val::Num(d) => Some(*d as i64), Val::Str(s) => if s.is_empty() { Some(0) } else { s.parse().ok() } } }
    fn to_s(v: &Val) -> String { match v { Val::Null => "null".into(), Val::Bool(b) => b.to_string(), Val::Int(i) => i.to_string(), Val::Num(d) => d.to_string(), Val::Str(s) => s.clone() } }

    /// `JexlArithmetic.equals`
    fn equals(l: &Val, r: &Val) -> bool {
        match (l, r) {
            (Val::Null, Val::Null) => true,
            (Val::Null, _) | (_, Val::Null) => false,
            (Val::Str(a), Val::Str(b)) => a == b,
            (Val::Bool(a), Val::Bool(b)) => a == b,
            _ if floating(l) || floating(r) => matches!((to_f64(l), to_f64(r)), (Some(a), Some(b)) if a == b),
            _ if matches!(l, Val::Int(_)) || matches!(r, Val::Int(_)) => matches!((to_i64(l), to_i64(r)), (Some(a), Some(b)) if a == b),
            _ => to_s(l) == to_s(r),
        }
    }

    /// `JexlArithmetic.compare` (a failed number conversion counts as "not comparable": the comparison is false)
    fn compare(l: &Val, r: &Val) -> Option<std::cmp::Ordering> {
        if matches!(l, Val::Null) || matches!(r, Val::Null) { return None; }
        if floating(l) || floating(r) { return to_f64(l)?.partial_cmp(&to_f64(r)?); }
        if matches!(l, Val::Int(_)) || matches!(r, Val::Int(_)) { return Some(to_i64(l)?.cmp(&to_i64(r)?)); }
        Some(to_s(l).cmp(&to_s(r)))
    }

    impl Expr {
        pub fn identifiers(&self, out: &mut Vec<[u8; 2]>) {
            match self {
                Expr::Var(s) => { let b = s.as_bytes(); if b.len() == 2 { out.push([b[0], b[1]]); } }
                Expr::Not(e) => e.identifiers(out),
                Expr::And(a, b) | Expr::Or(a, b) | Expr::Cmp(_, a, b) => { a.identifiers(out); b.identifiers(out); }
                Expr::Lit(_) => {}
            }
        }
        /// `Err`: the expression reads a tag the read does not have (GATK's JEXL engine is strict and throws
        /// `undefined variable`, which ends the run).
        pub fn eval(&self, tags: &[([u8; 2], AuxVal)]) -> Result<Val, String> {
            let truth = |v: Val| match v { Val::Bool(b) => b, Val::Null => false, Val::Int(i) => i != 0, Val::Num(d) => d != 0.0, Val::Str(s) => s == "true" };
            Ok(match self {
                Expr::Lit(v) => v.clone(),
                Expr::Var(s) => { let b = s.as_bytes(); let v = if b.len() == 2 { super::aux::get(tags, &[b[0], b[1]]) } else { None }; Val::Str(v.ok_or_else(|| format!("undefined variable {s}"))?.to_java_string()) }
                Expr::Not(e) => Val::Bool(!truth(e.eval(tags)?)),
                Expr::And(a, b) => Val::Bool(truth(a.eval(tags)?) && truth(b.eval(tags)?)),
                Expr::Or(a, b) => Val::Bool(truth(a.eval(tags)?) || truth(b.eval(tags)?)),
                Expr::Cmp(op, a, b) => {
                    let (l, r) = (a.eval(tags)?, b.eval(tags)?);
                    use std::cmp::Ordering::*;
                    Val::Bool(match *op {
                        "==" => equals(&l, &r),
                        "!=" => !equals(&l, &r),
                        "<" => compare(&l, &r) == Some(Less),
                        ">" => compare(&l, &r) == Some(Greater),
                        "<=" => equals(&l, &r) || compare(&l, &r) == Some(Less),
                        _ => equals(&l, &r) || compare(&l, &r) == Some(Greater),
                    })
                }
            })
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tool_arguments_are_taken_out_of_the_command_line() {
        let v = |s: &str| s.split(' ').map(str::to_string).collect::<Vec<_>>();
        let argv = v("-I a.bam -RF PairedReadFilter --read-filter OverclippedReadFilter --filter-too-short 50 --dont-require-soft-clips-both-ends -XRF FirstOfPairReadFilter -DF NotDuplicateReadFilter -O x --keep-reverse-strand-only false --keep-intervals 20:1-5");
        let (t, rest) = ToolReadFilters::extract(&argv, ReadFilterArgs::default()).unwrap();
        assert_eq!(rest, v("-I a.bam -O x"));
        assert!(t.given && !t.only_mapping_quality);
        assert_eq!((t.args.enabled, t.args.inverted, t.args.disabled), (v("PairedReadFilter OverclippedReadFilter"), v("FirstOfPairReadFilter"), v("NotDuplicateReadFilter")));
        assert_eq!((t.args.filter_too_short, t.args.dont_require_soft_clips_both_ends, t.args.keep_reverse_strand_only, t.keep_intervals), (50, true, Some(false), v("20:1-5")));
        assert!(t.args.dependent_given.contains(&("filter-too-short", "OverclippedReadFilter")));
        // nothing given: the tool's own path; the mapping-quality bounds alone do not need the chain
        let (t, rest) = ToolReadFilters::extract(&v("-I a.bam"), ReadFilterArgs::default()).unwrap();
        assert!(!t.given && rest.len() == 2);
        let (t, _) = ToolReadFilters::extract(&v("--minimum-mapping-quality 30 --maximum-mapping-quality 59"), ReadFilterArgs::default()).unwrap();
        assert!(t.given && t.only_mapping_quality && t.args.min_mapping_quality == 30 && t.args.max_mapping_quality == Some(59));
        assert!(ToolReadFilters::extract(&v("-RF"), ReadFilterArgs::default()).is_err());
        // a tool with other default filters: its defaults come first, and arguments of filters outside them need the filter
        let defaults = ["MappedReadFilter", "NotDuplicateReadFilter"];
        let (t, _) = ToolReadFilters::extract(&v("-RF PairedReadFilter -DF MappedReadFilter"), ReadFilterArgs::default()).unwrap();
        assert_eq!(ReadFilterChain::resolve_for(&t.args, &defaults).unwrap().names(), v("NotDuplicateReadFilter PairedReadFilter"));
        let (t, _) = ToolReadFilters::extract(&v("--min-read-length 80"), ReadFilterArgs::default()).unwrap();
        assert_eq!(ReadFilterChain::resolve_for(&t.args, &defaults).unwrap_err(), "Argument \"min-read-length\" is only valid when the argument \"ReadLengthReadFilter\" is specified");
        assert!(ReadFilterChain::resolve(&t.args).is_ok());
    }

    #[test]
    fn resolution_order_and_errors() {
        let c = ReadFilterChain::resolve(&ReadFilterArgs::default()).unwrap();
        assert_eq!(c.names(), TOOL_DEFAULT_FILTERS.iter().map(|s| s.to_string()).collect::<Vec<_>>());
        let a = ReadFilterArgs { enabled: vec!["ProperlyPairedReadFilter".into(), "MappedReadFilter".into()], disabled: vec!["NotDuplicateReadFilter".into()],
                                 inverted: vec!["FirstOfPairReadFilter".into()], ..Default::default() };
        let c = ReadFilterChain::resolve(&a).unwrap();
        assert_eq!(c.len(), 13);
        assert_eq!(c.names()[11], "ProperlyPairedReadFilter");
        assert_eq!(c.names()[12], "NOT FirstOfPairReadFilter");
        assert_eq!(c.warnings.len(), 1);
        let a = ReadFilterArgs { disable_tool_default: true, enabled: vec!["MappedReadFilter".into()], ..Default::default() };
        assert_eq!(ReadFilterChain::resolve(&a).unwrap().names(), vec!["MappedReadFilter"]);
        for bad in [ReadFilterArgs { enabled: vec!["Nope".into()], ..Default::default() }, ReadFilterArgs { disabled: vec!["Nope".into()], ..Default::default() },
                    ReadFilterArgs { enabled: vec!["ReadNameReadFilter".into()], ..Default::default() }, ReadFilterArgs { inverted: vec!["MappedReadFilter".into()], ..Default::default() },
                    ReadFilterArgs { enabled: vec!["PairedReadFilter".into()], disabled: vec!["PairedReadFilter".into()], ..Default::default() },
                    ReadFilterArgs { dependent_given: vec![("read-name", "ReadNameReadFilter")], ..Default::default() }] {
            assert!(ReadFilterChain::resolve(&bad).is_err());
        }
    }

    #[test]
    fn jexl_subset() {
        let tags = vec![(*b"NM", aux::AuxVal::Int(3)), (*b"XT", aux::AuxVal::Str("U".into()))];
        let t = |s: &str| jexl::parse(s).unwrap().eval(&tags) == Ok(jexl::Val::Bool(true));
        assert!(jexl::parse("ZZ == null").unwrap().eval(&tags).is_err() && t("NM == 3 || ZZ == 1"));
        assert!(t("NM == 3") && t("NM < 5") && !t("NM > 3") && t("NM >= 3 && XT == 'U'") && t("XT != \"M\" || NM == 0") && t("!(NM == 4)"));
        assert!(jexl::parse("NM =~ 'x'").is_err());
    }

    #[test]
    fn summaries() {
        let a = ReadFilterArgs { disable_tool_default: true, enabled: vec!["MappedReadFilter".into(), "PairedReadFilter".into()], inverted: vec!["FirstOfPairReadFilter".into()], ..Default::default() };
        let c = ReadFilterChain::resolve(&a).unwrap();
        assert_eq!(c.summary(&[1, 0, 2]), "1 read(s) filtered by: MappedReadFilter \n0 read(s) filtered by: PairedReadFilter \n2 read(s) filtered by: NOT FirstOfPairReadFilter \n");
        assert_eq!(aux::java_float_to_string(1.0), "1.0");
        assert_eq!(aux::java_float_to_string(0.25), "0.25");
    }
}
