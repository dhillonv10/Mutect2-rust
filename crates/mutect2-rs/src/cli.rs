//! Command line of `mutect2-rs`: the GATK 4.6.1.0 `Mutect2` arguments that are ported, with GATK's names,
//! short names and defaults. Every other GATK argument is rejected with a clear message (never ignored
//! silently), except a short list of arguments that cannot influence the output (logging, indices, ...).
//!
//! Parsing rules follow Barclay where it matters: `--name value` or `--name=value`; boolean flags take an
//! optional `true`/`false`; a list argument given on the command line REPLACES its default (`--kmer-size 15`
//! means `[15]`, not `[10, 25, 15]`); `--mitochondria-mode` only overrides arguments that were not given
//! explicitly (`ModeArgumentUtils.setArgValues`).

use m2_active::Params as ActiveParams;
use m2_assembly::AssemblyParams;
use m2_genotype::GenotypingParams;
use m2_likelihood::{LikelihoodParams, PairHmmImpl};
use std::collections::HashSet;

type Res<T> = Result<T, Box<dyn std::error::Error>>;

/// Everything the command line configures.
pub struct Args {
    /// `--dragstr-params-path` / `--dont-use-dragstr-pair-hmm-scores` (resolved into `likelihood.dragstr_params` by `finish`)
    pub dragstr_params_path: Option<String>,
    pub dont_use_dragstr_pair_hmm_scores: bool,
    /// `--flow-mode`: 0 NONE, 1 STANDARD, 2 ADVANCED
    pub flow_mode: u8,
    /// [engine-b] the `--mutect3-*` arguments
    pub m3: crate::m3_cmd::M3Args,
    pub reference: String,
    pub bams: Vec<String>,
    pub normals: Vec<String>,
    pub intervals: Vec<String>,
    pub exclude_intervals: Vec<String>,
    pub interval_padding: i64,
    pub interval_exclusion_padding: i64,
    pub output: String,
    pub germline: Option<String>,
    pub pon: Option<String>,
    /// `--alleles`
    pub alleles: Option<String>,
    /// `--force-call-filtered-alleles`
    pub force_call_filtered: bool,
    pub threads: usize,
    pub pair_hmm: PairHmmImpl,
    pub quiet: bool,
    pub timing_json: Option<String>,
    /// `--assembly-region-out`
    pub assembly_region_out: Option<String>,
    /// `--interval-set-rule` / `--interval-merging-rule`
    pub interval_rules: crate::intervals::IntervalRules,
    /// `--sequence-dictionary`
    pub sequence_dictionary: Option<String>,
    /// `--mitochondria-mode`
    pub mitochondria: bool,
    /// `--annotation OriginalAlignment` (added automatically by `--mitochondria-mode`)
    pub original_alignment_annotation: bool,
    pub active: ActiveParams,
    pub assembly: AssemblyParams,
    pub likelihood: LikelihoodParams,
    pub genotyping: GenotypingParams,
    /// `-ERC`, `--gvcf-lod-band`, `--bam-output` and friends (the pipeline of `ext`)
    pub ext: crate::ext::ExtArgs,
    /// `--f1r2-tar-gz`
    pub f1r2_tar_gz: Option<String>,
    f1r2: m2_active::F1r2Params,
    gvcf_lod_bands: Vec<f64>,
    /// `--read-filter`, `--inverted-read-filter`, `--disable-read-filter`, `--disable-tool-default-read-filters` and
    /// the arguments of the read filters (`keep_intervals` is filled in by `main::prepare`)
    pub read_filters: m2_active::read_filters::ReadFilterArgs,
    /// `--annotation`, `--annotation-group`, `--annotations-to-exclude`, ... as given
    pub annotation_args: m2_genotype::ann_config::AnnotationArgs,
    /// `--keep-intervals` (IntervalOverlapReadFilter), as given
    pub keep_intervals: Vec<String>,
    /// the filter set differs from the tool default by more than disabled default filters: a filter chain is built
    pub read_filter_chain: bool,
    /// [graph] `--graph-output`, `--pair-hmm-results-file`, `--debug-assembly-variants-out`
    pub side: crate::side::SideArgs,
    /// [graph] `--kmer-length-for-read-error-correction` (only validated)
    graph_kmer_length_for_read_error_correction: i64,
    /// warnings to log before the run (GATK logs the same)
    pub warnings: Vec<String>,
    /// long names of the arguments given explicitly
    pub set: HashSet<&'static str>,
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Kind {
    /// takes a value
    Val,
    /// boolean: optional `true` / `false`
    Flag,
}
use Kind::*;

struct ArgDef {
    long: &'static str,
    /// alternative spellings (GATK short names, legacy names of this tool), with their dashes
    aliases: &'static [&'static str],
    kind: Kind,
    /// value placeholder for the help text
    meta: &'static str,
    doc: &'static str,
}

const fn a(long: &'static str, aliases: &'static [&'static str], kind: Kind, meta: &'static str, doc: &'static str) -> ArgDef { ArgDef { long, aliases, kind, meta, doc } }

/// `(section title, arguments)` in help order.
const SECTIONS: &[(&str, &[ArgDef])] = &[
    ("Required", &[
        a("reference", &["-R"], Val, "FILE", "indexed FASTA (.fai)"),
        a("input", &["-I"], Val, "FILE", "coordinate-sorted, indexed BAM (repeatable)"),
        a("output", &["-O"], Val, "FILE", "output VCF (FILE.stats is written next to it)"),
    ]),
    ("Samples, intervals and resources", &[
        a("normal-sample", &["-normal", "--normal"], Val, "NAME", "SM name of a matched normal (repeatable)"),
        a("intervals", &["-L"], Val, "STR|FILE", "contig, contig:start-end, or a .list/.intervals/.interval_list/.bed file (repeatable)"),
        a("exclude-intervals", &["-XL"], Val, "STR|FILE", "intervals to exclude (repeatable)"),
        a("interval-padding", &["-ip"], Val, "INT", "bases added to each side of every -L interval [0]"),
        a("interval-exclusion-padding", &["-ixp"], Val, "INT", "bases added to each side of every -XL interval [0]"),
        a("interval-set-rule", &["-isr"], Val, "RULE", "UNION or INTERSECTION of the -L arguments [UNION]"),
        a("interval-merging-rule", &["-imr"], Val, "RULE", "ALL (merge abutting intervals) or OVERLAPPING_ONLY [ALL]"),
        a("sequence-dictionary", &[], Val, "FILE", "master sequence dictionary (.dict), validated against the reads"),
        a("disable-sequence-dictionary-validation", &[], Flag, "", "skip the reads / reference sequence dictionary validation"),
        a("arguments_file", &[], Val, "FILE", "read more arguments from a file (repeatable; '#' starts a comment)"),
        a("version", &[], Flag, "", "print the version and exit"),
        a("germline-resource", &[], Val, "FILE", "population VCF with AF (plain or gz)"),
        a("panel-of-normals", &["-pon"], Val, "FILE", "panel of normals VCF"),
        a("alleles", &[], Val, "FILE", "force-call the alleles of this VCF (plain or gz) in addition to discovered ones"),
        a("force-call-filtered-alleles", &["-genotype-filtered-alleles", "--genotype-filtered-alleles"], Flag, "", "also force-call filtered records of --alleles"),
        a("genotype-germline-sites", &[], Flag, "", "call apparent germline sites"),
        a("genotype-pon-sites", &[], Flag, "", "call sites in the panel of normals"),
    ]),
    ("Modes", &[
        a("mitochondria-mode", &[], Flag, "", "sets --af-of-alleles-not-in-resource 0.004, --tumor-lod-to-emit 0, --initial-tumor-lod 0, --recover-all-dangling-branches, --pruning-lod-threshold -9.21 and --annotation OriginalAlignment unless given explicitly"),
        a("independent-mates", &[], Flag, "", "let the two reads of a pair support different haplotypes"),
        a("annotation", &["-A"], Val, "NAME", "add an annotation (repeatable; every GATK annotation, listed below)"),
        a("annotation-group", &["-G"], Val, "NAME", "add the annotations of a group (repeatable; groups listed below)"),
        a("annotations-to-exclude", &["-AX"], Val, "NAME", "remove an annotation (repeatable)"),
        a("disable-tool-default-annotations", &[], Flag, "", "do not run the default (StandardMutectAnnotation) annotations"),
        a("enable-all-annotations", &[], Flag, "", "run every annotation"),
        a("dirichlet-prior-pseudo-count", &[], Val, "FLOAT", "AllelePseudoDepth: pseudo-count of the Dirichlet prior [1.0]"),
        a("dirichlet-keep-prior-in-count", &[], Flag, "", "AllelePseudoDepth: do not subtract the prior from the pseudo-depths"),
        a("pseudo-count-weight-decay-rate", &[], Val, "FLOAT", "AllelePseudoDepth: decay rate of the prior weight [1.0]"),
        a("flow-order-for-annotations", &[], Val, "[RG:]ORDER", "flow order of the flow annotations; CycleSkipStatus needs it (repeatable)"),
        a("assembly-complexity-reference-mode", &[], Flag, "", "AssemblyComplexity: measure against the reference haplotype instead of the germline haplotypes"),
        a("pedigree", &["-ped"], Val, "FILE", "pedigree file for the pedigree annotations (which emit nothing on Mutect2 genotypes)"),
        a("founder-id", &[], Val, "NAME", "founder sample for the pedigree annotations (repeatable)"),
        a("denovo-depth-threshold", &[], Val, "INT", "PossibleDeNovo: minimum depth [0]"),
        a("denovo-parent-gq-threshold", &[], Val, "INT", "PossibleDeNovo: minimum parent GQ [20]"),
        a("allow-old-rms-mapping-quality-annotation-data", &[], Flag, "", "RMSMappingQuality: accept the old raw MQ format (no such data exists in Mutect2)"),
    ]),
    ("Reference confidence, bamout and F1R2 outputs", &[
        a("emit-ref-confidence", &["-ERC"], Val, "X", "NONE (default) | GVCF | BP_RESOLUTION (single sample only)"),
        a("gvcf-lod-band", &["-LODB"], Val, "FLOAT", "exclusive upper bounds of the GVCF TLOD bands (repeatable) [-2.5 ... 1.0 step 0.5]"),
        a("bam-output", &["-bamout"], Val, "FILE", "write the realigned reads and the assembled haplotypes to a BAM"),
        a("bam-writer-type", &[], Val, "X", "CALLED_HAPLOTYPES (default) | ALL_POSSIBLE_HAPLOTYPES | NO_HAPLOTYPES | CALLED_HAPLOTYPES_NO_READS"),
        a("create-output-bam-index", &["-OBI"], Flag, "", "write the .bai index of --bam-output [true]"),
        a("bamout-java-version", &[], Val, "N", "Java runtime GATK is compared with; 17 changes the order of the haplotype records of regions with exactly 12, 24, 48, ... called haplotypes [21]"),
        a("f1r2-tar-gz", &[], Val, "FILE", "collect F1R2 counts for LearnReadOrientationModel (FILE must end in .tar.gz)"),
        a("f1r2-median-mq", &[], Val, "INT", "skip sites with median mapping quality below this value [50]"),
        a("f1r2-min-bq", &[], Val, "INT", "exclude bases below this quality from the F1R2 pileup [20]"),
        a("f1r2-max-depth", &[], Val, "INT", "sites with depth higher than this value are grouped [200]"),
    ]),
    ("Somatic genotyping", &[
        a("tumor-lod-to-emit", &["-emit-lod"], Val, "FLOAT", "log10 odds threshold to emit a variant [3.0]"),
        a("normal-lod", &[], Val, "FLOAT", "log10 odds threshold for calling a normal variant non-germline [2.2]"),
        a("af-of-alleles-not-in-resource", &["-default-af"], Val, "FLOAT", "population AF of alleles absent from the germline resource [1e-6 with a normal, 5e-8 tumor-only]"),
        a("minimum-allele-fraction", &["-min-AF", "--min-AF"], Val, "FLOAT", "lower bound of allele fractions considered in the variant LOD [0]"),
        a("max-mnp-distance", &["-mnp-dist"], Val, "INT", "merge substitutions at most this far apart into MNPs [1]"),
        a("allele-informative-reads-overlap-margin", &[], Val, "INT", "reads must overlap a variant by this many bases to be informative [2]"),
        a("phred-scaled-global-read-mismapping-rate", &[], Val, "INT", "global mismapping rate of reads [45]"),
    ]),
    ("Active regions and reads", &[
        a("initial-tumor-lod", &["-init-lod"], Val, "FLOAT", "log10 odds threshold to consider a pileup active [2.0]"),
        a("max-population-af", &["-max-af"], Val, "FLOAT", "maximum population AF in tumor-only mode [0.01]"),
        a("active-probability-threshold", &[], Val, "FLOAT", "minimum probability for a locus to be active [0.002]"),
        a("max-prob-propagation-distance", &[], Val, "INT", "upper limit on how far active probabilities flow [50]"),
        a("min-assembly-region-size", &[], Val, "INT", "[50]"),
        a("max-assembly-region-size", &[], Val, "INT", "[300]"),
        a("assembly-region-padding", &[], Val, "INT", "[100]"),
        a("force-active", &[], Flag, "", "mark every region active"),
        a("assembly-region-out", &[], Val, "FILE", "write the assembly regions in IGV format"),
        a("max-reads-per-alignment-start", &[], Val, "INT", "downsampling threshold per alignment start, 0 disables [50]"),
        a("downsampling-stride", &["-stride"], Val, "INT", "downsample a pool of reads starting within this many bases [1]"),
        a("max-suspicious-reads-per-alignment-start", &[], Val, "INT", "maximum suspicious reads per downsampling stride, 0 disables [0]"),
        a("callable-depth", &[], Val, "INT", "minimum depth to be callable in the stats file [10]"),
        a("base-qual-correction-factor", &[], Val, "INT", "[5]"),
        a("pcr-snv-qual", &[], Val, "INT", "phred-scaled PCR SNV qual for overlapping fragments [40]"),
        a("pcr-indel-qual", &[], Val, "INT", "phred-scaled PCR indel qual for overlapping fragments [40]"),
        a("ignore-itr-artifacts", &[], Flag, "", "turn off the inverted-tandem-repeat clipping read transformer"),
        a("minimum-mapping-quality", &[], Val, "INT", "MappingQualityReadFilter minimum [20]"),
        a("maximum-mapping-quality", &[], Val, "INT", "MappingQualityReadFilter maximum [none]"),
        a("min-read-length", &[], Val, "INT", "ReadLengthReadFilter minimum [30]"),
        a("max-read-length", &[], Val, "INT", "ReadLengthReadFilter maximum [2147483647]"),
        a("disable-read-filter", &["-DF"], Val, "NAME", "disable one of the default read filters (repeatable; see below)"),
    ]),
    ("Read filters (all GATK read filters; defaults: the 12 Mutect2 filters)", &[
        a("read-filter", &["-RF"], Val, "NAME", "apply this read filter after the default ones (repeatable)"),
        a("inverted-read-filter", &["-XRF"], Val, "NAME", "apply this read filter with flipped acceptance (repeatable, after the -RF filters)"),
        a("disable-tool-default-read-filters", &[], Flag, "", "switch all default read filters off"),
        a("ambig-filter-bases", &[], Val, "INT", "AmbiguousBaseReadFilter: maximum number of ambiguous bases [none: use the fraction]"),
        a("ambig-filter-frac", &[], Val, "FLOAT", "AmbiguousBaseReadFilter: maximum fraction of ambiguous bases [0.05]"),
        a("max-clipped-bases", &[], Val, "INT", "ExcessiveEndClippedReadFilter: maximum clipped bases on either end [1000]"),
        a("read-filter-max-hmer", &[], Val, "INT", "FlowBasedTPAttributeValidReadFilter: maxHmer [12]"),
        a("max-fragment-length", &[], Val, "INT", "FragmentLengthReadFilter: maximum insert size [1000000]"),
        a("min-fragment-length", &[], Val, "INT", "FragmentLengthReadFilter: minimum insert size [0]"),
        a("keep-intervals", &[], Val, "STR|FILE", "IntervalOverlapReadFilter: intervals to keep (repeatable)"),
        a("read-filter-expression", &[], Val, "JEXL", "JexlExpressionReadTagValueFilter: expression over read tags (repeatable; see NOTES.md for the JEXL subset)"),
        a("library", &[], Val, "NAME", "LibraryReadFilter: library to keep (repeatable)"),
        a("mate-too-distant-length", &[], Val, "INT", "MateDistantReadFilter: minimum start difference of distant mates [1000]"),
        a("dont-require-soft-clips-both-ends", &[], Flag, "", "OverclippedReadFilter: one soft-clipped block is enough"),
        a("filter-too-short", &[], Val, "INT", "OverclippedReadFilter: minimum number of aligned bases [30]"),
        a("platform-filter-name", &[], Val, "NAME", "PlatformReadFilter: platform (PL) to match (repeatable)"),
        a("black-listed-lanes", &[], Val, "NAME", "PlatformUnitReadFilter: platform unit (PU) to filter out (repeatable)"),
        a("read-group-black-list", &[], Val, "TAG:VALUE", "ReadGroupBlackListReadFilter: read group attribute to filter out (repeatable)"),
        a("keep-read-group", &[], Val, "ID", "ReadGroupReadFilter: read group to keep"),
        a("read-name", &[], Val, "NAME", "ReadNameReadFilter: read name to keep (repeatable)"),
        a("keep-reverse-strand-only", &[], Val, "BOOL", "ReadStrandFilter: keep only reverse (true) or forward (false) strand reads"),
        a("read-filter-tag", &[], Val, "TAG", "ReadTagValueFilter: tag to look at"),
        a("read-filter-tag-comp", &[], Val, "FLOAT", "ReadTagValueFilter: value to compare with [0.0]"),
        a("read-filter-tag-op", &[], Val, "OP", "ReadTagValueFilter: LESS, LESS_OR_EQUAL, GREATER, GREATER_OR_EQUAL, EQUAL, NOT_EQUAL [EQUAL]"),
        a("sample", &[], Val, "NAME", "SampleReadFilter: sample to keep (repeatable)"),
        a("max-soft-clipped-leading-trailing-ratio", &[], Val, "FLOAT", "SoftClippedReadFilter: maximum ratio of leading/trailing soft-clipped bases"),
        a("max-soft-clipped-ratio", &[], Val, "FLOAT", "SoftClippedReadFilter: maximum ratio of soft-clipped bases"),
    ]),
    ("Assembly", &[
        a("kmer-size", &[], Val, "INT", "kmer size of the read threading assembler (repeatable) [10, 25]"),
        a("dont-increase-kmer-sizes-for-cycles", &[], Flag, "", ""),
        a("allow-non-unique-kmers-in-ref", &[], Flag, "", ""),
        a("max-num-haplotypes-in-population", &[], Val, "INT", "[128]"),
        a("min-dangling-branch-length", &[], Val, "INT", "[4]"),
        a("recover-all-dangling-branches", &[], Flag, "", ""),
        a("disable-adaptive-pruning", &[], Flag, "", "prune by multiplicity (--min-pruning) instead of the adaptive algorithm"),
        a("min-pruning", &[], Val, "INT", "minimum support to not prune a path, only with --disable-adaptive-pruning [2]"),
        a("num-pruning-samples", &[], Val, "INT", "samples that must pass the --min-pruning threshold [1]"),
        a("adaptive-pruning-initial-error-rate", &[], Val, "FLOAT", "[0.001]"),
        a("pruning-lod-threshold", &[], Val, "FLOAT", "ln likelihood ratio threshold of adaptive pruning [2.302585092994046]"),
        a("pruning-seeding-lod-threshold", &[], Val, "FLOAT", "ln likelihood ratio threshold for seeding [9.210340371976184]"),
        a("max-unpruned-variants", &[], Val, "INT", "[100]"),
        a("min-base-quality-score", &["-mbq"], Val, "INT", "minimum base quality to be considered [10]"),
        a("dont-use-soft-clipped-bases", &[], Flag, "", "do not analyze soft clipped bases"),
        a("smith-waterman-dangling-end-match-value", &[], Val, "INT", "[25]"),
        a("smith-waterman-dangling-end-mismatch-penalty", &[], Val, "INT", "[-50]"),
        a("smith-waterman-dangling-end-gap-open-penalty", &[], Val, "INT", "[-110]"),
        a("smith-waterman-dangling-end-gap-extend-penalty", &[], Val, "INT", "[-6]"),
        a("smith-waterman-haplotype-to-reference-match-value", &[], Val, "INT", "[200]"),
        a("smith-waterman-haplotype-to-reference-mismatch-penalty", &[], Val, "INT", "[-150]"),
        a("smith-waterman-haplotype-to-reference-gap-open-penalty", &[], Val, "INT", "[-260]"),
        a("smith-waterman-haplotype-to-reference-gap-extend-penalty", &[], Val, "INT", "[-11]"),
    ]),
    // ---- [graph] begin: experimental / advanced / hidden assembly, pileup-detection and likelihood arguments ----
    ("Assembly and likelihood engine: advanced and hidden GATK arguments", &[
        a("linked-de-bruijn-graph", &[], Flag, "", "assemble with the experimental junction tree (linked de Bruijn) graph"),
        a("disable-artificial-haplotype-recovery", &[], Flag, "", "linked graph only: do not recover haplotypes from edges not covered by junction trees"),
        a("enable-legacy-graph-cycle-detection", &[], Flag, "", "prune the graph after (not before) checking it for cycles"),
        a("num-matching-bases-in-dangling-end-to-recover", &[], Val, "INT", "[-1]"),
        a("pileup-detection", &[], Flag, "", "add alleles seen in the pileups but missed by assembly as artificial haplotypes"),
        a("pileup-detection-enable-indel-pileup-calling", &[], Flag, "", ""),
        a("pileup-detection-snp-alt-threshold", &[], Val, "FLOAT", "[0.1]"),
        a("pileup-detection-indel-alt-threshold", &[], Val, "FLOAT", "[0.1]"),
        a("pileup-detection-absolute-alt-depth", &[], Val, "FLOAT", "[0]"),
        a("pileup-detection-snp-adjacent-to-assembled-indel-range", &[], Val, "INT", "[5]"),
        a("pileup-detection-snp-basequality-filter", &[], Val, "INT", "[12]"),
        a("pileup-detection-bad-read-tolerance", &[], Val, "FLOAT", "[0.0]"),
        a("pileup-detection-proper-pair-read-badness", &[], Flag, "", "[true]"),
        a("pileup-detection-edit-distance-read-badness-threshold", &[], Val, "FLOAT", "[0.08]"),
        a("pileup-detection-chimeric-read-badness", &[], Flag, "", "[true]"),
        a("pileup-detection-template-mean-badness-threshold", &[], Val, "FLOAT", "[0.0]"),
        a("pileup-detection-template-std-badness-threshold", &[], Val, "FLOAT", "[0.0]"),
        a("pileup-detection-active-region-phred-threshold", &[], Val, "FLOAT", "a value above 0 turns the pileup events off (as in GATK Mutect2) [0]"),
        a("num-artificial-haplotypes-to-add-per-allele", &[], Val, "INT", "[5]"),
        a("artifical-haplotype-filtering-kmer-size", &[], Val, "INT", "[10]"),
        a("padding-around-indels", &[], Val, "INT", "[75]"),
        a("padding-around-snps", &[], Val, "INT", "[20]"),
        a("padding-around-strs", &[], Val, "INT", "[75]"),
        a("soft-clip-low-quality-ends", &[], Flag, "", "soft clip (instead of hard clip) the low quality ends of reads"),
        a("override-fragment-softclip-check", &[], Flag, "", "use soft clipped bases of reads without a well defined fragment size"),
        a("native-pair-hmm-use-double-precision", &[], Flag, "", "compute every PairHMM likelihood in double precision"),
        a("enable-dynamic-read-disqualification-for-genotyping", &[], Flag, "", ""),
        a("dynamic-read-disqualification-threshold", &[], Val, "FLOAT", "[1.0]"),
        a("graph-output", &["graph"], Val, "FILE", "the assembly graphs of the last assembled region in dot format (vertex names, edge labels and line order differ from GATK, see NOTES)"),
        a("debug-graph-transformations", &[], Flag, "", "only its effect on --graph-output (first graph with kmer < 50); the per-step .dot files are not written"),
        a("debug-assembly-variants-out", &[], Val, "FILE", "the assembled variation events as GATK writes them (unsorted, with repeats; no index)"),
        a("pair-hmm-results-file", &[], Val, "FILE", "every PairHMM input and result"),
        a("error-correct-reads", &[], Flag, "", "GATK's kmer error corrector never corrects a base; this lowers the read tail quality cut to 6"),
        a("kmer-length-for-read-error-correction", &[], Val, "INT", "[25] (without effect, as in GATK)"),
        a("min-observations-for-kmer-to-be-solid", &[], Val, "INT", "[20] (without effect, as in GATK)"),
        a("error-correction-log-odds", &[], Val, "FLOAT", "pileup-based read error correction before assembly below this log odds [off]"),
        a("enable-legacy-assembly-region-trimming", &[], Flag, "", "trim regions as GATK did before 4.1.9"),
        a("max-extension-into-assembly-region-padding-legacy", &[], Val, "INT", "[25]"),
    ]),
    // ---- [graph] end ----
    ("Read likelihoods", &[
        a("pair-hmm-implementation", &["-pairHMM"], Val, "X", "FASTEST_AVAILABLE (default; bit-identical to GATK's native kernel) | AVX_LOGLESS_CACHING[_OMP] | LOGLESS_CACHING | EXACT | ORIGINAL (the last two: slow log10-space reference implementations)"),
        a("pair-hmm-gap-continuation-penalty", &[], Val, "INT", "[10]"),
        a("dragstr-params-path", &[], Val, "FILE", "DRAGstr model parameters: STR-aware gap penalties of the PairHMM (overrides the PCR indel model)"),
        a("dont-use-dragstr-pair-hmm-scores", &[], Flag, "", "ignore --dragstr-params-path in the PairHMM"),
        a("dragstr-het-hom-ratio", &[], Val, "INT", "accepted; without effect in Mutect2 [2]"),
        a("pcr-indel-model", &[], Val, "X", "NONE | HOSTILE | AGGRESSIVE | CONSERVATIVE [CONSERVATIVE]"),
        a("base-quality-score-threshold", &[], Val, "INT", "base qualities below this are reduced to the minimum (6) [18]"),
        a("disable-cap-base-qualities-to-map-quality", &[], Flag, "", ""),
        a("disable-symmetric-hmm-normalizing", &[], Flag, "", ""),
        a("expected-mismatch-rate-for-read-disqualification", &[], Val, "FLOAT", "[0.02]"),
        a("smith-waterman-read-to-haplotype-match-value", &[], Val, "INT", "[10]"),
        a("smith-waterman-read-to-haplotype-mismatch-penalty", &[], Val, "INT", "[-15]"),
        a("smith-waterman-read-to-haplotype-gap-open-penalty", &[], Val, "INT", "[-30]"),
        a("smith-waterman-read-to-haplotype-gap-extend-penalty", &[], Val, "INT", "[-5]"),
    ]),
    ("Flow-based (Ultima) data", &[
        a("flow-mode", &[], Val, "MODE", "NONE | STANDARD | ADVANCED: preset of flow arguments; overrides the arguments it sets [NONE]"),
        a("likelihood-calculation-engine", &[], Val, "X", "PairHMM | FlowBased | FlowBasedHMM [PairHMM]"),
        a("flow-filter-alleles", &[], Flag, "", "pre-filter alleles before genotyping"),
        a("flow-filter-alleles-qual-threshold", &[], Val, "FLOAT", "allele filtering: quality threshold [30]"),
        a("flow-filter-alleles-sor-threshold", &[], Val, "FLOAT", "allele filtering: SOR threshold [3]"),
        a("flow-filter-lone-alleles", &[], Flag, "", "allele filtering: also remove lone alleles"),
        a("flow-filter-alleles-debug-graphs", &[], Flag, "", "accepted; the allele interaction graphs are not written"),
        a("flow-assembly-collapse-hmer-size", &[], Val, "INT", "uncollapse haplotypes at reference hmers longer than this; -1: from the mc read group tag [0 = off]"),
        a("flow-assembly-collapse-partial-mode", &[], Flag, "", "uncollapse long hmers only up to the difference in the reference"),
        a("flow-likelihood-optimized-comp", &[], Flag, "", "FlowBased: precomputed log10 of the two common probabilities"),
        a("flow-likelihood-parallel-threads", &[], Val, "INT", "accepted; no effect on the results [0]"),
        a("trim-to-haplotype", &[], Flag, "", "FlowBased: trim the reads to the haplotypes [true]"),
        a("exact-matching", &[], Flag, "", "FlowBased: assume an exact match of haplotype and read"),
        a("flow-use-t0-tag", &[], Flag, "", "use the t0 tag of the reads in the flow matrix"),
        a("flow-fill-empty-bins-value", &[], Val, "FLOAT", "value of the empty cells of the flow matrix [0.001]"),
        a("flow-remove-non-single-base-pair-indels", &[], Flag, "", "flow matrix: drop the probabilities of hmer indels longer than one"),
        a("flow-remove-one-zero-probs", &[], Flag, "", "flow matrix: drop the probabilities of calls at zero-length flows"),
        a("flow-symmetric-indel-probs", &[], Flag, "", "flow matrix: symmetric hmer indel probabilities"),
        a("flow-report-insertion-or-deletion", &[], Flag, "", "flow matrix: keep the insertion or the deletion probability, not both"),
        a("flow-disallow-probs-larger-than-call", &[], Flag, "", "flow matrix: cap the error probabilities at 1"),
        a("flow-lump-probs", &[], Flag, "", "flow matrix: lump the indel probabilities of a flow"),
        a("flow-retain-max-n-probs-base-format", &[], Flag, "", "flow matrix: keep hmer/2 probabilities only"),
        a("flow-matrix-mods", &[], Val, "S,D{,S,D}", "flow matrix: copy hmer row S into row D"),
        a("flow-order-cycle-length", &[], Val, "INT", "length of the flow order cycle [4]"),
        a("keep-boundary-flows", &[], Flag, "", "do not spread the probabilities of the boundary flows"),
        a("flow-quantization-bins", &[], Val, "INT", "accepted; only read for the vestigial flow matrix formats [121]"),
        a("flow-probability-scaling-factor", &[], Val, "INT", "accepted; only read for the vestigial flow matrix formats [10]"),
        a("flow-hmm-engine-min-indel-adjust", &[], Val, "INT", "FlowBasedHMM: minimal indel quality [6]"),
        a("flow-hmm-engine-flat-insertion-penatly", &[], Val, "INT", "FlowBasedHMM: flat insertion penalty [45]"),
        a("flow-hmm-engine-flat-deletion-penatly", &[], Val, "INT", "FlowBasedHMM: flat deletion penalty [45]"),
    ]),
    ("Mutect3 (Permutect) dataset", &[
        a("mutect3-dataset", &[], Val, "FILE", "write the Mutect3 dataset here (contigs.table and read-groups.table next to it)"),
        a("mutect3-training-mode", &[], Flag, "", "collect labeled training data; also changes which sites are active"),
        a("mutect3-ref-downsample", &[], Val, "INT", "keep at most this many ref reads per site [10]"),
        a("mutect3-alt-downsample", &[], Val, "INT", "keep at most this many alt reads per allele [20]"),
        a("mutect3-non-artifact-ratio", &[], Val, "INT", "non-artifact data per artifact datum in training mode [1]"),
        a("mutect3-dataset-mode", &[], Val, "MODE", "ILLUMINA | ULTIMA [ILLUMINA]"),
        a("mutect3-training-truth", &[], Val, "VCF", "known variants for labeling the data"),
    ]),
    ("mutect2-rs", &[
        a("threads", &[], Val, "N", "worker threads [all cores]"),
        a("timing-json", &[], Val, "FILE", "write run statistics (stage timings, region counts) as JSON"),
        a("quiet", &["--QUIET"], Flag, "", "no progress / summary on stderr"),
        a("help", &["-h"], Flag, "", "print this help"),
    ]),
];

/// GATK arguments that cannot change the output of this tool; accepted and ignored. `(long, takes a value)`.
const NO_EFFECT: &[(&str, bool)] = &[
    ("verbosity", true), ("seconds-between-progress-updates", true), ("tmp-dir", true), ("native-pair-hmm-threads", true),
    ("use-jdk-deflater", false), ("use-jdk-inflater", false), ("read-validation-stringency", true),
    ("add-output-vcf-command-line", false), ("add-output-sam-program-record", false), ("disable-bam-index-caching", false),
    ("cloud-index-prefetch-buffer", true), ("cloud-prefetch-buffer", true), ("gcs-max-retries", true),
    ("gcs-project-for-requester-pays", true), ("create-output-variant-index", false), ("create-output-variant-md5", false),
    // [tools] add-output-vcf-command-line and these three are acted on by out_cmd.rs
    ("create-output-bam-md5", false), ("sites-only-vcf-output", false), ("max-variants-per-shard", true),
    ("smith-waterman", true), ("showHidden", false), ("read-index", true),
    // M2ArgumentCollection.tumorSample is read nowhere; --lenient only relaxes htsjdk's VCF header checks on output;
    // the GATK config file holds JVM / engine system properties
    ("tumor-sample", true), ("lenient", false), ("gatk-config-file", true),
    // [graph] PDHMM arguments: read only by HaplotypeCallerEngine / PartiallyDeterminedHaplotypeComputationEngine, never by
    // Mutect2Engine; --print-pileupcalling-status only prints debugging text; the two assembly-filtering arguments feed
    // AssemblyResultSet.removeHaplotypesWithBadAlleles, which finds no event maps on the freshly trimmed haplotypes;
    // SomaticReferenceConfidenceModel never reads refModelDeletionQuality (see m2-assembly/NOTES.md)
    ("use-pdhmm", false), ("use-pdhmm-overlap-optimization", false), ("pdhmm-results-file", true), ("make-determined-haps-from-pd-code", false),
    ("fallback-gga-if-pdhmm-fails", false), ("print-pileupcalling-status", false),
    ("pileup-detection-filter-assembly-alt-bad-read-tolerance", true), ("pileup-detection-edit-distance-read-badness-for-assembly-filtering-threshold", true),
    ("reference-model-deletion-quality", true),
    // [graph] the allele likelihood matrix writer is only created by HaplotypeCallerEngine; the assembly failure BAM is
    // only written when assembly throws (GATK then aborts); the last two are read by the flow-based likelihood engine only
    // [graph] only log messages; the histogram file is written by HaplotypeCallerEngine alone (verified: GATK Mutect2 creates no file)
    ("debug-assembly", false), ("haplotype-debug-histogram-output", true),
    ("alm-path", true), ("alm-interval", true), ("capture-assembly-failure-bam", false),
];
const NO_EFFECT_ALIASES: &[(&str, &str)] = &[("-jdk-deflater", "use-jdk-deflater"), ("-jdk-inflater", "use-jdk-inflater"), ("-VS", "read-validation-stringency"),
    ("-DBIC", "disable-bam-index-caching"), ("-CIPB", "cloud-index-prefetch-buffer"), ("-CPB", "cloud-prefetch-buffer"), ("-gcs-retries", "gcs-max-retries"),
    ("-OVI", "create-output-variant-index"), ("-OVM", "create-output-variant-md5"), ("-OBM", "create-output-bam-md5"),
    ("-tumor", "tumor-sample"), ("-LE", "lenient"), ("-debug", "debug-assembly")];

/// Arguments of GATK 4.6.1.0 `Mutect2 --help --showHidden true` that are recognised but not ported (rejected with
/// their own error message). Empty: every argument is in `SECTIONS` or `NO_EFFECT`.
const GATK_UNSUPPORTED: &[&str] = &[];

pub fn usage() -> String {
    let mut s = String::from("mutect2-rs - Rust port of GATK Mutect2 (4.6.1.0)\n\n\
usage: mutect2-rs [Mutect2] -R ref.fasta -I tumor.bam [-I normal.bam ...] [-normal SAMPLE ...] -O out.vcf [options]\n\
       mutect2-rs FilterMutectCalls --help | mutect2-rs LearnReadOrientationModel --help\n\
       mutect2-rs <Tool> --help for GetPileupSummaries, GatherPileupSummaries, CalculateContamination, CollectF1R2Counts,\n\
         GetNormalArtifactData, GatherNormalArtifactData, MergeMutectStats, CreateSomaticPanelOfNormals, IndexFeatureFile,\n\
         ComposeSTRTableFile, CalibrateDragstrModel, GenomicsDBImport\n\n\
Arguments have GATK's names, short names, meaning and defaults ([default] in brackets). Boolean flags take an\n\
optional true/false. A GATK Mutect2 argument that is not listed here is rejected, never ignored.\n");
    for (title, defs) in SECTIONS {
        s.push_str(&format!("\n{title}:\n"));
        for d in defs.iter() {
            let mut names = String::new();
            for al in d.aliases.iter().filter(|x| !x.starts_with("--")) { names.push_str(al); names.push_str(", "); }
            names.push_str("--"); names.push_str(d.long);
            if d.kind == Val { names.push(' '); names.push_str(d.meta); }
            if d.doc.is_empty() { s.push_str(&format!("  {names}\n")); }
            else if names.len() <= 44 { s.push_str(&format!("  {names:<44} {}\n", d.doc)); }
            else { s.push_str(&format!("  {names}\n  {:<44} {}\n", "", d.doc)); }
        }
    }
    s.push_str("\nRead filters (-RF / -XRF; the first 12 are the defaults, which -DF accepts):\n  ");
    let all = m2_active::read_filters::ALL_FILTERS;
    let defaults = m2_active::read_filters::TOOL_DEFAULT_FILTERS;
    s.push_str(&defaults.iter().chain(all.iter().filter(|f| !defaults.contains(f))).copied().collect::<Vec<_>>().join(", "));
    s.push_str("\n\nAnnotations (-A / -AX):\n  ");
    s.push_str(&m2_genotype::ann_config::ANNOTATIONS.iter().map(|x| x.0).collect::<Vec<_>>().join(", "));
    s.push_str("\n\nAnnotation groups (-G; StandardMutectAnnotation is the default):\n  ");
    s.push_str(&m2_genotype::ann_config::GROUPS.join(", "));
    s.push_str("\n\nAccepted for compatibility with GATK command lines, without effect on the output:\n  ");
    const ACTED_ON: &[&str] = &["add-output-vcf-command-line", "create-output-variant-index", "create-output-variant-md5", "create-output-bam-md5", "sites-only-vcf-output", "max-variants-per-shard"];
    s.push_str(&NO_EFFECT.iter().filter(|x| !ACTED_ON.contains(&x.0)).map(|x| format!("--{}", x.0)).collect::<Vec<_>>().join(", "));
    s.push_str("\n\nOutput files: -O x.vcf.gz is block-gzipped and gets a tabix index x.vcf.gz.tbi (--create-output-variant-index\n\
  false: no index; an uncompressed VCF gets no .idx). --create-output-variant-md5 and --create-output-bam-md5 write\n\
  <file>.md5, --sites-only-vcf-output drops the genotype columns, --max-variants-per-shard N writes\n\
  <output base>.shard_NNNNN.vcf.gz files of at most N records, --add-output-vcf-command-line false omits the\n\
  command-line and ##source header lines.");
    s.push_str("\n\nInputs: BAM or CRAM reads, plain or bgzip-compressed FASTA.\n\
-L / -XL take chr, chr:pos, chr:start-end, chr:start+, unmapped, .list / .intervals / .interval_list / .bed / .vcf files.\n\
Every argument of GATK 4.6.1.0 Mutect2 is recognised. Not reproducible: which reads --mutect3-dataset keeps\n\
  when an allele has more reads than its limit (GATK draws them with an unseeded random generator; here the\n\
  choice is a fixed function of the site). Reads without tp are read in the vestigial formats (kr with kh/kf/kd, or ti).\n");
    s
}

fn find(name: &str) -> Option<&'static ArgDef> {
    // Barclay (jopt-simple) takes every name with one or two dashes: --emit-lod, -tumor-lod-to-emit, --L
    let bare = name.strip_prefix("--").or_else(|| name.strip_prefix('-'))?;
    SECTIONS.iter().flat_map(|s| s.1.iter()).find(|d| bare == d.long || d.aliases.iter().any(|al| al.trim_start_matches('-') == bare))
}

fn parse_bool(v: &str) -> Option<bool> {
    match v.to_ascii_lowercase().as_str() { "true" | "t" => Some(true), "false" | "f" => Some(false), _ => None }
}

impl Args {
    fn defaults() -> Args {
        Args {
            dragstr_params_path: None, dont_use_dragstr_pair_hmm_scores: false, flow_mode: 0, m3: Default::default(),
            reference: String::new(), bams: vec![], normals: vec![], intervals: vec![], exclude_intervals: vec![], interval_padding: 0,
            interval_exclusion_padding: 0, output: String::new(), germline: None, pon: None, alleles: None, force_call_filtered: false,
            threads: std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1), pair_hmm: LikelihoodParams::default().pair_hmm,
            quiet: false, timing_json: None, assembly_region_out: None, interval_rules: Default::default(), sequence_dictionary: None, mitochondria: false, original_alignment_annotation: false,
            active: ActiveParams::default(), assembly: AssemblyParams::default(), likelihood: LikelihoodParams::default(),
            genotyping: GenotypingParams::default(), ext: crate::ext::ExtArgs::default(), f1r2_tar_gz: None, f1r2: m2_active::F1r2Params::default(),
            gvcf_lod_bands: Vec::new(), annotation_args: Default::default(), read_filters: Default::default(), keep_intervals: Vec::new(), read_filter_chain: false, graph_kmer_length_for_read_error_correction: 25, side: Default::default(), warnings: Vec::new(), set: HashSet::new(),
        }
    }

    /// Stores one argument. `v` is the value (`"true"`/`"false"` for flags).
    fn apply(&mut self, long: &'static str, v: &str) -> Res<()> {
        fn num<T: std::str::FromStr>(long: &str, v: &str) -> Res<T> { v.parse::<T>().map_err(|_| format!("bad value '{v}' for --{long}").into()) }
        let flag = || -> Res<bool> { parse_bool(v).ok_or_else(|| format!("bad boolean '{v}' for --{long}").into()) };
        // [graph] Double.parseDouble spellings of the infinities
        fn java_double(long: &str, v: &str) -> Res<f64> { match v { "-Infinity" => Ok(f64::NEG_INFINITY), "Infinity" | "+Infinity" => Ok(f64::INFINITY), _ => num(long, v) } }
        // [graph] a double in [0, 1] (Barclay minValue = 0, maxValue = 1)
        fn unit(long: &str, v: &str) -> Res<f64> { let x: f64 = num(long, v)?; if (0.0..=1.0).contains(&x) { Ok(x) } else { Err(format!("--{long} must be between 0 and 1").into()) } }
        let first = self.set.insert(long);
        match long {
            "reference" => self.reference = v.to_string(),
            "input" => self.bams.push(v.to_string()),
            "output" => self.output = v.to_string(),
            "normal-sample" => self.normals.push(v.to_string()),
            "intervals" => self.intervals.push(v.to_string()),
            "exclude-intervals" => self.exclude_intervals.push(v.to_string()),
            "interval-padding" => self.interval_padding = num(long, v)?,
            "interval-exclusion-padding" => self.interval_exclusion_padding = num(long, v)?,
            "interval-set-rule" => self.interval_rules.intersection = match v { "UNION" => false, "INTERSECTION" => true, _ => return Err(format!("A USER ERROR has occurred: Argument interval-set-rule has a bad value: {v}. '{v}' is not a valid value for IntervalSetRule. Allowed values are [UNION, INTERSECTION]").into()) },
            "interval-merging-rule" => self.interval_rules.overlapping_only = match v { "ALL" => false, "OVERLAPPING_ONLY" => true, _ => return Err(format!("A USER ERROR has occurred: Argument interval-merging-rule has a bad value: {v}. '{v}' is not a valid value for IntervalMergingRule. Allowed values are [ALL, OVERLAPPING_ONLY]").into()) },
            "sequence-dictionary" => self.sequence_dictionary = Some(v.to_string()),
            "disable-sequence-dictionary-validation" => self.active.skip_dictionary_validation = flag()?,
            "arguments_file" => {} // expanded before parsing
            "version" => { println!("mutect2-rs {} (Rust port of GATK Mutect2 4.6.1.0)", env!("CARGO_PKG_VERSION")); std::process::exit(0) }
            "germline-resource" => self.germline = Some(v.to_string()),
            "panel-of-normals" => self.pon = Some(v.to_string()),
            "alleles" => self.alleles = Some(v.to_string()),
            "force-call-filtered-alleles" => self.force_call_filtered = flag()?,
            "genotype-germline-sites" => { let b = flag()?; self.active.genotype_germline_sites = b; self.genotyping.genotype_germline_sites = b; }
            "genotype-pon-sites" => self.active.genotype_pon_sites = flag()?,
            "mitochondria-mode" => self.mitochondria = flag()?,
            "independent-mates" => self.genotyping.independent_mates = flag()?,
            "annotation" => self.annotation_args.enabled.push(v.to_string()),
            "annotation-group" => self.annotation_args.groups.push(v.to_string()),
            "annotations-to-exclude" => self.annotation_args.excluded.push(v.to_string()),
            "disable-tool-default-annotations" => self.annotation_args.disable_tool_default = flag()?,
            "enable-all-annotations" => self.annotation_args.enable_all = flag()?,
            "dirichlet-prior-pseudo-count" => { self.annotation_args.dirichlet_prior_pseudo_count = num(long, v)?; self.annotation_args.dependent_given.push((long, m2_genotype::ann_config::Ann::AllelePseudoDepth)); }
            "dirichlet-keep-prior-in-count" => { self.annotation_args.dirichlet_keep_prior_in_count = flag()?; self.annotation_args.dependent_given.push((long, m2_genotype::ann_config::Ann::AllelePseudoDepth)); }
            "pseudo-count-weight-decay-rate" => { self.annotation_args.pseudo_count_weight_decay_rate = num(long, v)?; self.annotation_args.dependent_given.push((long, m2_genotype::ann_config::Ann::AllelePseudoDepth)); }
            "flow-order-for-annotations" => self.annotation_args.flow_order.push(v.to_string()),
            "assembly-complexity-reference-mode" => { self.annotation_args.assembly_complexity_reference_mode = flag()?; self.annotation_args.dependent_given.push((long, m2_genotype::ann_config::Ann::AssemblyComplexity)); }
            "pedigree" => { if !std::path::Path::new(v).exists() { return Err(format!("A USER ERROR has occurred: Couldn't read file {v}. Error was: It doesn't exist.").into()); } self.annotation_args.pedigree_given = true; }
            "founder-id" => self.annotation_args.pedigree_given = true,
            "denovo-depth-threshold" | "denovo-parent-gq-threshold" => { let _: i32 = num(long, v)?; self.annotation_args.dependent_given.push((long, m2_genotype::ann_config::Ann::PossibleDeNovo)); }
            "allow-old-rms-mapping-quality-annotation-data" => { flag()?; self.annotation_args.dependent_given.push((long, m2_genotype::ann_config::Ann::RMSMappingQuality)); }
            "emit-ref-confidence" => self.ext.erc = m2_refconf::ReferenceConfidenceMode::parse(v).ok_or_else(|| format!("unknown reference confidence mode {v} (NONE, BP_RESOLUTION, GVCF)"))?,
            "gvcf-lod-band" => self.gvcf_lod_bands.push(num(long, v)?),
            "bam-output" => self.ext.bam_output = Some(v.to_string()),
            "bam-writer-type" => self.ext.bam_writer_type = m2_bamout::WriterType::parse(v).ok_or_else(|| format!("unknown bam writer type {v}"))?,
            "create-output-bam-index" => self.ext.create_bam_index = flag()?,
            "bamout-java-version" => self.ext.bamout_java_version = num(long, v)?,
            "f1r2-tar-gz" => self.f1r2_tar_gz = Some(v.to_string()),
            "f1r2-median-mq" => self.f1r2.min_median_map_qual = num(long, v)?,
            "f1r2-min-bq" => self.f1r2.min_base_quality = num(long, v)?,
            "f1r2-max-depth" => self.f1r2.max_depth = num(long, v)?,
            "tumor-lod-to-emit" => self.genotyping.emission_log10_odds = num(long, v)?,
            "normal-lod" => self.genotyping.normal_log10_odds = num(long, v)?,
            "af-of-alleles-not-in-resource" => self.genotyping.af_of_alleles_not_in_germline_resource = num(long, v)?,
            "minimum-allele-fraction" => {
                self.genotyping.min_af = num(long, v)?;
                if !(0.0..1.0).contains(&self.genotyping.min_af) { return Err("minAF must be < 1 and >= 0".into()); }
            }
            "max-mnp-distance" => { let d: i32 = num(long, v)?; if d < 0 { return Err("--max-mnp-distance may not be negative".into()); } self.genotyping.max_mnp_distance = d; self.assembly.max_mnp_distance = d; }
            "allele-informative-reads-overlap-margin" => self.genotyping.informative_read_overlap_margin = num(long, v)?,
            "phred-scaled-global-read-mismapping-rate" => { let q: i32 = num(long, v)?; self.genotyping.phred_scaled_global_read_mismapping_rate = q; self.likelihood.phred_scaled_global_read_mismapping_rate = q; }
            "initial-tumor-lod" => self.active.initial_tumor_log10_odds = num(long, v)?,
            "max-population-af" => self.active.max_population_allele_frequency = num(long, v)?,
            "active-probability-threshold" => self.active.active_prob_threshold = num(long, v)?,
            "max-prob-propagation-distance" => self.active.max_prob_propagation_distance = num(long, v)?,
            "min-assembly-region-size" => self.active.min_assembly_region_size = num(long, v)?,
            "max-assembly-region-size" => self.active.max_assembly_region_size = num(long, v)?,
            "assembly-region-padding" => self.active.assembly_region_padding = num(long, v)?,
            "force-active" => self.active.force_active = flag()?,
            "assembly-region-out" => self.assembly_region_out = Some(v.to_string()),
            "max-reads-per-alignment-start" => self.active.max_reads_per_alignment_start = num(long, v)?,
            "downsampling-stride" => self.active.downsampling_stride = num(long, v)?,
            "max-suspicious-reads-per-alignment-start" => self.active.max_suspicious_reads_per_alignment_start = num(long, v)?,
            "callable-depth" => self.active.callable_depth = num(long, v)?,
            "base-qual-correction-factor" => self.active.multiple_substitution_base_qual_correction = num(long, v)?,
            "pcr-snv-qual" => { let q: i32 = num(long, v)?; self.active.pcr_snv_qual = q; self.assembly.pcr_snv_qual = q; }
            "pcr-indel-qual" => { let q: i32 = num(long, v)?; self.active.pcr_indel_qual = q; self.assembly.pcr_indel_qual = q; }
            "ignore-itr-artifacts" => self.active.dont_clip_itr_artifacts = flag()?,
            "minimum-mapping-quality" => self.active.min_mapping_quality = num(long, v)?,
            "maximum-mapping-quality" => self.active.max_mapping_quality = num(long, v)?,
            "min-read-length" => self.active.min_read_length = num(long, v)?,
            "max-read-length" => self.active.max_read_length = num(long, v)?,
            "disable-read-filter" => self.read_filters.disabled.push(v.to_string()),
            "read-filter" => self.read_filters.enabled.push(v.to_string()),
            "inverted-read-filter" => self.read_filters.inverted.push(v.to_string()),
            "disable-tool-default-read-filters" => self.read_filters.disable_tool_default = flag()?,
            "ambig-filter-bases" => { self.read_filters.ambig_filter_bases = Some(num(long, v)?); self.read_filters.dependent_given.push((long, "AmbiguousBaseReadFilter")); }
            "ambig-filter-frac" => { self.read_filters.ambig_filter_frac = num(long, v)?; self.read_filters.dependent_given.push((long, "AmbiguousBaseReadFilter")); }
            "max-clipped-bases" => { self.read_filters.max_clipped_bases = num(long, v)?; self.read_filters.dependent_given.push((long, "ExcessiveEndClippedReadFilter")); }
            "read-filter-max-hmer" => { self.read_filters.read_filter_max_hmer = num(long, v)?; self.read_filters.dependent_given.push((long, "FlowBasedTPAttributeValidReadFilter")); }
            "max-fragment-length" => { self.read_filters.max_fragment_length = num(long, v)?; self.read_filters.dependent_given.push((long, "FragmentLengthReadFilter")); }
            "min-fragment-length" => { self.read_filters.min_fragment_length = num(long, v)?; self.read_filters.dependent_given.push((long, "FragmentLengthReadFilter")); }
            "keep-intervals" => { self.keep_intervals.push(v.to_string()); self.read_filters.dependent_given.push((long, "IntervalOverlapReadFilter")); }
            "read-filter-expression" => { self.read_filters.read_filter_expressions.push(v.to_string()); self.read_filters.dependent_given.push((long, "JexlExpressionReadTagValueFilter")); }
            "library" => { self.read_filters.library.push(v.to_string()); self.read_filters.dependent_given.push((long, "LibraryReadFilter")); }
            "mate-too-distant-length" => { self.read_filters.mate_too_distant_length = num(long, v)?; self.read_filters.dependent_given.push((long, "MateDistantReadFilter")); }
            "dont-require-soft-clips-both-ends" => { self.read_filters.dont_require_soft_clips_both_ends = flag()?; self.read_filters.dependent_given.push((long, "OverclippedReadFilter")); }
            "filter-too-short" => { self.read_filters.filter_too_short = num(long, v)?; self.read_filters.dependent_given.push((long, "OverclippedReadFilter")); }
            "platform-filter-name" => { self.read_filters.platform_filter_name.push(v.to_string()); self.read_filters.dependent_given.push((long, "PlatformReadFilter")); }
            "black-listed-lanes" => { self.read_filters.black_listed_lanes.push(v.to_string()); self.read_filters.dependent_given.push((long, "PlatformUnitReadFilter")); }
            "read-group-black-list" => { self.read_filters.read_group_black_list.push(v.to_string()); self.read_filters.dependent_given.push((long, "ReadGroupBlackListReadFilter")); }
            "keep-read-group" => { self.read_filters.keep_read_group = Some(v.to_string()); self.read_filters.dependent_given.push((long, "ReadGroupReadFilter")); }
            "read-name" => { self.read_filters.read_name.push(v.to_string()); self.read_filters.dependent_given.push((long, "ReadNameReadFilter")); }
            "keep-reverse-strand-only" => { self.read_filters.keep_reverse_strand_only = Some(flag()?); self.read_filters.dependent_given.push((long, "ReadStrandFilter")); }
            "read-filter-tag" => { self.read_filters.read_filter_tag = Some(v.to_string()); self.read_filters.dependent_given.push((long, "ReadTagValueFilter")); }
            "read-filter-tag-comp" => { self.read_filters.read_filter_tag_comp = num(long, v)?; self.read_filters.dependent_given.push((long, "ReadTagValueFilter")); }
            "read-filter-tag-op" => {
                self.read_filters.read_filter_tag_op = m2_active::read_filters::TagOp::parse(v).ok_or_else(|| format!("bad value '{v}' for --{long} (LESS, LESS_OR_EQUAL, GREATER, GREATER_OR_EQUAL, EQUAL, NOT_EQUAL)"))?;
                self.read_filters.dependent_given.push((long, "ReadTagValueFilter"));
            }
            "sample" => { self.read_filters.sample.push(v.to_string()); self.read_filters.dependent_given.push((long, "SampleReadFilter")); }
            "max-soft-clipped-leading-trailing-ratio" => { self.read_filters.max_soft_clipped_leading_trailing_ratio = Some(num(long, v)?); self.read_filters.dependent_given.push((long, "SoftClippedReadFilter")); }
            "max-soft-clipped-ratio" => { self.read_filters.max_soft_clipped_ratio = Some(num(long, v)?); self.read_filters.dependent_given.push((long, "SoftClippedReadFilter")); }
            "kmer-size" => { if first { self.assembly.kmer_sizes.clear(); } self.assembly.kmer_sizes.push(num(long, v)?); }
            "dont-increase-kmer-sizes-for-cycles" => self.assembly.dont_increase_kmer_sizes_for_cycles = flag()?,
            "allow-non-unique-kmers-in-ref" => self.assembly.allow_non_unique_kmers_in_ref = flag()?,
            "max-num-haplotypes-in-population" => self.assembly.max_num_haplotypes_in_population = num(long, v)?,
            "min-dangling-branch-length" => self.assembly.min_dangling_branch_length = num(long, v)?,
            "recover-all-dangling-branches" => self.assembly.recover_all_dangling_branches = flag()?,
            "disable-adaptive-pruning" => self.assembly.disable_adaptive_pruning = flag()?,
            "min-pruning" => { let n: i32 = num(long, v)?; if n < 0 { return Err("--min-pruning must be >= 0".into()); } self.assembly.min_prune_factor = n; }
            "num-pruning-samples" => { let n: usize = num(long, v)?; if n == 0 { return Err("--num-pruning-samples must be > 0".into()); } self.assembly.num_pruning_samples = n; }
            "adaptive-pruning-initial-error-rate" => self.assembly.initial_error_rate_for_pruning = num(long, v)?,
            "pruning-lod-threshold" => self.assembly.pruning_log_odds_threshold = num(long, v)?,
            "pruning-seeding-lod-threshold" => self.assembly.pruning_seeding_log_odds_threshold = num(long, v)?,
            "max-unpruned-variants" => self.assembly.max_unpruned_variants = num(long, v)?,
            "min-base-quality-score" => {
                // a Java byte: `(byte)(minBaseQualityScore - 1)` is the tail-clipping quality
                let q: i8 = num(long, v)?;
                if q < 0 { return Err("--min-base-quality-score below 0 is not supported by mutect2-rs".into()); }
                self.assembly.min_base_quality_score = q as u8; self.assembly.min_base_quality_to_use_in_assembly = q as u8;
            }
            "dont-use-soft-clipped-bases" => self.assembly.dont_use_soft_clipped_bases = flag()?,
            "smith-waterman-dangling-end-match-value" => self.assembly.dangling_end_sw_parameters.match_value = num(long, v)?,
            "smith-waterman-dangling-end-mismatch-penalty" => self.assembly.dangling_end_sw_parameters.mismatch_penalty = num(long, v)?,
            "smith-waterman-dangling-end-gap-open-penalty" => self.assembly.dangling_end_sw_parameters.gap_open_penalty = num(long, v)?,
            "smith-waterman-dangling-end-gap-extend-penalty" => self.assembly.dangling_end_sw_parameters.gap_extend_penalty = num(long, v)?,
            "smith-waterman-haplotype-to-reference-match-value" => self.assembly.haplotype_to_reference_sw_parameters.match_value = num(long, v)?,
            "smith-waterman-haplotype-to-reference-mismatch-penalty" => self.assembly.haplotype_to_reference_sw_parameters.mismatch_penalty = num(long, v)?,
            "smith-waterman-haplotype-to-reference-gap-open-penalty" => self.assembly.haplotype_to_reference_sw_parameters.gap_open_penalty = num(long, v)?,
            "smith-waterman-haplotype-to-reference-gap-extend-penalty" => self.assembly.haplotype_to_reference_sw_parameters.gap_extend_penalty = num(long, v)?,
            "pair-hmm-implementation" => {
                self.pair_hmm = match v {
                    "LOGLESS_CACHING" => PairHmmImpl::JavaExact,
                    "EXACT" => PairHmmImpl::Log10Exact,
                    "ORIGINAL" => PairHmmImpl::Log10Original,
                    "FASTEST_AVAILABLE" | "AVX_LOGLESS_CACHING" | "AVX_LOGLESS_CACHING_OMP" => LikelihoodParams::default().pair_hmm,
                    o => return Err(format!("unsupported pair HMM implementation {o}").into()),
                }
            }
            "pair-hmm-gap-continuation-penalty" => self.likelihood.constant_gcp = num(long, v)?,
            // [engine-b] flow-based arguments
            "flow-mode" => self.flow_mode = match v { "NONE" => 0, "STANDARD" => 1, "ADVANCED" => 2, o => return Err(format!("bad value '{o}' for --flow-mode (NONE, STANDARD, ADVANCED)").into()) },
            "likelihood-calculation-engine" => {
                use m2_likelihood::engine::LikelihoodEngineImplementation as I;
                self.likelihood.implementation = match v { "PairHMM" => I::PairHmm, "FlowBased" => I::FlowBased, "FlowBasedHMM" => I::FlowBasedHmm,
                    o => return Err(format!("bad value '{o}' for --likelihood-calculation-engine (PairHMM, FlowBased, FlowBasedHMM)").into()) };
            }
            "flow-filter-alleles" => self.genotyping.filter_alleles = flag()?,
            "flow-filter-alleles-qual-threshold" => self.genotyping.prefilter_qual_threshold = num::<f32>(long, v)?,
            "flow-filter-alleles-sor-threshold" => self.genotyping.prefilter_sor_threshold = num::<f32>(long, v)?,
            "flow-filter-lone-alleles" => self.genotyping.filter_lone_alleles = flag()?,
            "flow-filter-alleles-debug-graphs" => { if flag()? { self.warnings.push("--flow-filter-alleles-debug-graphs: the allele interaction graphs are not written".into()); } }
            "flow-assembly-collapse-hmer-size" => self.assembly.flow_assembly_collapse_hmer_size = num(long, v)?,
            "flow-assembly-collapse-partial-mode" => self.assembly.flow_assembly_collapse_partial_mode = flag()?,
            "flow-likelihood-optimized-comp" => self.likelihood.flow.flow_likelihood_optimized_comp = flag()?,
            "flow-likelihood-parallel-threads" => self.likelihood.flow.flow_likelihood_parallel_threads = num(long, v)?,
            "trim-to-haplotype" => self.likelihood.flow.trim_to_haplotype = flag()?,
            "exact-matching" => self.likelihood.flow.exact_matching = flag()?,
            "flow-use-t0-tag" => self.likelihood.flow.use_t0_tag = flag()?,
            "flow-fill-empty-bins-value" => self.likelihood.flow.filling_value = java_double(long, v)?,
            "flow-remove-non-single-base-pair-indels" => self.likelihood.flow.remove_longer_than_one_indels = flag()?,
            "flow-remove-one-zero-probs" => self.likelihood.flow.remove_one_to_zero_probs = flag()?,
            "flow-symmetric-indel-probs" => self.likelihood.flow.symmetric_indels = flag()?,
            "flow-report-insertion-or-deletion" => self.likelihood.flow.only_ins_or_del = flag()?,
            "flow-disallow-probs-larger-than-call" => self.likelihood.flow.disallow_larger_probs = flag()?,
            "flow-lump-probs" => self.likelihood.flow.lump_probs = flag()?,
            "flow-retain-max-n-probs-base-format" => self.likelihood.flow.retain_max_n_probs = flag()?,
            "flow-matrix-mods" => self.likelihood.flow.flow_matrix_mods = Some(v.to_string()),
            "flow-order-cycle-length" => self.likelihood.flow.flow_order_cycle_length = num(long, v)?,
            "keep-boundary-flows" => self.likelihood.flow.keep_boundary_flows = flag()?,
            "flow-quantization-bins" => self.likelihood.flow.probability_quantization = num(long, v)?,
            "flow-probability-scaling-factor" => self.likelihood.flow.probability_scaling_factor = num(long, v)?,
            "flow-hmm-engine-min-indel-adjust" => self.likelihood.flow_hmm_min_usable_indel_score = num(long, v)?,
            "flow-hmm-engine-flat-insertion-penatly" => self.likelihood.flow_hmm_flat_insertion_penalty = num(long, v)?,
            "flow-hmm-engine-flat-deletion-penatly" => self.likelihood.flow_hmm_flat_deletion_penalty = num(long, v)?,
            "mutect3-dataset" => self.m3.dataset = Some(v.to_string()),
            "mutect3-training-mode" => { let b = flag()?; self.m3.training_mode = b; self.active.mutect3_training_mode = b; }
            "mutect3-ref-downsample" => self.m3.ref_downsample = num(long, v)?,
            "mutect3-alt-downsample" => self.m3.alt_downsample = num(long, v)?,
            "mutect3-non-artifact-ratio" => self.m3.non_artifact_ratio = num(long, v)?,
            "mutect3-dataset-mode" => self.m3.ultima = match v { "ILLUMINA" => false, "ULTIMA" => true, o => return Err(format!("bad value '{o}' for --mutect3-dataset-mode (ILLUMINA, ULTIMA)").into()) },
            "mutect3-training-truth" => self.m3.training_truth = Some(v.to_string()),
            "dragstr-params-path" => self.dragstr_params_path = Some(v.to_string()),
            "dont-use-dragstr-pair-hmm-scores" => self.dont_use_dragstr_pair_hmm_scores = flag()?,
            "dragstr-het-hom-ratio" => { let _: i32 = num(long, v)?; }
            "pcr-indel-model" => {
                use m2_likelihood::engine::PcrErrorModel as M;
                self.likelihood.pcr_error_model = match v { "NONE" => M::None, "HOSTILE" => M::Hostile, "AGGRESSIVE" => M::Aggressive, "CONSERVATIVE" => M::Conservative,
                    o => return Err(format!("bad value '{o}' for --pcr-indel-model (NONE, HOSTILE, AGGRESSIVE, CONSERVATIVE)").into()) };
            }
            "base-quality-score-threshold" => self.likelihood.base_quality_score_threshold = num(long, v)?,
            "disable-cap-base-qualities-to-map-quality" => self.likelihood.disable_cap_read_qualities_to_map_q = flag()?,
            "disable-symmetric-hmm-normalizing" => self.likelihood.symmetrically_normalize_alleles_to_reference = !flag()?,
            "expected-mismatch-rate-for-read-disqualification" => self.likelihood.expected_error_rate_per_base = num(long, v)?,
            "smith-waterman-read-to-haplotype-match-value" => self.likelihood.read_to_haplotype_sw_parameters.match_value = num(long, v)?,
            "smith-waterman-read-to-haplotype-mismatch-penalty" => self.likelihood.read_to_haplotype_sw_parameters.mismatch_penalty = num(long, v)?,
            "smith-waterman-read-to-haplotype-gap-open-penalty" => self.likelihood.read_to_haplotype_sw_parameters.gap_open_penalty = num(long, v)?,
            "smith-waterman-read-to-haplotype-gap-extend-penalty" => self.likelihood.read_to_haplotype_sw_parameters.gap_extend_penalty = num(long, v)?,
            // ---- [graph] begin ----
            "linked-de-bruijn-graph" => self.assembly.linked_de_bruijn_graph = flag()?,
            "disable-artificial-haplotype-recovery" => self.assembly.disable_artificial_haplotype_recovery = flag()?,
            "enable-legacy-graph-cycle-detection" => self.assembly.enable_legacy_graph_cycle_detection = flag()?,
            "num-matching-bases-in-dangling-end-to-recover" => self.assembly.min_matching_bases_to_dangling_end_recovery = num(long, v)?,
            "pileup-detection" => self.assembly.pileup.use_pileup_detection = flag()?,
            "pileup-detection-enable-indel-pileup-calling" => self.assembly.pileup.detect_indels = flag()?,
            "pileup-detection-snp-alt-threshold" => self.assembly.pileup.snp_threshold = unit(long, v)?,
            "pileup-detection-indel-alt-threshold" => self.assembly.pileup.indel_threshold = unit(long, v)?,
            "pileup-detection-absolute-alt-depth" => self.assembly.pileup.pileup_absolute_depth = unit(long, v)?,
            "pileup-detection-snp-adjacent-to-assembled-indel-range" => { let n: i32 = num(long, v)?; if n < 0 { return Err(format!("--{long} must be >= 0").into()); } self.assembly.pileup.snp_adjacent_to_assembly_indel = n; }
            "pileup-detection-snp-basequality-filter" => self.assembly.pileup.quality_for_snps_in_pileup_detection = num(long, v)?,
            "pileup-detection-bad-read-tolerance" => self.assembly.pileup.bad_read_threshold = unit(long, v)?,
            "pileup-detection-proper-pair-read-badness" => self.assembly.pileup.bad_read_proper_pair = flag()?,
            "pileup-detection-edit-distance-read-badness-threshold" => self.assembly.pileup.bad_read_edit_distance = unit(long, v)?,
            "pileup-detection-chimeric-read-badness" => self.assembly.pileup.bad_read_secondary_or_supplementary = flag()?,
            "pileup-detection-template-mean-badness-threshold" => { let x: f64 = num(long, v)?; if x < 0.0 { return Err(format!("--{long} must be >= 0").into()); } self.assembly.pileup.template_length_mean = x; }
            "pileup-detection-template-std-badness-threshold" => { let x: f64 = num(long, v)?; if x < 0.0 { return Err(format!("--{long} must be >= 0").into()); } self.assembly.pileup.template_length_std = x; }
            "pileup-detection-active-region-phred-threshold" => self.assembly.pileup.active_region_phred_threshold = java_double(long, v)?,
            "num-artificial-haplotypes-to-add-per-allele" => { let n: usize = num(long, v)?; if n == 0 { return Err(format!("--{long} must be > 0").into()); } self.assembly.pileup.num_haplotypes_to_iterate = n; }
            "artifical-haplotype-filtering-kmer-size" => { let n: usize = num(long, v)?; if n == 0 { return Err(format!("--{long} must be > 0").into()); } self.assembly.pileup.filtering_kmer_size = n; }
            "padding-around-indels" => self.assembly.indel_padding_for_genotyping = num(long, v)?,
            "padding-around-snps" => self.assembly.snp_padding_for_genotyping = num(long, v)?,
            "padding-around-strs" => self.assembly.str_padding_for_genotyping = num(long, v)?,
            "soft-clip-low-quality-ends" => self.assembly.soft_clip_low_quality_ends = flag()?,
            "override-fragment-softclip-check" => self.assembly.override_soft_clip_fragment_check = flag()?,
            "native-pair-hmm-use-double-precision" => self.likelihood.native_double_precision = flag()?,
            "enable-dynamic-read-disqualification-for-genotyping" => self.likelihood.dynamic_read_disqualification = flag()?,
            "dynamic-read-disqualification-threshold" => self.likelihood.read_disqualification_threshold_constant = num(long, v)?,
            "graph-output" => self.side.graph_output = Some(v.to_string()),
            "debug-graph-transformations" => self.assembly.debug_graph_transformations = flag()?,
            "debug-assembly-variants-out" => self.side.debug_assembly_variants_out = Some(v.to_string()),
            "pair-hmm-results-file" => self.side.pair_hmm_results_file = Some(v.to_string()),
            "error-correct-reads" => self.assembly.error_correct_reads = flag()?,
            "kmer-length-for-read-error-correction" => self.graph_kmer_length_for_read_error_correction = num(long, v)?,
            "min-observations-for-kmer-to-be-solid" => { let _: i64 = num(long, v)?; }
            "error-correction-log-odds" => self.assembly.pileup_error_correction_log_odds = Some(java_double(long, v)?),
            "enable-legacy-assembly-region-trimming" => self.assembly.enable_legacy_assembly_region_trimming = flag()?,
            "max-extension-into-assembly-region-padding-legacy" => self.assembly.max_extension_into_region_padding = num(long, v)?,
            // ---- [graph] end ----
            "threads" => self.threads = num::<usize>(long, v)?.max(1),
            "timing-json" => self.timing_json = Some(v.to_string()),
            "quiet" => self.quiet = flag()?,
            "help" => { print!("{}", usage()); std::process::exit(0) }
            o => return Err(format!("internal error: argument --{o} has no handler").into()),
        }
        Ok(())
    }

    /// Resolves the annotation arguments like `GATKAnnotationPluginDescriptor`. The default set (and the default set
    /// plus OriginalAlignment, which `--mitochondria-mode` runs) stays on the default annotation path.
    fn finish_annotations(&mut self) -> Res<()> {
        use m2_genotype::ann_config::{Ann, AnnotationConfig};
        let cfg = AnnotationConfig::resolve(&self.annotation_args).map_err(|e| format!("A USER ERROR has occurred: {e}"))?;
        self.warnings.extend(cfg.warnings.iter().cloned());
        self.original_alignment_annotation = cfg.has(Ann::OriginalAlignment);
        self.genotyping.annotations = if cfg.is_tool_default() || cfg.is_tool_default_plus_original_alignment() { None } else { Some(std::sync::Arc::new(cfg)) };
        Ok(())
    }

    /// Validates the read-filter arguments like `GATKReadFilterPluginDescriptor` and decides between the default
    /// filter path (possibly with some default filters masked out) and a filter chain.
    fn finish_read_filters(&mut self) -> Res<()> {
        use m2_active::read_filters::{ReadFilterChain, TOOL_DEFAULT_FILTERS};
        let rf = &mut self.read_filters;
        rf.min_mapping_quality = self.active.min_mapping_quality;
        rf.max_mapping_quality = if self.set.contains("maximum-mapping-quality") { Some(self.active.max_mapping_quality) } else { None };
        rf.min_read_length = self.active.min_read_length as i32;
        rf.max_read_length = self.active.max_read_length.min(i32::MAX as usize) as i32;
        // (the intervals of --keep-intervals need the sequence dictionary: main::prepare parses them and resolves again)
        if !self.keep_intervals.is_empty() { rf.keep_intervals = vec![m2_core::Loc::new(0, 1, 1)]; }
        let chain = ReadFilterChain::resolve(rf).map_err(|e| format!("A USER ERROR has occurred: {e}"))?;
        rf.keep_intervals.clear();
        self.warnings.extend(chain.warnings.iter().cloned());
        self.read_filter_chain = !rf.is_default_set() && (rf.disable_tool_default || !rf.inverted.is_empty() || rf.enabled.iter().any(|e| !TOOL_DEFAULT_FILTERS.contains(&e.as_str())));
        self.active.disabled_read_filters = 0;
        if !self.read_filter_chain {
            for d in &rf.disabled { if let Some(i) = TOOL_DEFAULT_FILTERS.iter().position(|n| n == d) { self.active.disabled_read_filters |= 1 << i; } }
        }
        Ok(())
    }

    /// `Mutect2.customCommandLineValidation` -> `ModeArgumentUtils.setArgValues(parser, MTAC.getMitochondriaModeNameValuePairs(), ..)`:
    /// each value is applied only if its argument was not given on the command line.
    /// [engine-b] `ModeArgumentUtils.setArgValues(parser, MTAC.flowMode.getNameValuePairs(), "flow-mode")`: the values
    /// of `M2ArgumentCollection.FlowMode` for the arguments that were not given on the command line
    fn apply_flow_mode(&mut self) -> Res<()> {
        const STANDARD: &[(&str, &str)] = &[("min-base-quality-score", "0"), ("flow-filter-alleles", "true"), ("flow-filter-alleles-sor-threshold", "3"),
            ("flow-assembly-collapse-hmer-size", "-1"), ("override-fragment-softclip-check", "true"), ("flow-likelihood-parallel-threads", "2"),
            ("flow-likelihood-optimized-comp", "true"), ("likelihood-calculation-engine", "FlowBased")];
        const ADVANCED: &[(&str, &str)] = &[("pruning-lod-threshold", "3.0"), ("enable-dynamic-read-disqualification-for-genotyping", "true"),
            ("dynamic-read-disqualification-threshold", "10"), ("minimum-mapping-quality", "1")];
        let pairs: Vec<(&str, &str)> = match self.flow_mode { 1 => STANDARD.to_vec(), 2 => ADVANCED.iter().chain(STANDARD).copied().collect(), _ => return Ok(()) };
        for (name, value) in pairs {
            if !self.set.contains(name) { self.apply(name, value)?; }
        }
        Ok(())
    }

    fn apply_mitochondria_mode(&mut self) -> Res<()> {
        // DEFAULT_AF_FOR_MITO_CALLING, DEFAULT_MITO_EMISSION_LOD, DEFAULT_MITO_INITIAL_LOG_10_ODDS, recover all dangling
        // branches, DEFAULT_MITO_PRUNING_LOG_ODDS_THRESHOLD = MathUtils.log10ToLog(-4) (a natural-log value, like the argument)
        if !self.set.contains("af-of-alleles-not-in-resource") { self.genotyping.af_of_alleles_not_in_germline_resource = 4e-3; }
        if !self.set.contains("tumor-lod-to-emit") { self.genotyping.emission_log10_odds = 0.0; }
        if !self.set.contains("initial-tumor-lod") { self.active.initial_tumor_log10_odds = 0.0; }
        if !self.set.contains("recover-all-dangling-branches") { self.assembly.recover_all_dangling_branches = true; }
        if !self.set.contains("pruning-lod-threshold") { self.assembly.pruning_log_odds_threshold = m2_math::mathutils::log10_to_log(-4.0); }
        if !self.set.contains("annotation") { self.annotation_args.enabled.push("OriginalAlignment".to_string()); }
        Ok(())
    }
}

/// Parses `argv` (without the program name).
/// Barclay's `--arguments_file`: the whitespace-separated tokens of the file (lines starting with `#` are
/// comments) are parsed after the command line; such files do not nest.
pub(crate) fn expand_arguments_files(argv: Vec<String>) -> Res<Vec<String>> {
    let mut out = Vec::with_capacity(argv.len());
    let mut files = Vec::new();
    let mut it = argv.into_iter();
    while let Some(tok) = it.next() {
        if tok == "--arguments_file" { files.push(it.next().ok_or("missing value for --arguments_file")?); }
        else if let Some(f) = tok.strip_prefix("--arguments_file=") { files.push(f.to_string()); }
        else { out.push(tok); }
    }
    for f in files {
        let text = std::fs::read_to_string(&f).map_err(|e| format!("A USER ERROR has occurred: I/O error loading arguments file: '{f}' ({e})"))?;
        for line in text.lines().filter(|l| !l.starts_with('#')) { out.extend(line.split_whitespace().map(str::to_string)); }
    }
    Ok(out)
}

pub fn parse_from<I: IntoIterator<Item = String>>(argv: I) -> Res<Args> {
    let mut args = Args::defaults();
    let mut it = expand_arguments_files(argv.into_iter().collect())?.into_iter().peekable();
    while let Some(tok) = it.next() {
        let (name, inline) = match tok.split_once('=') { Some((n, v)) if n.starts_with('-') => (n.to_string(), Some(v.to_string())), _ => (tok.clone(), None) };
        let bare = name.trim_start_matches('-');
        if let Some(def) = find(&name) {
            let value = match def.kind {
                Val => match inline { Some(v) => v, None => it.next().ok_or_else(|| format!("missing value for {name}"))? },
                Flag => match inline {
                    Some(v) => v,
                    None => match it.peek().and_then(|n| parse_bool(n)) { Some(b) => { it.next(); b.to_string() } None => "true".to_string() },
                },
            };
            // Barclay: of the arguments with a value, only collections may be given more than once
            if def.kind == Val && args.set.contains(def.long) && !def.doc.contains("(repeatable") {
                return Err(format!("A USER ERROR has occurred: Illegal argument value: Argument '{}' cannot be specified more than once.", def.long).into());
            }
            args.apply(def.long, &value)?;
            continue;
        }
        let no_effect = NO_EFFECT.iter().find(|x| name.strip_prefix("--").or_else(|| name.strip_prefix('-')) == Some(x.0)).or_else(|| NO_EFFECT_ALIASES.iter().find(|x| x.0.trim_start_matches('-') == bare).and_then(|al| NO_EFFECT.iter().find(|x| x.0 == al.1)));
        if let Some(&(_, takes_value)) = no_effect {
            if inline.is_none() { if takes_value { it.next(); } else if it.peek().and_then(|n| parse_bool(n)).is_some() { it.next(); } }
            continue;
        }
        if GATK_UNSUPPORTED.iter().any(|x| *x == name || (name.starts_with("--") && *x == bare)) {
            return Err(format!("the GATK Mutect2 argument {name} is not supported by mutect2-rs (run with --help for the supported arguments)").into());
        }
        return Err(format!("unknown argument {name} (run with --help for the supported arguments)").into());
    }
    if args.mitochondria { args.apply_mitochondria_mode()?; }
    args.apply_flow_mode()?;
    if args.reference.is_empty() || args.bams.is_empty() || args.output.is_empty() { return Err("-R, -I and -O are required (run with --help)".into()); }
    // a list argument given on the command line replaces the default list
    if !args.gvcf_lod_bands.is_empty() { args.ext.lod_bands = std::mem::take(&mut args.gvcf_lod_bands); }
    if let Some(p) = &args.f1r2_tar_gz {
        // Mutect2.onTraversalStart
        if !p.ends_with(".tar.gz") { return Err(format!("--f1r2-tar-gz file must end in .tar.gz: {p}").into()); }
        args.active.f1r2 = Some(args.f1r2.clone());
    }
    // [graph] ReadThreadingAssembler.setArtificialHaplotypeRecoveryMode: GATK rejects the flag exactly when it could matter
    if args.assembly.disable_artificial_haplotype_recovery && args.assembly.linked_de_bruijn_graph {
        return Err("A USER ERROR has occurred: Argument '--experimental-dangling-branch-recover' requires '--linked-de-bruijn-graph' to be set".into());
    }
    args.assembly.disable_artificial_haplotype_recovery = false;
    // [graph] new NearbyKmerErrorCorrector(kmerLength, ...): kmerLength must be > 0
    if args.assembly.error_correct_reads && args.assembly.pileup_error_correction_log_odds.is_none_or(|t| t == f64::NEG_INFINITY) && args.graph_kmer_length_for_read_error_correction <= 0 {
        return Err(format!("kmerLength must be > 0 but got {}", args.graph_kmer_length_for_read_error_correction).into());
    }
    args.assembly.graph_output = args.side.graph_output.is_some();
    args.assembly.debug_assembly_variants_out = args.side.debug_assembly_variants_out.is_some();
    args.likelihood.collect_pair_hmm_results = args.side.pair_hmm_results_file.is_some();
    if args.assembly.debug_graph_transformations { args.warnings.push("--debug-graph-transformations: the .dot files of the individual graph transformations are not written".into()); }
    // [engine-b] the bad-read heuristics read the NM and SA tags through `m2_core::read_tags`
    args.assembly.pileup.read_tags = Some(crate::m3_cmd::pileup_tags);
    // [graph] ReadThreadingAssembler sorts the kmer sizes
    args.assembly.kmer_sizes.sort();
    if args.assembly.kmer_sizes.is_empty() { return Err("--kmer-size needs at least one value".into()); }
    // --kmer-size 0 is accepted as in GATK: the reference always has a repeated empty kmer, so that size is skipped
    // (and fails with GATK's "kmerSize must be > 0" once a graph is built with --allow-non-unique-kmers-in-ref)
    if args.interval_padding < 0 || args.interval_exclusion_padding < 0 { return Err("interval padding must be >= 0".into()); }
    if args.active.max_reads_per_alignment_start < 0 { return Err("--max-reads-per-alignment-start must be >= 0".into()); }
    args.likelihood.pair_hmm = args.pair_hmm;
    // [engine-b] AssemblyBasedCallerUtils.createLikelihoodCalculationEngine: dontUseDragstrPairHMMScores ? null : DragstrParamUtils.parse(path)
    if let (Some(path), false) = (&args.dragstr_params_path, args.dont_use_dragstr_pair_hmm_scores) {
        args.likelihood.dragstr_params = Some(std::sync::Arc::new(m2_likelihood::dragstr::DragstrParams::from_file(path).map_err(|e| format!("A USER ERROR has occurred: {e}"))?));
    }
    args.finish_read_filters()?;
    args.finish_annotations()?;
    Ok(args)
}

/// The command line of the process; a leading `Mutect2` (as in `gatk Mutect2 ...`) is optional.
pub fn parse_args() -> Res<Args> {
    let skip = if crate::argv::args().nth(1).as_deref() == Some("Mutect2") { 2 } else { 1 };
    parse_from(crate::argv::args().skip(skip))
}

#[cfg(test)]
mod tests {
    use super::*;
    fn p(s: &str) -> Res<Args> { parse_from(s.split_whitespace().map(String::from)) }
    const BASE: &str = "-R r.fa -I t.bam -O o.vcf";

    #[test]
    fn defaults_are_the_mutect2_defaults() {
        let a = p(BASE).unwrap();
        assert_eq!(a.genotyping.emission_log10_odds, 3.0);
        assert_eq!(a.active.initial_tumor_log10_odds, 2.0);
        assert_eq!(a.assembly.kmer_sizes, vec![10, 25]);
        assert!(!a.assembly.recover_all_dangling_branches && !a.assembly.disable_adaptive_pruning);
        assert_eq!(a.active.disabled_read_filters, 0);
    }

    #[test]
    fn names_short_names_and_values() {
        let a = p(&format!("{BASE} -emit-lod 1.5 --normal-lod=1 -mnp-dist 3 --kmer-size 15 --kmer-size 20 -normal N --genotype-germline-sites false \
            --independent-mates -DF NotDuplicateReadFilter -XL 20:1-5 -ip 7 --verbosity ERROR --alleles a.vcf -genotype-filtered-alleles true")).unwrap();
        assert_eq!(a.genotyping.emission_log10_odds, 1.5);
        assert_eq!(a.genotyping.normal_log10_odds, 1.0);
        assert_eq!((a.genotyping.max_mnp_distance, a.assembly.max_mnp_distance), (3, 3));
        assert_eq!(a.assembly.kmer_sizes, vec![15, 20]);
        assert_eq!(a.normals, vec!["N".to_string()]);
        assert!(!a.genotyping.genotype_germline_sites && a.genotyping.independent_mates && a.force_call_filtered);
        assert_eq!(a.active.disabled_read_filters, 1 << 5);
        assert_eq!((a.exclude_intervals.len(), a.interval_padding), (1, 7));
        assert_eq!(a.alleles.as_deref(), Some("a.vcf"));
    }

    #[test]
    fn mitochondria_mode_overrides_only_unset_arguments() {
        let a = p(&format!("{BASE} --mitochondria-mode")).unwrap();
        assert_eq!(a.genotyping.af_of_alleles_not_in_germline_resource, 4e-3);
        assert_eq!((a.genotyping.emission_log10_odds, a.active.initial_tumor_log10_odds), (0.0, 0.0));
        assert!(a.assembly.recover_all_dangling_branches && a.original_alignment_annotation);
        assert_eq!(a.assembly.pruning_log_odds_threshold, -4.0 * std::f64::consts::LN_10);
        let a = p(&format!("{BASE} --mitochondria-mode --tumor-lod-to-emit 2 --pruning-lod-threshold 1.0")).unwrap();
        assert_eq!((a.genotyping.emission_log10_odds, a.active.initial_tumor_log10_odds), (2.0, 0.0));
        assert_eq!(a.assembly.pruning_log_odds_threshold, 1.0);
    }

    #[test]
    fn unsupported_and_unknown_arguments_are_errors() {
        for bad in ["--emit-ref-confidence FOO", "--f1r2-tar-gz x.tgz", "-RF NoSuchReadFilter", "-RF ReadNameReadFilter", "--read-name x", "-XRF MappedReadFilter", "--flow-mode FAST", "--minimum-allele-fraction 1", "--mutect3-dataset-mode x", "--likelihood-calculation-engine Foo", "--no-such-flag",
                    "-A Coverage2", "-G NoSuchGroup", "-A CountNs -A CountNs", "-AX NoSuch", "-A CountNs -AX CountNs", "--founder-id x", "--assembly-complexity-reference-mode", "-DF PairedReadFilter -RF PairedReadFilter", "--pcr-indel-model FOO", "--min-base-quality-score -1"] {
            let e = p(&format!("{BASE} {bad}"));
            assert!(e.is_err(), "{bad} must be rejected");
        }
        // every argument of GATK's Mutect2 is ported or accepted without effect
        assert!(GATK_UNSUPPORTED.is_empty());
        let a = p(&format!("{BASE} --flow-mode STANDARD --mutect3-dataset x --mutect3-training-mode --pileup-detection --pileup-detection-bad-read-tolerance 0.2 --pileup-detection-active-region-phred-threshold 3")).unwrap();
        assert!(a.flow_mode == 1 && a.genotyping.filter_alleles && a.assembly.min_base_quality_score == 0);
        assert!(a.m3.dataset.as_deref() == Some("x") && a.m3.training_mode && a.active.mutect3_training_mode && (a.m3.ref_downsample, a.m3.alt_downsample, a.m3.non_artifact_ratio) == (10, 20, 1));
        assert!(a.assembly.pileup.bad_read_threshold == 0.2 && a.assembly.pileup.active_region_phred_threshold == 3.0 && a.assembly.pileup.read_tags.is_some());
        assert!(p(&format!("{BASE} --no-such-flag")).err().unwrap().to_string().contains("unknown argument"));
        let a = p("-R r.fa.gz -I t.cram -O o.g.vcf -ERC GVCF -LODB -1 -LODB 0.5 -bamout b.bam -OBI false --bam-writer-type NO_HAPLOTYPES --f1r2-tar-gz f.tar.gz --f1r2-min-bq 10").unwrap();
        assert!(a.ext.enabled() && a.ext.erc == m2_refconf::ReferenceConfidenceMode::Gvcf && a.ext.lod_bands == vec![-1.0, 0.5] && !a.ext.create_bam_index);
        assert_eq!(a.active.f1r2.as_ref().map(|f| f.min_base_quality), Some(10));
    }

    #[test]
    fn every_argument_has_a_handler_and_a_unique_name() {
        let mut seen = HashSet::new();
        for d in SECTIONS.iter().flat_map(|s| s.1.iter()) {
            assert!(seen.insert(d.long.to_string()), "duplicate {}", d.long);
            for al in d.aliases { assert!(seen.insert(al.to_string()), "duplicate {al}"); }
            assert!(!GATK_UNSUPPORTED.contains(&d.long), "{} is both supported and unsupported", d.long);
            if d.long == "help" || d.long == "version" { continue; }
            let v = match d.kind { Flag => "true", Val => match d.long {
                "pair-hmm-implementation" => "LOGLESS_CACHING", "pcr-indel-model" => "NONE", "annotation" => "OriginalAlignment", "interval-set-rule" => "UNION", "interval-merging-rule" => "ALL", "annotations-to-exclude" => "Coverage", "pedigree" => "/dev/null",
                "annotation-group" => "StandardMutectAnnotation", "disable-read-filter" => "NotDuplicateReadFilter",
                "emit-ref-confidence" => "GVCF", "read-filter" | "inverted-read-filter" => "PairedReadFilter", "read-filter-tag-op" => "LESS", "keep-reverse-strand-only" => "true", "bam-writer-type" => "NO_HAPLOTYPES", "create-output-bam-index" => "true", "minimum-allele-fraction" => "0.1", "flow-mode" => "STANDARD", "likelihood-calculation-engine" => "FlowBased", "mutect3-dataset-mode" => "ULTIMA", "flow-matrix-mods" => "1,2", _ => "1" } };
            let mut a = Args::defaults();
            a.apply(d.long, v).unwrap_or_else(|e| panic!("--{}: {e}", d.long));
        }
        assert!(usage().contains("--tumor-lod-to-emit"));
        let a = p(&format!("{BASE} -A CountNs -G StandardAnnotation -AX Coverage")).unwrap();
        let cfg = a.genotyping.annotations.as_ref().unwrap();
        assert!(cfg.has(m2_genotype::ann_config::Ann::CountNs) && cfg.has(m2_genotype::ann_config::Ann::FisherStrand) && !cfg.has(m2_genotype::ann_config::Ann::Coverage));
        assert!(p(&format!("{BASE} -A Coverage -G StandardMutectAnnotation")).unwrap().genotyping.annotations.is_none());
        let a = p(&format!("{BASE} -RF PairedReadFilter -DF NotDuplicateReadFilter")).unwrap();
        assert!(a.read_filter_chain && a.active.disabled_read_filters == 0);
    }
}
