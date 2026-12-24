//! Assembly parameters (the Mutect2 defaults of GATK 4.6.1.0).

use m2_math::sw::{SWParameters, DANGLING_END_SW_PARAMETERS, HAPLOTYPE_TO_REFERENCE_SW_PARAMETERS};

/// The command line arguments that influence assembly and trimming on the default Mutect2 path.
///
/// Options that are hard-coded because only their default is ported (Java names):
/// `--disable-adaptive-pruning` (false), `--linked-de-bruijn-graph` (false), `--recover-all-dangling-branches`
/// (false; dangling branch recovery itself is always on in Mutect2, there is no option to disable it), `--num-pruning-samples` (1), `--min-pruning` (irrelevant with adaptive pruning; the assembler receives
/// `pruneFactor = 0`), `--error-correct-reads` / `--pileup-correction-log-odds` (off), `--dont-use-soft-clipped-bases`
/// (false), `--soft-clip-low-quality-ends` (false), `--override-fragment-softclip-check` (false),
/// `--enable-legacy-assembly-region-trimming` (false), `--pileup-detection` (false), `--alleles` (none),
/// `--flow-assembly-collapse-hmer-size` (0), `--debug-assembly`, `--graph-output`.
#[derive(Clone, Debug)]
pub struct AssemblyParams {
    /// `--kmer-size` (10, 25)
    pub kmer_sizes: Vec<usize>,
    /// `--dont-increase-kmer-sizes-for-cycles` (false)
    pub dont_increase_kmer_sizes_for_cycles: bool,
    /// `--allow-non-unique-kmers-in-ref` (false)
    pub allow_non_unique_kmers_in_ref: bool,
    /// `--max-num-haplotypes-in-population` (128)
    pub max_num_haplotypes_in_population: usize,
    /// `--min-dangling-branch-length` (4)
    pub min_dangling_branch_length: usize,
    /// `--num-matching-bases-in-dangling-end-to-recover` (-1)
    pub min_matching_bases_to_dangling_end_recovery: i32,
    /// `--adaptive-pruning-initial-error-rate` (0.001)
    pub initial_error_rate_for_pruning: f64,
    /// `--pruning-lod-threshold` (ln(10) * 1.0), natural log
    pub pruning_log_odds_threshold: f64,
    /// `--pruning-seeding-lod-threshold` (ln(10) * 4.0), natural log
    pub pruning_seeding_log_odds_threshold: f64,
    /// `--max-unpruned-variants` (100)
    pub max_unpruned_variants: i32,
    /// `--min-base-quality-score` (10): reads are tail-clipped below `min_base_quality_score - 1`
    pub min_base_quality_score: u8,
    /// `ReadThreadingAssembler.DEFAULT_MIN_BASE_QUALITY_TO_USE` (10)
    pub min_base_quality_to_use_in_assembly: u8,
    /// `--pcr-snv-qual` (40)
    pub pcr_snv_qual: i32,
    /// `--pcr-indel-qual` (40)
    pub pcr_indel_qual: i32,
    /// `--max-mnp-distance` (1)
    pub max_mnp_distance: i32,
    /// `--padding-around-snps` (20)
    pub snp_padding_for_genotyping: i64,
    /// `--padding-around-indels` (75)
    pub indel_padding_for_genotyping: i64,
    /// `--padding-around-strs` (75)
    pub str_padding_for_genotyping: i64,
    /// `--recover-all-dangling-branches` (false; `--mitochondria-mode` turns it on)
    pub recover_all_dangling_branches: bool,
    /// `--disable-adaptive-pruning` (false): prune chains by multiplicity (`LowWeightChainPruner`) instead
    pub disable_adaptive_pruning: bool,
    /// `--min-pruning` (2); only read with `disable_adaptive_pruning` (otherwise the assembler's `pruneFactor` is 0)
    pub min_prune_factor: i32,
    /// `--num-pruning-samples` (1)
    pub num_pruning_samples: usize,
    /// `--dont-use-soft-clipped-bases` (false)
    pub dont_use_soft_clipped_bases: bool,
    /// `--smith-waterman-dangling-end-*` (STANDARD_NGS)
    pub dangling_end_sw_parameters: SWParameters,
    /// `--smith-waterman-haplotype-to-reference-*` (NEW_SW_PARAMETERS)
    pub haplotype_to_reference_sw_parameters: SWParameters,
    /// `--soft-clip-low-quality-ends` (false)
    pub soft_clip_low_quality_ends: bool,
    /// `--override-fragment-softclip-check` (false)
    pub override_soft_clip_fragment_check: bool,
    /// `--enable-legacy-graph-cycle-detection` (false): prune chains after instead of before the cycle check
    pub enable_legacy_graph_cycle_detection: bool,
    /// `--error-correct-reads` (false): only changes the tail quality of `finalizeRegion` (see `error_correct`)
    pub error_correct_reads: bool,
    /// `--error-correction-log-odds` (not set = -infinity): `PileupReadErrorCorrector` before assembly
    pub pileup_error_correction_log_odds: Option<f64>,
    /// `--enable-legacy-assembly-region-trimming` (false)
    pub enable_legacy_assembly_region_trimming: bool,
    /// `--max-extension-into-assembly-region-padding-legacy` (25); only read by the legacy trimming
    pub max_extension_into_region_padding: i64,
    /// `--linked-de-bruijn-graph` (false)
    pub linked_de_bruijn_graph: bool,
    /// `--disable-artificial-haplotype-recovery` (false); only read with `linked_de_bruijn_graph`
    pub disable_artificial_haplotype_recovery: bool,
    /// `--pileup-detection` and its arguments
    pub pileup: crate::pileup::PileupDetectionArgs,
    /// `--flow-assembly-collapse-hmer-size` (0) and `--flow-assembly-collapse-partial-mode` (false)
    pub flow_assembly_collapse_hmer_size: i32,
    pub flow_assembly_collapse_partial_mode: bool,
    /// `--graph-output`: keep the .dot text of the region's graphs in the workspace
    pub graph_output: bool,
    /// `--debug-assembly-variants-out`: keep the variation events of each region in the workspace
    pub debug_assembly_variants_out: bool,
    /// `--debug-graph-transformations` (false): only changes which graphs `--graph-output` prints
    pub debug_graph_transformations: bool,
}

/// `AssemblyBasedCallerUtils.REFERENCE_PADDING_FOR_ASSEMBLY`
pub const REFERENCE_PADDING_FOR_ASSEMBLY: i64 = 500;
/// `AssemblyBasedCallerUtils.MINIMUM_READ_LENGTH_AFTER_TRIMMING`
pub const MINIMUM_READ_LENGTH_AFTER_TRIMMING: usize = 10;
/// `Mutect2Engine.HUGE_FRAGMENT_LENGTH`
pub const HUGE_FRAGMENT_LENGTH: i32 = 1_000_000;
/// `ReadThreadingAssembler.KMER_SIZE_ITERATION_INCREASE`
pub const KMER_SIZE_ITERATION_INCREASE: usize = 10;
/// `ReadThreadingAssembler.MAX_KMER_ITERATIONS_TO_ATTEMPT`
pub const MAX_KMER_ITERATIONS_TO_ATTEMPT: usize = 6;
/// `ReadThreadingAssembler.MIN_HAPLOTYPE_REFERENCE_LENGTH`
pub const MIN_HAPLOTYPE_REFERENCE_LENGTH: i64 = 30;

impl AssemblyParams {
    /// The `pruneFactor` `MutectReadThreadingAssemblerArgumentCollection.makeReadThreadingAssembler` hands to the
    /// assembler: `disableAdaptivePruning ? minPruneFactor : 0`
    pub fn prune_factor(&self) -> i32 { if self.disable_adaptive_pruning { self.min_prune_factor } else { 0 } }
}

impl Default for AssemblyParams {
    fn default() -> Self {
        AssemblyParams {
            kmer_sizes: vec![10, 25],
            dont_increase_kmer_sizes_for_cycles: false,
            allow_non_unique_kmers_in_ref: false,
            max_num_haplotypes_in_population: 128,
            min_dangling_branch_length: 4,
            min_matching_bases_to_dangling_end_recovery: -1,
            initial_error_rate_for_pruning: 0.001,
            pruning_log_odds_threshold: m2_math::mathutils::log10_to_log(1.0),
            pruning_seeding_log_odds_threshold: m2_math::mathutils::log10_to_log(4.0),
            max_unpruned_variants: 100,
            min_base_quality_score: 10,
            min_base_quality_to_use_in_assembly: 10,
            pcr_snv_qual: 40,
            pcr_indel_qual: 40,
            max_mnp_distance: 1,
            snp_padding_for_genotyping: 20,
            indel_padding_for_genotyping: 75,
            str_padding_for_genotyping: 75,
            recover_all_dangling_branches: false,
            disable_adaptive_pruning: false,
            min_prune_factor: 2,
            num_pruning_samples: 1,
            dont_use_soft_clipped_bases: false,
            dangling_end_sw_parameters: DANGLING_END_SW_PARAMETERS,
            haplotype_to_reference_sw_parameters: HAPLOTYPE_TO_REFERENCE_SW_PARAMETERS,
            soft_clip_low_quality_ends: false,
            override_soft_clip_fragment_check: false,
            enable_legacy_graph_cycle_detection: false,
            error_correct_reads: false,
            pileup_error_correction_log_odds: None,
            enable_legacy_assembly_region_trimming: false,
            max_extension_into_region_padding: 25,
            linked_de_bruijn_graph: false,
            disable_artificial_haplotype_recovery: false,
            pileup: crate::pileup::PileupDetectionArgs::default(),
            flow_assembly_collapse_hmer_size: 0,
            flow_assembly_collapse_partial_mode: false,
            graph_output: false,
            debug_assembly_variants_out: false,
            debug_graph_transformations: false,
        }
    }
}
