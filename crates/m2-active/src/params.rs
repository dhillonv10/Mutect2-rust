//! Tunable arguments with Mutect2's defaults (GATK 4.6.1.0).

/// Arguments that influence the traversal. Defaults are those of `Mutect2` in GATK 4.6.1.0
/// (`AssemblyRegionArgumentCollection` - Mutect2 does not override any of its defaults - and `M2ArgumentCollection`).
#[derive(Clone, Debug)]
pub struct Params {
    /// `--min-assembly-region-size` (50)
    pub min_assembly_region_size: usize,
    /// `--max-assembly-region-size` (300)
    pub max_assembly_region_size: usize,
    /// `--assembly-region-padding` (100)
    pub assembly_region_padding: i64,
    /// `--max-reads-per-alignment-start` (50); 0 disables downsampling by depth
    pub max_reads_per_alignment_start: i32,
    /// `--active-probability-threshold` (0.002)
    pub active_prob_threshold: f64,
    /// `--max-prob-propagation-distance` (50)
    pub max_prob_propagation_distance: usize,
    /// `--force-active` (false)
    pub force_active: bool,
    /// `--initial-tumor-lod` / `-init-lod` (2.0, log10)
    pub initial_tumor_log10_odds: f64,
    /// `--callable-depth` (10)
    pub callable_depth: usize,
    /// `--pcr-snv-qual` (40)
    pub pcr_snv_qual: i32,
    /// `--pcr-indel-qual` (40)
    pub pcr_indel_qual: i32,
    /// `--base-qual-correction-factor` (round(10*log10(3)) = 5)
    pub multiple_substitution_base_qual_correction: i32,
    /// `--max-suspicious-reads-per-alignment-start` (0 = disabled)
    pub max_suspicious_reads_per_alignment_start: i32,
    /// `--downsampling-stride` (1)
    pub downsampling_stride: i32,
    /// `--dont-use-soft-clipped-bases`-unrelated: `--ignore-itr-artifacts` (false => the
    /// PalindromeArtifactClipReadTransformer IS applied by default)
    pub dont_clip_itr_artifacts: bool,
    /// `--genotype-germline-sites` (false)
    /// [engine-b] `--mutect3-training-mode`: a site that passes the tumor log odds is active whatever the normal,
    /// the germline resource and the panel of normals say
    pub mutect3_training_mode: bool,
    pub genotype_germline_sites: bool,
    /// `--genotype-pon-sites` (false)
    pub genotype_pon_sites: bool,
    /// `--max-population-af` (0.01), only used with a germline resource in tumor-only mode
    pub max_population_allele_frequency: f64,
    /// `Mutect2Engine.READ_QUALITY_FILTER_THRESHOLD` (20): minimum MAPQ of the MappingQualityReadFilter
    pub min_mapping_quality: i32,
    /// `Mutect2Engine.MIN_READ_LENGTH` (30)
    pub min_read_length: usize,
    /// `--maximum-mapping-quality` of the MappingQualityReadFilter (none = `i32::MAX`)
    pub max_mapping_quality: i32,
    /// `--max-read-length` of the ReadLengthReadFilter (`Integer.MAX_VALUE`)
    pub max_read_length: usize,
    /// `--disable-read-filter`: bit `i` set = filter `filters::FILTER_NAMES[i]` is not applied (0 = all on)
    pub disabled_read_filters: u16,
    /// A non-default read filter set (`--read-filter`, `--inverted-read-filter`, ...); `None` = the Mutect2 defaults
    /// (minus `disabled_read_filters`) on the fast path. Verdict indices of a chain are `filters::CHAIN_BASE + position`.
    pub read_filter_chain: Option<std::sync::Arc<crate::read_filters::ReadFilterChain>>,
    /// `--interval-merging-rule OVERLAPPING_ONLY`: the intervals are already sorted and merged; abutting ones stay
    /// separate traversal intervals (default `false` = rule ALL)
    pub keep_abutting_intervals: bool,
    /// only `-L unmapped`: no locus is traversed
    pub traverse_nothing: bool,
    /// `--disable-sequence-dictionary-validation`
    pub skip_dictionary_validation: bool,
    /// `Mutect2Engine.MIN_PALINDROME_SIZE` (5)
    pub min_palindrome_size: usize,
    /// Seed of the global java.util.Random (`Utils.GATK_RANDOM_SEED` = 47382911)
    pub random_seed: i64,
    /// Threads the traversal may use. 1 = the single-threaded reference implementation (a line-by-line port of
    /// GATK's traversal); 0 (default) = one per available core; N > 1 = the parallel pipeline with about N busy
    /// threads. Both modes yield the same regions with the same reads (see NOTES.md).
    pub threads: usize,
    /// Whether inactive regions carry their reads (GATK attaches reads to every region, but Mutect2 never looks
    /// at the reads of an inactive region). Default false: `AssemblyRegion::reads` is empty for inactive regions.
    pub inactive_region_reads: bool,
    /// `--f1r2-tar-gz` given: collect F1R2 counts with these arguments (`--f1r2-median-mq`, `--f1r2-min-bq`,
    /// `--f1r2-max-depth`). None (default): no collection. The counts are written with `Traversal::write_f1r2`.
    pub f1r2: Option<crate::f1r2::F1r2Params>,
}

impl Default for Params {
    fn default() -> Self {
        Params {
            min_assembly_region_size: 50,
            max_assembly_region_size: 300,
            assembly_region_padding: 100,
            max_reads_per_alignment_start: 50,
            active_prob_threshold: 0.002,
            max_prob_propagation_distance: 50,
            force_active: false,
            initial_tumor_log10_odds: 2.0,
            callable_depth: 10,
            pcr_snv_qual: 40,
            pcr_indel_qual: 40,
            multiple_substitution_base_qual_correction: 5,
            max_suspicious_reads_per_alignment_start: 0,
            downsampling_stride: 1,
            dont_clip_itr_artifacts: false,
            mutect3_training_mode: false,
            genotype_germline_sites: false,
            genotype_pon_sites: false,
            max_population_allele_frequency: 0.01,
            min_mapping_quality: 20,
            min_read_length: 30,
            max_mapping_quality: i32::MAX,
            max_read_length: i32::MAX as usize,
            disabled_read_filters: 0,
            read_filter_chain: None,
            keep_abutting_intervals: false,
            traverse_nothing: false,
            skip_dictionary_validation: false,
            min_palindrome_size: 5,
            random_seed: crate::local_util::JavaRandom::GATK_RANDOM_SEED,
            threads: 0,
            inactive_region_reads: false,
            f1r2: None,
        }
    }
}

impl Params {
    /// `AssemblyRegionArgumentCollection.validate` + the checks done by MutectDownsampler's constructor.
    pub fn validate(&self) -> crate::Result<()> {
        let bad = |m: &str| Err(crate::Error::msg(m.to_string()));
        if self.min_assembly_region_size == 0 || self.max_assembly_region_size == 0 { return bad("min/max assembly region size must be > 0"); }
        if self.min_assembly_region_size > self.max_assembly_region_size { return bad("minAssemblyRegionSize must be <= maxAssemblyRegionSize"); }
        if self.assembly_region_padding < 0 { return bad("assemblyRegionPadding must be >= 0"); }
        if self.max_reads_per_alignment_start < 0 { return bad("maxReadsPerAlignmentStart must be >= 0"); }
        if self.downsampling_stride <= 0 { return bad("stride must be > 0"); }
        if self.f1r2.as_ref().is_some_and(|f| f.max_depth < 1) { return bad("--f1r2-max-depth must be at least 1"); }
        Ok(())
    }
}
