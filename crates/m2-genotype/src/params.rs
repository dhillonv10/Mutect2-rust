//! Arguments and per-run context of the genotyping stage (`M2ArgumentCollection` and friends).

use m2_active::MergedHeader;
use m2_core::types::SeqDict;
use std::sync::Arc;

/// `M2ArgumentCollection.DEFAULT_AF_FOR_TUMOR_ONLY_CALLING`
pub const DEFAULT_AF_FOR_TUMOR_ONLY_CALLING: f64 = 5e-8;
/// `M2ArgumentCollection.DEFAULT_AF_FOR_TUMOR_NORMAL_CALLING`
pub const DEFAULT_AF_FOR_TUMOR_NORMAL_CALLING: f64 = 1e-6;

/// The `M2ArgumentCollection` / `AssemblyBasedCallerArgumentCollection` / `LikelihoodEngineArgumentCollection`
/// values read by `SomaticGenotypingEngine`. `Default` = Mutect2 defaults.
#[derive(Clone, Debug)]
pub struct GenotypingParams {
    /// `--tumor-lod-to-emit` (log10), default 3.0 (`DEFAULT_EMISSION_LOG_10_ODDS`)
    pub emission_log10_odds: f64,
    /// `--normal-lod` (log10), default 2.2 (`DEFAULT_NORMAL_LOG_10_ODDS`)
    pub normal_log10_odds: f64,
    /// `--af-of-alleles-not-in-resource`; negative (default -1) = 5e-8 tumor-only / 1e-6 with a matched normal
    pub af_of_alleles_not_in_germline_resource: f64,
    /// `--max-mnp-distance`, Mutect2 default 1
    pub max_mnp_distance: i32,
    /// `--informative-read-overlap-margin`, default 2
    pub informative_read_overlap_margin: i64,
    /// `--phred-scaled-global-read-mismapping-rate`, default 45
    pub phred_scaled_global_read_mismapping_rate: i32,
    /// `--genotype-germline-sites`, default false
    pub genotype_germline_sites: bool,
    /// `--minimum-allele-fraction`, default 0
    pub min_af: f64,
    /// `--emit-ref-confidence` is GVCF or BP_RESOLUTION (`emitRefConf` of `callMutations`), default false:
    /// every merged site gets the `<NON_REF>` allele and the emission LOD is `DEFAULT_GVCF_LOG_10_ODDS` (-inf)
    pub emit_ref_conf: bool,
    /// `--independent-mates`, default false: reads are not grouped into fragments by name
    pub independent_mates: bool,
    /// `--annotation OriginalAlignment` (INFO `OCM`), default false; `--mitochondria-mode` turns it on
    pub original_alignment_annotation: bool,
    /// a non-default annotation set (`--annotation`, `--annotation-group`, `--annotations-to-exclude`, ...);
    /// `None` (default) = the standard Mutect2 annotations on the fast path
    pub annotations: Option<Arc<crate::ann_config::AnnotationConfig>>,
    /// `--flow-filter-alleles` (false): `AlleleFilteringMutect` before genotyping
    pub filter_alleles: bool,
    /// `--flow-filter-alleles-qual-threshold` (30) / `--flow-filter-alleles-sor-threshold` (3): Java floats
    pub prefilter_qual_threshold: f32,
    pub prefilter_sor_threshold: f32,
    /// `--flow-filter-lone-alleles` (false)
    pub filter_lone_alleles: bool,
}

impl Default for GenotypingParams {
    fn default() -> Self {
        GenotypingParams {
            emission_log10_odds: 3.0,
            normal_log10_odds: 2.2,
            af_of_alleles_not_in_germline_resource: -1.0,
            max_mnp_distance: 1,
            informative_read_overlap_margin: 2,
            phred_scaled_global_read_mismapping_rate: 45,
            genotype_germline_sites: false,
            min_af: 0.0,
            emit_ref_conf: false,
            independent_mates: false,
            original_alignment_annotation: false,
            annotations: None,
            filter_alleles: false,
            prefilter_qual_threshold: 30.0,
            prefilter_sor_threshold: 3.0,
            filter_lone_alleles: false,
        }
    }
}

impl GenotypingParams {
    /// `M2ArgumentCollection.getEmissionLogOdds()` (natural log)
    pub fn get_emission_log_odds(&self) -> f64 {
        // [gvcf] emitReferenceConfidence != NONE -> log10ToLog(DEFAULT_GVCF_LOG_10_ODDS)
        if self.emit_ref_conf { return f64::NEG_INFINITY; }
        m2_math::mathutils::log10_to_log(self.emission_log10_odds)
    }
    /// `M2ArgumentCollection.getDefaultAlleleFrequency()`
    pub fn get_default_allele_frequency(&self, has_normal: bool) -> f64 {
        if self.af_of_alleles_not_in_germline_resource >= 0.0 {
            self.af_of_alleles_not_in_germline_resource
        } else if has_normal {
            DEFAULT_AF_FOR_TUMOR_NORMAL_CALLING
        } else {
            DEFAULT_AF_FOR_TUMOR_ONLY_CALLING
        }
    }
}

/// One record of the germline resource starting at the queried position (the parts of the htsjdk
/// `VariantContext` that `getGermlineAltAlleleFrequencies` reads).
#[derive(Clone, Debug, PartialEq)]
pub struct GermlineVariant {
    pub ref_allele: Vec<u8>,
    pub alt_alleles: Vec<Vec<u8>>,
    /// The AF INFO values as `Mutect2Engine.getAttributeAsDoubleList(vc, "AF", default)` sees them:
    /// one entry per comma separated value, `None` for `.`; an absent AF key is an empty vector.
    pub af: Vec<Option<f64>>,
}

/// `--germline-resource`: records that START at `pos` (1-based) on contig `tid`
/// (`featureContext.getValues(MTAC.germlineResource, loc)`), in file order.
pub trait GermlineResource: Send + Sync {
    fn variants_starting_at(&self, tid: i32, pos: i64) -> Vec<GermlineVariant>;
}

/// `--panel-of-normals`: is there a record starting at `pos`?
/// (`!featureContext.getValues(MTAC.pon, mergedVC.getStart()).isEmpty()`)
pub trait PanelOfNormals: Send + Sync {
    fn has_site(&self, tid: i32, pos: i64) -> bool;
}

/// Everything `call_mutations` needs besides the region itself. Immutable and shareable between threads.
#[derive(Clone)]
pub struct GenotypingContext {
    pub seq_dict: SeqDict,
    /// sample names in likelihood/sample-index order (= `MergedHeader::samples`, sorted; VCF column order)
    pub samples: Vec<String>,
    /// per sample index: is it one of the `-normal` samples?
    pub is_normal: Vec<bool>,
    pub params: GenotypingParams,
    pub germline_resource: Option<Arc<dyn GermlineResource>>,
    pub panel_of_normals: Option<Arc<dyn PanelOfNormals>>,
}

impl GenotypingContext {
    pub fn new(seq_dict: SeqDict, samples: Vec<String>, normal_samples: &[String], params: GenotypingParams) -> Self {
        let is_normal = samples.iter().map(|s| normal_samples.iter().any(|n| n == s)).collect();
        GenotypingContext { seq_dict, samples, is_normal, params, germline_resource: None, panel_of_normals: None }
    }
    /// Convenience constructor from the merged BAM header of `m2-active`.
    pub fn from_header(header: &MergedHeader, normal_samples: &[String], params: GenotypingParams) -> Self {
        Self::new(header.seq_dict.clone(), header.samples.clone(), normal_samples, params)
    }
    pub fn with_germline_resource(mut self, r: Arc<dyn GermlineResource>) -> Self { self.germline_resource = Some(r); self }
    pub fn with_panel_of_normals(mut self, r: Arc<dyn PanelOfNormals>) -> Self { self.panel_of_normals = Some(r); self }
    /// `SomaticGenotypingEngine.hasNormal`
    pub fn has_normal(&self) -> bool { self.is_normal.iter().any(|&b| b) }
    pub fn default_allele_frequency(&self) -> f64 { self.params.get_default_allele_frequency(self.has_normal()) }
}
