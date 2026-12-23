//! Reference-confidence (`-ERC GVCF` / `-ERC BP_RESOLUTION`) support for the Mutect2 port (GATK 4.6.1.0):
//!
//! * [`model`]: `SomaticReferenceConfidenceModel` (+ the parts of `ReferenceConfidenceModel` it uses),
//!   `Mutect2Engine.referenceModelForNoVariation`, `ReferenceConfidenceModel.calculateRefConfidence` and the
//!   non-variant flank logic of `Mutect2Engine.callRegion`;
//! * [`gvcf`]: `SomaticGVCFWriter` / `SomaticGVCFBlockCombiner` / `GVCFBlockCombiner` / `TLODBlock` / `GVCFBlock`
//!   and the VCF text of reference-confidence records.
//!
//! See `NOTES.md`.

pub mod gvcf;
pub mod model;

pub use gvcf::{erc_header_lines, format_ref_site, GvcfBlockCombiner, OutputRecord, DEFAULT_GVCF_LOD_BANDS};
pub use model::{
    calculate_ref_confidence, finalize_region_for_ref_model, reference_model_for_no_variation, region_with_calls, RefConfItem, RefSite,
    SomaticReferenceConfidenceModel,
};

/// `ReferenceConfidenceMode` (`--emit-ref-confidence` / `-ERC`)
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ReferenceConfidenceMode {
    None,
    BpResolution,
    Gvcf,
}

impl ReferenceConfidenceMode {
    /// Parses the GATK argument value (`NONE`, `BP_RESOLUTION`, `GVCF`).
    pub fn parse(s: &str) -> Option<Self> {
        match s {
            "NONE" => Some(Self::None),
            "BP_RESOLUTION" => Some(Self::BpResolution),
            "GVCF" => Some(Self::Gvcf),
            _ => None,
        }
    }
}
