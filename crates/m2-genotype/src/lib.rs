//! Last stage of the Mutect2 port: from read-haplotype likelihoods to annotated VCF records
//! (`SomaticGenotypingEngine.callMutations`, the default Mutect2 annotations, VCF and `.stats` writers).
//! See NOTES.md.

pub mod allele;
pub mod allele_filter;
pub mod ann_config;
pub mod ann_ext;
pub mod ann_header;
pub mod ann_stats;
pub mod annotations;
mod cmath;
mod fastmath;
mod fastmath_tables;
pub mod engine;
pub mod given_alleles;
pub mod javafmt;
pub mod mutect3;
pub mod params;
pub mod phasing;
pub mod record;
pub mod resources;
pub mod tribble;
pub mod vcf;
pub mod vcutils;

pub use allele::VAllele;
pub use engine::{CalledHaplotypes, RegionInput, call_mutations, call_mutations_with_haplotypes, get_germline_alt_allele_frequencies};
pub use engine::{CallExtras, call_mutations_ext};
pub use engine::{call_mutations_full, call_mutations_given};
pub use params::{GenotypingContext, GenotypingParams, GermlineResource, GermlineVariant, PanelOfNormals};
pub use record::{Genotype, Value, VariantRecord};
pub use resources::VcfSites;
pub use vcf::{VcfWriter, write_stats};

#[cfg(test)]
mod tests {
    #[test]
    fn context_is_shareable_between_threads() {
        fn assert_send_sync<T: Send + Sync>() {}
        assert_send_sync::<super::GenotypingContext>();
        assert_send_sync::<super::VariantRecord>();
        assert_send_sync::<super::VcfSites>();
    }
}
