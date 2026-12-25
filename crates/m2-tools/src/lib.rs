//! Companion tools of the somatic workflow around Mutect2 (GATK 4.6.1.0): `GetPileupSummaries`,
//! `GatherPileupSummaries`, `CalculateContamination`, `MergeMutectStats`, `CollectF1R2Counts`,
//! `CreateSomaticPanelOfNormals`, the DRAGstr tools `ComposeSTRTableFile` and `CalibrateDragstrModel`, plus output
//! plumbing (tabix / Tribble indexes, MD5 side files).
//! See NOTES.md.

pub mod calibrate_dragstr;
pub mod commons;
pub mod compose_str_table;
pub mod contamination;
pub mod gendb;
pub mod genomicsdb_import;
pub mod get_pileup_summaries;
pub mod intervals;
pub mod locus;
pub mod left_align;
pub mod liftover_vcf;
pub mod merge_vcfs;
pub mod pileup_summary;
pub mod pon;
pub mod sam_tools;
pub mod segmenter;
pub mod select_variants;
pub mod split_intervals;
pub mod str_table;
pub mod tribble_index;
pub mod variant_filtration;
pub mod vcf_index;
pub mod vcfio;
pub mod vcfrt;
pub mod vjexl;
pub mod walkers;

pub type Res<T> = Result<T, Box<dyn std::error::Error + Send + Sync>>;
