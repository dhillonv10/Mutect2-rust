//! Companion tools of the somatic workflow around Mutect2 (GATK 4.6.1.0): `GetPileupSummaries`,
//! `GatherPileupSummaries`, `CalculateContamination`, `MergeMutectStats`, `CollectF1R2Counts`,
//! `CreateSomaticPanelOfNormals`, plus output plumbing (tabix / Tribble indexes, MD5 side files).
//! See NOTES.md.

pub mod commons;
pub mod contamination;
pub mod get_pileup_summaries;
pub mod intervals;
pub mod locus;
pub mod pileup_summary;
pub mod pon;
pub mod segmenter;
pub mod tribble_index;
pub mod vcf_index;
pub mod vcfio;
pub mod walkers;

pub type Res<T> = Result<T, Box<dyn std::error::Error + Send + Sync>>;
