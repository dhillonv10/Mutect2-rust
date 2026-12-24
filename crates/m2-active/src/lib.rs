//! m2-active: from "BAM files on disk" to "a stream of assembly regions with their reads".
//!
//! Rust equivalent of GATK's `AssemblyRegionWalker` traversal as configured by `Mutect2`
//! (GATK 4.6.1.0): merged multi-BAM input, Mutect2 read filters, palindrome-artifact clipping transformer,
//! `MutectDownsampler`, `LocusIteratorByState`, `Mutect2Engine.isActive`, `BandPassActivityProfile` and
//! `AssemblyRegionIterator`. See NOTES.md for the API summary, port map and deviations.

pub use m2_core::types::*;

pub mod activity;
pub mod bam_input;
pub mod downsampler;
pub mod f1r2;
// [tools] CollectF1R2Counts entry point
pub mod f1r2_standalone;
pub mod filters;
pub mod forced;
pub mod fragments;
pub mod header;
pub mod libs;
pub mod local_util;
pub mod mutect_active;
pub mod params;
pub mod read_filters;
mod parallel;
pub mod reference;
mod store;
pub mod transformer;
pub mod traversal;

pub use f1r2::F1r2Params;
pub use filters::FilterCounts;
pub use forced::ForcedSites;
pub use fragments::clean_overlapping_read_pairs;
pub use header::{MergedHeader, ReadGroup, TidMap};
pub use mutect_active::{GermlineAllele, LocusResources};
pub use params::Params;
pub use traversal::{write_igv_header, write_igv_region, AssemblyRegion, Traversal, TraversalStats};

/// Error type of this crate (a message; I/O and htslib errors are converted to text).
#[derive(Debug, Clone)]
pub struct Error(pub String);
impl Error { pub fn msg<S: Into<String>>(s: S) -> Error { Error(s.into()) } }
impl std::fmt::Display for Error { fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result { f.write_str(&self.0) } }
impl std::error::Error for Error {}
pub type Result<T> = std::result::Result<T, Error>;
