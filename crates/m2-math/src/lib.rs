//! Self-contained numeric kernels of the Mutect2 port (GATK 4.6.1.0):
//! math helpers, `java.util.Random`, somatic likelihoods, Smith-Waterman and PairHMM.
//! See NOTES.md for the API summary, provenance and known deviations.

mod java_tables;
pub mod javafmt;
pub mod log10_pairhmm;
pub mod mathutils;
pub mod pairhmm;
pub mod random;
pub mod somatic_likelihoods;
pub mod sw;
