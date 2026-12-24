//! Read-vs-haplotype likelihoods for the Mutect2 port (GATK 4.6.1.0): `AlleleLikelihoods`, `Fragment`,
//! `PairHMMLikelihoodCalculationEngine` and the read realignment step of `Mutect2Engine.callRegion`.
//! See `NOTES.md`.

pub mod allele_likelihoods;
pub mod collapse;
pub mod dragstr;
pub mod engine;
pub mod flow;
pub mod fragment;
pub mod java_hash;
pub mod kernel;
pub mod realign;

pub use allele_likelihoods::{Allele, AlleleLikelihoods, BestAllele, LOG_10_INFORMATIVE_THRESHOLD, NATURAL_LOG_INFORMATIVE_THRESHOLD, SampleMatrix, SampleMatrixMut};
pub use engine::{EngineScratch, LikelihoodParams, PairHmmImpl, PairHmmLikelihoodCalculationEngine, PcrErrorModel};
pub use fragment::{Fragment, Locatable};
pub use realign::{haplotype_alignment_tiebreaking_priority, realign_reads_to_their_best_haplotype, split_reads_by_sample};

use m2_core::haplotype::Haplotype;
use m2_core::types::{Loc, Read};
use m2_math::sw::SmithWatermanAligner;

/// Per-thread reusable buffers for [`compute_read_likelihoods_with`].
#[derive(Default)]
pub struct LikelihoodScratch {
    pub engine: EngineScratch,
    pub aligner: SmithWatermanAligner,
}

impl LikelihoodScratch {
    pub fn new() -> Self { Self::default() }
}

/// The likelihood section of `Mutect2Engine.callRegion`:
///
/// ```text
/// reads = splitReadsBySample(regionForGenotyping.getReads());
/// readLikelihoods = likelihoodCalculationEngine.computeReadLikelihoods(assemblyResult, samplesList, reads, true);
/// readLikelihoods.switchToNaturalLog();
/// readRealignments = realignReadsToTheirBestHaplotype(readLikelihoods, refHaplotype, paddedReferenceLoc, aligner, swParams);
/// readLikelihoods.changeEvidence(readRealignments);
/// ```
///
/// * `haplotypes`: `assemblyResult.getHaplotypeList()` in Java order (each needs its cigar and
///   `alignment_start_hap_wrt_ref`); `ref_hap_index`: index of the reference haplotype in it.
/// * `padded_reference_loc`: `assemblyResult.getPaddedReferenceLoc()`.
/// * `reads`: the reads of `regionForGenotyping` (after `removeReadStubs`) in Java order; `Read::sample` is the
///   sample index (`< n_samples`).
///
/// Returns natural-log likelihoods with alleles = clones of `haplotypes` (same order) and, per sample, the
/// surviving reads in input order, realigned to their best haplotype. Reads removed as poorly modelled are in
/// `filtered_sample_evidence` (not realigned). This is the object Java passes to `genotypingEngine.callMutations`
/// (haplotype collapsing and `--enable-allele-filtering` are off by default).
///
/// No global state: may be called concurrently from many threads.
pub fn compute_read_likelihoods(haplotypes: &[Haplotype], ref_hap_index: usize, padded_reference_loc: Loc, reads: Vec<Read>, n_samples: usize, params: &LikelihoodParams) -> AlleleLikelihoods<Read, Haplotype> {
    let mut scratch = LikelihoodScratch::default();
    compute_read_likelihoods_with(&mut scratch, haplotypes, ref_hap_index, padded_reference_loc, reads, n_samples, params)
}

/// [`compute_read_likelihoods`] with caller-provided scratch buffers (keep one [`LikelihoodScratch`] per thread).
pub fn compute_read_likelihoods_with(scratch: &mut LikelihoodScratch, haplotypes: &[Haplotype], ref_hap_index: usize, padded_reference_loc: Loc, reads: Vec<Read>, n_samples: usize, params: &LikelihoodParams) -> AlleleLikelihoods<Read, Haplotype> {
    let per_sample = split_reads_by_sample(reads, n_samples);
    let mut read_likelihoods = match params.implementation {
        engine::LikelihoodEngineImplementation::PairHmm => PairHmmLikelihoodCalculationEngine::new(params).compute_read_likelihoods(haplotypes, per_sample, &mut scratch.engine),
        _ => flow::compute_read_likelihoods(haplotypes, per_sample, params),
    };
    read_likelihoods.switch_to_natural_log();
    realign_reads_to_their_best_haplotype(&mut read_likelihoods, ref_hap_index, padded_reference_loc, &mut scratch.aligner, &params.read_to_haplotype_sw_parameters);
    read_likelihoods
}
