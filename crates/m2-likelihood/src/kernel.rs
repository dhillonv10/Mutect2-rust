//! Driver for the PairHMM kernels of `m2-math` (`PairHMM.computeLog10Likelihoods` /
//! `VectorLoglessPairHMM.computeLog10Likelihoods`).

use crate::engine::PairHmmImpl;
use m2_math::pairhmm::{PairHMM, PairHmmImplementation, PairHmmRead};

/// A read as handed to the PairHMM: bases, modified base qualities, insertion / deletion gap open penalties and
/// gap continuation penalties, all of the same length.
#[derive(Clone, Debug, Default)]
pub struct ProcessedRead {
    pub bases: Vec<u8>,
    pub quals: Vec<u8>,
    pub ins: Vec<u8>,
    pub del: Vec<u8>,
    pub gcp: Vec<u8>,
}

impl PairHmmImpl {
    /// The `m2-math` kernel flavour implementing this choice.
    pub fn kernel_implementation(self) -> PairHmmImplementation {
        match self {
            PairHmmImpl::JavaExact => PairHmmImplementation::Logless,
            PairHmmImpl::GklLike => PairHmmImplementation::GklAvx512,
            PairHmmImpl::GklAvxLike => PairHmmImplementation::GklAvx,
        }
    }
}

/// Reusable kernel state (SIMD lane buffers, per-read probability tables, result buffer).
#[derive(Default)]
pub struct HmmScratch {
    hmm: Option<PairHMM>,
    by_read: Vec<f64>,
    /// `--native-pair-hmm-use-double-precision`
    pub double_precision: bool,
}

/// Fills `out` (allele-major: `out[hap * reads.len() + read]`) with the log10 likelihood of every read given
/// every haplotype. Every (read, haplotype) pair is an independent computation in both the Java and the GKL
/// implementation (Java's `LoglessPairHMM` is always called with `recacheReadValues = true`, so its
/// haplotype-prefix caching never kicks in), hence the evaluation order does not influence the results and the
/// kernel is free to batch pairs into SIMD lanes.
pub fn compute_log10_likelihoods(imp: PairHmmImpl, haplotypes: &[&[u8]], reads: &[ProcessedRead], out: &mut [f64], scratch: &mut HmmScratch) {
    let n = reads.len();
    let n_haps = haplotypes.len();
    assert_eq!(out.len(), n_haps * n);
    if out.is_empty() {
        return;
    }
    let kernel_imp = imp.kernel_implementation();
    if scratch.hmm.as_ref().map(|h| h.implementation()) != Some(kernel_imp) {
        scratch.hmm = Some(PairHMM::new(kernel_imp));
    }
    let hmm = scratch.hmm.as_mut().expect("just initialised");
    hmm.set_double_precision(scratch.double_precision);
    let hmm_reads: Vec<PairHmmRead<'_>> = reads.iter().map(|r| PairHmmRead { bases: &r.bases, quals: &r.quals, ins_gop: &r.ins, del_gop: &r.del, gcp: &r.gcp }).collect();
    if n_haps == 1 {
        hmm.compute_log10_likelihoods_into(&hmm_reads, haplotypes, out);
        return;
    }
    scratch.by_read.clear();
    scratch.by_read.resize(n * n_haps, 0.0);
    hmm.compute_log10_likelihoods_into(&hmm_reads, haplotypes, &mut scratch.by_read);
    for (r, row) in scratch.by_read.chunks_exact(n_haps).enumerate() {
        for (h, &v) in row.iter().enumerate() {
            out[h * n + r] = v;
        }
    }
}
