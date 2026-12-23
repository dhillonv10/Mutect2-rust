#[path = "../tests/common/mod.rs"]
mod common;
use m2_likelihood::kernel::{self, HmmScratch, ProcessedRead};
use m2_likelihood::*;
use std::time::Instant;
fn main() {
    let mut regions = Vec::new();
    for f in std::env::args().skip(1) { regions.extend(common::parse_fixture(std::path::Path::new(&f))); }
    let params = LikelihoodParams::default();
    let engine = PairHmmLikelihoodCalculationEngine::new(&params);
    let t = Instant::now();
    let mut processed: Vec<Vec<ProcessedRead>> = Vec::new();
    for r in &regions {
        let mut v = Vec::new();
        for read in r.reads.iter().flatten() { let mut p = ProcessedRead::default(); engine.modify_read_qualities(read, &mut p); v.push(p); }
        processed.push(v);
    }
    println!("modify_read_qualities: {:.3}s", t.elapsed().as_secs_f64());
    {
        use m2_likelihood::engine::{RepeatScratch, find_tandem_repeat_units, tandem_repeat_lengths};
        let t = Instant::now();
        let (mut sc, mut out, mut sum) = (RepeatScratch::default(), Vec::new(), 0u64);
        for r in &regions { for read in r.reads.iter().flatten() { tandem_repeat_lengths(&read.bases, &mut sc, &mut out); sum += out.iter().map(|&x| x as u64).sum::<u64>(); } }
        println!("tandem_repeat_lengths (fast): {:.3}s ({sum})", t.elapsed().as_secs_f64());
        let t = Instant::now();
        let mut sum = 0u64;
        for r in &regions { for read in r.reads.iter().flatten() { for i in 1..read.bases.len() { sum += find_tandem_repeat_units(&read.bases, i - 1).1 as u64; } } }
        println!("find_tandem_repeat_units (literal): {:.3}s ({sum})", t.elapsed().as_secs_f64());
    }
    {
        use m2_math::sw::{SmithWatermanAligner, SWOverhangStrategy};
        let mut aligner = SmithWatermanAligner::new();
        let (mut t_sw, mut n_sw, mut n_exact) = (0.0, 0usize, 0usize);
        let mut scratch = LikelihoodScratch::new();
        let t = Instant::now();
        for r in &regions {
            let lk = engine.compute_read_likelihoods(&r.haplotypes, r.reads.clone(), &mut scratch.engine);
            for b in lk.best_alleles_breaking_ties_with(haplotype_alignment_tiebreaking_priority) {
                let read = &lk.sample_evidence(b.sample_index)[b.evidence_index];
                let clipped = m2_core::clipping::hard_clip_soft_clipped_bases(read);
                let hap = &r.haplotypes[b.allele_index.unwrap()].bases;
                if m2_math::sw::last_index_of(hap, &clipped.bases) >= 0 { n_exact += 1; }
                let t1 = Instant::now();
                std::hint::black_box(aligner.align(hap, &clipped.bases, &params.read_to_haplotype_sw_parameters, SWOverhangStrategy::SoftClip));
                t_sw += t1.elapsed().as_secs_f64();
                n_sw += 1;
            }
        }
        println!("SW alone: {t_sw:.3}s for {n_sw} alignments ({n_exact} exact substring matches); loop total {:.3}s", t.elapsed().as_secs_f64());
    }
    for imp in [PairHmmImpl::GklLike, PairHmmImpl::GklAvxLike, PairHmmImpl::JavaExact] {
        let mut scratch = HmmScratch::default();
        let t = Instant::now();
        let mut sum = 0.0;
        for (r, p) in regions.iter().zip(&processed) {
            let haps: Vec<&[u8]> = r.haplotypes.iter().map(|h| h.bases.as_slice()).collect();
            let mut out = vec![0.0; haps.len() * p.len()];
            kernel::compute_log10_likelihoods(imp, &haps, p, &mut out, &mut scratch);
            sum += out.iter().sum::<f64>();
        }
        println!("kernel {:?}: {:.3}s (checksum {sum})", imp, t.elapsed().as_secs_f64());
    }
}
