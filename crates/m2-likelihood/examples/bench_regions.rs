//! Benchmark of the likelihood stage on region fixtures dumped from real Mutect2 runs
//! (`tests/data/java/M2Dump.java`).
//!
//! usage: bench_regions [--impl gkl|gklavx|java] [--reps N] [--threads T] <dump.txt>...
#[path = "../tests/common/mod.rs"]
mod common;
use m2_likelihood::*;
use std::time::Instant;

fn main() {
    let mut imp = PairHmmImpl::GklLike;
    let mut reps = 3usize;
    let mut threads = 1usize;
    let mut files = Vec::new();
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        match a.as_str() {
            "--impl" => imp = match args.next().unwrap().as_str() { "gkl" => PairHmmImpl::GklLike, "gklavx" => PairHmmImpl::GklAvxLike, "java" => PairHmmImpl::JavaExact, o => panic!("unknown impl {o}") },
            "--reps" => reps = args.next().unwrap().parse().unwrap(),
            "--threads" => threads = args.next().unwrap().parse().unwrap(),
            _ => files.push(a),
        }
    }
    let mut regions = Vec::new();
    for f in &files {
        regions.extend(common::parse_fixture(std::path::Path::new(f)));
    }
    let n_reads: usize = regions.iter().map(|r| r.n_reads()).sum();
    let pairs: usize = regions.iter().map(|r| r.n_reads() * r.haplotypes.len()).sum();
    let cells: usize = regions.iter().map(|r| {
        let hap: usize = r.haplotypes.iter().map(|h| h.bases.len()).sum();
        let read: usize = r.reads.iter().flatten().map(|x| x.bases.len()).sum();
        hap * read
    }).sum();
    println!("{} regions, {} reads, {} read-haplotype pairs, {:.3e} HMM cells; impl {:?}, {} thread(s)", regions.len(), n_reads, pairs, cells as f64, imp, threads);
    let params = LikelihoodParams { pair_hmm: imp, ..Default::default() };
    let engine = PairHmmLikelihoodCalculationEngine::new(&params);

    for rep in 0..reps {
        // inputs are cloned outside the timed sections
        let inputs: Vec<Vec<m2_core::types::Read>> = regions.iter().map(|r| r.all_reads()).collect();
        if threads > 1 {
            let t0 = Instant::now();
            let next = std::sync::atomic::AtomicUsize::new(0);
            let inputs: Vec<std::sync::Mutex<Option<Vec<m2_core::types::Read>>>> = inputs.into_iter().map(|v| std::sync::Mutex::new(Some(v))).collect();
            std::thread::scope(|sc| {
                for _ in 0..threads {
                    sc.spawn(|| {
                        let mut scratch = LikelihoodScratch::new();
                        loop {
                            let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                            if i >= regions.len() { break; }
                            let reads = inputs[i].lock().unwrap().take().unwrap();
                            let r = &regions[i];
                            std::hint::black_box(compute_read_likelihoods_with(&mut scratch, &r.haplotypes, r.ref_hap_index, r.padded_ref_loc, reads, r.n_samples, &params));
                        }
                    });
                }
            });
            let t = t0.elapsed().as_secs_f64();
            println!("rep {rep}: total {:.3}s wall  ({:.3e} cells/s)", t, cells as f64 / t);
            continue;
        }
        let mut scratch = LikelihoodScratch::new();
        let (mut t_hmm, mut t_realign) = (0.0, 0.0);
        let t0 = Instant::now();
        for (r, reads) in regions.iter().zip(inputs) {
            let t = Instant::now();
            let per_sample = split_reads_by_sample(reads, r.n_samples);
            let mut lk = engine.compute_read_likelihoods(&r.haplotypes, per_sample, &mut scratch.engine);
            lk.switch_to_natural_log();
            t_hmm += t.elapsed().as_secs_f64();
            let t = Instant::now();
            realign_reads_to_their_best_haplotype(&mut lk, r.ref_hap_index, r.padded_ref_loc, &mut scratch.aligner, &params.read_to_haplotype_sw_parameters);
            t_realign += t.elapsed().as_secs_f64();
            std::hint::black_box(&lk);
        }
        let total = t0.elapsed().as_secs_f64();
        println!("rep {rep}: total {:.3}s  (likelihoods {:.3}s = {:.3e} cells/s, realignment {:.3}s)", total, t_hmm, cells as f64 / t_hmm, t_realign);
    }
}
