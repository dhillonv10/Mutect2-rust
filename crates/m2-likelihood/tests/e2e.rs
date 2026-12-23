//! End-to-end differential test against real GATK 4.6.1.0 Mutect2 runs: the inputs and outputs of the
//! likelihood section of `Mutect2Engine.callRegion` were dumped by `tests/data/java/M2Dump.java`.

mod common;
use common::*;
use m2_core::types::cigar_to_string;
use m2_likelihood::*;

#[derive(Default, Debug)]
struct Stats {
    regions: usize,
    reads: usize,
    values: usize,
    max_abs_diff: f64,
    bit_exact: usize,
    over_1e9: usize,
    structural_mismatch_regions: usize,
    realign_mismatch: usize,
}

fn compare(path: &std::path::Path, imp: PairHmmImpl) -> Stats {
    let regions = parse_fixture(path);
    let params = LikelihoodParams { pair_hmm: imp, ..Default::default() };
    let mut scratch = LikelihoodScratch::new();
    let mut st = Stats::default();
    for region in &regions {
        st.regions += 1;
        let res = compute_read_likelihoods_with(&mut scratch, &region.haplotypes, region.ref_hap_index, region.padded_ref_loc, region.all_reads(), region.n_samples, &params);
        assert!(res.is_natural_log());
        assert_eq!(res.number_of_alleles(), region.haplotypes.len());
        let mut structural_ok = true;
        for s in 0..region.n_samples {
            let ev = res.sample_evidence(s);
            let got: Vec<usize> = ev.iter().map(|r| r.id as usize).collect();
            let exp: Vec<usize> = region.out[s].iter().map(|o| o.orig_index).collect();
            let got_f: Vec<usize> = res.filtered_sample_evidence(s).iter().map(|r| r.id as usize).collect();
            if got != exp || got_f != region.filtered[s] {
                structural_ok = false;
                eprintln!("{}: region {} sample {}: surviving/filtered reads differ: filtered got {:?} expected {:?}", path.display(), region.idx, s, got_f, region.filtered[s]);
                continue;
            }
            let m = res.sample_matrix(s);
            for (r, o) in region.out[s].iter().enumerate() {
                st.reads += 1;
                if ev[r].start != o.start || cigar_to_string(&ev[r].cigar) != o.cigar || ev[r].flags != o.flags {
                    st.realign_mismatch += 1;
                    if st.realign_mismatch <= 5 {
                        eprintln!("{}: region {} sample {} read {}: realigned {} {} flags {} expected {} {} flags {}", path.display(), region.idx, s, ev[r].name, ev[r].start, cigar_to_string(&ev[r].cigar), ev[r].flags, o.start, o.cigar, o.flags);
                    }
                }
                for (a, &e) in o.lik.iter().enumerate() {
                    let g = m.get(a, r);
                    st.values += 1;
                    if g.to_bits() == e.to_bits() { st.bit_exact += 1; }
                    let d = (g - e).abs();
                    if d > st.max_abs_diff { st.max_abs_diff = d; }
                    if d > 1e-9 { st.over_1e9 += 1; }
                }
            }
        }
        if !structural_ok { st.structural_mismatch_regions += 1; }
    }
    st
}

fn data(name: &str) -> std::path::PathBuf {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(name)
}

#[test]
fn java_exact_vs_logless_caching_checked_in() {
    let st = compare(&data("regions_logless.txt"), PairHmmImpl::JavaExact);
    eprintln!("{st:?}");
    assert!(st.regions > 0 && st.values > 0);
    assert_eq!(st.structural_mismatch_regions, 0);
    assert_eq!(st.realign_mismatch, 0);
    // not bit exact everywhere: Rust's `log10` (libm) and the JVM's intrinsic differ by one ulp on a few inputs
    assert!(st.max_abs_diff <= 1e-9, "max abs diff {}", st.max_abs_diff);
    assert!(st.bit_exact * 1000 >= st.values * 995);
}

#[test]
fn gkl_like_vs_native_checked_in() {
    let st = compare(&data("regions_gkl.txt"), PairHmmImpl::GklLike);
    eprintln!("{st:?}");
    assert!(st.regions > 0 && st.values > 0);
    assert_eq!(st.structural_mismatch_regions, 0);
    assert_eq!(st.realign_mismatch, 0);
    // the fixture comes from an AVX-512 machine, whose GKL flavour `GklLike` models bit for bit
    assert_eq!(st.bit_exact, st.values);
    assert_eq!(st.max_abs_diff, 0.0);
}

/// All 1,406 regions of the four DREAM tumor/normal pairs (fixtures are large and live outside the repository:
/// regenerate them with `tests/data/java/run_dump.sh`; the test is skipped when they are absent).
/// Run with `cargo test --release -p m2-likelihood -- --ignored`.
#[test]
#[ignore = "needs the large fixtures outside the repository; run in release mode"]
fn full_dream_dumps() {
    let dir = big_fixture_dir();
    let mut any = false;
    for i in 1..=4 {
        for (tag, imp, tol) in [("logless", PairHmmImpl::JavaExact, 1e-9), ("gkl", PairHmmImpl::GklLike, 1e-4)] {
            let p = dir.join(format!("dump_{i}_{tag}.txt"));
            if !p.exists() { continue; }
            any = true;
            let st = compare(&p, imp);
            eprintln!("dump_{i}_{tag}: {st:?}");
            assert_eq!(st.structural_mismatch_regions, 0, "dump_{i}_{tag}");
            assert_eq!(st.realign_mismatch, 0, "dump_{i}_{tag}");
            assert!(st.max_abs_diff <= tol, "dump_{i}_{tag}: max abs diff {}", st.max_abs_diff);
            if imp == PairHmmImpl::GklLike {
                // the GKL model is bit exact on an AVX-512 host (which produced the fixtures)
                assert_eq!(st.bit_exact, st.values, "dump_{i}_{tag}");
            }
        }
    }
    if !any { eprintln!("no large fixtures found in {}; skipped", dir.display()); }
}
