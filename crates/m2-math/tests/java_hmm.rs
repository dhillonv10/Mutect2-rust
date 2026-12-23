//! PairHMM differential tests against GATK 4.6.1.0: the Java `LoglessPairHMM` and the Intel GKL native
//! library (AVX-512 build, float mode and double mode). Fixtures come from `tests/java/Gen.java`.

mod common;
use common::*;
use m2_math::pairhmm::*;
use m2_math::random::JavaRandom;

struct Case {
    hap: Vec<u8>,
    read: Vec<u8>,
    quals: Vec<u8>,
    ins: Vec<u8>,
    del: Vec<u8>,
    gcp: Vec<u8>,
    java: Option<f64>,
    native_float: f64,
    native_double: f64,
}

impl Case {
    fn read(&self) -> PairHmmRead<'_> {
        PairHmmRead { bases: &self.read, quals: &self.quals, ins_gop: &self.ins, del_gop: &self.del, gcp: &self.gcp }
    }
}

fn phred33(s: &str) -> Vec<u8> {
    s.bytes().map(|b| b - 33).collect()
}

fn hex(s: &str) -> Vec<u8> {
    (0..s.len() / 2).map(|i| u8::from_str_radix(&s[2 * i..2 * i + 2], 16).unwrap()).collect()
}

/// hmm.txt: caseId, hap, read, quals, ins, del, gcp (phred+33), java, native float mode, native double mode
fn main_cases() -> Vec<Case> {
    data("hmm.txt")
        .lines()
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            Case {
                hap: f[1].as_bytes().to_vec(),
                read: f[2].as_bytes().to_vec(),
                quals: phred33(f[3]),
                ins: phred33(f[4]),
                del: phred33(f[5]),
                gcp: phred33(f[6]),
                java: Some(pf(f[7])),
                native_float: pf(f[8]),
                native_double: pf(f[9]),
            }
        })
        .collect()
}

/// probe files: hap, read, quals, ins, del, gcp (hex), native float mode, native double mode
fn probe_cases(name: &str) -> Vec<Case> {
    data(name)
        .lines()
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            Case {
                hap: f[0].as_bytes().to_vec(),
                read: f[1].as_bytes().to_vec(),
                quals: hex(f[2]),
                ins: hex(f[3]),
                del: hex(f[4]),
                gcp: hex(f[5]),
                java: None,
                native_float: pf(f[6]),
                native_double: pf(f[7]),
            }
        })
        .collect()
}

fn same(a: f64, b: f64) -> bool {
    a.to_bits() == b.to_bits()
}

#[test]
fn logless_matches_java_bit_exactly() {
    let cases = main_cases();
    assert!(cases.len() > 2000);
    let mut literal = LoglessPairHMM::new();
    let mut engine = PairHMM::new(PairHmmImplementation::Logless);
    let (mut max_read, mut max_hap) = (0, 0);
    for (n, c) in cases.iter().enumerate() {
        let want = c.java.unwrap();
        max_read = max_read.max(c.read.len());
        max_hap = max_hap.max(c.hap.len());
        literal.initialize(c.read.len(), c.hap.len());
        let a = literal.compute_read_likelihood_given_haplotype_log10(&c.hap, &c.read, &c.quals, &c.ins, &c.del, &c.gcp);
        let b = reference_log10(PairHmmImplementation::Logless, &c.hap, &c.read, &c.quals, &c.ins, &c.del, &c.gcp);
        let e = engine.compute_read_likelihood_given_haplotype_log10(&c.hap, &c.read, &c.quals, &c.ins, &c.del, &c.gcp);
        assert!(same(a, want), "case {n}: literal port {a:e} != java {want:e}");
        assert!(same(b, want), "case {n}: scalar reference {b:e} != java {want:e}");
        assert!(same(e, want), "case {n}: engine {e:e} != java {want:e}");
    }
    eprintln!("[LoglessPairHMM] {} cases bit-exact vs Java (read length up to {max_read}, haplotype up to {max_hap})", cases.len());
}

#[test]
fn gkl_emulation_matches_native_bit_exactly() {
    let imp = PairHmmImplementation::GklAvx512;
    let mut engine = PairHMM::new(imp);
    let mut total = 0;
    let (mut n_float_path, mut n_double_path) = (0, 0);
    for (name, cases) in [("hmm.txt", main_cases()), ("hmm_probe.txt", probe_cases("hmm_probe.txt")), ("hmm_native_probe.txt", probe_cases("hmm_native_probe.txt"))] {
        for (n, c) in cases.iter().enumerate() {
            let f = reference_log10(imp, &c.hap, &c.read, &c.quals, &c.ins, &c.del, &c.gcp);
            let d = gkl_reference_double_log10(imp, &c.hap, &c.read, &c.quals, &c.ins, &c.del, &c.gcp);
            let e = engine.compute_read_likelihood_given_haplotype_log10(&c.hap, &c.read, &c.quals, &c.ins, &c.del, &c.gcp);
            assert!(same(f, c.native_float), "{name} case {n}: float-mode emulation {f:e} != native {:e}", c.native_float);
            assert!(same(d, c.native_double), "{name} case {n}: double-mode emulation {d:e} != native {:e}", c.native_double);
            assert!(same(e, c.native_float), "{name} case {n}: engine {e:e} != native {:e}", c.native_float);
            if (c.native_float as f32) as f64 == c.native_float { n_float_path += 1 } else { n_double_path += 1 }
            total += 1;
        }
    }
    eprintln!("[GKL emulation] {total} cases bit-exact vs native in float mode and in double mode ({n_float_path} float-representable results, {n_double_path} from the double fallback)");
}

/// How far the three "truths" are from each other; purely informative apart from loose sanity bounds.
#[test]
fn java_vs_native_deviation() {
    let cases = main_cases();
    let (mut jf, mut jd, mut na) = (Dev::default(), Dev::default(), Dev::default());
    let mut worst_float_path = 0.0f64;
    for c in &cases {
        let j = c.java.unwrap();
        if j.is_infinite() || c.native_float.is_infinite() {
            assert!(same(j, c.native_float) && same(j, c.native_double));
            continue;
        }
        jf.check("java vs native(float mode)", c.native_float, j, 1e-4);
        jd.check("java vs native(double mode)", c.native_double, j, 1e-6);
        let avx = reference_log10(PairHmmImplementation::GklAvx, &c.hap, &c.read, &c.quals, &c.ins, &c.del, &c.gcp);
        na.check("GklAvx model vs native AVX-512", avx, c.native_float, 1e-4);
        if (c.native_float as f32) as f64 == c.native_float {
            worst_float_path = worst_float_path.max((c.native_float - j).abs());
        }
    }
    jf.report("Java LoglessPairHMM vs GKL native, default (float) mode");
    jd.report("Java LoglessPairHMM vs GKL native, double mode");
    na.report("GklAvx (no FMA) model vs GKL AVX-512 native");
    eprintln!("max |java - native| over float-path results: {worst_float_path:e}");
}

fn random_case(rng: &mut JavaRandom, max_len: i32, with_n: bool) -> Case {
    let hl = rng.next_int_bound(max_len) as usize + 1;
    let rl = rng.next_int_bound(max_len) as usize + 1;
    let alphabet: &[u8] = if with_n { b"ACGTN" } else { b"ACGT" };
    let hap: Vec<u8> = (0..hl).map(|_| alphabet[rng.next_int_bound(alphabet.len() as i32) as usize]).collect();
    // reads are mostly a noisy copy of part of the haplotype so that likelihoods are not all tiny
    let start = rng.next_int_bound(hl as i32) as usize;
    let read: Vec<u8> = (0..rl)
        .map(|i| if rng.next_int_bound(10) == 0 { alphabet[rng.next_int_bound(alphabet.len() as i32) as usize] } else { hap[(start + i) % hl] })
        .collect();
    let q = |rng: &mut JavaRandom, lo: i32, hi: i32| (lo + rng.next_int_bound(hi - lo + 1)) as u8;
    Case {
        quals: (0..rl).map(|_| q(rng, 6, 45)).collect(),
        ins: (0..rl).map(|_| q(rng, 10, 60)).collect(),
        del: (0..rl).map(|_| q(rng, 10, 60)).collect(),
        gcp: (0..rl).map(|_| q(rng, 3, 20)).collect(),
        hap,
        read,
        java: None,
        native_float: 0.0,
        native_double: 0.0,
    }
}

const ALL_IMPLEMENTATIONS: [PairHmmImplementation; 3] = [PairHmmImplementation::Logless, PairHmmImplementation::GklAvx512, PairHmmImplementation::GklAvx];
const ALL_LEVELS: [SimdLevel; 3] = [SimdLevel::Baseline, SimdLevel::Avx2Fma, SimdLevel::Avx512];

/// The lane engine must equal the scalar reference bit for bit: every implementation, every SIMD level,
/// ragged batches (mixed read and haplotype lengths, group sizes that do not fill the lanes), `N` bases.
#[test]
fn batch_engine_equals_scalar_reference() {
    let mut rng = JavaRandom::new(20240611);
    let mut checked = 0usize;
    for round in 0..40 {
        let max_len = [3, 17, 40, 120, 330][round % 5];
        let n_reads = 1 + rng.next_int_bound(23) as usize;
        let n_haps = 1 + rng.next_int_bound(9) as usize;
        let cases: Vec<Case> = (0..n_reads.max(n_haps)).map(|_| random_case(&mut rng, max_len, round % 3 == 0)).collect();
        let reads: Vec<PairHmmRead> = cases[..n_reads].iter().map(|c| c.read()).collect();
        let haps: Vec<&[u8]> = cases[..n_haps].iter().map(|c| c.hap.as_slice()).collect();
        for imp in ALL_IMPLEMENTATIONS {
            let want: Vec<f64> = reads
                .iter()
                .flat_map(|r| haps.iter().map(move |h| reference_log10(imp, h, r.bases, r.quals, r.ins_gop, r.del_gop, r.gcp)))
                .collect();
            for level in ALL_LEVELS {
                let mut engine = PairHMM::with_simd_level(imp, level);
                let got = engine.compute_log10_likelihoods(&reads, &haps);
                assert_eq!(got.len(), want.len());
                for (i, (g, w)) in got.iter().zip(&want).enumerate() {
                    assert!(same(*g, *w), "round {round} {imp:?} {:?} read {} hap {}: engine {g:e} != reference {w:e}", engine.simd_level(), i / n_haps, i % n_haps);
                }
                // the engine is reusable: a second, differently shaped call must not be affected by the first
                let single = engine.compute_read_likelihood_given_haplotype_log10(haps[0], reads[0].bases, reads[0].quals, reads[0].ins_gop, reads[0].del_gop, reads[0].gcp);
                assert!(same(single, want[0]));
                checked += got.len();
            }
        }
    }
    eprintln!("[batch engine] {checked} pair evaluations identical to the scalar reference; host SIMD level {:?}", SimdLevel::detect());
}

/// Fixture reads against fixture haplotypes in one batch (includes the tiny-likelihood pairs that take
/// GKL's double precision fallback and low qualities).
#[test]
fn batch_engine_on_fixture_reads() {
    let cases = main_cases();
    let picked: Vec<&Case> = cases.iter().step_by(7).collect();
    let reads: Vec<PairHmmRead> = picked.iter().map(|c| c.read()).collect();
    let haps: Vec<&[u8]> = picked.iter().step_by(40).map(|c| c.hap.as_slice()).collect();
    for imp in ALL_IMPLEMENTATIONS {
        let mut engine = PairHMM::new(imp);
        let got = engine.compute_log10_likelihoods(&reads, &haps);
        let mut n_double = 0;
        for (ri, r) in reads.iter().enumerate() {
            for (hi, h) in haps.iter().enumerate() {
                let want = reference_log10(imp, h, r.bases, r.quals, r.ins_gop, r.del_gop, r.gcp);
                let g = got[ri * haps.len() + hi];
                assert!(same(g, want), "{imp:?} read {ri} hap {hi}: {g:e} != {want:e}");
                if (g as f32) as f64 != g {
                    n_double += 1;
                }
            }
        }
        eprintln!("[batch fixture] {imp:?}: {} pairs identical ({n_double} not float-representable)", got.len());
    }
}

#[test]
fn degenerate_inputs() {
    let q = [30u8; 4];
    for imp in ALL_IMPLEMENTATIONS {
        let mut e = PairHMM::new(imp);
        assert_eq!(e.compute_log10_likelihoods(&[], &[b"ACGT".as_slice()]).len(), 0);
        let read = PairHmmRead { bases: b"ACGT", quals: &q, ins_gop: &q, del_gop: &q, gcp: &q };
        assert_eq!(e.compute_log10_likelihoods(&[read], &[]).len(), 0);
        // empty haplotype / empty read: likelihood 0
        let empty = PairHmmRead { bases: b"", quals: &[], ins_gop: &[], del_gop: &[], gcp: &[] };
        let out = e.compute_log10_likelihoods(&[read, empty], &[b"".as_slice(), b"ACGT".as_slice()]);
        assert_eq!(out[0], f64::NEG_INFINITY);
        assert!(out[1].is_finite() && out[1] < 0.0);
        assert_eq!(out[2], f64::NEG_INFINITY);
        assert_eq!(out[3], f64::NEG_INFINITY);
        // all-N read matches everything
        let n = PairHmmRead { bases: b"NNNN", quals: &q, ins_gop: &q, del_gop: &q, gcp: &q };
        let out = e.compute_log10_likelihoods(&[n, read], &[b"ACGT".as_slice(), b"TTTT".as_slice()]);
        assert!(same(out[0], out[1]));
        assert!(out[2] > out[3]);
        assert!(out[0] >= out[2]);
    }
}

/// Micro benchmark: `cargo test -p m2-math --release --test java_hmm -- --ignored --nocapture bench`
#[test]
#[ignore]
fn bench_pairhmm_cells_per_second() {
    use std::time::Instant;
    let mut rng = JavaRandom::new(7);
    // a Mutect2-like region: 1000 reads of 151 bases against 16 haplotypes of ~300-400 bases
    let n_reads = 1000;
    let n_haps = 16;
    let base: Vec<u8> = (0..420).map(|_| b"ACGT"[rng.next_int_bound(4) as usize]).collect();
    let haps_owned: Vec<Vec<u8>> = (0..n_haps)
        .map(|k| {
            let mut h = base[..300 + 8 * k].to_vec();
            for _ in 0..k {
                let p = rng.next_int_bound(h.len() as i32) as usize;
                h[p] = b"ACGT"[rng.next_int_bound(4) as usize];
            }
            h
        })
        .collect();
    let cases: Vec<Case> = (0..n_reads)
        .map(|_| {
            let rl = 151usize;
            let start = rng.next_int_bound(140) as usize;
            let read: Vec<u8> = (0..rl).map(|i| if rng.next_int_bound(100) == 0 { b"ACGT"[rng.next_int_bound(4) as usize] } else { base[start + i] }).collect();
            Case {
                hap: Vec::new(),
                quals: (0..rl).map(|_| if rng.next_int_bound(20) == 0 { 6 } else { 20 + rng.next_int_bound(20) as u8 }).collect(),
                ins: vec![45; rl],
                del: vec![45; rl],
                gcp: vec![10; rl],
                read,
                java: None,
                native_float: 0.0,
                native_double: 0.0,
            }
        })
        .collect();
    let reads: Vec<PairHmmRead> = cases.iter().map(|c| c.read()).collect();
    let haps: Vec<&[u8]> = haps_owned.iter().map(|h| h.as_slice()).collect();
    let cells: usize = reads.iter().map(|r| r.bases.len()).sum::<usize>() * haps.iter().map(|h| h.len()).sum::<usize>();
    eprintln!("benchmark: {n_reads} reads x {n_haps} haplotypes = {:.1} M cells per pass", cells as f64 / 1e6);

    let time = |name: &str, f: &mut dyn FnMut() -> f64| {
        let mut best = f64::INFINITY;
        let mut sum = 0.0;
        for _ in 0..3 {
            let t = Instant::now();
            sum = f();
            best = best.min(t.elapsed().as_secs_f64());
        }
        eprintln!("{name:<46} {:>8.1} M cells/s   (checksum {sum:.6})", cells as f64 / best / 1e6);
    };

    let mut literal = LoglessPairHMM::new();
    literal.initialize(151, 420);
    let filter = std::env::var("M2_BENCH_FILTER").ok();
    if filter.is_none() {
        time("LoglessPairHMM literal port (scalar, f64)", &mut || {
        let mut s = 0.0;
        for r in &reads {
            for h in &haps {
                s += literal.compute_read_likelihood_given_haplotype_log10(h, r.bases, r.quals, r.ins_gop, r.del_gop, r.gcp);
            }
        }
            s
        });
    }
    for imp in ALL_IMPLEMENTATIONS {
        for level in ALL_LEVELS {
            let mut engine = PairHMM::with_simd_level(imp, level);
            let name = format!("{imp:?} / {level:?}");
            if engine.simd_level() != level || filter.as_ref().is_some_and(|f| !name.contains(f.as_str())) {
                continue;
            }
            let mut out = vec![0.0; reads.len() * haps.len()];
            time(&format!("PairHMM {name}"), &mut || {
                engine.compute_log10_likelihoods_into(&reads, &haps, &mut out);
                out.iter().sum()
            });
        }
    }
}
