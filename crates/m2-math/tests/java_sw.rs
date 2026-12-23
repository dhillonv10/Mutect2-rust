//! Smith-Waterman differential tests against `SmithWatermanJavaAligner` (and the GKL native aligner).
mod common;
use common::*;
use m2_core::types::cigar_to_string;
use m2_math::sw::*;

fn strategy(s: &str) -> SWOverhangStrategy {
    match s {
        "SOFTCLIP" => SWOverhangStrategy::SoftClip,
        "INDEL" => SWOverhangStrategy::Indel,
        "LEADING_INDEL" => SWOverhangStrategy::LeadingIndel,
        "IGNORE" => SWOverhangStrategy::Ignore,
        _ => panic!("{s}"),
    }
}

#[test]
fn sw_matches_java_and_native() {
    let text = data("sw.txt");
    let mut aligner = SmithWatermanAligner::new();
    let (mut n, mut n_native_same, mut n_native_diff_ignore, mut shortcut) = (0, 0, 0, 0);
    let mut per_strategy = std::collections::BTreeMap::new();
    for line in text.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let (r, a) = (f[0].as_bytes(), f[1].as_bytes());
        let p: Vec<i32> = pis(f[2]);
        let params = SWParameters::new(p[0], p[1], p[2], p[3]);
        let strat = strategy(f[3]);
        let reference = align_reference(r, a, &params, strat);
        let fast = aligner.align(r, a, &params, strat);
        let one_shot = align(r, a, &params, strat);
        let got = format!("{},{}", cigar_to_string(&fast.cigar), fast.alignment_offset);
        assert_eq!(format!("{},{}", cigar_to_string(&reference.cigar), reference.alignment_offset), f[4], "reference impl vs Java: {line}");
        assert_eq!(got, f[4], "fast impl vs Java: {line}");
        assert_eq!(one_shot, fast);
        if (strat == SWOverhangStrategy::SoftClip || strat == SWOverhangStrategy::Ignore) && last_index_of(r, a) >= 0 {
            shortcut += 1;
        }
        if f[5] == got {
            n_native_same += 1;
        } else {
            // the only GKL deviation: trailing overhang reported as S under IGNORE
            assert_eq!(strat, SWOverhangStrategy::Ignore, "native differs outside IGNORE: {line}");
            assert!(f[5].split(',').next().unwrap().ends_with('S'));
            n_native_diff_ignore += 1;
        }
        *per_strategy.entry(f[3].to_string()).or_insert(0) += 1;
        n += 1;
    }
    eprintln!("[sw] {n} cases {per_strategy:?}; exact-match shortcut taken {shortcut}; identical to GKL native {n_native_same}; GKL IGNORE trailing-clip quirk {n_native_diff_ignore}");
    assert_eq!(n, 3600);
}

#[test]
fn named_parameter_sets() {
    assert_eq!(DANGLING_END_SW_PARAMETERS, SWParameters::new(25, -50, -110, -6));
    assert_eq!(HAPLOTYPE_TO_REFERENCE_SW_PARAMETERS, SWParameters::new(200, -150, -260, -11));
    assert_eq!(READ_TO_HAPLOTYPE_SW_PARAMETERS, SWParameters::new(10, -15, -30, -5));
    assert_eq!(ORIGINAL_DEFAULT, SWParameters::new(3, -1, -4, -3));
}

#[test]
fn last_index_of_semantics() {
    assert_eq!(last_index_of(b"ACGTACGT", b"ACG"), 4);
    assert_eq!(last_index_of(b"ACGTACGT", b"ACGTACGT"), 0);
    assert_eq!(last_index_of(b"ACGTACGT", b"ACGTACGTA"), -1);
    assert_eq!(last_index_of(b"ACGTACGT", b"TT"), -1);
    assert_eq!(last_index_of(b"AAAA", b"A"), 3);
}

/// Random stress: production aligner == literal transcription, with buffer reuse across very different sizes.
#[test]
fn fast_equals_reference_random() {
    let mut rng = m2_math::random::JavaRandom::new(99);
    let mut aligner = SmithWatermanAligner::new();
    let strategies = [SWOverhangStrategy::SoftClip, SWOverhangStrategy::Indel, SWOverhangStrategy::LeadingIndel, SWOverhangStrategy::Ignore];
    let params = [ORIGINAL_DEFAULT, STANDARD_NGS, NEW_SW_PARAMETERS, ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS, SWParameters::new(1, 0, 0, 0), SWParameters::new(2, -3, -1, -1)];
    for it in 0..3000 {
        let alphabet = if it % 5 == 0 { 2 } else { 4 };
        let rl = 1 + rng.next_int_bound(if it % 100 == 0 { 600 } else { 60 }) as usize;
        let al = 1 + rng.next_int_bound(if it % 100 == 1 { 600 } else { 60 }) as usize;
        let r: Vec<u8> = (0..rl).map(|_| b"ACGT"[rng.next_int_bound(alphabet) as usize]).collect();
        let a: Vec<u8> = if it % 3 == 0 {
            (0..al).map(|_| b"ACGT"[rng.next_int_bound(alphabet) as usize]).collect()
        } else {
            // mutated copy of a window of r
            let s = rng.next_int_bound(rl as i32) as usize;
            let mut v = Vec::new();
            for &b in &r[s..] {
                match rng.next_int_bound(20) {
                    0 => v.push(b"ACGT"[rng.next_int_bound(4) as usize]),
                    1 => {}
                    2 => {
                        v.push(b);
                        v.push(b)
                    }
                    _ => v.push(b),
                }
            }
            if v.is_empty() {
                v.push(b'A');
            }
            v
        };
        let p = params[rng.next_int_bound(params.len() as i32) as usize];
        for s in strategies {
            let want = align_reference(&r, &a, &p, s);
            // portable, AVX2 and best-available kernels must all agree with the literal port
            for level in 0..3u8 {
                aligner.set_max_simd_level(level);
                assert_eq!(aligner.align(&r, &a, &p, s), want, "level {level} {:?} {:?} {p:?} {s:?}", String::from_utf8_lossy(&r), String::from_utf8_lossy(&a));
            }
        }
    }
}

/// Micro benchmark (same workload as `tests/java/Bench.java`):
/// `cargo test -p m2-math --release --test java_sw -- --ignored --nocapture bench`
#[test]
#[ignore]
fn bench_smith_waterman() {
    use m2_math::random::JavaRandom;
    use std::time::Instant;
    let mut r = JavaRandom::new(11);
    let n = 2000;
    let mut pairs = Vec::new();
    let mut cells = 0.0;
    for _ in 0..n {
        let rl = 300 + r.next_int_bound(200) as usize;
        let reference: Vec<u8> = (0..rl).map(|_| b"ACGT"[r.next_int_bound(4) as usize]).collect();
        let del = 50 + r.next_int_bound(rl as i32 - 100) as usize;
        let mut alt = vec![0u8; rl - 5];
        for j in 0..alt.len() {
            alt[j] = reference[if j < del { j } else { j + 5 }];
            if r.next_int_bound(100) == 0 {
                alt[j] = b"ACGT"[r.next_int_bound(4) as usize];
            }
        }
        cells += (rl * alt.len()) as f64;
        pairs.push((reference, alt));
    }
    eprintln!("SW workload: {n} alignments, {:.1} M cells per pass", cells / 1e6);
    let mut aligner = SmithWatermanAligner::new();
    let run = |name: &str, f: &mut dyn FnMut(&[u8], &[u8]) -> SWAlignment| {
        let mut best = f64::INFINITY;
        let mut chk = 0i64;
        for _ in 0..4 {
            let t = Instant::now();
            chk = 0;
            for (a, b) in &pairs {
                let x = f(a, b);
                chk += x.alignment_offset as i64 + x.cigar.len() as i64;
            }
            best = best.min(t.elapsed().as_secs_f64());
        }
        eprintln!("{name:<44} {:>8.1} M cells/s (checksum {chk})", cells / best / 1e6);
    };
    for level in 0..2u8 {
        let mut capped = SmithWatermanAligner::new();
        capped.set_max_simd_level(level);
        run(["SmithWatermanAligner capped to portable code", "SmithWatermanAligner capped to AVX2"][level as usize], &mut |a, b| capped.align(a, b, &NEW_SW_PARAMETERS, SWOverhangStrategy::SoftClip));
    }
    run("align_reference (literal port)", &mut |a, b| align_reference(a, b, &NEW_SW_PARAMETERS, SWOverhangStrategy::SoftClip));
    run("SmithWatermanAligner (anti-diagonal SIMD)", &mut |a, b| aligner.align(a, b, &NEW_SW_PARAMETERS, SWOverhangStrategy::SoftClip));
}
