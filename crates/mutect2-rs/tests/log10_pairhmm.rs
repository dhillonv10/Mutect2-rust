//! `--pair-hmm-implementation EXACT` / `ORIGINAL` (`Log10PairHMM`): every result must equal GATK's bit for bit.
//!
//! `tests/data/hmm/log10_pairhmm.tsv` was written by `Log10Dump.java` (same directory) running GATK 4.6.1.0's
//! `Log10PairHMM(true)` and `Log10PairHMM(false)` on 400 pseudo-random read / haplotype pairs, each on one
//! instance called in sequence, as `PairHMM.computeLog10Likelihoods` calls it. Columns: haplotype, read, base
//! qualities, insertion and deletion gap-open penalties, gap continuation penalties (hex), then the raw bits of
//! the EXACT and of the ORIGINAL result.

use m2_math::log10_pairhmm::{JvmMath, Log10Scratch, log10_pair_hmm, set_jvm_math};
use std::path::Path;

fn unhex(s: &str) -> Vec<u8> {
    (0..s.len() / 2).map(|i| u8::from_str_radix(&s[2 * i..2 * i + 2], 16).unwrap()).collect()
}

#[test]
fn log10_pair_hmm_equals_gatk_bit_for_bit() {
    if !m2_filter::jintrinsics::JVM_EXACT_INTRINSICS {
        eprintln!("skipped: Math.log10 / Math.pow are only reproduced bit for bit on x86-64 Linux");
        return;
    }
    set_jvm_math(JvmMath { log10: m2_filter::jmath::log10, pow: m2_filter::jmath::pow, log1p: m2_filter::jmath::log1p });
    let text = std::fs::read_to_string(Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/hmm/log10_pairhmm.tsv")).unwrap();
    let mut scratch = Log10Scratch::default();
    let (mut n, mut differing) = (0, 0);
    for (i, line) in text.lines().enumerate() {
        let f: Vec<&str> = line.split('\t').collect();
        assert_eq!(f.len(), 8, "line {i}");
        let (hap, read) = (f[0].as_bytes(), f[1].as_bytes());
        let (q, ins, del, gcp) = (unhex(f[2]), unhex(f[3]), unhex(f[4]), unhex(f[5]));
        for (exact, expected) in [(true, f[6]), (false, f[7])] {
            let r = log10_pair_hmm(exact, hap, read, &q, &ins, &del, &gcp, &mut scratch);
            assert_eq!(format!("{:016x}", r.to_bits()), expected, "line {i}, exact = {exact}: {r}");
        }
        n += 1;
        differing += (f[6] != f[7]) as usize;
    }
    assert_eq!(n, 400);
    // the two implementations are told apart by the fixture
    assert!(differing > 300, "{differing}");
}
