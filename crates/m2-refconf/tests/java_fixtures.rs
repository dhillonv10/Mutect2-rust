//! Differential test of the reference-confidence likelihood ratio against the real GATK 4.6.1.0 code.
//! Fixture: `tests/data/llr_af_prior.txt`, produced by `tests/data/java/LlrGen.java` (see its header).

use m2_refconf::SomaticReferenceConfidenceModel;

#[test]
fn log_likelihood_ratio_vs_java() {
    let text = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/llr_af_prior.txt")).unwrap();
    let mut n = 0;
    let mut with_prior = 0;
    for line in text.lines() {
        let f: Vec<&str> = line.split(' ').collect();
        let min_af = f64::from_bits(u64::from_str_radix(f[0], 16).unwrap());
        let n_ref: usize = f[1].parse().unwrap();
        let want = u64::from_str_radix(f[2], 16).unwrap();
        let quals: Vec<u8> = f[3..].iter().map(|x| x.parse().unwrap()).collect();
        let mut model = SomaticReferenceConfidenceModel::new(min_af);
        let got = model.log_likelihood_ratio(n_ref, &quals);
        assert_eq!(got.to_bits(), want, "line {}: minAF {min_af} nRef {n_ref} nAlt {}: {got} vs {}", n + 1, quals.len(), f64::from_bits(want));
        if min_af != 0.0 { with_prior += 1; }
        n += 1;
    }
    assert_eq!(n, 1500);
    assert!(with_prior > 1000);
}
