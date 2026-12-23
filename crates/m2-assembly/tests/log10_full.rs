//! Exhaustive check of `java_log10_int` against a table produced by Java's `Math.log10` (big-endian f64 bits for
//! n = 0..N). Ignored by default: set M2_LOG10_TABLE to the table file.
use m2_assembly::javamath::java_log10_int;

#[test]
#[ignore]
fn log10_matches_java_table() {
    let path = std::env::var("M2_LOG10_TABLE").expect("set M2_LOG10_TABLE");
    let data = std::fs::read(path).unwrap();
    let mut bad = 0;
    for (n, chunk) in data.chunks_exact(8).enumerate() {
        let want = u64::from_be_bytes(chunk.try_into().unwrap());
        let got = java_log10_int(n as i32).to_bits();
        if want != got { bad += 1; if bad < 10 { eprintln!("n={n} want {want:x} got {got:x}"); } }
    }
    assert_eq!(bad, 0);
}
