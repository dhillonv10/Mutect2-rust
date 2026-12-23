//! Bit-exactness of the commons-math / JDK ports against values produced by the real GATK jar
//! (tests/java/MathFixture.java -> tests/data/java_math.tsv.gz).

use m2_filter::{cmath, fastmath, jmath};
use std::collections::BTreeMap;
use std::io::{BufRead, BufReader};

fn f(h: &str) -> f64 {
    f64::from_bits(u64::from_str_radix(h, 16).unwrap())
}

#[test]
fn java_math_fixture_is_bit_exact() {
    // M2F_JAVA_MATH_FIXTURE: run against a larger file produced by tests/java/MathFixture.java
    let path = std::env::var("M2F_JAVA_MATH_FIXTURE").unwrap_or_else(|_| concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/java_math.tsv.gz").to_string());
    let r = BufReader::new(flate2::read::MultiGzDecoder::new(std::fs::File::open(path).unwrap()));
    let mut stats: BTreeMap<String, (usize, usize)> = BTreeMap::new();
    let mut examples: Vec<String> = Vec::new();
    for line in r.lines() {
        let line = line.unwrap();
        let p: Vec<&str> = line.split('\t').collect();
        let name = p[0];
        let ok = match name {
            "to_string" => jmath::double_to_string(f(p[1])) == p[2],
            "fmt" => {
                let v = f(p[1]);
                format!("{} {} {}", m2_genotype::javafmt::format_fixed(v, 4), m2_genotype::javafmt::format_fixed(v, 2), m2_genotype::javafmt::format_fixed(v, 3)) == p[2]
            }
            _ => {
                let a: Vec<f64> = p[1..p.len() - 1].iter().map(|h| f(h)).collect();
                let want = f(p[p.len() - 1]);
                let got = match name {
                    "fm_log" => fastmath::log(a[0]),
                    "fm_exp" => fastmath::exp(a[0]),
                    "fm_log1p" => fastmath::log1p(a[0]),
                    "log_gamma" => cmath::log_gamma(a[0]),
                    "digamma" => cmath::digamma(a[0]),
                    "gamma" => cmath::gamma(a[0]),
                    "log_beta" => cmath::log_beta(a[0], a[1]),
                    "reg_beta" => cmath::regularized_beta(a[0], a[1], a[2]),
                    "binom_coef_log" => cmath::binomial_coefficient_log(a[0] as i32, a[1] as i32),
                    "binom_logp" => cmath::BinomialDistribution::new(a[0] as i32, a[2]).log_probability(a[1] as i32),
                    "binom_p" => cmath::BinomialDistribution::new(a[0] as i32, a[2]).probability(a[1] as i32),
                    "binom_cdf" => cmath::BinomialDistribution::new(a[0] as i32, a[2]).cumulative_probability(a[1] as i32),
                    "betabinom_logp" => cmath::beta_binomial_log_probability(a[0], a[1], a[2] as i32, a[3] as i32),
                    "brent" => {
                        let (c, s, q) = (a[0], a[1], a[2]);
                        cmath::brent_argmax(|x| -(x - c).abs() * q - (x - c) * (x - c) / s + java_sin(x) * q, 0.01, 100.0, 1.0, 0.01, 0.01, 100)
                    }
                    "jm_log" => jmath::log(a[0]),
                    "jm_exp" => jmath::exp(a[0]),
                    "jm_log10" => jmath::log10(a[0]),
                    "jm_pow" => jmath::pow(a[0], a[1]),
                    "jm_log1p" => jmath::log1p(a[0]),
                    "jm_expm1" => jmath::expm1(a[0]),
                    "round3" => jmath::round_to_n_decimal_places(a[0], 3),
                    "round2" => jmath::round_to_n_decimal_places(a[0], 2),
                    other => panic!("unknown fixture function {other}"),
                };
                got.to_bits() == want.to_bits() || (got.is_nan() && want.is_nan())
            }
        };
        let e = stats.entry(name.to_string()).or_insert((0, 0));
        e.0 += 1;
        if !ok {
            e.1 += 1;
            if examples.len() < 20 {
                examples.push(line.clone());
            }
        }
    }
    let mut bad = 0;
    for (k, (n, miss)) in &stats {
        println!("{k:16} {n:6} cases, {miss} mismatches");
        // "brent" evaluates Math.sin inside the objective, which is not part of the port
        // the four HotSpot intrinsics are only reproduced exactly where the Intel LIBM code is linked in
        let exact = k != "brent" && (m2_filter::jintrinsics::JVM_EXACT_INTRINSICS || !matches!(k.as_str(), "jm_log" | "jm_exp" | "jm_log10" | "jm_pow"));
        if exact {
            bad += miss;
        }
    }
    assert!(bad == 0, "mismatches: {examples:#?}");
    assert!(!stats.contains_key("brent") || stats["brent"].1 * 20 <= stats["brent"].0, "brent: too many mismatches {:?}", stats["brent"]);
}

fn java_sin(x: f64) -> f64 {
    x.sin()
}
