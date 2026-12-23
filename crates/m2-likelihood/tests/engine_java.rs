//! Differential test of the likelihood engine on synthetic data against the real GATK 4.6.1.0
//! `PairHMMLikelihoodCalculationEngine` (LOGLESS_CACHING) with default and non-default arguments, reads with
//! BI/BD tags, extreme qualities and mapping qualities; and of `findTandemRepeatUnits`.
//! Fixture: `tests/data/enggen.txt` from `tests/data/java/EngGen.java`.

use m2_core::haplotype::Haplotype;
use m2_core::types::{CigarElement, CigarOp, Read};
use m2_likelihood::engine::{EngineScratch, find_tandem_repeat_units};
use m2_likelihood::kernel::ProcessedRead;
use m2_likelihood::*;
use std::io::{BufRead, BufReader};

fn hex(s: &str) -> f64 { f64::from_bits(u64::from_str_radix(s, 16).unwrap()) }
fn fastq(s: &str) -> Vec<u8> { s.bytes().map(|b| b - 33).collect() }

#[test]
fn engine_vs_java() {
    let p = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/enggen.txt");
    let mut lines = BufReader::new(std::fs::File::open(p).unwrap()).lines().map(|l| l.unwrap());
    let mut n_tandem = 0;
    let mut n_cases = 0;
    let mut n_values = 0usize;
    let mut n_exact = 0usize;
    let mut max_diff = 0.0f64;
    let mut n_filtered = 0usize;
    let mut scratch = EngineScratch::default();
    let mut line = lines.next().unwrap();
    loop {
        if line == "DONE" { break; }
        let v: Vec<&str> = line.split(' ').collect();
        if v[0] == "T" {
            let s = v[1].as_bytes();
            for off in 0..s.len() {
                let (unit, rl) = find_tandem_repeat_units(s, off);
                assert_eq!(std::str::from_utf8(&s[unit]).unwrap(), v[2 + 2 * off], "unit of {} at {off}", v[1]);
                assert_eq!(rl, v[3 + 2 * off].parse::<i32>().unwrap(), "repeat length of {} at {off}", v[1]);
            }
            n_tandem += 1;
            line = lines.next().unwrap();
            continue;
        }
        assert_eq!(v[0], "CASE");
        let case = v[1];
        let params = LikelihoodParams {
            pair_hmm: PairHmmImpl::JavaExact,
            constant_gcp: v[2].parse().unwrap(),
            phred_scaled_global_read_mismapping_rate: v[3].parse().unwrap(),
            pcr_error_model: match v[4] { "NONE" => PcrErrorModel::None, "HOSTILE" => PcrErrorModel::Hostile, "AGGRESSIVE" => PcrErrorModel::Aggressive, "CONSERVATIVE" => PcrErrorModel::Conservative, o => panic!("{o}") },
            base_quality_score_threshold: v[5].parse().unwrap(),
            expected_error_rate_per_base: hex(v[6]),
            symmetrically_normalize_alleles_to_reference: v[7] == "1",
            disable_cap_read_qualities_to_map_q: v[8] == "1",
            ..Default::default()
        };
        let n_haps: usize = v[9].parse().unwrap();
        let n_samples: usize = v[10].parse().unwrap();
        let mut haps = Vec::new();
        for _ in 0..n_haps {
            let l = lines.next().unwrap();
            let h: Vec<&str> = l.split(' ').collect();
            haps.push(Haplotype::new(h[2].as_bytes(), h[1] == "1"));
        }
        let mut reads: Vec<Vec<Read>> = Vec::new();
        for s in 0..n_samples {
            let l = lines.next().unwrap();
            let n: usize = l.strip_prefix("S ").unwrap().parse().unwrap();
            let mut rs = Vec::new();
            for i in 0..n {
                let l = lines.next().unwrap();
                let r: Vec<&str> = l.split(' ').collect();
                let bases = r[2].as_bytes().to_vec();
                rs.push(Read {
                    name: format!("r{s}_{i}"), flags: 0, tid: 0, start: 1000, mapq: r[1].parse::<u32>().unwrap() as u8,
                    cigar: vec![CigarElement::new(bases.len() as u32, CigarOp::M)], quals: fastq(r[3]), bases,
                    mate_tid: -1, mate_start: 0, tlen: 0, sample: s as u16, read_group: 0,
                    base_ins_quals: if r[4] == "*" { None } else { Some(fastq(r[4])) },
                    base_del_quals: if r[5] == "*" { None } else { Some(fastq(r[5])) },
                    id: i as u64, _reserved: (),
                });
            }
            reads.push(rs);
        }
        let engine = PairHmmLikelihoodCalculationEngine::new(&params);
        let res = engine.compute_read_likelihoods(&haps, reads, &mut scratch);
        assert!(!res.is_natural_log());
        let mut processed = ProcessedRead::default();
        for s in 0..n_samples {
            let l = lines.next().unwrap();
            let n: usize = l.strip_prefix("OUT ").unwrap().parse().unwrap();
            assert_eq!(res.sample_evidence_count(s), n, "case {case} sample {s}: surviving reads");
            let m = res.sample_matrix(s);
            for r in 0..n {
                let l = lines.next().unwrap();
                let o: Vec<&str> = l.split(' ').collect();
                let read = &m.evidence()[r];
                assert_eq!(read.id, o[1].parse::<u64>().unwrap(), "case {case} sample {s}: read order");
                engine.modify_read_qualities(read, &mut processed);
                assert_eq!(processed.quals, fastq(o[2]), "case {case} sample {s} read {r}: HMM base qualities");
                for a in 0..n_haps {
                    let e = hex(o[3 + a]);
                    let g = m.get(a, r);
                    n_values += 1;
                    if e.to_bits() == g.to_bits() { n_exact += 1; }
                    let d = (e - g).abs();
                    if d > max_diff { max_diff = d; }
                    assert!(d <= 1e-9, "case {case} sample {s} read {r} allele {a}: got {g} expected {e}");
                }
            }
            let l = lines.next().unwrap();
            let exp: Vec<u64> = l.split(' ').skip(1).map(|x| x.parse().unwrap()).collect();
            let got: Vec<u64> = res.filtered_sample_evidence(s).iter().map(|r| r.id).collect();
            assert_eq!(got, exp, "case {case} sample {s}: filtered reads");
            n_filtered += exp.len();
        }
        n_cases += 1;
        line = lines.next().unwrap();
    }
    eprintln!("tandem strings {n_tandem}, cases {n_cases}, values {n_values} (bit exact {n_exact}, max abs diff {max_diff:e}), filtered reads {n_filtered}");
    assert!(n_tandem > 100 && n_cases > 100 && n_values > 1000 && n_filtered > 100);
}
