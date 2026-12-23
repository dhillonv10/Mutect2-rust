//! Differential test of `AlleleLikelihoods` / `Fragment` against the real GATK 4.6.1.0 classes.
//! Fixture: `tests/data/algen.txt`, produced by `tests/data/java/AlGen.java` (see its header).

mod common;
use m2_core::types::{CigarElement, CigarOp, Loc, Read};
use m2_likelihood::*;
use std::io::{BufRead, BufReader};

#[derive(Clone, Debug, PartialEq)]
struct A { is_ref: bool, id: usize }
impl Allele for A { fn is_reference(&self) -> bool { self.is_ref } }

fn hex(s: &str) -> f64 { f64::from_bits(u64::from_str_radix(s, 16).unwrap()) }

struct Lines { it: std::io::Lines<BufReader<std::fs::File>>, peeked: Option<String>, line_no: usize }
impl Lines {
    fn next(&mut self) -> String {
        self.line_no += 1;
        if let Some(p) = self.peeked.take() { return p; }
        self.it.next().expect("unexpected end of fixture").unwrap()
    }
    fn expect_tag(&mut self, tag: &str) -> Vec<String> {
        let l = self.next();
        let mut v: Vec<String> = l.split(' ').map(String::from).collect();
        assert_eq!(v[0], tag, "line {}: {l}", self.line_no);
        v.remove(0);
        v
    }
}

fn read_matrix(lines: &mut Lines, n_alleles: usize, counts: &[usize]) -> Vec<Vec<f64>> {
    counts.iter().map(|&n| {
        let mut v = Vec::with_capacity(n_alleles * n);
        for _ in 0..n_alleles {
            let row = lines.expect_tag("V");
            assert_eq!(row.len(), n);
            v.extend(row.iter().map(|x| hex(x)));
        }
        v
    }).collect()
}

fn assert_matrix<E, AL>(lk: &AlleleLikelihoods<E, AL>, expected: &[Vec<f64>], what: &str, case: usize) {
    for s in 0..lk.number_of_samples() {
        let got = lk.sample_values(s);
        assert_eq!(got.len(), expected[s].len(), "case {case} {what} sample {s}: size");
        for (i, (g, e)) in got.iter().zip(&expected[s]).enumerate() {
            assert_eq!(g.to_bits(), e.to_bits(), "case {case} {what} sample {s} value {i}: got {g} expected {e}");
        }
    }
}

fn check_best(lines: &mut Lines, got: &[BestAllele], ids: impl Fn(usize, usize) -> usize, what: &str, case: usize) {
    for b in got {
        let v = lines.expect_tag("B");
        let exp_allele: i64 = v[2].parse().unwrap();
        let exp_second: i64 = v[3].parse().unwrap();
        let ctx = format!("case {case} {what} sample {} evidence {}", b.sample_index, b.evidence_index);
        assert_eq!(b.sample_index, v[0].parse::<usize>().unwrap(), "{ctx}");
        assert_eq!(ids(b.sample_index, b.evidence_index), v[1].parse::<usize>().unwrap(), "{ctx}");
        assert_eq!(b.allele_index.map(|x| x as i64).unwrap_or(-1), exp_allele, "{ctx}: best allele");
        assert_eq!(b.second_best_allele_index.map(|x| x as i64).unwrap_or(-1), exp_second, "{ctx}: second best allele");
        assert_eq!(b.likelihood.to_bits(), hex(&v[4]).to_bits(), "{ctx}: likelihood");
        assert_eq!(b.second_best_likelihood.to_bits(), hex(&v[5]).to_bits(), "{ctx}: second likelihood");
        assert_eq!(b.confidence.to_bits(), hex(&v[6]).to_bits(), "{ctx}: confidence");
        assert_eq!(b.is_informative(), v[7] == "1", "{ctx}: informative");
    }
    lines.expect_tag("BEND");
}

fn run(path: &std::path::Path) -> usize {
    let mut lines = Lines { it: BufReader::with_capacity(1 << 20, std::fs::File::open(path).unwrap()).lines(), peeked: None, line_no: 0 };
    let mut n_cases = 0;
    loop {
        let l = lines.next();
        if l == "DONE" { break; }
        let h: Vec<&str> = l.split(' ').collect();
        assert_eq!(h[0], "CASE");
        let case: usize = h[1].parse().unwrap();
        let n_samples: usize = h[2].parse().unwrap();
        let n_alleles: usize = h[3].parse().unwrap();
        let ref_idx: i64 = h[4].parse().unwrap();
        let alleles: Vec<A> = (0..n_alleles).map(|i| A { is_ref: i as i64 == ref_idx, id: i }).collect();
        let mut evidence: Vec<Vec<Read>> = Vec::new();
        for s in 0..n_samples {
            let n: usize = lines.expect_tag("E")[0].parse().unwrap();
            let mut l = Vec::with_capacity(n);
            for i in 0..n {
                let v = lines.expect_tag("R");
                let len: usize = v[3].parse().unwrap();
                l.push(Read {
                    name: v[0].clone(), flags: v[1].parse().unwrap(), tid: 0, start: v[2].parse().unwrap(), mapq: 60,
                    cigar: vec![CigarElement::new(len as u32, CigarOp::M)], bases: vec![b'A'; len], quals: vec![30; len],
                    mate_tid: -1, mate_start: 0, tlen: 0, sample: s as u16, read_group: 0, base_ins_quals: None, base_del_quals: None, id: i as u64, _reserved: (),
                });
            }
            evidence.push(l);
        }
        let counts: Vec<usize> = evidence.iter().map(Vec::len).collect();
        let values = read_matrix(&mut lines, n_alleles, &counts);
        let make = || {
            let mut lk = AlleleLikelihoods::new(alleles.clone(), evidence.clone());
            for s in 0..n_samples {
                let mut m = lk.sample_matrix_mut(s);
                for a in 0..n_alleles { for r in 0..counts[s] { m.set(a, r, values[s][a * counts[s] + r]); } }
            }
            lk
        };
        assert_eq!(make().index_of_reference(), if ref_idx < 0 { None } else { Some(ref_idx as usize) });

        // normalizeLikelihoods
        for _ in 0..2 {
            let v = lines.expect_tag("NORM");
            let mut lk = make();
            lk.normalize_likelihoods(hex(&v[0]), v[1] == "1");
            let exp = read_matrix(&mut lines, n_alleles, &counts);
            assert_matrix(&lk, &exp, "normalize", case);
        }
        // bestAllelesBreakingTies
        for _ in 0..4 {
            let v = lines.expect_tag("BEST");
            let natural = v[0] == "1";
            let custom = v[1] == "1";
            let prio: Vec<f64> = v[2..].iter().map(|x| hex(x)).collect();
            let mut lk = make();
            if natural { lk.switch_to_natural_log(); }
            let best = if custom { lk.best_alleles_breaking_ties_with(|a| prio[a.id]) } else { lk.best_alleles_breaking_ties() };
            assert_eq!(best.len(), lk.evidence_count());
            check_best(&mut lines, &best, |s, r| lk.sample_evidence(s)[r].id as usize, "best", case);
            // per-sample variants agree with the all-sample ones
            let mut cat = Vec::new();
            for s in 0..n_samples {
                cat.extend(if custom { lk.best_alleles_breaking_ties_for_sample_with(s, |a| prio[a.id]) } else { lk.best_alleles_breaking_ties_for_sample(s) });
            }
            assert_eq!(cat, best);
            if natural {
                let exp = read_matrix(&mut lines, n_alleles, &counts);
                assert_matrix(&lk, &exp, "switchToNaturalLog", case);
            }
        }
        // marginalize
        {
            let v = lines.expect_tag("MARG");
            let n_new: usize = v[0].parse().unwrap();
            let mut p = 1;
            let mut map = Vec::new();
            for b in 0..n_new {
                let is_ref = v[p] == "1";
                let k: usize = v[p + 1].parse().unwrap();
                let olds: Vec<usize> = v[p + 2..p + 2 + k].iter().map(|x| x.parse().unwrap()).collect();
                p += 2 + k;
                map.push((A { is_ref, id: b }, olds));
            }
            let lk = make();
            let m = lk.marginalize(map);
            assert_eq!(m.number_of_alleles(), n_new);
            let exp = read_matrix(&mut lines, n_new, &counts);
            assert_matrix(&m, &exp, "marginalize", case);
            let best = m.best_alleles_breaking_ties();
            check_best(&mut lines, &best, |s, r| m.sample_evidence(s)[r].id as usize, "marginalized best", case);
        }
        // groupEvidence
        {
            let v = lines.expect_tag("GROUP");
            let mut lk = make();
            if v[0] == "1" { lk.switch_to_natural_log(); }
            let mut g = lk.group_reads_into_fragments();
            assert_eq!(g.is_natural_log(), v[0] == "1");
            let mut new_counts = Vec::new();
            for s in 0..n_samples {
                let n: usize = lines.expect_tag("G")[0].parse().unwrap();
                new_counts.push(n);
                assert_eq!(g.sample_evidence_count(s), n, "case {case} group sample {s}: number of fragments");
                for (i, f) in g.sample_evidence(s).iter().enumerate() {
                    let v = lines.expect_tag("F");
                    let exp_reads: Vec<u64> = v[2..].iter().map(|x| x.parse().unwrap()).collect();
                    let got_reads: Vec<u64> = f.reads.iter().map(|r| r.id).collect();
                    assert_eq!(got_reads, exp_reads, "case {case} group sample {s} fragment {i}: reads (order of fragments / members)");
                    assert_eq!((f.get_start(), f.get_end()), (v[0].parse().unwrap(), v[1].parse().unwrap()), "case {case} group sample {s} fragment {i}: interval");
                }
            }
            let exp = read_matrix(&mut lines, n_alleles, &new_counts);
            assert_matrix(&g, &exp, "groupEvidence", case);
            // the generic entry point gives the same result
            let g2 = lk.group_evidence(|r: &Read| r.name.clone(), |m| Fragment::create_and_avoid_failure(m));
            for s in 0..n_samples {
                assert_eq!(g2.sample_values(s), g.sample_values(s));
                let a: Vec<u64> = g2.sample_evidence(s).iter().map(|f| f.reads[0].id).collect();
                let b: Vec<u64> = g.sample_evidence(s).iter().map(|f| f.reads[0].id).collect();
                assert_eq!(a, b);
            }
            lines.expect_tag("GRETAIN");
            let iv = Loc::new(0, 1100, 1150);
            g.retain_evidence(|f| f.loc().overlaps(&iv));
            let mut kept_counts = Vec::new();
            for s in 0..n_samples {
                let v = lines.expect_tag("G");
                let exp: Vec<u64> = v.iter().filter(|x| !x.is_empty()).map(|x| x.parse().unwrap()).collect();
                let got: Vec<u64> = g.sample_evidence(s).iter().map(|f| f.reads[0].id).collect();
                assert_eq!(got, exp, "case {case} retain fragments sample {s}");
                kept_counts.push(exp.len());
            }
            let exp = read_matrix(&mut lines, n_alleles, &kept_counts);
            assert_matrix(&g, &exp, "retain fragments", case);
        }
        // filterPoorlyModeledEvidence + retainEvidence
        {
            let v = lines.expect_tag("FILTER");
            let scale = hex(&v[0]);
            let mut lk = make();
            lk.filter_poorly_modeled_evidence(|r| -scale * (r.start % 7) as f64);
            for (tag, pred) in [("FILTER", None), ("RETAIN", Some(()))] {
                if pred.is_some() {
                    lines.expect_tag("RETAIN");
                    lk.retain_evidence(|r| r.start % 3 != 0);
                }
                let mut kept_counts = Vec::new();
                for s in 0..n_samples {
                    let v = lines.expect_tag("K");
                    let exp: Vec<u64> = v.iter().filter(|x| !x.is_empty()).map(|x| x.parse().unwrap()).collect();
                    let got: Vec<u64> = lk.sample_evidence(s).iter().map(|r| r.id).collect();
                    assert_eq!(got, exp, "case {case} {tag} kept sample {s}");
                    kept_counts.push(exp.len());
                }
                for s in 0..n_samples {
                    let v = lines.expect_tag("X");
                    let exp: Vec<u64> = v.iter().filter(|x| !x.is_empty()).map(|x| x.parse().unwrap()).collect();
                    let got: Vec<u64> = lk.filtered_sample_evidence(s).iter().map(|r| r.id).collect();
                    assert_eq!(got, exp, "case {case} {tag} filtered sample {s}");
                }
                let exp = read_matrix(&mut lines, n_alleles, &kept_counts);
                assert_matrix(&lk, &exp, tag, case);
                assert_eq!(lk.evidence_count(), kept_counts.iter().sum::<usize>());
            }
        }
        n_cases += 1;
    }
    n_cases
}

#[test]
fn allele_likelihoods_vs_java() {
    let p = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/algen.txt");
    let n = run(&p);
    assert!(n >= 30);
}

/// Larger fixture (600 cases, samples of up to 700 reads with engineered HashMap collisions); skipped if absent.
#[test]
#[ignore = "needs the large fixture outside the repository"]
fn allele_likelihoods_vs_java_big() {
    let p = common::big_fixture_dir().join("algen_big.txt");
    if !p.exists() { eprintln!("{} not found; skipped", p.display()); return; }
    let n = run(&p);
    eprintln!("{n} cases");
    assert!(n >= 100);
}
