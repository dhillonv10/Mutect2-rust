//! Differential test of `AlleleLikelihoods::add_non_reference_allele` against the real GATK 4.6.1.0 class.
//! Fixture: `tests/data/nonref.txt`, produced by `tests/data/java/NonRefGen.java` (see its header).

use m2_likelihood::*;

#[derive(Clone, Debug, PartialEq)]
struct A { is_ref: bool, id: usize }
impl Allele for A { fn is_reference(&self) -> bool { self.is_ref } }

fn row(line: &str, tag: &str) -> Vec<u64> {
    let mut it = line.split(' ');
    assert_eq!(it.next(), Some(tag), "{line}");
    it.map(|x| u64::from_str_radix(x, 16).unwrap()).collect()
}

#[test]
fn add_non_reference_allele_vs_java() {
    let text = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/nonref.txt")).unwrap();
    let mut lines = text.lines();
    let (mut cases, mut nan, mut cells) = (0, 0, 0);
    while let Some(head) = lines.next() {
        let h: Vec<&str> = head.split(' ').collect();
        assert_eq!(h[0], "C");
        let (n_alleles, ref_idx, n_reads): (usize, i64, usize) = (h[1].parse().unwrap(), h[2].parse().unwrap(), h[3].parse().unwrap());
        let alleles: Vec<A> = (0..n_alleles).map(|i| A { is_ref: i as i64 == ref_idx, id: i }).collect();
        let mut lk = AlleleLikelihoods::new(alleles, vec![(0..n_reads).collect::<Vec<usize>>()]);
        for a in 0..n_alleles {
            let v = row(lines.next().unwrap(), "V");
            assert_eq!(v.len(), n_reads);
            for (r, bits) in v.iter().enumerate() { lk.set(0, a, r, f64::from_bits(*bits)); }
        }
        let non_ref = A { is_ref: false, id: usize::MAX };
        lk.add_non_reference_allele(non_ref.clone());
        assert_eq!(lk.number_of_alleles(), n_alleles + 1);
        assert_eq!(lk.get_allele(n_alleles), &non_ref);
        for a in 0..=n_alleles {
            let expected = row(lines.next().unwrap(), "O");
            for (r, bits) in expected.iter().enumerate() {
                let (got, want) = (lk.get(0, a, r), f64::from_bits(*bits));
                if want.is_nan() { nan += 1; assert!(got.is_nan(), "case {cases} allele {a} read {r}: {got} vs NaN"); }
                else { assert_eq!(got.to_bits(), *bits, "case {cases} allele {a} read {r}: {got} vs {want}"); }
                cells += 1;
            }
        }
        // adding it again is a no-op
        lk.add_non_reference_allele(non_ref);
        assert_eq!(lk.number_of_alleles(), n_alleles + 1);
        cases += 1;
    }
    assert_eq!(cases, 400);
    assert!(nan > 50 && cells > 5000, "{nan} {cells}");
}
