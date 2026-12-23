//! Unit fixtures produced by the real GATK 4.6.1.0 / htsjdk classes (`tests/data/java/GenoGen.java`,
//! `GenoGenHC.java` -> `tests/data/genogen.txt`).

use m2_core::haplotype::{EventMap, Haplotype};
use m2_core::types::{Loc, cigar_from_str};
use m2_genotype::phasing::{PhaseGroup, construct_phase_set_mapping};
use m2_genotype::vcutils::*;
use m2_genotype::*;
use std::collections::BTreeSet;

fn fixture() -> String {
    // M2_GENOGEN: a bigger fixture generated with a larger scale argument
    let path = std::env::var_os("M2_GENOGEN").map(std::path::PathBuf::from).unwrap_or_else(|| std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data/genogen.txt"));
    std::fs::read_to_string(path).unwrap()
}
fn hex(s: &str) -> f64 { f64::from_bits(u64::from_str_radix(s, 16).unwrap()) }
fn alleles(s: &str) -> Vec<VAllele> { s.split(',').enumerate().map(|(i, a)| VAllele::new(a.as_bytes(), i == 0)).collect() }
fn show(a: &[VAllele]) -> String { a.iter().map(|x| x.display()).collect::<Vec<_>>().join(",") }

#[test]
fn format_vcf_double_matches_htsjdk() {
    let mut n = 0;
    for l in fixture().lines().filter(|l| l.starts_with("FMT\t")) {
        let f: Vec<&str> = l.split('\t').collect();
        assert_eq!(javafmt::format_vcf_double(hex(f[1])), f[2], "{l}");
        n += 1;
    }
    assert!(n > 2000);
}

#[test]
fn trim_alleles_matches_gatk() {
    let mut n = 0;
    for l in fixture().lines().filter(|l| l.starts_with("TRIM\t")) {
        let f: Vec<&str> = l.split('\t').collect();
        if f[4] == "EXC" { continue; }
        let (trimmed, start) = trim_alleles(&alleles(f[2]), f[1].parse().unwrap(), f[3] == "1", true);
        assert_eq!((start.to_string().as_str(), show(&trimmed).as_str()), (f[4], f[5]), "{l}");
        n += 1;
    }
    assert!(n > 1000);
}

#[test]
fn tandem_repeat_units_match_gatk() {
    let (mut n, mut some) = (0, 0);
    for l in fixture().lines().filter(|l| l.starts_with("STR\t")) {
        let f: Vec<&str> = l.split('\t').collect();
        if f[4] == "EXC" { continue; }
        let all = alleles(&format!("{},{}", f[1], f[2]));
        let ctx: &[u8] = if f[3] == "-" { b"" } else { f[3].as_bytes() };
        let got = match get_num_tandem_repeat_units(&all[0], &all[1..], ctx) {
            None => ("NULL".to_string(), "-".to_string()),
            Some((c, u)) => { some += 1; (c.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(","), String::from_utf8(u).unwrap()) }
        };
        assert_eq!((got.0.as_str(), got.1.as_str()), (f[4], f[5]), "{l}");
        n += 1;
    }
    assert!(n > 500 && some > 50, "{n} {some}");
}

#[test]
fn germline_alt_allele_frequencies_match_gatk() {
    let mut n = 0;
    for l in fixture().lines().filter(|l| l.starts_with("GAF\t")) {
        let f: Vec<&str> = l.split('\t').collect();
        if f[3] == "EXC" { continue; }
        let vcs: Vec<GermlineVariant> = f[5..]
            .iter()
            .map(|d| {
                let p: Vec<&str> = d.split('|').collect();
                GermlineVariant {
                    ref_allele: p[0].as_bytes().to_vec(),
                    alt_alleles: p[1].split(',').map(|a| a.as_bytes().to_vec()).collect(),
                    af: if p[2] == "-" { vec![] } else { p[2].split(',').map(|x| if x == "." { None } else { Some(x.parse().unwrap()) }).collect() },
                }
            })
            .collect();
        let got = get_germline_alt_allele_frequencies(&alleles(f[1]), &vcs, hex(f[2]));
        let expected: Vec<f64> = f[3].split(',').map(hex).collect();
        assert_eq!(got, expected, "{l}");
        n += 1;
    }
    assert!(n > 300, "{n}");
}

#[test]
fn phase_set_mapping_matches_gatk() {
    let mut n = 0;
    for l in fixture().lines().filter(|l| l.starts_with("PHASE\t")) {
        let f: Vec<&str> = l.split('\t').collect();
        let sets: Vec<BTreeSet<usize>> = f[2].split(' ').map(|s| if s == "-" { BTreeSet::new() } else { s.split(',').map(|x| x.parse().unwrap()).collect() }).collect();
        let got: Vec<String> = construct_phase_set_mapping(&sets)
            .iter()
            .map(|p| match p { None => "-".to_string(), Some((id, g)) => format!("{id}:{}", if *g == PhaseGroup::Phase01 { "0|1" } else { "1|0" }) })
            .collect();
        assert_eq!(got.join(" "), f[3], "{l}");
        n += 1;
    }
    assert!(n >= 800);
}

#[test]
fn merged_vc_and_allele_mapper_match_gatk() {
    let text = fixture();
    let mut lines = text.lines().skip_while(|l| !l.starts_with("MERGE\t")).peekable();
    let (mut blocks, mut sites) = (0, 0);
    while let Some(l) = lines.next() {
        if !l.starts_with("MERGE\t") { continue; }
        let f: Vec<&str> = l.split('\t').collect();
        let reference = f[1].as_bytes();
        let max_mnp: i32 = f[2].parse().unwrap();
        let ref_loc = Loc::new(0, 1, reference.len() as i64);
        let mut event_maps = Vec::new();
        for i in 0..f[3].parse::<usize>().unwrap() {
            let h: Vec<&str> = lines.next().unwrap().split('\t').collect();
            let hap = Haplotype::with_cigar(h[2].as_bytes(), i == 0, 0, &cigar_from_str(h[1]));
            event_maps.push(EventMap::from_haplotype(&hap, reference, ref_loc, max_mnp));
        }
        while let Some(r) = lines.next() {
            if r == "ENDMERGE" { break; }
            let f: Vec<&str> = r.split('\t').collect();
            let loc: i64 = f[1].parse().unwrap();
            let events = get_variants_from_active_haplotypes(loc, &event_maps, false);
            let merged = make_merged_variant_context(&events);
            let Some(merged) = merged else { assert_eq!(f[2], "NULL", "{r}"); continue };
            assert_eq!(show(&merged.alleles), f[2], "{r}");
            let mapper = create_allele_mapper(&merged, loc, &event_maps, true);
            let got = mapper.iter().map(|(a, hs)| format!("{}={}", a.display(), hs.iter().map(|h| h.to_string()).collect::<Vec<_>>().join(","))).collect::<Vec<_>>().join(";");
            assert_eq!(got, f[3], "{r}");
            sites += 1;
        }
        blocks += 1;
    }
    assert!(blocks >= 250 && sites > 1000, "{blocks} {sites}");
}
