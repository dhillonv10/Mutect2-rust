//! End-to-end: `call_mutations` driven by region dumps of the real GATK 4.6.1.0 Mutect2 (inputs of
//! `callMutations` captured by the `M2Dump` hook, see `tests/data/java/README.txt`); the expected files hold
//! records that are byte-identical to GATK's own VCF for the same regions.

mod common;

use m2_core::types::SeqDict;
use m2_genotype::*;
use std::path::{Path, PathBuf};
use std::sync::Arc;

fn data(name: &str) -> PathBuf { Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/data").join(name) }

fn dict() -> SeqDict { SeqDict { names: vec!["20".into(), "21".into()], lengths: vec![63025520, 48129895] } }

/// Runs the fixture and returns the whole VCF text.
fn run(dump: &str, normals: &[&str], params: GenotypingParams, tweak: impl FnOnce(GenotypingContext) -> GenotypingContext) -> String {
    let regions = common::parse_dump(&data(dump));
    assert!(!regions.is_empty());
    let normals: Vec<String> = normals.iter().map(|s| s.to_string()).collect();
    let ctx = tweak(GenotypingContext::new(dict(), regions[0].sample_names.clone(), &normals, params));
    let assemblies = vec![Some("GRCh37".to_string()); 2];
    let mut w = VcfWriter::new(Vec::new(), &ctx, Some(&assemblies), &[]).unwrap();
    // sparse contig: only the bases the fixture carries are filled in
    let mut contig = vec![b'N'; 63025520];
    for r in &regions {
        let (start, bases) = r.ref_bases.as_ref().expect("fixture region without X line");
        contig[(*start - 1) as usize..(*start - 1) as usize + bases.len()].copy_from_slice(bases);
        let full_ref = contig[(r.padded_ref_loc.start - 1) as usize..r.padded_ref_loc.end as usize].to_vec();
        let calls = call_mutations(r.likelihoods(), r.padded_ref_loc, &full_ref, r.genotyping_span, r.ref_context_window, &contig, &ctx);
        assert!(!calls.is_empty(), "fixture regions all produce calls");
        w.write_records(&calls).unwrap();
    }
    String::from_utf8(w.finish().unwrap()).unwrap()
}

fn check(got: &str, expected_file: &str) {
    let expected = std::fs::read_to_string(data(expected_file)).unwrap();
    let (g, e): (Vec<&str>, Vec<&str>) = (got.lines().collect(), expected.lines().collect());
    for (i, (a, b)) in g.iter().zip(&e).enumerate() {
        assert_eq!(a, b, "line {} of {expected_file}", i + 1);
    }
    assert_eq!(g.len(), e.len());
}

#[test]
fn tumor_normal_pair3() {
    check(&run("tn3.dump.txt", &["G15512.prenormal.sorted"], GenotypingParams::default(), |c| c), "tn3.expected.vcf");
}

#[test]
fn tumor_only_low_emission_lod_min_af() {
    let params = GenotypingParams { emission_log10_odds: 0.0, min_af: 0.05, ..Default::default() };
    check(&run("to1_lowlod.dump.txt", &[], params, |c| c), "to1_lowlod.expected.vcf");
}

#[test]
fn two_tumors_two_normals() {
    check(&run("multi34.dump.txt", &["G15512.prenormal.sorted", "synthetic.challenge.set4.normal"], GenotypingParams::default(), |c| c), "multi34.expected.vcf");
}

#[test]
fn tumor_only_germline_resource() {
    let sites = Arc::new(VcfSites::open(data("to3_gnomad.resource.vcf"), &dict()).unwrap());
    assert!(sites.len() > 100);
    let got = run("to3_gnomad.dump.txt", &[], GenotypingParams::default(), |c| c.with_germline_resource(sites.clone()));
    check(&got, "to3_gnomad.expected.vcf");
    assert!(got.lines().filter(|l| !l.starts_with('#')).all(|l| !l.contains("POPAF=7.30;")));
}

struct EveryCall;
impl PanelOfNormals for EveryCall {
    fn has_site(&self, _tid: i32, _pos: i64) -> bool { true }
}

#[test]
fn panel_of_normals_flag() {
    let got = run("tn3.dump.txt", &["G15512.prenormal.sorted"], GenotypingParams::default(), |c| c.with_panel_of_normals(Arc::new(EveryCall)));
    let expected = std::fs::read_to_string(data("tn3.expected.vcf")).unwrap();
    // PON sorts between NLOD and POPAF
    let with_pon: Vec<String> = expected.lines().map(|l| if l.starts_with('#') { l.to_string() } else { l.replacen(";POPAF=", ";PON;POPAF=", 1) }).collect();
    assert_eq!(got.lines().collect::<Vec<_>>(), with_pon);
}

/// The full comparison against the GATK VCFs (needs the scratch dumps and /home/user/data; run with
/// `cargo test --release -p m2-genotype -- --ignored`). Directory override: `M2_GENOTYPE_FIXTURES`.
#[test]
#[ignore]
fn full_dumps_match_gatk() {
    let dir: PathBuf = std::env::var_os("M2_GENOTYPE_FIXTURES").map(Into::into).unwrap_or_else(|| "/tmp/claude-0/s/172531291293/scratchpad/genotype".into());
    let fasta = Path::new("/home/user/data/human_g1k_v37.20.21.fasta");
    if !dir.join("dump_1_tn.txt").exists() || !fasta.exists() {
        eprintln!("fixtures missing, skipping");
        return;
    }
    let mut reference = m2_core::reference::Reference::open(fasta).unwrap();
    let normal = ["synthetic.challenge.set1.normal", "synthetic.challenge.set2.normal", "G15512.prenormal.sorted", "synthetic.challenge.set4.normal"];
    let mut total = 0;
    for i in 1..=4usize {
        for mode in ["tn", "to"] {
            let regions = common::parse_dump(&dir.join(format!("dump_{i}_{mode}.txt")));
            let normals: Vec<String> = if mode == "tn" { vec![normal[i - 1].to_string()] } else { vec![] };
            let ctx = GenotypingContext::new(reference.dict().clone(), regions[0].sample_names.clone(), &normals, GenotypingParams::default());
            if mode == "tn" { assert!(ctx.has_normal(), "normal sample name of pair {i} not found among {:?}", ctx.samples); }
            let mut got = Vec::new();
            for r in &regions {
                let contig = reference.contig(r.padded_ref_loc.tid).unwrap();
                let full_ref = &contig[(r.padded_ref_loc.start - 1) as usize..r.padded_ref_loc.end as usize];
                for c in call_mutations(r.likelihoods(), r.padded_ref_loc, full_ref, r.genotyping_span, r.ref_context_window, &contig, &ctx) {
                    got.push(vcf::format_record(&c, "20"));
                }
            }
            let expected = std::fs::read_to_string(dir.join(format!("out_{i}_{mode}.vcf"))).unwrap();
            let expected: Vec<&str> = expected.lines().filter(|l| !l.starts_with('#')).collect();
            assert_eq!(got.len(), expected.len(), "pair {i} {mode}");
            for (a, b) in got.iter().zip(&expected) {
                assert_eq!(a, b, "pair {i} {mode}");
            }
            total += got.len();
        }
    }
    eprintln!("{total} records identical");
}
