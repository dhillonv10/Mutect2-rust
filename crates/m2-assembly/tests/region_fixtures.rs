//! End-to-end check of `assemble_and_trim` against GATK 4.6.1.0 on a handful of real active regions (DREAM
//! synthetic challenge tumor/normal pairs, chromosome 20), chosen to cover: no variation after trimming, kmer
//! escalation (35 ... 85), indels, MNPs, many haplotypes, haplotypes collapsing on trimming.
//!
//! `regions_input.txt`: regions and reads as GATK hands them to `Mutect2Engine.callRegion`;
//! `regions_expected.txt`: the dump of the Java side (`tests/java/DumpM2.java`) for these regions: read digests
//! after each preparation step, untrimmed haplotypes (order, cigar, score bits, kmer size), events, genotyping
//! spans, trimmed haplotypes and the digest of the reads for genotyping;
//! `regions_ref.txt`: the reference bases around each region.

use m2_assembly::dump::{parse_dump_read, Dumper};
use m2_assembly::{assemble_and_trim, assemble_and_trim_with, AssemblyParams, AssemblyWorkspace, RegionInput};
use m2_core::types::Loc;

const CONTIG_LEN: usize = 63_025_520; // chromosome 20, b37

fn load() -> (Vec<u8>, Vec<(String, RegionInput)>, Vec<String>) {
    let dir = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data/");
    let mut contig = vec![b'N'; CONTIG_LEN];
    for l in std::fs::read_to_string(format!("{dir}regions_ref.txt")).unwrap().lines() {
        let f: Vec<&str> = l.split('\t').collect();
        let start: usize = f[1].parse().unwrap();
        contig[start - 1..start - 1 + f[2].len()].copy_from_slice(f[2].as_bytes());
    }
    let input = std::fs::read_to_string(format!("{dir}regions_input.txt")).unwrap();
    let mut lines = input.lines();
    let mut regions = Vec::new();
    let mut samples = Vec::new();
    let mut id = 0;
    while let Some(l) = lines.next() {
        let f: Vec<&str> = l.split('\t').collect();
        assert_eq!(f[0], "REGION");
        let n: usize = f[6].parse().unwrap();
        let reads = (0..n).map(|_| { id += 1; parse_dump_read(lines.next().unwrap(), &mut samples, id).unwrap() }).collect();
        let p = |i: usize| f[i].parse::<i64>().unwrap();
        regions.push((f[1].to_string(), RegionInput { loc: Loc::new(0, p(2), p(3)), padded_loc: Loc::new(0, p(4), p(5)), reads, sample_count: 2 }));
    }
    let expected = std::fs::read_to_string(format!("{dir}regions_expected.txt")).unwrap();
    let mut blocks: Vec<String> = Vec::new();
    for l in expected.lines() {
        if l.starts_with("REGION") { blocks.push(String::new()); }
        let b = blocks.last_mut().unwrap();
        b.push_str(l);
        b.push('\n');
    }
    (contig, regions, blocks)
}

#[test]
fn regions_match_gatk() {
    let (contig, regions, expected) = load();
    assert_eq!(regions.len(), expected.len());
    let params = AssemblyParams::default();
    let mut ws = AssemblyWorkspace::new();
    for ((name, region), want) in regions.into_iter().zip(&expected) {
        let mut d = Dumper::new(false);
        d.region(&name, &region);
        let simple = assemble_and_trim(region.clone(), &contig, CONTIG_LEN as i64, &params);
        let result = assemble_and_trim_with(region, &contig, CONTIG_LEN as i64, &params, &mut ws, &mut d);
        // the plain entry point returns None exactly for the no-call outcomes
        assert_eq!(simple.is_some(), result.is_ok());
        if let (Some(a), Ok(b)) = (&simple, &result) {
            assert_eq!(a.haplotypes, b.haplotypes);
            assert_eq!(a.reads.len(), b.reads.len());
            assert!(b.haplotypes[b.ref_haplotype].is_ref && b.haplotypes.iter().filter(|h| h.is_ref).count() == 1);
            assert!(b.haplotypes.iter().all(|h| h.genome_location == Some(b.genotyping_padded_span)));
            assert!(b.genotyping_padded_span.contains(&b.genotyping_span));
            assert_eq!(b.full_reference_with_padding.len() as i64, b.padded_reference_loc.size());
        }
        d.result(&result);
        assert_eq!(&d.out, want, "region dump differs from GATK");
    }
}
