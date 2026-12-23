//! End-to-end check against real GATK 4.6.1.0 output (`--assembly-region-out` IGV files and `.stats`) for the
//! DREAM tumor/normal pairs. Skipped (with a note) when the benchmark files are not present on this machine.

use m2_active::{write_igv_header, write_igv_region, Params, Traversal};
use std::path::Path;

const DATA: &str = "/home/user/data";
const GATK: &str = "/home/user/bench/gatk";

fn normal_sample(bam: &str) -> String {
    // SM of the first @RG of the normal BAM (what bench/run_gatk.sh passes as -normal)
    let reader = rust_htslib::bam::Reader::from_path(bam).unwrap();
    use rust_htslib::bam::Read;
    let text = String::from_utf8_lossy(reader.header().as_bytes()).into_owned();
    let rg = text.lines().find(|l| l.starts_with("@RG")).unwrap();
    rg.split('\t').find(|f| f.starts_with("SM:")).unwrap()[3..].to_string()
}

fn run_pair(i: usize) {
    let tumor = format!("{}/tumor_{}.bam", DATA, i);
    let normal = format!("{}/normal_{}.bam", DATA, i);
    let igv = format!("{}/tn_{}.regions.igv", GATK, i);
    let stats = format!("{}/tn_{}.vcf.stats", GATK, i);
    if ![&tumor, &normal, &igv, &stats].iter().all(|p| Path::new(p).exists()) {
        eprintln!("benchmark data for pair {} not found; skipping", i);
        return;
    }
    let reference = format!("{}/human_g1k_v37.20.21.fasta", DATA);
    let probe = Traversal::new(&[&tumor, &normal], &reference, &[], &[], Params::default()).unwrap();
    let loc = probe.header().parse_interval("20").unwrap();
    drop(probe);
    let mut t = Traversal::new(&[&tumor, &normal], &reference, &[loc], &[normal_sample(&normal)], Params::default()).unwrap();
    let mut out = Vec::new();
    write_igv_header(&mut out).unwrap();
    let mut prev_end = 0;
    while let Some(r) = t.next() {
        let r = r.unwrap();
        assert_eq!(r.loc.start, prev_end + 1, "regions must tile the interval");
        prev_end = r.loc.end;
        for w in r.reads.windows(2) { assert!(w[0].start <= w[1].start && w[0].id < w[1].id); }
        for read in &r.reads { assert!(read.start <= r.padded_loc.end && read.end() >= r.padded_loc.start); }
        write_igv_region(&mut out, "20", &r.loc, r.is_active).unwrap();
    }
    let expected = std::fs::read(&igv).unwrap();
    assert!(out == expected, "assembly regions differ from GATK for pair {}", i);
    let callable: f64 = std::fs::read_to_string(&stats).unwrap().lines().find(|l| l.starts_with("callable")).unwrap().split('\t').nth(1).unwrap().parse().unwrap();
    assert_eq!(t.stats().callable_sites as f64, callable);
}

#[test] fn dream_pair_1() { run_pair(1) }
#[test] fn dream_pair_2() { run_pair(2) }
#[test] fn dream_pair_3() { run_pair(3) }
#[test] fn dream_pair_4() { run_pair(4) }
