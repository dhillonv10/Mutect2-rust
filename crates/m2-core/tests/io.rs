//! Reference reader and BAM conversion checked against htsjdk/GATK output
//! (`tests/data/Gen2.java` -> `reference_expected.tsv`, `bam_expected.tsv`).
//! The parts that need the large files under /home/user/data are skipped when those files are absent.

use m2_core::bam_convert::{read_from_record, ReadGroups};
use m2_core::reference::{seq_dict_from_fai, Reference};
use m2_core::*;
use rust_htslib::bam::{self, Read as BamRead};
use std::path::Path;

const DATA: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/data");
const B37: &str = "/home/user/data/human_g1k_v37.20.21.fasta";
const BAM: &str = "/home/user/data/tumor_1.bam";

fn check_reference(which: &str, fasta: &str) -> usize {
    let expected = std::fs::read_to_string(format!("{DATA}/reference_expected.tsv")).unwrap();
    let mut r = Reference::open(fasta).unwrap();
    let dict = seq_dict_from_fai(format!("{fasta}.fai")).unwrap();
    assert_eq!(dict.names, r.dict().names);
    let (mut n, mut nd) = (0, 0);
    for line in expected.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        if f[1] != which { continue; }
        if f[0] == "DICT" {
            assert_eq!(dict.names[nd], f[2]);
            assert_eq!(dict.lengths[nd], f[3].parse::<i64>().unwrap());
            nd += 1;
        } else {
            let tid = dict.tid(f[2]).unwrap();
            let (s, e): (i64, i64) = (f[3].parse().unwrap(), f[4].parse().unwrap());
            assert_eq!(String::from_utf8(r.get(tid, s, e)).unwrap(), f[5], "{line}");
            assert_eq!(r.get_by_name(f[2], s, e).unwrap(), f[5].as_bytes());
            assert_eq!(r.get_loc(Loc::new(tid, s, e)), f[5].as_bytes());
            n += 1;
        }
    }
    assert_eq!(nd, dict.names.len());
    n
}

#[test]
fn reference_tiny_fasta_matches_gatk() {
    // lower case, N and IUPAC codes; three contigs with a cache of two
    assert_eq!(check_reference("tiny", &format!("{DATA}/tiny.fasta")), 60);
}

#[test]
fn reference_b37_matches_gatk() {
    if !Path::new(B37).exists() { eprintln!("skipping: {B37} not found"); return; }
    assert_eq!(check_reference("b37", B37), 40);
}

#[test]
fn reference_rejects_non_iupac() {
    let dir = std::env::temp_dir().join(format!("m2core_ref_test_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let fa = dir.join("bad.fa");
    std::fs::write(&fa, ">x\nACGT*ACGT\n").unwrap();
    std::fs::write(dir.join("bad.fa.fai"), "x\t9\t3\t9\t10\n").unwrap();
    let mut r = Reference::open(&fa).unwrap();
    assert!(r.contig(0).is_err());
    // no trailing newline at end of file
    std::fs::write(&fa, ">x\nACGTAC\nGT").unwrap();
    std::fs::write(dir.join("bad.fa.fai"), "x\t8\t3\t6\t7\n").unwrap();
    let mut r = Reference::open(&fa).unwrap();
    assert_eq!(r.get(0, 1, 8), b"ACGTACGT");
    assert_eq!(r.get(0, 6, 7), b"CG");
    assert_eq!(r.get(0, 3, 2), b"");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn bam_records_match_htsjdk() {
    if !Path::new(BAM).exists() { eprintln!("skipping: {BAM} not found"); return; }
    let expected = std::fs::read_to_string(format!("{DATA}/bam_expected.tsv")).unwrap();
    let mut reader = bam::Reader::from_path(BAM).unwrap();
    let rgs = ReadGroups::from_header(reader.header());
    let exp_rg: Vec<(&str, &str)> = expected.lines().filter(|l| l.starts_with("RG\t")).map(|l| { let f: Vec<&str> = l.split('\t').collect(); (f[1], f[2]) }).collect();
    assert_eq!(rgs.groups.len(), exp_rg.len());
    for (g, e) in rgs.groups.iter().zip(&exp_rg) { assert_eq!(g.id, e.0); assert_eq!(g.sample.as_deref(), Some(e.1)); }

    let mut recs = expected.lines().filter(|l| l.starts_with("REC\t")).peekable();
    let mut rec = bam::Record::new();
    let mut idx: u64 = 0;
    let mut checked = 0;
    while let Some(line) = recs.peek() {
        let f: Vec<&str> = line.split('\t').collect();
        let want: u64 = f[1].parse().unwrap();
        match reader.read(&mut rec) { Some(Ok(())) => {}, other => panic!("BAM ended early: {other:?}") }
        if idx == want {
            let rg_idx = rgs.index_for_record(&rec);
            let r = read_from_record(&rec, 3, rg_idx.unwrap_or(0) as u16, idx);
            let q: String = r.quals.iter().map(|b| (b + 33) as char).collect();
            let iq = |q: &Option<Vec<u8>>| q.as_ref().map(|v| v.iter().map(|b| (b + 33) as char).collect::<String>()).unwrap_or("~".into());
            let got = format!("{}|{}|{}|{}|{}|{}|{}|{}|{}|{}|{}|{}", r.flags, r.tid, r.start, r.mapq, cigar_to_string(&r.cigar), String::from_utf8_lossy(&r.bases), q,
                r.mate_tid, r.mate_start, r.tlen, iq(&r.base_ins_quals), iq(&r.base_del_quals));
            assert_eq!(r.name, f[2]);
            assert_eq!(got, f[3], "record {idx}");
            assert_eq!(rg_idx.map(|i| rgs.groups[i].id.as_str()).unwrap_or("~"), f[4]);
            assert_eq!(rgs.sample_for_record(&rec).unwrap_or("~"), f[5]);
            assert_eq!((r.sample, r.id), (3, idx));
            checked += 1;
            recs.next();
        }
        idx += 1;
    }
    assert_eq!(checked, 300);
}

#[test]
fn read_groups_from_header_text() {
    let rg = ReadGroups::from_header_text("@HD\tVN:1.5\n@SQ\tSN:20\tLN:5\n@RG\tID:a\tSM:tumor\tPL:ILLUMINA\tLB:l1\n@RG\tID:b\tSM:normal\n@RG\tID:c\tSM:tumor\n@RG\tID:d\n");
    assert_eq!(rg.groups.len(), 4);
    assert_eq!(rg.samples, vec!["tumor".to_string(), "normal".to_string()]);
    assert_eq!(rg.index_of("c"), Some(2));
    assert_eq!(rg.sample_of(2), Some("tumor"));
    assert_eq!(rg.sample_of(3), None);
    assert_eq!(rg.groups[0].platform.as_deref(), Some("ILLUMINA"));
    assert_eq!(rg.groups[0].library.as_deref(), Some("l1"));
}
