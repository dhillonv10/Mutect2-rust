//! Parser for the fixtures written by `tests/data/java/M2Dump.java` (hooked into the real `Mutect2Engine.callRegion`).
#![allow(dead_code)]

use m2_core::haplotype::Haplotype;
use m2_core::types::{Loc, Read, cigar_from_str};
use std::io::{BufRead, BufReader};

pub struct OutRead {
    /// index of the read in the sample's input list
    pub orig_index: usize,
    pub start: i64,
    pub cigar: String,
    pub flags: u16,
    /// natural-log likelihood per haplotype
    pub lik: Vec<f64>,
}

pub struct Region {
    pub idx: usize,
    pub padded_ref_loc: Loc,
    pub ref_hap_index: usize,
    pub haplotypes: Vec<Haplotype>,
    pub n_samples: usize,
    /// input reads per sample
    pub reads: Vec<Vec<Read>>,
    /// expected output per sample
    pub out: Vec<Vec<OutRead>>,
    pub filtered: Vec<Vec<usize>>,
}

impl Region {
    /// all reads in one list (sample by sample), `Read::sample` set and `Read::id` = index within the sample
    pub fn all_reads(&self) -> Vec<Read> {
        self.reads.iter().flatten().cloned().collect()
    }
    pub fn n_reads(&self) -> usize { self.reads.iter().map(Vec::len).sum() }
}

fn hex_f64(s: &str) -> f64 { f64::from_bits(u64::from_str_radix(s, 16).unwrap()) }

pub fn parse_fixture(path: &std::path::Path) -> Vec<Region> {
    let f = BufReader::with_capacity(1 << 20, std::fs::File::open(path).unwrap_or_else(|e| panic!("{}: {e}", path.display())));
    let mut regions = Vec::new();
    let mut cur: Option<Region> = None;
    let mut cur_sample = 0usize;
    for line in f.lines() {
        let line = line.unwrap();
        let mut it = line.split(' ');
        match it.next().unwrap() {
            "REGION" => {
                let v: Vec<i64> = it.map(|x| x.parse().unwrap()).collect();
                cur = Some(Region {
                    idx: v[0] as usize,
                    padded_ref_loc: Loc::new(v[1] as i32, v[2], v[3]),
                    ref_hap_index: v[5] as usize,
                    haplotypes: Vec::with_capacity(v[4] as usize),
                    n_samples: v[6] as usize,
                    reads: vec![Vec::new(); v[6] as usize],
                    out: (0..v[6]).map(|_| Vec::new()).collect(),
                    filtered: vec![Vec::new(); v[6] as usize],
                });
            }
            "H" => {
                let r = cur.as_mut().unwrap();
                let is_ref = it.next().unwrap() == "1";
                let ls: i64 = it.next().unwrap().parse().unwrap();
                let le: i64 = it.next().unwrap().parse().unwrap();
                let astart: i32 = it.next().unwrap().parse().unwrap();
                let cigar = it.next().unwrap();
                let score = hex_f64(it.next().unwrap());
                let bases = it.next().unwrap().as_bytes();
                let mut h = Haplotype::new(bases, is_ref);
                if ls >= 0 { h.genome_location = Some(Loc::new(r.padded_ref_loc.tid, ls, le)); }
                h.alignment_start_hap_wrt_ref = astart;
                if cigar != "*" { h.cigar = Some(cigar_from_str(cigar)); }
                h.score = score;
                r.haplotypes.push(h);
            }
            "S" => { cur_sample = it.next().unwrap().parse().unwrap(); }
            "R" => {
                let r = cur.as_mut().unwrap();
                let name = it.next().unwrap().to_string();
                let flags: u16 = it.next().unwrap().parse().unwrap();
                let tid: i32 = it.next().unwrap().parse().unwrap();
                let start: i64 = it.next().unwrap().parse().unwrap();
                let mapq: u8 = it.next().unwrap().parse::<u32>().unwrap() as u8;
                let cigar = it.next().unwrap();
                let mate_tid: i32 = it.next().unwrap().parse().unwrap();
                let mate_start: i64 = it.next().unwrap().parse().unwrap();
                let tlen: i32 = it.next().unwrap().parse().unwrap();
                let bases = it.next().unwrap().as_bytes().to_vec();
                let quals: Vec<u8> = it.next().unwrap().bytes().map(|b| b - 33).collect();
                let bi = it.next().unwrap();
                let bd = it.next().unwrap();
                let id = r.reads[cur_sample].len() as u64;
                r.reads[cur_sample].push(Read {
                    name, flags, tid, start, mapq,
                    cigar: if cigar == "*" { Vec::new() } else { cigar_from_str(cigar) },
                    bases, quals, mate_tid, mate_start, tlen,
                    sample: cur_sample as u16, read_group: 0,
                    base_ins_quals: if bi == "*" { None } else { Some(bi.bytes().map(|b| b - 33).collect()) },
                    base_del_quals: if bd == "*" { None } else { Some(bd.bytes().map(|b| b - 33).collect()) },
                    id, _reserved: (),
                });
            }
            "OUT" => { cur_sample = it.next().unwrap().parse().unwrap(); }
            "O" => {
                let r = cur.as_mut().unwrap();
                let orig_index = it.next().unwrap().parse().unwrap();
                let start = it.next().unwrap().parse().unwrap();
                let cigar = it.next().unwrap().to_string();
                let flags = it.next().unwrap().parse().unwrap();
                let lik = it.map(hex_f64).collect();
                r.out[cur_sample].push(OutRead { orig_index, start, cigar, flags, lik });
            }
            "F" => {
                let r = cur.as_mut().unwrap();
                let s: usize = it.next().unwrap().parse().unwrap();
                r.filtered[s] = it.map(|x| x.parse().unwrap()).collect();
            }
            "END" => regions.push(cur.take().unwrap()),
            other => panic!("unexpected record {other}"),
        }
    }
    regions
}

/// Directory with the large (not checked-in) fixtures; override with `M2_LIKELIHOOD_FIXTURES`.
pub fn big_fixture_dir() -> std::path::PathBuf {
    std::env::var_os("M2_LIKELIHOOD_FIXTURES").map(Into::into).unwrap_or_else(|| "/tmp/claude-0/s/172531291293/scratchpad/likelihood".into())
}
