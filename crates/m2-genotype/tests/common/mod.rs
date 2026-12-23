//! Parser for the per-region dumps written by `tests/data/java/M2Dump.java` (a hook in the real
//! `Mutect2Engine.callRegion`, see `tests/data/java/README.txt`): everything `callMutations` receives.
#![allow(dead_code)]

use m2_core::haplotype::Haplotype;
use m2_core::types::{Loc, Read, cigar_from_str};
use m2_likelihood::AlleleLikelihoods;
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
    /// regionForGenotyping.getSpan()
    pub genotyping_span: Loc,
    /// referenceContext.getWindow()
    pub ref_context_window: Loc,
    pub ref_hap_index: usize,
    pub haplotypes: Vec<Haplotype>,
    pub n_samples: usize,
    pub sample_names: Vec<String>,
    /// input reads per sample (before the likelihood stage)
    pub reads: Vec<Vec<Read>>,
    /// state after `changeEvidence` per sample
    pub out: Vec<Vec<OutRead>>,
    pub filtered: Vec<Vec<usize>>,
    /// fixture subsets only (`X` line): reference bases starting at this 1-based position
    pub ref_bases: Option<(i64, Vec<u8>)>,
    /// raw text of the region (for writing fixture subsets)
    pub text: String,
}

impl Region {
    /// The `AlleleLikelihoods` exactly as `callMutations` receives it, built from the dumped matrix.
    pub fn likelihoods(&self) -> AlleleLikelihoods<Read, Haplotype> {
        let n_haps = self.haplotypes.len();
        let mut evidence = Vec::new();
        let mut filtered = Vec::new();
        let mut values = Vec::new();
        for s in 0..self.n_samples {
            let n = self.out[s].len();
            let mut ev = Vec::with_capacity(n);
            let mut vals = vec![0.0; n_haps * n];
            for (r, o) in self.out[s].iter().enumerate() {
                let mut read = self.reads[s][o.orig_index].clone();
                read.start = o.start;
                read.cigar = if o.cigar == "*" { Vec::new() } else { cigar_from_str(&o.cigar) };
                read.flags = o.flags;
                ev.push(read);
                for a in 0..n_haps {
                    vals[a * n + r] = o.lik[a];
                }
            }
            evidence.push(ev);
            filtered.push(self.filtered[s].iter().map(|&i| self.reads[s][i].clone()).collect());
            values.push(vals);
        }
        AlleleLikelihoods::from_parts(self.haplotypes.clone(), evidence, Some(filtered), values, true)
    }
    pub fn all_reads(&self) -> Vec<Read> { self.reads.iter().flatten().cloned().collect() }
}

fn hex_f64(s: &str) -> f64 { f64::from_bits(u64::from_str_radix(s, 16).unwrap()) }

pub fn parse_dump(path: &std::path::Path) -> Vec<Region> {
    let f = BufReader::with_capacity(1 << 20, std::fs::File::open(path).unwrap_or_else(|e| panic!("{}: {e}", path.display())));
    parse_dump_from(f)
}

pub fn parse_dump_from<R: BufRead>(f: R) -> Vec<Region> {
    let mut regions = Vec::new();
    let mut cur: Option<Region> = None;
    let mut cur_sample = 0usize;
    for line in f.lines() {
        let line = line.unwrap();
        let mut it = line.split(' ');
        let tag = it.next().unwrap();
        if tag == "REGION" {
            let v: Vec<i64> = it.map(|x| x.parse().unwrap()).collect();
            let n = v[6] as usize;
            cur = Some(Region {
                idx: v[0] as usize,
                padded_ref_loc: Loc::new(v[1] as i32, v[2], v[3]),
                genotyping_span: Loc::new(v[1] as i32, 0, 0),
                ref_context_window: Loc::new(v[1] as i32, 0, 0),
                ref_hap_index: v[5] as usize,
                haplotypes: Vec::with_capacity(v[4] as usize),
                n_samples: n,
                sample_names: vec![String::new(); n],
                reads: vec![Vec::new(); n],
                out: (0..n).map(|_| Vec::new()).collect(),
                filtered: vec![Vec::new(); n],
                ref_bases: None,
                text: String::new(),
            });
            let r = cur.as_mut().unwrap();
            r.text.push_str(&line);
            r.text.push('\n');
            continue;
        }
        let r = cur.as_mut().unwrap();
        r.text.push_str(&line);
        r.text.push('\n');
        match tag {
            "X" => {
                let start: i64 = it.next().unwrap().parse().unwrap();
                r.ref_bases = Some((start, it.next().unwrap().as_bytes().to_vec()));
            }
            "G" => {
                let v: Vec<i64> = it.map(|x| x.parse().unwrap()).collect();
                r.genotyping_span = Loc::new(r.padded_ref_loc.tid, v[0], v[1]);
                r.ref_context_window = Loc::new(r.padded_ref_loc.tid, v[2], v[3]);
            }
            "H" => {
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
            "S" => {
                // "S <index> <sample name, may contain spaces> <read count>"
                let rest: Vec<&str> = it.collect();
                cur_sample = rest[0].parse().unwrap();
                r.sample_names[cur_sample] = rest[1..rest.len() - 1].join(" ");
            }
            "R" => {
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
                let orig_index = it.next().unwrap().parse().unwrap();
                let start = it.next().unwrap().parse().unwrap();
                let cigar = it.next().unwrap().to_string();
                let flags = it.next().unwrap().parse().unwrap();
                let lik = it.map(hex_f64).collect();
                r.out[cur_sample].push(OutRead { orig_index, start, cigar, flags, lik });
            }
            "F" => {
                let s: usize = it.next().unwrap().parse().unwrap();
                r.filtered[s] = it.map(|x| x.parse().unwrap()).collect();
            }
            "END" => regions.push(cur.take().unwrap()),
            other => panic!("unexpected record {other}"),
        }
    }
    regions
}
