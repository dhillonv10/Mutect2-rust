//! Text dump of the assembly stages, in the line format of the Java differential dumper (`tests/java/DumpM2.java`).
//! Used by the `m2_assemble` binary and the fixture tests.

use crate::{AssembledRegion, AssemblyObserver, NoCall, RegionInput};
use m2_core::haplotype::{Event, Haplotype};
use m2_core::types::{cigar_from_str, cigar_to_string, Loc, Read};
use std::fmt::Write as _;

fn fnv(mut h: u64, b: &[u8]) -> u64 {
    for &x in b { h ^= x as u64; h = h.wrapping_mul(0x100000001b3); }
    h ^= 0xff;
    h.wrapping_mul(0x100000001b3)
}
fn read_line(r: &Read) -> String { format!("{}\t{}\t{}\t{}", r.name, r.flags, r.start, cigar_to_string(&r.cigar)) }
fn digest(reads: &[Read]) -> u64 {
    let mut h = 0xcbf29ce484222325u64;
    for r in reads {
        h = fnv(h, read_line(r).as_bytes());
        h = fnv(h, &r.bases);
        h = fnv(h, &r.quals);
        if r.base_ins_quals.is_some() || r.base_del_quals.is_some() {
            h = fnv(h, &m2_core::read_utils::get_base_insertion_qualities(r));
            h = fnv(h, &m2_core::read_utils::get_base_deletion_qualities(r));
        }
    }
    h
}

/// Collects the dump of one region in `out`.
pub struct Dumper { pub out: String, pub verbose: bool }
impl Dumper {
    pub fn new(verbose: bool) -> Self { Dumper { out: String::new(), verbose } }
    /// the `REGION` line
    pub fn region(&mut self, contig_name: &str, region: &RegionInput) {
        writeln!(self.out, "REGION\t{}\t{}\t{}\t{}\t{}", contig_name, region.loc.start, region.loc.end, region.padded_loc.start, region.padded_loc.end).unwrap();
    }
    /// the `RESULT` line and what follows it
    pub fn result(&mut self, result: &Result<AssembledRegion, NoCall>) {
        match result {
            Err(NoCall::Empty) => writeln!(self.out, "RESULT\tNOCALL_EMPTY").unwrap(),
            Err(NoCall::NoVariationAfterTrimming) => writeln!(self.out, "RESULT\tNOCALL_TRIM").unwrap(),
            Err(NoCall::NoVariationInHaplotypes) => writeln!(self.out, "RESULT\tNOCALL_NOVAR").unwrap(),
            Ok(r) => {
                writeln!(self.out, "RESULT\tOK").unwrap();
                writeln!(self.out, "GSPAN\t{}\t{}\t{}\t{}", r.genotyping_span.start, r.genotyping_span.end, r.genotyping_padded_span.start, r.genotyping_padded_span.end).unwrap();
                self.haps("H", &r.haplotypes);
                self.reads("GREADS", &r.reads);
            }
        }
    }
    pub fn reads(&mut self, tag: &str, reads: &[Read]) {
        writeln!(self.out, "{}\t{}\t{:x}", tag, reads.len(), digest(reads)).unwrap();
        if self.verbose { for r in reads { writeln!(self.out, "{}R\t{}", &tag[..1], read_line(r)).unwrap(); } }
    }
    pub fn haps(&mut self, tag: &str, haps: &[Haplotype]) {
        for h in haps {
            let loc = h.genome_location.unwrap();
            let score = if h.score.is_nan() { "NaN".to_string() } else { format!("{:x}", h.score.to_bits()) };
            writeln!(self.out, "{}\t{}\t{}\t{}-{}\t{}\t{}\t{}\t{}", tag, if h.is_ref { 1 } else { 0 }, h.alignment_start_hap_wrt_ref, loc.start, loc.end,
                     cigar_to_string(h.cigar.as_ref().unwrap()), score, h.kmer_size, std::str::from_utf8(&h.bases).unwrap()).unwrap();
        }
    }
}
impl AssemblyObserver for Dumper {
    fn input_reads(&mut self, reads: &[Read]) { self.reads("INPUT", reads); }
    fn deduplicated_reads(&mut self, reads: &[Read]) { self.reads("DEDUP", reads); }
    fn assembled(&mut self, finalized: &[Read], padded_reference_loc: Loc, haplotypes: &[Haplotype], events: &[Event]) {
        self.reads("FINALIZED", finalized);
        writeln!(self.out, "PADREF\t{}\t{}", padded_reference_loc.start, padded_reference_loc.end).unwrap();
        self.haps("UH", haplotypes);
        for e in events {
            writeln!(self.out, "EV\t{}\t{}\t{}", e.start, std::str::from_utf8(&e.ref_allele).unwrap(), std::str::from_utf8(&e.alt_allele).unwrap()).unwrap();
        }
    }
}


fn unq(s: &str) -> Vec<u8> { if s == "*" { Vec::new() } else { s.bytes().map(|b| b - 33).collect() } }

/// Parses one read line of the Java input dump (`--dump-input`): name, flags, start, cigar, mapq, mate reference
/// index, mate start, tlen, sample name, bases, quals (phred+33), BI|-, BD|-, reference index. Sample names are
/// mapped to indices in order of first appearance in `samples`.
pub fn parse_dump_read(line: &str, samples: &mut Vec<String>, id: u64) -> Result<Read, Box<dyn std::error::Error>> {
    let c: Vec<&str> = line.split('\t').collect();
    if c.len() < 14 { return Err(format!("bad read line: {line}").into()); }
    let sample = match samples.iter().position(|s| s == c[8]) { Some(i) => i, None => { samples.push(c[8].to_string()); samples.len() - 1 } };
    Ok(Read {
        name: c[0].to_string(), flags: c[1].parse()?, tid: c[13].parse()?, start: c[2].parse()?, mapq: c[4].parse()?, cigar: cigar_from_str(c[3]),
        bases: if c[9] == "*" { Vec::new() } else { c[9].as_bytes().to_vec() }, quals: unq(c[10]), mate_tid: c[5].parse()?, mate_start: c[6].parse()?,
        tlen: c[7].parse()?, sample: sample as u16, read_group: sample as u16,
        base_ins_quals: if c[11] == "-" { None } else { Some(unq(c[11])) }, base_del_quals: if c[12] == "-" { None } else { Some(unq(c[12])) },
        id, _reserved: (),
    })
}

/// FNV-1a style digest of a read list as computed by the Java dumper.
pub fn reads_digest(reads: &[Read]) -> u64 { digest(reads) }
