//! Read error correction before assembly (GATK 4.6.1.0).
//!
//! * `--error-correction-log-odds`: `PileupReadErrorCorrector`, ported here.
//! * `--error-correct-reads`: `NearbyKmerErrorCorrector.correctReads`. Its kmer counts are only filled by
//!   `addReadsToKmers`, which nothing in GATK calls, so the correction map is always empty and the reads come back
//!   unchanged; the flag's only effect is the tail quality of `finalizeRegion`
//!   (`HaplotypeCallerEngine.MIN_TAIL_QUALITY_WITH_ERROR_CORRECTION`). `--kmer-length-for-read-error-correction` and
//!   `--min-observations-for-kmer-to-be-solid` are therefore without effect.

use m2_core::read_utils::is_base_inside_adaptor;
use m2_core::types::{CigarOp, Read};
use m2_math::somatic_likelihoods::log_likelihood_ratio;

/// `HaplotypeCallerEngine.MIN_TAIL_QUALITY_WITH_ERROR_CORRECTION`
pub const MIN_TAIL_QUALITY_WITH_ERROR_CORRECTION: u8 = 6;
const GOOD_QUAL: u8 = 30;
const INDEL_SPAN: i64 = 15;
const INDEL_MISMATCHES: usize = 3;

struct Element { read: usize, offset: usize, near_indel_or_clip: bool }

/// `new PileupReadErrorCorrector(logOddsThreshold, header).correctReads(reads)`: copies of the reads (coordinate
/// sorted) in which bases that disagree with the plurality base of a pileup that looks like pure sequencing error
/// are replaced by it.
pub fn pileup_correct_reads(reads: &[Read], log_odds_threshold: f64) -> Vec<Read> {
    let mut out: Vec<Read> = reads.to_vec();
    let Some(first) = reads.iter().map(|r| r.start).min() else { return out };
    let last = reads.iter().map(|r| r.end()).max().unwrap();
    // the pileups of new LocusIteratorByState(reads, NONE, samples, header, includeReadsWithDeletionAtLoci = false)
    let mut loci: Vec<Vec<Element>> = (0..(last - first + 1).max(0)).map(|_| Vec::new()).collect();
    let on_genome = |op: CigarOp| matches!(op, CigarOp::M | CigarOp::Eq | CigarOp::X | CigarOp::D);
    for (ri, read) in reads.iter().enumerate() {
        let (mut pos, mut offset) = (read.start, 0usize);
        for (ci, e) in read.cigar.iter().enumerate() {
            let len = e.len as usize;
            match e.op {
                CigarOp::M | CigarOp::Eq | CigarOp::X => {
                    let prev = if ci > 0 { Some(read.cigar[ci - 1].op) } else { None };
                    let next = read.cigar.get(ci + 1).map(|x| x.op);
                    let prev_on_genome = read.cigar[..ci].iter().rev().find(|x| on_genome(x.op)).map(|x| x.op);
                    let next_on_genome = read.cigar[ci + 1..].iter().find(|x| on_genome(x.op)).map(|x| x.op);
                    for k in 0..len {
                        let p = pos + k as i64;
                        if is_base_inside_adaptor(read, p) { continue; }
                        let (at_start, at_end) = (k == 0, k == len - 1);
                        // isBeforeInsertion || isAfterDeletionEnd || isBeforeDeletionStart || isAfterInsertion || isAfterSoftClip
                        let near = (at_end && next == Some(CigarOp::I)) || (at_start && prev_on_genome == Some(CigarOp::D)) || (at_end && next_on_genome == Some(CigarOp::D))
                            || (at_start && prev == Some(CigarOp::I)) || (at_start && prev == Some(CigarOp::S));
                        loci[(p - first) as usize].push(Element { read: ri, offset: offset + k, near_indel_or_clip: near });
                    }
                    pos += len as i64; offset += len;
                }
                CigarOp::D | CigarOp::N => pos += len as i64,
                CigarOp::I | CigarOp::S => offset += len,
                CigarOp::H | CigarOp::P => {}
            }
        }
    }
    let mut potential_corrections: Vec<Vec<(usize, u8)>> = vec![Vec::new(); reads.len()];
    let mut alt_qual_buffer: Vec<u8> = Vec::new();
    for pileup in &loci {
        if pileup.is_empty() { continue; }
        // Nucleotide.STANDARD_BASES.stream().max(comparingLong(counter::get)): the first of equal counts
        let mut counts = [0i64; 4];
        for pe in pileup {
            match reads[pe.read].bases[pe.offset] { b'A' | b'a' => counts[0] += 1, b'C' | b'c' => counts[1] += 1, b'G' | b'g' => counts[2] += 1, b'T' | b't' => counts[3] += 1, _ => {} }
        }
        let mut best = 0;
        for i in 1..4 { if counts[i] > counts[best] { best = i; } }
        let reference = b"ACGT"[best];
        alt_qual_buffer.clear();
        let mut ref_count = 0;
        for pe in pileup {
            let r = &reads[pe.read];
            if r.bases[pe.offset] == reference { ref_count += 1; } else { alt_qual_buffer.push(r.quals[pe.offset]); }
        }
        let log_odds = log_likelihood_ratio(ref_count, &alt_qual_buffer);
        if log_odds < log_odds_threshold {
            for pe in pileup {
                if reads[pe.read].bases[pe.offset] != reference && !pe.near_indel_or_clip { potential_corrections[pe.read].push((pe.offset, reference)); }
            }
        }
    }
    for (read, edits) in out.iter_mut().zip(&potential_corrections) {
        let size = edits.len();
        let off = |n: usize| edits[n].0 as i64;
        let mut first_edit: i64 = 0;
        let mut n = 0usize;
        while n + INDEL_MISMATCHES < size && off(n + INDEL_MISMATCHES - 1) - off(n) < INDEL_SPAN { first_edit = (n + INDEL_MISMATCHES) as i64; n += 1; }
        let mut last_edit: i64 = size as i64 - 1;
        let mut n = size as i64 - 1;
        while n >= INDEL_MISMATCHES as i64 - 1 && off(n as usize) - off(n as usize + 1 - INDEL_MISMATCHES) < INDEL_SPAN { last_edit = n - INDEL_MISMATCHES as i64; n -= 1; }
        let mut n = first_edit;
        while n <= last_edit {
            let (o, b) = edits[n as usize];
            read.bases[o] = b;
            read.quals[o] = GOOD_QUAL;
            n += 1;
        }
    }
    out
}
