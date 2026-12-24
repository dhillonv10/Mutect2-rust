//! GATK `ComposeSTRTableFile` (4.6.1.0): scans the reference for short tandem repeats and writes the sampled
//! sites as the STR table zip that `CalibrateDragstrModel` reads.
//!
//! At every position that is not inside the repeat found before, the period (1 ..= `--max-period`) with the most
//! repeat units is taken (ties go to the shorter period); the repeat is extended in both directions over the
//! whole contig, whatever the traversal intervals are. Each (contig, period, repeat count) combination has a
//! running number that starts at the contig index; the decimation table decides from its low bits whether the
//! site is written.

use crate::intervals::{self, IntervalRules};
use crate::str_table::{DecimationTable, Locus, StrTableBuilder};
use crate::Res;
use m2_active::reference::Reference;
use m2_core::types::Loc;
use std::path::PathBuf;

/// `ComposeSTRTableFile` arguments.
#[derive(Clone, Debug)]
pub struct ComposeArgs {
    /// `-R`
    pub reference: PathBuf,
    /// `-O`
    pub output: PathBuf,
    /// `--decimation`: `DEFAULT`, `NONE` or a matrix file
    pub decimation: String,
    /// `--generate-sites-text-output`
    pub generate_sites_text_output: bool,
    /// `--max-period` (1..=20)
    pub max_period: i32,
    /// `--max-repeats` (1..=100)
    pub max_repeats: i32,
    /// `-L`, `-XL`, `-ip`, `-ixp`, `-isr`, `-imr`
    pub intervals: Vec<String>,
    pub exclude_intervals: Vec<String>,
    pub interval_padding: i64,
    pub interval_exclusion_padding: i64,
    pub interval_rules: IntervalRules,
    /// `--sequence-dictionary`: its `@SQ` lines go into the table instead of those of the reference's `.dict`
    /// (same contigs required)
    pub sequence_dictionary: Option<PathBuf>,
    /// the `commandLine` annotation of `summary.txt`
    pub command_line: String,
}

impl Default for ComposeArgs {
    fn default() -> Self {
        ComposeArgs {
            reference: PathBuf::new(), output: PathBuf::new(), decimation: "DEFAULT".to_string(), generate_sites_text_output: false, max_period: 8, max_repeats: 20,
            intervals: Vec::new(), exclude_intervals: Vec::new(), interval_padding: 0, interval_exclusion_padding: 0, interval_rules: Default::default(),
            sequence_dictionary: None, command_line: String::new(),
        }
    }
}

/// What a run did.
#[derive(Clone, Debug, Default)]
pub struct ComposeSummary {
    /// sites written
    pub emitted: u64,
    /// sites found (written or decimated)
    pub total: u64,
    pub warnings: Vec<String>,
}

/// `Nucleotide.decode(base)` reduced to what the scan needs: 1..=4 for A, C, G, T/U (either case), 5 for the other
/// IUPAC codes (valid but not standard) and 0 for anything else (`INVALID`, never equal to anything).
const fn nucleotide_codes() -> [u8; 256] {
    let mut t = [0u8; 256];
    let std: [(u8, u8); 5] = [(b'A', 1), (b'C', 2), (b'G', 3), (b'T', 4), (b'U', 4)];
    let mut i = 0;
    while i < std.len() {
        t[std[i].0 as usize] = std[i].1;
        t[(std[i].0 + 32) as usize] = std[i].1;
        i += 1;
    }
    // each ambiguity code is its own value
    let amb = *b"RYSWKMBDHVN";
    let mut i = 0;
    while i < amb.len() {
        t[amb[i] as usize] = 5 + i as u8;
        t[(amb[i] + 32) as usize] = 5 + i as u8;
        i += 1;
    }
    t
}
const CODES: [u8; 256] = nucleotide_codes();

/// `BestPeriodRepeat`
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BestPeriodRepeat {
    pub period: i32,
    pub repeats: i32,
    /// 1-based, inclusive
    pub start: i64,
    pub end: i64,
}

/// `findBestPeriodRepeatCombination(sequence, pos, length, unitBuffer)`: the STR at 1-based `pos` of the contig
/// `seq`; `None` if the base there is not A, C, G or T.
pub fn find_best_period_repeat(seq: &[u8], pos: i64, max_period: i32) -> Option<BestPeriodRepeat> {
    let codes: Vec<u8> = seq.iter().map(|&b| CODES[b as usize]).collect();
    find_best_in_codes(&codes, pos, max_period)
}

/// [`find_best_period_repeat`] on the nucleotide codes of the contig (see `CODES`; 0 never equals anything).
#[inline]
fn find_best_in_codes(codes: &[u8], pos: i64, max_period: i32) -> Option<BestPeriodRepeat> {
    let length = codes.len() as i64;
    let code = |p: i64| codes[(p - 1) as usize];
    let is_standard = |c: u8| (1..=4).contains(&c);
    let first = code(pos);
    if !is_standard(first) { return None; }
    // copyBytesAt: the unit is cut at the end of the contig
    let max_period_at_pos = (max_period as i64).min(length - pos + 1) as i32;
    // period 1
    let mut beg = pos - 1;
    while beg >= 1 && code(beg) == first { beg -= 1; }
    beg += 1;
    let mut end = pos + 1;
    while end <= length && code(end) == first { end += 1; }
    end -= 1;
    let mut best = BestPeriodRepeat { period: 1, repeats: (end - beg + 1) as i32, start: beg, end };
    for period in 2..=max_period_at_pos {
        // the last base of the unit must be A, C, G or T
        if !is_standard(code(pos + period as i64 - 1)) { break; }
        let unit = &codes[(pos - 1) as usize..(pos - 1) as usize + period as usize];
        let mut beg = pos - 1;
        let mut cmp = period - 1;
        while beg >= 1 && code(beg) == unit[cmp as usize] {
            cmp -= 1;
            if cmp == -1 { cmp = period - 1; }
            beg -= 1;
        }
        beg += 1;
        let mut cmp = 0;
        let mut end = pos + period as i64;
        while end <= length && code(end) == unit[cmp as usize] {
            cmp += 1;
            if cmp == period { cmp = 0; }
            end += 1;
        }
        end -= 1;
        // updateIfBetter
        let repeats = (end - beg + 1) as i32 / period;
        if repeats > best.repeats || (repeats == best.repeats && period < best.period) {
            best = BestPeriodRepeat { period, repeats, start: beg, end };
        }
    }
    Some(best)
}

/// `ComposeSTRTableFile.traverse()`
pub fn run_compose_str_table(a: &ComposeArgs) -> Res<ComposeSummary> {
    if !(1..=20).contains(&a.max_period) {
        return Err(format!("A USER ERROR has occurred: Argument --max-period has a bad value: {}. Allowed range [1, 20]", a.max_period).into());
    }
    if !(1..=100).contains(&a.max_repeats) {
        return Err(format!("A USER ERROR has occurred: Argument --max-repeats has a bad value: {}. Allowed range [1, 100]", a.max_repeats).into());
    }
    let (max_period, max_repeat) = (a.max_period as usize, a.max_repeats as usize);
    let decimation = DecimationTable::new(&a.decimation)?;
    let mut summary = ComposeSummary::default();
    if decimation.is_empty() {
        summary.warnings.push("Decimation matrix path provided does not seem to contain any values, we will proceed without any decimation".to_string());
    }
    let reference = Reference::open(&a.reference).map_err(|e| e.to_string())?;
    let dict = reference.dict().clone();
    // reference.dict: the dictionary of the reference, i.e. the .dict next to the FASTA
    let dict_text = match &a.sequence_dictionary {
        Some(p) => Some(crate::calibrate_dragstr::master_dictionary_text(p, &dict)?),
        None => crate::calibrate_dragstr::dictionary_path_of(&a.reference).and_then(|p| std::fs::read_to_string(p).ok()),
    };
    if dict_text.is_none() {
        summary.warnings.push(format!("no sequence dictionary (.dict) found for {}: reference.dict is written from the FASTA index, without the attributes a .dict would have (GATK requires the .dict)", a.reference.display()));
    }
    let dictionary_text = crate::str_table::encode_reference_dictionary(dict_text.as_deref(), &dict);

    // composeAndGroupTraversalIntervalsByContig: whole contigs, or the user intervals sorted and merged (abutting
    // ones too), contig by contig in dictionary order
    let header = m2_active::MergedHeader::from_headers(&[("@HD\tVN:1.6\n".to_string(), dict.clone())]).map_err(|e| e.to_string())?;
    let user_intervals = !a.intervals.is_empty() || !a.exclude_intervals.is_empty();
    let resolved = intervals::resolve_with(&a.intervals, &a.exclude_intervals, a.interval_padding, a.interval_exclusion_padding, &header, a.interval_rules)?;
    let mut locs: Vec<Loc> = Vec::with_capacity(resolved.len());
    for l in resolved {
        match locs.last_mut() {
            Some(p) if user_intervals && p.tid == l.tid && l.start <= p.end + 1 => p.end = p.end.max(l.end),
            _ => locs.push(l),
        }
    }

    let mut out = StrTableBuilder::new(dict.clone(), &dictionary_text, decimation.clone(), a.generate_sites_text_output, max_period, max_repeat)?;
    out.annotate("commandLine", &a.command_line);
    // nextMasks[contig][period][repeats]: the running numbers start at the contig index
    let mut i = 0usize;
    while i < locs.len() {
        let tid = locs[i].tid;
        let mut seq = reference.load_contig(dict.name(tid)).map_err(|e| e.to_string())?;
        for b in seq.iter_mut() { *b = CODES[*b as usize]; }
        let mut next_masks = vec![tid; (max_period + 1) * (max_repeat + 1)];
        while i < locs.len() && locs[i].tid == tid {
            let (seq_start, seq_end) = (locs[i].start, locs[i].end.min(seq.len() as i64));
            let mut pos = seq_start;
            while pos <= seq_end {
                if let Some(best) = find_best_in_codes(&seq, pos, a.max_period) {
                    pos = best.end;
                    // emitOrDecimateSTR
                    let effective_repeats = (best.repeats as usize).min(max_repeat);
                    let slot = &mut next_masks[best.period as usize * (max_repeat + 1) + effective_repeats];
                    let mask = *slot as i64;
                    *slot = slot.wrapping_add(1);
                    summary.total += 1;
                    if !decimation.decimate(mask, best.period as usize, best.repeats as i64) {
                        // `(short) (best.end - best.start + 1)`
                        let locus = Locus::make(tid, best.start, best.period as i8, (best.end - best.start + 1) as i16, mask)
                            .map_err(|e| format!("{e} (the repeat at {}:{}-{} is longer than a Java short can hold; GATK fails here too)", dict.name(tid), best.start, best.end))?;
                        out.emit(&locus)?;
                    } else {
                        out.decimate(best.period as usize, best.repeats as usize);
                    }
                }
                pos += 1;
            }
            i += 1;
        }
    }
    summary.emitted = out.records;
    out.store(&a.output)?;
    Ok(summary)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn best(seq: &str, pos: i64) -> Option<(i32, i32, i64, i64)> {
        find_best_period_repeat(seq.as_bytes(), pos, 8).map(|b| (b.period, b.repeats, b.start, b.end))
    }

    #[test]
    fn best_period_and_repeat() {
        // homopolymer, extended in both directions from any position inside it
        assert_eq!(best("CAAAAT", 3), Some((1, 4, 2, 5)));
        // the period with the most units wins, ties go to the shorter period
        assert_eq!(best("ACGACGT", 1), Some((3, 2, 1, 6)));
        assert_eq!(best("TCGCGTTGACGCGTTGA", 2), Some((2, 2, 2, 5)));
        assert_eq!(best("TCGCGTTGACGCGTTGA", 6), Some((1, 2, 6, 7)));
        // ... so a later site can start before an earlier one (period 8 from position 8 reaches back to 2)
        assert_eq!(best("TCGCGTTGACGCGTTGA", 8), Some((8, 2, 2, 17)));
        // N: no site at an N; a unit never contains one; an N never matches
        assert_eq!(best("ANNA", 2), None);
        assert_eq!(best("ACNACN", 1), Some((1, 1, 1, 1)));
        assert_eq!(best("NANAN", 2), Some((1, 1, 2, 2)));
        // lower case is the same base
        assert_eq!(best("acACac", 3), Some((2, 3, 1, 6)));
        // a partial unit at the end belongs to the site but is not a repeat
        assert_eq!(best("GACACAT", 2), Some((2, 2, 2, 6)));
        // the unit is cut at the end of the contig
        assert_eq!(best("TTACG", 3), Some((1, 1, 3, 3)));
    }
}
