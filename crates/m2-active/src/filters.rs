//! Mutect2's default read filters (`Mutect2Engine.makeStandardMutect2ReadFilters`), applied in order with
//! short-circuit AND semantics and per-filter counts exactly like GATK's `CountingReadFilter` chain.
//! (`Mutect2.getDefaultReadFilters` REPLACES the AssemblyRegionWalker defaults - WellformedReadFilter and
//! MappedReadFilter are already in the Mutect2 list - so nothing else is added by the engine.)

use crate::bam_input::RecordExtra;
use crate::header::MergedHeader;
use crate::local_util::is_unmapped;
use crate::params::Params;
use m2_core::types::*;

/// Names in GATK order (as printed in the GATK log summary).
pub const FILTER_NAMES: [&str; 12] = [
    "MappingQualityReadFilter",
    "MappingQualityAvailableReadFilter",
    "MappingQualityNotZeroReadFilter",
    "MappedReadFilter",
    "NotSecondaryAlignmentReadFilter",
    "NotDuplicateReadFilter",
    "PassesVendorQualityCheckReadFilter",
    "NonChimericOriginalAlignmentReadFilter",
    "NonZeroReferenceLengthAlignmentReadFilter",
    "ReadLengthReadFilter",
    "GoodCigarReadFilter",
    "WellformedReadFilter", // needs the header (contig lengths, read groups)
];

/// Per-filter counters (`CountingReadFilter`).
#[derive(Clone, Debug, Default)]
pub struct FilterCounts {
    /// number of reads rejected by each filter (index as in [`FILTER_NAMES`]); a read is counted for the
    /// first filter that rejects it
    pub filtered: [u64; 12],
    /// reads seen by the filter chain
    pub processed: u64,
    /// with a `Params::read_filter_chain`: reads rejected by each filter of the chain (by position)
    pub chain: Vec<u64>,
}

/// First verdict index of a read-filter chain (`Params::read_filter_chain`): verdict = `CHAIN_BASE + position`.
pub const CHAIN_BASE: usize = 12;

impl FilterCounts {
    pub fn total_filtered(&self) -> u64 { self.filtered.iter().sum::<u64>() + self.chain.iter().sum::<u64>() }
    /// Count a read rejected with the given verdict index.
    #[inline]
    pub fn bump(&mut self, verdict: usize) {
        if verdict < CHAIN_BASE { self.filtered[verdict] += 1; } else {
            let i = verdict - CHAIN_BASE;
            if self.chain.len() <= i { self.chain.resize(i + 1, 0); }
            self.chain[i] += 1;
        }
    }
    /// [`FilterCounts::summary`] for a run with `--disable-read-filter` (bit mask as in `Params::disabled_read_filters`)
    /// or a read-filter chain: only the filters that ran are listed, as in GATK.
    pub fn summary_for(&self, p: &Params) -> String {
        let mut s = match &p.read_filter_chain {
            Some(chain) => chain.summary(&self.chain),
            None => FILTER_NAMES.iter().zip(self.filtered.iter()).enumerate().filter(|(i, _)| p.disabled_read_filters & (1 << i) == 0)
                .map(|(_, (n, c))| format!("{} read(s) filtered by: {} \n", c, n)).collect(),
        };
        s.push_str(&format!("{} total reads filtered out of {} reads processed", self.total_filtered(), self.processed));
        s
    }
    /// Same text as GATK logs at the end of traversal (`CountingReadFilter.getSummaryLine`).
    pub fn summary(&self) -> String {
        let mut s = String::new();
        for (n, c) in FILTER_NAMES.iter().zip(self.filtered.iter()) {
            s.push_str(&format!("{} read(s) filtered by: {} \n", c, n));
        }
        s.push_str(&format!("{} total reads filtered out of {} reads processed", self.total_filtered(), self.processed));
        s
    }
}

/// htsjdk `Cigar.isValid(null, -1) == null`
pub fn cigar_is_valid(c: &[CigarElement]) -> bool {
    if c.is_empty() { return true; }
    let is_real = |op: CigarOp| matches!(op, CigarOp::M | CigarOp::Eq | CigarOp::X | CigarOp::I | CigarOp::D | CigarOp::N);
    let n = c.len();
    let mut seen_real = false;
    for i in 0..n {
        let e = c[i];
        if e.len == 0 { return false; }
        let op = e.op;
        if op.is_clipping() {
            if op == CigarOp::H {
                if i != 0 && i != n - 1 { return false; }
            } else if i == 0 || i == n - 1 {
            } else if i == 1 {
                if n == 3 && c[2].op == CigarOp::H {
                } else if c[0].op != CigarOp::H { return false; }
            } else if i == n - 2 {
                if c[n - 1].op != CigarOp::H { return false; }
            } else { return false; }
        } else if is_real(op) {
            seen_real = true;
            if op.is_indel() {
                for nx in &c[i + 1..] {
                    if (is_real(nx.op) && !nx.op.is_indel()) || nx.op == CigarOp::P { break; }
                    if nx.op.is_indel() && nx.op == op { return false; }
                }
            }
        } else if op == CigarOp::P {
            if i == 0 {
            } else if i == n - 1 { return false; }
            else if !is_real(c[i - 1].op) || !is_real(c[i + 1].op) { return false; }
        }
    }
    seen_real
}

/// GATK `CigarUtils.isGood`
pub fn cigar_is_good(c: &[CigarElement]) -> bool {
    if !cigar_is_valid(c) { return false; }
    // hasConsecutiveIndels
    let mut prev_indel = false;
    for e in c {
        let indel = e.op.is_indel();
        if prev_indel && indel { return false; }
        prev_indel = indel;
    }
    // startsOrEndsWithDeletionIgnoringClips
    for e in c.iter() { if e.op == CigarOp::D { return false; } else if !e.op.is_clipping() { break; } }
    for e in c.iter().rev() { if e.op == CigarOp::D { return false; } else if !e.op.is_clipping() { break; } }
    true
}

/// `WellformedReadFilter` (all eight sub-filters).
pub fn is_wellformed(r: &Read, extra: &RecordExtra, header: &MergedHeader) -> bool {
    let unmapped = is_unmapped(r);
    // ValidAlignmentStartReadFilter
    if !(unmapped || r.start > 0) { return false; }
    // ValidAlignmentEndReadFilter
    if !(unmapped || (r.end() - r.start + 1) >= 0) { return false; }
    // AlignmentAgreesWithHeaderReadFilter
    if !unmapped {
        if r.tid < 0 || r.tid as usize >= header.seq_dict.names.len() { return false; }
        if r.start > header.seq_dict.len(r.tid) { return false; }
    }
    // HasReadGroupReadFilter
    if !extra.has_read_group { return false; }
    // MatchingBasesAndQualsReadFilter
    if r.bases.len() != r.quals.len() { return false; }
    // ReadLengthEqualsCigarLengthReadFilter
    if !(unmapped || r.bases.len() == cigar_read_len(&r.cigar)) { return false; }
    // SeqIsStoredReadFilter
    if r.bases.is_empty() { return false; }
    // CigarContainsNoNOperator
    if r.cigar.iter().any(|e| e.op == CigarOp::N) { return false; }
    true
}

/// The filters that only look at flags, MAPQ and the position (`FILTER_NAMES[0..=6]`), in order.
/// A read that fails one of them can be rejected without decoding its cigar, bases, qualities and tags.
pub fn first_failing_cheap_filter(r: &Read, p: &Params) -> Option<usize> {
    if p.disabled_read_filters != 0 { return first_failing_cheap_filter_masked(r, p); }
    if (r.mapq as i32) < p.min_mapping_quality || (r.mapq as i32) > p.max_mapping_quality { return Some(0); }
    if r.mapq == 255 { return Some(1); }
    if r.mapq == 0 { return Some(2); }
    if is_unmapped(r) { return Some(3); }
    if r.is_secondary() { return Some(4); }
    if r.is_duplicate() { return Some(5); }
    if r.fails_vendor_qc() { return Some(6); }
    None
}

/// [`first_failing_cheap_filter`] with some filters switched off (`--disable-read-filter`).
fn first_failing_cheap_filter_masked(r: &Read, p: &Params) -> Option<usize> {
    let on = |i: usize| p.disabled_read_filters & (1 << i) == 0;
    if on(0) && ((r.mapq as i32) < p.min_mapping_quality || (r.mapq as i32) > p.max_mapping_quality) { return Some(0); }
    if on(1) && r.mapq == 255 { return Some(1); }
    if on(2) && r.mapq == 0 { return Some(2); }
    if on(3) && is_unmapped(r) { return Some(3); }
    if on(4) && r.is_secondary() { return Some(4); }
    if on(5) && r.is_duplicate() { return Some(5); }
    if on(6) && r.fails_vendor_qc() { return Some(6); }
    None
}

/// `FILTER_NAMES[7..]` for a read that passed [`first_failing_cheap_filter`].
pub fn first_failing_expensive_filter(r: &Read, extra: &RecordExtra, header: &MergedHeader, p: &Params) -> Option<usize> {
    let on = |i: usize| p.disabled_read_filters & (1 << i) == 0;
    if on(7) && !extra.non_chimeric_original_alignment { return Some(7); }
    if on(8) && !r.cigar.iter().any(|e| e.op.consumes_ref() && e.len > 0) { return Some(8); }
    if on(9) && ((r.bases.len() as i64) < p.min_read_length as i64 || r.bases.len() > p.max_read_length) { return Some(9); }
    if on(10) && !cigar_is_good(&r.cigar) { return Some(10); }
    if on(11) && !is_wellformed(r, extra, header) { return Some(11); }
    None
}

/// Returns `None` if the read passes all filters, else the index (into [`FILTER_NAMES`]) of the first failing one.
pub fn first_failing_filter(r: &Read, extra: &RecordExtra, header: &MergedHeader, p: &Params) -> Option<usize> {
    if let Some(chain) = &p.read_filter_chain { return chain.first_failing(r, extra, header).map(|i| CHAIN_BASE + i); }
    first_failing_cheap_filter(r, p).or_else(|| first_failing_expensive_filter(r, extra, header, p))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn good_cigar() {
        // expected values produced with GATK CigarUtils.isGood (see NOTES.md)
        for (c, good) in [("100M", true), ("10S90M", true), ("10H10S80M", true), ("5M5I5D5M", false), ("5D95M", false),
                          ("10S5D85M", false), ("95M5D", false), ("95M5D5S", false), ("5I95M", true), ("50M0I50M", false),
                          ("10M5S85M", false), ("5S", false), ("*", true), ("10M2I3M2I10M", true), ("10M2I2S", true),
                          ("10M2P10M", true), ("10M2D2P2D10M", true), ("3H10M3H", true), ("10M3H10M", false)] {
            assert_eq!(cigar_is_good(&cigar_from_str(c)), good, "{}", c);
        }
    }
}
