//! GATK `CalibrateDragstrModel` (4.6.1.0): estimates the DRAGstr model parameters of a sample from the reads over
//! the sites of an STR table (`ComposeSTRTableFile`), with `DragstrParametersEstimator`, `DragstrHyperParameters`,
//! `DoubleSequence`, `DragstrParamsBuilder`, `DragstrLocusCase(s)` and `StratifiedDragstrLocusCases`.
//!
//! Nothing here is random: sites are sampled by the decimation masks stored in the STR table, and the estimate is
//! an exhaustive search over the grids of the gap-penalty and indel-prior values.

use crate::intervals::{self, IntervalRules};
use crate::str_table::{DecimationTable, Locus, StrTable};
use crate::Res;
use m2_active::MergedHeader;
use m2_core::types::{Loc, SeqDict};
use m2_filter::jmath;
use m2_likelihood::dragstr::DragstrParams;
use rust_htslib::bam::{self, Read as BamRead};
use std::io::Write;
use std::path::{Path, PathBuf};

fn err(e: impl std::fmt::Display) -> Box<dyn std::error::Error + Send + Sync> {
    e.to_string().into()
}

/// The `.dict` htsjdk looks for next to a FASTA (`ReferenceSequenceFileFactory.getDefaultDictionaryForReferenceSequence`).
pub fn dictionary_path_of(fasta: &Path) -> Option<PathBuf> {
    let s = fasta.to_str()?;
    for ext in [".fasta.gz", ".fa.gz", ".fna.gz", ".txt.gz", ".fasta", ".fa", ".fna", ".txt"] {
        if let Some(stem) = s.strip_suffix(ext) {
            let p = PathBuf::from(format!("{stem}.dict"));
            return p.is_file().then_some(p);
        }
    }
    let p = fasta.with_extension("dict");
    p.is_file().then_some(p)
}

// ------------------------------------------------------------------------------------------------------------
// DoubleSequence, DragstrHyperParameters
// ------------------------------------------------------------------------------------------------------------

/// `DoubleSequence`: `start:step:end`.
#[derive(Clone, Debug, PartialEq)]
pub struct DoubleSequence {
    input: String,
    values: Vec<f64>,
}

/// Length of the prefix of `s` that matches `[-+]?[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?` (0 if none does).
fn double_prefix(s: &[u8]) -> usize {
    let digits = |from: usize| s[from..].iter().take_while(|b| b.is_ascii_digit()).count();
    let mut i = 0;
    if i < s.len() && (s[i] == b'+' || s[i] == b'-') { i += 1; }
    let int = digits(i);
    let mut end = 0;
    // with a dot: digits must follow it; without: the integer digits are the mantissa
    if i + int < s.len() && s[i + int] == b'.' && digits(i + int + 1) > 0 {
        end = i + int + 1 + digits(i + int + 1);
    } else if int > 0 {
        end = i + int;
    }
    if end == 0 { return 0; }
    if end < s.len() && (s[end] == b'e' || s[end] == b'E') {
        let mut j = end + 1;
        if j < s.len() && (s[j] == b'+' || s[j] == b'-') { j += 1; }
        if digits(j) > 0 { end = j + digits(j); }
    }
    end
}

impl DoubleSequence {
    pub fn new(descriptor: &str) -> Res<DoubleSequence> {
        let bad = || -> Box<dyn std::error::Error + Send + Sync> { format!("A USER ERROR has occurred: Argument invalid double sequence specificatior: {descriptor} has a bad value") .into() };
        let b = descriptor.as_bytes();
        let mut parts = Vec::with_capacity(3);
        let mut p = 0;
        for k in 0..3 {
            let n = double_prefix(&b[p..]);
            if n == 0 { return Err(bad()); }
            parts.push(&descriptor[p..p + n]);
            p += n;
            if k < 2 {
                if b.get(p) != Some(&b':') { return Err(bad()); }
                p += 1;
            }
        }
        if p != b.len() { return Err(bad()); }
        let parse = |s: &str, role: &str| s.parse::<f64>().map_err(|_| format!("A USER ERROR has occurred: Bad input: {role} is not a double formatted string: {s}"));
        let (start, step, limit) = (parse(parts[0], "start")?, parse(parts[1], "step")?, parse(parts[2], "limit")?);
        let values = doubles(start, limit, step).map_err(|e| format!("A USER ERROR has occurred: Bad input: {e} ({descriptor})"))?;
        Ok(DoubleSequence { input: descriptor.to_string(), values })
    }
    pub fn values(&self) -> &[f64] { &self.values }
    pub fn input(&self) -> &str { &self.input }
    /// `min()`: the smaller end of a sequence of more than two values, else the first value.
    pub fn min(&self) -> f64 {
        let v = &self.values;
        if v.len() > 2 { jmath::jmin(v[0], v[v.len() - 1]) } else { v.first().copied().unwrap_or(f64::NAN) }
    }
    pub fn max(&self) -> f64 {
        let v = &self.values;
        if v.len() > 2 { jmath::jmax(v[0], v[v.len() - 1]) } else { v.first().copied().unwrap_or(f64::NAN) }
    }
    pub fn step(&self) -> f64 {
        if self.values.len() < 2 { f64::NAN } else { self.values[1] - self.values[0] }
    }
}

/// `MathUtils.doubles(start, limit, step)`
fn doubles(start: f64, limit: f64, step: f64) -> Result<Vec<f64>, String> {
    for (v, what) in [(start, "start"), (limit, "limit"), (step, "step")] {
        if !v.is_finite() { return Err(format!("the {what} must be finite")); }
    }
    let tolerance = jmath::pow(10.0, jmath::jmin(0.0, jmath::log10(step.abs()) - 3.0).floor());
    let diff = limit - start;
    if diff.abs() < tolerance { return Ok(vec![start]); }
    if !(diff * step > 0.0) { return Err("the difference between start and end must have the same sign as the step".to_string()); }
    let length = jmath::round((1.0 + tolerance + diff / step).floor());
    if length > i32::MAX as i64 { return Err(format!("cannot produce such a large sequence with {length} elements")); }
    let mut result: Vec<f64> = (0..length).map(|i| start + step * i as f64).collect();
    if let Some(last) = result.last_mut() {
        if (*last - limit).abs() <= tolerance { *last = limit; }
    }
    Ok(result)
}

/// `DragstrHyperParameters`
#[derive(Clone, Debug)]
pub struct HyperParameters {
    /// `--gp-values` (10:1.0:50)
    pub gp_values: DoubleSequence,
    /// `--api-values` (0:1.0:40)
    pub api_values: DoubleSequence,
    /// `--gop-values` (10:.25:50)
    pub gop_values: DoubleSequence,
    /// `--het-to-hom-ratio` (2.0)
    pub het_to_hom_ratio: f64,
    /// `--min-loci-count` (50)
    pub min_loci_count: i32,
    /// `--api-mono-threshold` (3)
    pub api_mono_threshold: i32,
    /// `--max-period` (8; 2..=10)
    pub max_period: i32,
    /// `--max-repeats` (20; 2..=100)
    pub max_repeat_length: i32,
    /// `--minimum-depth` (10)
    pub min_depth: i32,
    /// `--pileup-padding` (5)
    pub str_padding: i32,
    /// `--sampling-min-mq` (20)
    pub min_mq: i32,
    /// whether `--gp-values` / `--api-values` were given (GATK's `validate` compares object identity)
    pub gp_given: bool,
    pub api_given: bool,
}

impl Default for HyperParameters {
    fn default() -> Self {
        HyperParameters {
            gp_values: DoubleSequence::new("10:1.0:50").unwrap(), api_values: DoubleSequence::new("0:1.0:40").unwrap(), gop_values: DoubleSequence::new("10:.25:50").unwrap(),
            het_to_hom_ratio: 2.0, min_loci_count: 50, api_mono_threshold: 3, max_period: 8, max_repeat_length: 20, min_depth: 10, str_padding: 5, min_mq: 20, gp_given: false, api_given: false,
        }
    }
}

impl HyperParameters {
    /// The argument ranges Barclay enforces, then `DragstrHyperParameters.validate()` (an `else if` chain: only
    /// the first of the non-default settings is looked at).
    pub fn validate(&self) -> Res<()> {
        let range = |name: &str, v: f64, ok: bool, allowed: &str| -> Res<()> {
            if ok { Ok(()) } else { Err(format!("A USER ERROR has occurred: Argument --{name} has a bad value: {v}. Allowed range {allowed}").into()) }
        };
        range("het-to-hom-ratio", self.het_to_hom_ratio, self.het_to_hom_ratio >= 0.0, "[0, Infinity]")?;
        range("min-loci-count", self.min_loci_count as f64, self.min_loci_count >= 1, "[1, Infinity]")?;
        range("api-mono-threshold", self.api_mono_threshold as f64, self.api_mono_threshold >= 0, "[0, Infinity]")?;
        range("max-period", self.max_period as f64, (2..=10).contains(&self.max_period), "[2, 10]")?;
        range("max-repeats", self.max_repeat_length as f64, (2..=100).contains(&self.max_repeat_length), "[2, 100]")?;
        let phred = |name: &str, s: &DoubleSequence| -> Res<()> {
            match s.values().iter().find(|d| !d.is_finite() || **d < 0.0) {
                Some(d) => Err(format!("A USER ERROR has occurred: Argument {name} has a bad value: Not a valid Phred value: {}", jmath::double_to_string(*d)).into()),
                None => Ok(()),
            }
        };
        if self.gp_given {
            phred("gp-values", &self.gp_values)?;
        } else if self.api_given {
            phred("api-values", &self.api_values)?;
        } else if !self.het_to_hom_ratio.is_finite() || self.het_to_hom_ratio <= 0.0 {
            return Err(format!("A USER ERROR has occurred: Argument het-to-hom-ratio has a bad value: must be finite and greater than 0 but found {}", jmath::double_to_string(self.het_to_hom_ratio)).into());
        }
        Ok(())
    }
}

// ------------------------------------------------------------------------------------------------------------
// cases
// ------------------------------------------------------------------------------------------------------------

/// `DragstrLocusCase`: what the reads show at one site.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Case {
    pub locus: Locus,
    /// reads that span the padded repeat
    pub depth: i32,
    /// insertions and deletions of those reads inside the repeat
    pub indels: i32,
    /// lowest mapping quality among them (255 if there are none)
    pub min_mq: i32,
    /// supplementary alignments among them
    pub n_sup: i32,
}

impl Case {
    #[inline]
    fn qualifies(&self, min_depth: i32, min_mq: i32, max_sup: i32) -> bool {
        self.depth >= min_depth && self.n_sup <= max_sup && self.min_mq >= min_mq
    }
}

/// `StratifiedDragstrLocusCases`: the cases by `[period - 1][min(repeats, maxRepeats) - 1]`.
#[derive(Clone, Debug)]
pub struct Stratified {
    pub bins: Vec<Vec<Vec<Case>>>,
}

impl Stratified {
    pub fn new(max_period: usize, max_repeats: usize) -> Stratified {
        Stratified { bins: vec![vec![Vec::new(); max_repeats]; max_period] }
    }
    /// `add(caze)`
    pub fn add(&mut self, c: Case) -> Res<()> {
        let (period, repeats) = (c.locus.period(), c.locus.repeats());
        if period < 1 || period as usize > self.bins.len() {
            return Err(format!("a site of the STR table has period {period}, beyond --max-period {} (GATK fails here too: the table was made with a larger --max-period)", self.bins.len()).into());
        }
        let row = &mut self.bins[period as usize - 1];
        let j = (row.len() as i32 - 1).min(repeats - 1);
        if j < 0 { return Err("the input case has a repeat-length smaller than this collections".into()); }
        row[j as usize].push(c);
        Ok(())
    }
    /// `get(period, repeats)`
    #[inline]
    pub fn get(&self, period: usize, repeats: usize) -> &Vec<Case> {
        let row = &self.bins[period - 1];
        &row[(repeats - 1).min(row.len() - 1)]
    }
    pub fn size(&self) -> usize { self.bins.iter().flatten().map(|b| b.len()).sum() }
    /// `qualifyingOnly(minDepth, minMQ, maxSup)`
    pub fn qualifying_only(&self, min_depth: i32, min_mq: i32, max_sup: i32) -> Stratified {
        Stratified { bins: self.bins.iter().map(|row| row.iter().map(|b| b.iter().filter(|c| c.qualifies(min_depth, min_mq, max_sup)).copied().collect()).collect()).collect() }
    }
}

// ------------------------------------------------------------------------------------------------------------
// reads
// ------------------------------------------------------------------------------------------------------------

/// What `CalibrateDragstrModel` looks at in a read, and as an entry of the read buffer an `EquivalentReadSet`:
/// `count` reads of one start, end and [`equivalence_hash`], with the mapping quality, supplementary flag and
/// CIGAR of the set's example read.
struct LiteRead {
    start: i32,
    end: i32,
    mq: i32,
    supplementary: bool,
    /// BAM-encoded CIGAR (`length << 4 | op`)
    cigar: Vec<u32>,
    /// reads in the set
    count: i32,
}

/// Stand-ins for `CigarOperator.hashCode()` (M, I, D, N, S, H, P, =, X). In Java these are identity hash codes,
/// 31-bit numbers that change from run to run, so GATK's own hash of two CIGARs with different operators
/// collides by chance only (about 1 in 2^31 per pair); fixed numbers of the same kind keep that property.
const OPERATOR_HASH: [i32; 9] = [0x2f0b_9d17, 0x5c61_e3a9, 0x1b87_4f63, 0x7a35_c0d5, 0x4e92_167b, 0x09d4_ab31, 0x63f8_52c7, 0x3817_e98d, 0x16ac_7d4f];

/// `EquivalentReadSet.hashCode(read)`: `((Boolean.hashCode(supplementary) * 31) + mq * 31) + cigar.hashCode()`
/// in Java `int` arithmetic. The read buffer joins the reads of one start and end by this number alone (it never
/// calls `belongs`), so reads that differ can fall into one set: a supplementary read of mapping quality q + 6
/// and a primary one of quality q with the same CIGAR (`Boolean.hashCode` is 1231 / 1237), or CIGARs with the
/// same operators whose lengths cancel in the polynomial.
fn equivalence_hash(supplementary: bool, mq: i32, cigar: &[u32]) -> i32 {
    let mut h = 1i32; // List.hashCode
    for &c in cigar {
        let element = 31i32.wrapping_mul((c >> 4) as i32).wrapping_add(OPERATOR_HASH.get((c & 0xf) as usize).copied().unwrap_or(0));
        h = h.wrapping_mul(31).wrapping_add(element);
    }
    (if supplementary { 1231i32 } else { 1237 }).wrapping_mul(31).wrapping_add(mq.wrapping_mul(31)).wrapping_add(h)
}

/// flags of the reads that are discarded: unmapped, secondary, failing vendor quality checks
const DISCARD_FLAGS: u16 = 0x4 | 0x100 | 0x200;

struct FileCursor {
    path: PathBuf,
    reader: bam::IndexedReader,
    record: bam::Record,
    head: Option<LiteRead>,
    fetching: bool,
}

/// The inputs of one thread: `ReadsPathDataSource.query(interval)` reduced to the fields above, with the read
/// filter of `readStream` and the `DRAGENMappingQualityReadTransformer` (an `XQ` tag replaces the mapping quality).
struct Reads {
    files: Vec<FileCursor>,
}

impl Reads {
    fn open(paths: &[PathBuf], reference: &Path) -> Res<Reads> {
        let mut files = Vec::with_capacity(paths.len());
        for p in paths {
            let reader = m2_active::bam_input::open_indexed(p, Some(reference)).map_err(err)?;
            files.push(FileCursor { path: p.clone(), reader, record: bam::Record::new(), head: None, fetching: false });
        }
        Ok(Reads { files })
    }

    /// Starts the query of `[start, end]` (1-based) on merged contig `tid`.
    fn query(&mut self, header: &MergedHeader, tid: i32, start: i64, end: i64) -> Res<()> {
        for (i, f) in self.files.iter_mut().enumerate() {
            f.head = None;
            f.fetching = false;
            let Some(file_tid) = m2_active::bam_input::file_tid(header.tid_map(i), tid) else { continue };
            f.reader.fetch((file_tid, start - 1, end)).map_err(|e| format!("query of {} failed: {e}", f.path.display()))?;
            f.fetching = true;
            Self::advance(f)?;
        }
        Ok(())
    }

    fn advance(f: &mut FileCursor) -> Res<()> {
        f.head = None;
        while f.fetching {
            match f.reader.read(&mut f.record) {
                None => f.fetching = false,
                Some(Err(e)) => return Err(format!("reading {} failed: {e}", f.path.display()).into()),
                Some(Ok(())) => {
                    let rec = &f.record;
                    if rec.flags() & DISCARD_FLAGS != 0 { continue; }
                    let cigar = rec.raw_cigar();
                    let ref_len: i64 = cigar.iter().filter(|&&c| matches!(c & 0xf, 0 | 2 | 3 | 7 | 8)).map(|&c| (c >> 4) as i64).sum();
                    // read.getAssignedStart() <= read.getEnd()
                    if ref_len < 1 { continue; }
                    let start = rec.pos() + 1;
                    let mut mq = rec.mapq() as i32;
                    // DRAGENMappingQualityReadTransformer: read.getAttributeAsInteger("XQ")
                    if let Ok(aux) = rec.aux(b"XQ") {
                        use rust_htslib::bam::record::Aux;
                        mq = match aux {
                            Aux::I8(v) => v as i32, Aux::U8(v) => v as i32, Aux::I16(v) => v as i32, Aux::U16(v) => v as i32, Aux::I32(v) => v, Aux::U32(v) => v as i32,
                            Aux::String(s) => s.parse::<i32>().map_err(|_| format!("Attribute XQ not of (or convertible to) type integer (read {})", String::from_utf8_lossy(rec.qname())))?,
                            Aux::Char(c) => (c as char).to_string().parse::<i32>().map_err(|_| format!("Attribute XQ not of (or convertible to) type integer (read {})", String::from_utf8_lossy(rec.qname())))?,
                            _ => return Err(format!("Attribute XQ not of (or convertible to) type integer (read {})", String::from_utf8_lossy(rec.qname())).into()),
                        };
                    }
                    f.head = Some(LiteRead { start: start as i32, end: (start + ref_len - 1) as i32, mq, supplementary: rec.flags() & 0x800 != 0, cigar: cigar.to_vec(), count: 1 });
                    return Ok(());
                }
            }
        }
        Ok(())
    }

    /// The next read of the query. One input: file order. Several: htsjdk's `MergingSamRecordIterator`, which
    /// orders the heads of the inputs with `SAMRecordCoordinateComparator` (start, strand, name, flags, mapping
    /// quality, mate, insert size); the order among reads of one start decides which read is the example of a
    /// set of the read buffer.
    fn next_read(&mut self) -> Res<Option<LiteRead>> {
        use m2_active::bam_input::{coordinate_compare_keys, SortKey};
        // the reads of a query are on one contig; the mate's contig is compared by the index in its own file
        fn key(f: &FileCursor) -> SortKey<'_> {
            let r = &f.record;
            SortKey { tid: 0, start: r.pos() + 1, flags: r.flags(), name: r.qname(), mapq: r.mapq(), mate_tid: r.mtid(), mate_start: r.mpos() + 1, tlen: r.insert_size() as i32 }
        }
        let mut best: Option<usize> = None;
        for (i, f) in self.files.iter().enumerate() {
            if f.head.is_some() && best.is_none_or(|b| coordinate_compare_keys(&key(f), &key(&self.files[b])) == std::cmp::Ordering::Less) { best = Some(i); }
        }
        let Some(i) = best else { return Ok(None) };
        let out = self.files[i].head.take();
        Self::advance(&mut self.files[i])?;
        Ok(out)
    }
}

/// `ShardReadBuffer`: the reads read so far that may still overlap a site, as sets of equivalent reads in the
/// order their first read came (by start). GATK keeps an interval tree with one node per start and end, each
/// node a map from [`equivalence_hash`] to a set; here the sets of a node are entries with the same start and end,
/// and the removed ones make a dead prefix that is cut off now and then.
#[derive(Default)]
struct ReadBuffer {
    reads: Vec<LiteRead>,
    /// `equivalence_hash` of the entries of `reads`
    hashes: Vec<i32>,
    /// index of the first live entry
    head: usize,
}

impl ReadBuffer {
    fn live(&self) -> &[LiteRead] { &self.reads[self.head..] }

    /// `add(start, end, read)`, i.e. `IntervalTree.merge` with `mergeEquivalentReadSets(new, present)`:
    /// * no node of this start and end: a new node with the read as a set of one;
    /// * the node has one set: with the same hash the NEW read becomes the example of the set (the function
    ///   copies the new singleton map and adds the old set's size to it), with another hash there are two sets;
    /// * the node has several sets: the read joins the set of its hash (whose example stays) or makes a new one.
    fn push(&mut self, r: LiteRead) {
        let hash = equivalence_hash(r.supplementary, r.mq, &r.cigar);
        // the entries of the node are among those of the same start, which are the last ones
        let (mut sets, mut same) = (0usize, None);
        for i in (self.head..self.reads.len()).rev() {
            let e = &self.reads[i];
            if e.start != r.start { break; }
            if e.end == r.end {
                sets += 1;
                if self.hashes[i] == hash { same = Some(i); }
            }
        }
        match same {
            Some(i) if sets == 1 => {
                let count = self.reads[i].count + 1;
                self.reads[i] = LiteRead { count, ..r };
            }
            Some(i) => self.reads[i].count += 1,
            None => {
                self.reads.push(r);
                self.hashes.push(hash);
            }
        }
    }

    /// `removeUpstreamFrom(start)`: drops the entries that end before `start` (they all start before it, so only
    /// that prefix is looked at; the order of the others is kept).
    fn remove_upstream_from(&mut self, start: i64) {
        let n = self.head + self.reads[self.head..].partition_point(|r| (r.start as i64) < start);
        let mut w = n;
        for i in (self.head..n).rev() {
            if self.reads[i].end as i64 >= start {
                w -= 1;
                self.reads.swap(w, i);
                self.hashes.swap(w, i);
            }
        }
        self.head = w;
        if self.head > 4096 && self.head * 2 > self.reads.len() {
            self.reads.drain(..self.head);
            self.hashes.drain(..self.head);
            self.head = 0;
        }
    }
}

/// `DragstrLocusCaseCollector`: the case of `locus` given the read sets of the buffer (sorted by start).
fn compose_case(locus: &Locus, buffer: &[LiteRead], padding: i64, contig_length: i64) -> Res<Case> {
    let (str_start, str_end) = (locus.start, locus.end());
    let str_end_plus_one = str_end + 1;
    let padded_start = 1.max(str_start - padding);
    let padded_end = contig_length.min(str_end + padding);
    let (mut n, mut k, mut n_sup) = (0i32, 0i32, 0i32);
    let mut min_mq = 255i32; // SAMRecord.UNKNOWN_MAPPING_QUALITY
    for r in buffer {
        // ShardReadBuffer.overlapping(locus.start, locus.end); the reads after this one start later still
        if r.start as i64 > str_end { break; }
        if (r.end as i64) < str_start { continue; }
        if r.start as i64 <= padded_start && r.end as i64 >= padded_end {
            // the whole set counts as its example read
            let size = r.count;
            if r.supplementary { n_sup += size; }
            min_mq = min_mq.min(r.mq);
            let mut ref_pos = r.start as i64;
            for &c in &r.cigar {
                let (op, length) = (c & 0xf, (c >> 4) as i64);
                if op == 1 && ref_pos >= str_start && ref_pos <= str_end_plus_one {
                    k += size;
                } else if op == 2 && ref_pos + length - 1 >= str_start && ref_pos <= str_end {
                    k += size;
                }
                if matches!(op, 0 | 2 | 3 | 7 | 8) { ref_pos += length; }
                if ref_pos > str_end_plus_one { break; }
            }
            n += size;
        }
    }
    if min_mq < 0 { return Err("the min-MQ must be 0 or positive".into()); }
    Ok(Case { locus: *locus, depth: n, indels: k, min_mq, n_sup })
}

/// `streamShardCasesStats(shard, reads, loci)`: one case per site of the STR table that starts in the interval.
fn collect_interval(reads: &mut Reads, header: &MergedHeader, table: &StrTable, contig: &str, start: i64, end: i64, contig_length: i64, padding: i64) -> Res<Vec<Case>> {
    let mut out = Vec::new();
    // strTable.locusReader(interval): the contig index is that of the table's dictionary (-1: no sites)
    let table_tid = table.dictionary.tid(contig).unwrap_or(-1);
    let mut loci = table.locus_reader(table_tid, start as i32, end as i32)?;
    let mut buffer = ReadBuffer::default();
    let mut started = false;
    let mut more = true;
    while let Some(locus) = loci.next_locus()? {
        if !started {
            // the read query is opened lazily, with the first site
            started = true;
            match header.seq_dict.tid(contig) {
                Some(tid) => reads.query(header, tid, start, end)?,
                None => more = false,
            }
        }
        buffer.remove_upstream_from(locus.start);
        // read up to and including the first read that starts after the site (every site reads at least one
        // more read, so between covered regions the buffer runs ahead of the sites, as GATK's does)
        while more {
            match reads.next_read()? {
                Some(r) => {
                    let s = r.start as i64;
                    buffer.push(r);
                    if s > locus.end() { break; }
                }
                None => more = false,
            }
        }
        out.push(compose_case(&locus, buffer.live(), padding, contig_length)?);
    }
    Ok(out)
}

// ------------------------------------------------------------------------------------------------------------
// sharding and the order of a parallel run
// ------------------------------------------------------------------------------------------------------------

/// `shardIntervals(raw, shardSize)`
fn shard_intervals(raw: &[Loc], shard_size: i64) -> Vec<Loc> {
    // sortAndMergeOverlappingIntervals: the traversal intervals are sorted and do not overlap already
    let threshold = jmath::round(shard_size as f64 * 1.5);
    let mut out = Vec::new();
    for l in raw {
        if l.end - l.start + 1 < threshold {
            out.push(*l);
        } else {
            let mut start = l.start;
            let stop = l.end - threshold + 1;
            while start < stop {
                let end = start + shard_size - 1;
                out.push(Loc::new(l.tid, start, end));
                start = end + 1;
            }
            if start <= l.end { out.push(Loc::new(l.tid, start, l.end)); }
        }
    }
    out
}

/// The order in which the results of the shards end up in the merged collection of GATK's parallel run:
/// `StreamSupport.stream(new InterleavingListSpliterator<>(shards), true).map(..).reduce(merge)` in a
/// `ForkJoinPool` of `parallelism` threads. The stream is split while a part has more than
/// `max(1, n / (4 * parallelism))` shards; each split hands the odd elements of the part to the left child and
/// keeps the even ones, and a reduction combines left before right.
pub fn parallel_merge_order(n: usize, parallelism: usize) -> Vec<usize> {
    fn go(start: usize, inc: usize, remaining: usize, threshold: usize, out: &mut Vec<usize>) {
        if remaining > threshold && remaining >= 2 {
            go(start + inc, inc * 2, remaining / 2, threshold, out);
            go(start, inc * 2, remaining.div_ceil(2), threshold, out);
        } else {
            out.extend((0..remaining).map(|k| start + k * inc));
        }
    }
    let threshold = (n / (parallelism.max(1) * 4)).max(1);
    let mut out = Vec::with_capacity(n);
    go(0, 1, n, threshold, &mut out);
    out
}

// ------------------------------------------------------------------------------------------------------------
// down-sampling
// ------------------------------------------------------------------------------------------------------------

/// `downSample(in, minDecimationBit, downsampleSize, ..)`: the cases to keep and those dropped. Decimation bits
/// of the site masks are applied one after the other, from the bit the STR table already used, until at most
/// `downsample_size` cases with reads are left.
fn down_sample(cases: &[Case], min_decimation_bit: i32, downsample_size: usize) -> Res<(Vec<Case>, Vec<Case>)> {
    let in_size = cases.len();
    if in_size <= downsample_size { return Ok((cases.to_vec(), Vec::new())); }
    if !(0..=64).contains(&min_decimation_bit) { return Err(format!("the decimation bit {min_decimation_bit} of the STR table is out of range").into()); }
    let first = min_decimation_bit as usize;
    // `new int[Long.SIZE - minDecimationBit]`, indexed by the bit itself
    let mut count = vec![0i64; 64 - first];
    let mut zero_depth = 0usize;
    for c in cases {
        if c.depth <= 0 {
            zero_depth += 1;
            continue;
        }
        let mask = c.locus.mask as u64;
        // the first set bit at or above the minimum
        let above = if first >= 64 { 0 } else { mask >> first << first };
        if above != 0 {
            let j = above.trailing_zeros() as usize;
            *count.get_mut(j).ok_or_else(|| format!("Index {j} out of bounds for length {} (GATK fails here too: decimation bit {first} and site mask {mask:#x})", 64 - first))? += 1;
        }
    }
    let mut final_size = in_size as i64 - zero_depth as i64;
    let mut filter_mask = 0u64;
    let mut j = first;
    while final_size > downsample_size as i64 && j < 64 {
        final_size -= *count.get(j).ok_or_else(|| format!("Index {j} out of bounds for length {} (GATK fails here too)", 64 - first))?;
        filter_mask |= 1u64 << j;
        j += 1;
    }
    let (mut kept, mut dropped) = (Vec::with_capacity(final_size.max(0) as usize), Vec::new());
    for c in cases {
        if (c.locus.mask as u64 & filter_mask) == 0 && c.depth > 0 { kept.push(*c) } else { dropped.push(*c) }
    }
    Ok((kept, dropped))
}

// ------------------------------------------------------------------------------------------------------------
// DragstrParametersEstimator
// ------------------------------------------------------------------------------------------------------------

/// `MathUtils.log10SumLog10(a, b)`
#[inline]
fn log10_sum_2(a: f64, b: f64) -> f64 {
    if a > b { a + jmath::log10(1.0 + jmath::pow(10.0, b - a)) } else { b + jmath::log10(1.0 + jmath::pow(10.0, a - b)) }
}

/// `MathUtils.log10SumLog10(a, b, c)`
#[inline]
fn log10_sum_3(a: f64, b: f64, c: f64) -> f64 {
    if a >= b && a >= c {
        a + jmath::log10(1.0 + jmath::pow(10.0, b - a) + jmath::pow(10.0, c - a))
    } else if b >= c {
        b + jmath::log10(1.0 + jmath::pow(10.0, a - b) + jmath::pow(10.0, c - b))
    } else {
        c + jmath::log10(1.0 + jmath::pow(10.0, a - c) + jmath::pow(10.0, b - c))
    }
}

/// `MathUtils.log10OneMinusPow10(a)`
fn log10_one_minus_pow10(a: f64) -> f64 {
    if a > 0.0 { return f64::NAN; }
    if a == 0.0 { return f64::NEG_INFINITY; }
    // NaturalLogUtils.log1mexp(a * LOG_10) * INV_LOG_10
    jmath::log1mexp(a * jmath::LOG_10) * (1.0 / jmath::LOG_10)
}

/// `Arrays.binarySearch(double[], double)`
fn java_binary_search(a: &[f64], key: f64) -> i64 {
    let (mut low, mut high) = (0i64, a.len() as i64 - 1);
    while low <= high {
        let mid = (low + high) >> 1;
        let v = a[mid as usize];
        if v < key {
            low = mid + 1;
        } else if v > key {
            high = mid - 1;
        } else {
            // Double.doubleToLongBits order (NaN above everything, -0.0 below 0.0)
            let bits = |d: f64| if d.is_nan() { 0x7ff8000000000000u64 as i64 } else { d.to_bits() as i64 };
            match bits(v).cmp(&bits(key)) {
                std::cmp::Ordering::Equal => return mid,
                std::cmp::Ordering::Less => low = mid + 1,
                std::cmp::Ordering::Greater => high = mid - 1,
            }
        }
    }
    -(low + 1)
}

/// The cases of one (period, repeat count) bin for the estimator: the distinct (depth, indels) pairs and, per
/// case, the index of its pair. The likelihood of a case depends on nothing else, so it is computed once per
/// pair and added once per case, in the order of the cases (the same additions as in GATK).
struct BinCases {
    pairs: Vec<(i32, i32)>,
    of_case: Vec<u32>,
}

impl BinCases {
    fn new(cases: &[Case]) -> BinCases {
        let mut index: std::collections::HashMap<(i32, i32), u32> = std::collections::HashMap::new();
        let mut pairs = Vec::new();
        let of_case = cases.iter().map(|c| {
            *index.entry((c.depth, c.indels)).or_insert_with(|| {
                pairs.push((c.depth, c.indels));
                pairs.len() as u32 - 1
            })
        }).collect();
        BinCases { pairs, of_case }
    }
}

/// `DragstrParametersEstimator`
pub struct Estimator<'a> {
    hyper: &'a HyperParameters,
    phred_gp: Vec<f64>,
    phred_api: Vec<f64>,
    log10_api: Vec<f64>,
    log10_het_over_hom_var: f64,
    min_gp_index_by_period: Vec<i64>,
    /// `[gp][period - 1][repeats - 1]`
    log10_p_error: Vec<Vec<Vec<f64>>>,
    log10_p_correct: Vec<Vec<Vec<f64>>>,
    log10_one_half: f64,
}

impl<'a> Estimator<'a> {
    pub fn new(hyper: &'a HyperParameters) -> Res<Estimator<'a>> {
        let phred_gp = hyper.gp_values.values().to_vec();
        let phred_api = hyper.api_values.values().to_vec();
        let log10_gp: Vec<f64> = phred_gp.iter().map(|d| -0.1 * d).collect();
        let log10_api: Vec<f64> = phred_api.iter().map(|d| -0.1 * d).collect();
        let log10_one_half = jmath::log10(0.5);
        let (max_period, max_repeats) = (hyper.max_period as usize, hyper.max_repeat_length as usize);
        let mut log10_p_error = vec![vec![vec![0.0; max_repeats]; max_period]; phred_gp.len()];
        let mut log10_p_correct = log10_p_error.clone();
        for i in 0..phred_gp.len() {
            let per_position = log10_one_minus_pow10(-log10_one_half + log10_gp[i]);
            for k in 0..max_period {
                for j in 0..max_repeats {
                    let length_in_bases = ((j + 1) * (k + 1)) as f64;
                    log10_p_correct[i][k][j] = length_in_bases * per_position;
                    log10_p_error[i][k][j] = log10_one_minus_pow10(log10_p_correct[i][k][j]);
                }
            }
        }
        let mut min_gp_index_by_period = Vec::with_capacity(max_period);
        for i in 0..max_period {
            let period = (i + 1) as i32;
            let gp_min = (-10.0 * jmath::log10(1.0 - jmath::pow(0.5, (1.0 / (hyper.max_repeat_length * period) as f64) / 2.0))).ceil();
            let index = java_binary_search(&phred_gp, gp_min);
            // GATK looks the neighbour up in the API values (sic)
            let chosen = if index >= 0 {
                index
            } else if index < -1 && (gp_min - *phred_api.get((-index - 2) as usize).ok_or_else(|| format!("Index {} out of bounds for length {} (GATK fails here too: fewer --api-values than --gp-values below {gp_min})", -index - 2, phred_api.len()))?).abs() < 0.001 {
                -index - 2
            } else {
                -index - 1
            };
            min_gp_index_by_period.push(chosen);
        }
        Ok(Estimator { hyper, phred_gp, phred_api, log10_api, log10_het_over_hom_var: jmath::log10(hyper.het_to_hom_ratio), min_gp_index_by_period, log10_p_error, log10_p_correct, log10_one_half })
    }

    /// `estimate(cases)`; the periods are independent of each other and run on up to `threads` threads.
    pub fn estimate(&self, cases: &Stratified, threads: usize) -> Res<DragstrParams> {
        let max_period = self.hyper.max_period as usize;
        let next = std::sync::atomic::AtomicUsize::new(0);
        let results: Vec<std::sync::Mutex<Option<Res<PeriodEstimate>>>> = (0..max_period).map(|_| std::sync::Mutex::new(None)).collect();
        std::thread::scope(|s| {
            for _ in 0..threads.clamp(1, max_period) {
                s.spawn(|| loop {
                    let p = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    if p >= max_period { break; }
                    *results[p].lock().unwrap() = Some(self.estimate_period(p + 1, cases));
                });
            }
        });
        let (mut gp, mut gcp, mut api) = (Vec::new(), Vec::new(), Vec::new());
        for r in results {
            let e = r.into_inner().unwrap().expect("every period was estimated")?;
            gp.push(e.gp);
            gcp.push(e.gcp);
            api.push(e.api);
        }
        // DragstrParamsBuilder.make(gopValues)
        let (min_gop, max_gop, step) = (self.hyper.gop_values.min(), self.hyper.gop_values.max(), self.hyper.gop_values.step());
        if step <= 0.0 { return Err("the --gop-values must be an increasing sequence (GATK does not return with a decreasing one)".into()); }
        let mut gop = vec![vec![0.0; self.hyper.max_repeat_length as usize]; max_period];
        for i in 0..max_period {
            for j in 0..gop[i].len() {
                gop[i][j] = jmath::jmax(min_gop, gop_calculation(gp[i][j], gcp[i][j], i as i32 + 1, 0.0, max_gop, step));
            }
        }
        // DragstrParams.of
        for (name, m) in [("gop", &gop), ("gcp", &gcp), ("api", &api)] {
            if let Some(v) = m.iter().flatten().find(|v| !(**v >= 0.0 && v.is_finite())) {
                return Err(format!("bad {name} value: {}", jmath::double_to_string(*v)).into());
            }
        }
        Ok(DragstrParams { max_period, max_repeats: self.hyper.max_repeat_length as usize, gop, gcp, api })
    }

    /// `estimatePeriod(period, destination, cases)`
    fn estimate_period(&self, period: usize, cases: &Stratified) -> Res<PeriodEstimate> {
        let max_repeats = self.hyper.max_repeat_length as usize;
        let min_loci = self.hyper.min_loci_count as i64;
        let bins: Vec<BinCases> = (1..=max_repeats).map(|r| BinCases::new(cases.get(period, r))).collect();
        let mut dest = PeriodEstimate { gp: vec![0.0; max_repeats], gcp: vec![0.0; max_repeats], api: vec![0.0; max_repeats] };
        // the repeat counts with too little data on either side are grouped
        let mut accum = 0i64;
        let mut left_flank = 0usize;
        while left_flank < max_repeats {
            left_flank += 1;
            accum += cases.get(period, left_flank).len() as i64;
            if accum >= min_loci { break; }
        }
        let mut right_flank = max_repeats;
        accum = 0;
        while right_flank > 1 {
            right_flank -= 1;
            accum += cases.get(period, right_flank).len() as i64;
            if accum >= min_loci { break; }
        }
        let mut pending: std::collections::VecDeque<(usize, usize)> = std::collections::VecDeque::new();
        if right_flank >= left_flank {
            pending.push_back((1, left_flank));
            for r in left_flank + 1..=right_flank { pending.push_back((r, r)); }
            // Range.of orders its arguments
            let r = right_flank + 1;
            pending.push_back((r.min(max_repeats), r.max(max_repeats)));
        } else {
            pending.push_back((1, max_repeats));
        }
        let mut done: Vec<(usize, usize)> = Vec::new();
        let mut last: Option<(usize, usize)> = None;
        let mut scratch = Scratch::default();
        while let Some(next) = pending.pop_front() {
            self.estimate_period_repeat_interval(period, next, &mut dest, &bins, &mut scratch)?;
            let gp1 = dest.gp[next.0 - 1];
            let api1 = dest.api[next.0 - 1];
            // accepted if GP and API do not increase with respect to the group of smaller repeat counts
            let accept = match last {
                None => true,
                Some(l) => dest.gp[l.1 - 1] >= gp1 && dest.api[l.1 - 1] + self.hyper.api_mono_threshold as f64 >= api1,
            };
            if accept {
                done.push(next);
                last = Some(next);
            } else {
                // otherwise the group is joined with the last one and estimated again
                let l = last.unwrap();
                pending.push_front((l.0.min(next.1), l.0.max(next.1)));
                done.pop();
                last = done.last().copied();
            }
        }
        Ok(dest)
    }

    /// `estimatePeriodRepeatInterval`: the GP and API of the grid that maximise the likelihood of the cases.
    fn estimate_period_repeat_interval(&self, period: usize, range: (usize, usize), dest: &mut PeriodEstimate, bins: &[BinCases], scratch: &mut Scratch) -> Res<()> {
        let (mut max_api_idx, mut max_gp_idx) = (-1i64, -1i64);
        let mut max_log10_prob = f64::NEG_INFINITY;
        let period_idx = period - 1;
        let max_log10_p_het = self.log10_het_over_hom_var - jmath::log10(1.0 + self.hyper.het_to_hom_ratio);
        let first_gp = self.min_gp_index_by_period[period_idx];
        if first_gp < 0 { return Err(format!("Index {first_gp} out of bounds for length {} (GATK fails here too)", self.phred_gp.len()).into()); }
        for i in 0..self.log10_api.len() {
            let log10_p_het = jmath::jmin(self.log10_api[i], max_log10_p_het);
            let log10_p_hom_var = log10_p_het - self.log10_het_over_hom_var;
            let log10_p_hom_ref = log10_one_minus_pow10(log10_sum_2(log10_p_het, log10_p_hom_var));
            'gp: for j in first_gp as usize..self.phred_gp.len() {
                let mut acc = 0.0f64;
                for r in range.0..=range.1 {
                    let bin = &bins[r - 1];
                    if bin.of_case.is_empty() { continue; }
                    let log10_p_error = self.log10_p_error[j][period_idx][r - 1];
                    let log10_p_correct = self.log10_p_correct[j][period_idx][r - 1];
                    scratch.reset(bin.pairs.len());
                    for &pi in &bin.of_case {
                        let pi = pi as usize;
                        if scratch.stamp[pi] != scratch.generation {
                            let (n, k) = bin.pairs[pi];
                            // log10ProbFunc
                            scratch.value[pi] = log10_sum_3(
                                log10_p_hom_ref + k as f64 * log10_p_error + (n - k) as f64 * log10_p_correct,
                                log10_p_het + n as f64 * self.log10_one_half,
                                if n == k { log10_p_hom_var } else { f64::NEG_INFINITY });
                            scratch.stamp[pi] = scratch.generation;
                        }
                        acc += scratch.value[pi];
                        // abort as soon as it is below the maximum so far
                        if acc < max_log10_prob { continue 'gp; }
                    }
                }
                if acc > max_log10_prob {
                    max_api_idx = i as i64;
                    max_gp_idx = j as i64;
                    max_log10_prob = acc;
                }
            }
        }
        if max_gp_idx < 0 || max_api_idx < 0 {
            return Err(format!("Index -1 out of bounds for length {} (GATK fails here too: no GP / API value has a likelihood for period {period}, repeats {}-{})", self.phred_gp.len(), range.0, range.1).into());
        }
        for r in range.0..=range.1 {
            dest.gp[r - 1] = self.phred_gp[max_gp_idx as usize];
            dest.gcp[r - 1] = 10.0 / period as f64;
            dest.api[r - 1] = self.phred_api[max_api_idx as usize];
        }
        Ok(())
    }
}

/// The estimates of one period by repeat count.
struct PeriodEstimate {
    gp: Vec<f64>,
    gcp: Vec<f64>,
    api: Vec<f64>,
}

/// Per-pair likelihood cache of one (API, GP, repeat count) combination.
#[derive(Default)]
struct Scratch {
    value: Vec<f64>,
    stamp: Vec<u64>,
    generation: u64,
}

impl Scratch {
    #[inline]
    fn reset(&mut self, n: usize) {
        self.generation += 1;
        if self.value.len() < n {
            self.value.resize(n, 0.0);
            self.stamp.resize(n, 0);
        }
    }
}

/// `DragstrParamsBuilder.gopCalculation`
fn gop_calculation(gp: f64, gcp: f64, period: i32, min_gop: f64, max_gop: f64, stepwise: f64) -> f64 {
    let gp_prob = jmath::pow(10.0, -0.1 * gp);
    let mut best_gop = min_gop;
    let c = jmath::pow(10.0, -0.1 * gcp);
    let mut best_cost = f64::INFINITY;
    let mut gop = min_gop;
    while max_gop - gop > -0.001 {
        let g = jmath::pow(10.0, -0.1 * gop);
        let pr_gap = g * jmath::pow(c, (period - 1) as f64) * (1.0 - c);
        let pr_no_gap = jmath::pow(1.0 - 2.0 * g, (period + 1) as f64);
        let cost = (pr_gap / pr_no_gap - gp_prob).abs();
        if cost < best_cost {
            best_gop = gop;
            best_cost = cost;
        }
        gop += stepwise;
    }
    best_gop
}

// ------------------------------------------------------------------------------------------------------------
// the tool
// ------------------------------------------------------------------------------------------------------------

/// `CalibrateDragstrModel` arguments.
#[derive(Clone, Debug)]
pub struct CalibrateArgs {
    /// `-I`
    pub inputs: Vec<PathBuf>,
    /// `-R`
    pub reference: PathBuf,
    /// `-str`, `--str-table-path`
    pub str_table: PathBuf,
    /// `-O`
    pub output: PathBuf,
    /// `--parallel`
    pub parallel: bool,
    /// `--threads` (0: all processors; more than 1 switches `--parallel` on)
    pub threads: i32,
    /// `--shard-size` (1,000,000; at least 100)
    pub shard_size: i32,
    /// `--down-sample-size` (4096; at least 512)
    pub down_sample_size: i32,
    /// `--debug-sites-output`
    pub debug_sites_output: Option<PathBuf>,
    /// `--force-estimation`
    pub force_estimation: bool,
    pub hyper: HyperParameters,
    /// `-L`, `-XL`, `-ip`, `-ixp`, `-isr`, `-imr`
    pub intervals: Vec<String>,
    pub exclude_intervals: Vec<String>,
    pub interval_padding: i64,
    pub interval_exclusion_padding: i64,
    pub interval_rules: IntervalRules,
    /// `--sequence-dictionary` (must name the contigs of the reference)
    pub sequence_dictionary: Option<PathBuf>,
    /// the `commandLine` annotation of the output
    pub command_line: String,
}

impl Default for CalibrateArgs {
    fn default() -> Self {
        CalibrateArgs {
            inputs: Vec::new(), reference: PathBuf::new(), str_table: PathBuf::new(), output: PathBuf::new(), parallel: false, threads: 0, shard_size: 1_000_000, down_sample_size: 4096,
            debug_sites_output: None, force_estimation: false, hyper: HyperParameters::default(), intervals: Vec::new(), exclude_intervals: Vec::new(), interval_padding: 0,
            interval_exclusion_padding: 0, interval_rules: Default::default(), sequence_dictionary: None, command_line: String::new(),
        }
    }
}

/// What a run did.
#[derive(Clone, Debug, Default)]
pub struct CalibrateSummary {
    pub sample: Option<String>,
    pub read_groups: Vec<String>,
    /// `estimated`, `defaults` or `estimatedByForce`
    pub status: String,
    /// sites with a case, sites kept by the down-sampling, sites used for the estimate
    pub all_sites: usize,
    pub down_sampled_sites: usize,
    pub qualifying_sites: usize,
    pub parallel: bool,
    pub threads: usize,
    pub warnings: Vec<String>,
}

/// `MINIMUM_CASES_BY_PERIOD_AND_LENGTH[period][repeats]`
const MINIMUM_CASES: [&[usize]; 9] = [
    &[],
    &[0, 200, 200, 200, 200, 200, 200, 200, 200, 200, 0],
    &[0, 0, 200, 200, 200, 200, 0, 0, 0, 0, 0],
    &[0, 0, 200, 200, 200, 0, 0, 0, 0, 0, 0],
    &[0, 0, 200, 200, 0, 0, 0, 0, 0, 0, 0],
    &[0, 0, 200, 0, 0, 0, 0, 0, 0, 0, 0],
    &[0, 0, 200, 0, 0, 0, 0, 0, 0, 0, 0],
    &[0, 0, 200, 0, 0, 0, 0, 0, 0, 0, 0],
    &[0, 0, 200, 0, 0, 0, 0, 0, 0, 0, 0],
];

/// The (period, repeats, count, minimum) combinations with too few cases for an estimation (`isThereEnoughCases`).
fn failing_combos(sites: &Stratified, hyper: &HyperParameters) -> Vec<(usize, usize, usize, usize)> {
    let mut failing = Vec::new();
    for i in 1..=(hyper.max_period as usize).min(MINIMUM_CASES.len() - 1) {
        for j in 1..=(hyper.max_repeat_length as usize).min(MINIMUM_CASES[i].len() - 1) {
            let n = sites.get(i, j).len();
            if n < MINIMUM_CASES[i][j] { failing.push((i, j, n, MINIMUM_CASES[i][j])); }
        }
    }
    failing
}

/// `outputSiteDetails`
fn site_details(c: &Case, fate: &str) -> String {
    format!("{}:{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n", c.locus.chr, c.locus.start - 1, c.locus.period(), c.locus.repeats(), c.depth, c.indels, c.min_mq, c.n_sup, fate)
}

/// Read-group ids and samples of the reads header as GATK sees them: the header of a single input as it is,
/// the merged header (read groups sorted by id) of several.
fn read_groups_of(inputs: &[PathBuf], reference: &Path, header: &MergedHeader) -> Res<(Vec<String>, Vec<Option<String>>)> {
    if inputs.len() == 1 {
        let reader = m2_active::bam_input::open_indexed(&inputs[0], Some(reference)).map_err(err)?;
        let text = String::from_utf8_lossy(reader.header().as_bytes()).into_owned();
        let mut ids = Vec::new();
        let mut samples = Vec::new();
        for l in text.lines().filter(|l| l.starts_with("@RG\t")) {
            let field = |tag: &str| l.split('\t').skip(1).find_map(|f| f.strip_prefix(tag)).map(str::to_string);
            if let Some(id) = field("ID:") {
                ids.push(id);
                samples.push(field("SM:"));
            }
        }
        return Ok((ids, samples));
    }
    Ok((header.read_groups.iter().map(|g| g.id.clone()).collect(), header.read_groups.iter().map(|g| g.sample.clone()).collect()))
}

/// `SequenceDictionaryUtils.compareDictionaries(reference, strTable, false)` accepting IDENTICAL and SUPERSET.
/// `--sequence-dictionary` of the DRAGstr tools: GATK takes it as the dictionary of the run in place of the
/// reference's. Only the case in which that changes nothing but the `@SQ` attributes is supported: the same contigs,
/// in the same order, with the same lengths. Returns the text of the file.
pub fn master_dictionary_text(path: &Path, reference: &SeqDict) -> Res<String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("cannot read the sequence dictionary {}: {e}", path.display()))?;
    let d = crate::str_table::parse_dictionary(&text);
    if d.names != reference.names || d.lengths != reference.lengths {
        return Err(format!("--sequence-dictionary {} does not list the contigs of the reference; a dictionary other than the reference's is not supported by this tool", path.display()).into());
    }
    Ok(text)
}

fn check_dictionaries(reference: &SeqDict, table: &SeqDict) -> Res<()> {
    let fail = |what: &str| -> Res<()> { Err(format!("the reference and str-table sequence dictionary are incompatible: {what}").into()) };
    let mut common = 0usize;
    for (name, &len) in table.names.iter().zip(&table.lengths) {
        if let Some(tid) = reference.tid(name) {
            common += 1;
            let ref_len = reference.len(tid);
            if ref_len != len && ref_len != 0 && len != 0 { return fail("UNEQUAL_COMMON_CONTIGS"); }
        }
    }
    if common == 0 { return fail("NO_COMMON_CONTIGS"); }
    if common != table.names.len() { return fail("COMMON_SUBSET"); }
    Ok(())
}

/// `CalibrateDragstrModel.traverse()`
pub fn run_calibrate_dragstr_model(a: &CalibrateArgs) -> Res<CalibrateSummary> {
    let hyper = &a.hyper;
    hyper.validate()?;
    if a.threads < 0 { return Err(format!("A USER ERROR has occurred: Argument --threads has a bad value: {}. Allowed range [0, Infinity]", a.threads).into()); }
    if a.shard_size < 100 { return Err(format!("A USER ERROR has occurred: Argument --shard-size has a bad value: {}. Allowed range [100, Infinity]", a.shard_size).into()); }
    if a.down_sample_size < 512 { return Err(format!("A USER ERROR has occurred: Argument --down-sample-size has a bad value: {}. Allowed range [512, Infinity]", a.down_sample_size).into()); }
    if hyper.str_padding < 0 { return Err("padding must be 0 or greater".into()); }
    let mut summary = CalibrateSummary::default();
    let (max_period, max_repeats) = (hyper.max_period as usize, hyper.max_repeat_length as usize);

    let reference = m2_active::reference::Reference::open(&a.reference).map_err(err)?;
    let ref_dict = reference.dict().clone();
    if let Some(p) = &a.sequence_dictionary { master_dictionary_text(p, &ref_dict)?; }
    let (_, header) = m2_active::bam_input::MergedBamReader::open_with_reference(&a.inputs, Some(a.reference.as_path())).map_err(err)?;
    reference.check_compatible(&header.seq_dict, &[]).map_err(err)?;

    // sample and read groups
    let (read_group_ids, rg_samples) = read_groups_of(&a.inputs, &a.reference, &header)?;
    let mut sample_names: Vec<Option<String>> = Vec::new();
    for s in rg_samples {
        if !sample_names.contains(&s) { sample_names.push(s); }
    }
    if sample_names.len() > 1 {
        return Err(format!("the input alignment(s) have more than one sample: {}", sample_names.iter().map(|s| s.clone().unwrap_or_else(|| "null".to_string())).collect::<Vec<_>>().join(", ")).into());
    }
    summary.sample = sample_names.into_iter().next().flatten();
    if summary.sample.is_none() {
        summary.warnings.push("there is no sample id in the alignment header, assuming that all reads and read/groups make reference to the same anonymous sample".to_string());
    }
    summary.read_groups = read_group_ids;

    let table = StrTable::open(&a.str_table)?;
    check_dictionaries(&ref_dict, &table.dictionary)?;

    // getTraversalIntervals(): the user intervals or every contig of the reference
    let ref_header = MergedHeader::from_headers(&[("@HD\tVN:1.6\n".to_string(), ref_dict.clone())]).map_err(err)?;
    let traversal = intervals::resolve_with(&a.intervals, &a.exclude_intervals, a.interval_padding, a.interval_exclusion_padding, &ref_header, a.interval_rules)?;

    let run_in_parallel = a.parallel || a.threads > 1;
    if a.parallel && a.threads == 1 {
        summary.warnings.push("parallel processing was requested but the number of threads was set to 1".to_string());
    }
    let system_threads = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1);
    let threads = if !run_in_parallel { 1 } else if a.threads == 0 { system_threads } else { a.threads as usize };
    summary.parallel = run_in_parallel;
    summary.threads = threads;
    let padding = hyper.str_padding as i64;

    let collect = |reads: &mut Reads, l: &Loc| -> Res<Vec<Case>> {
        let name = ref_dict.name(l.tid);
        collect_interval(reads, &header, &table, name, l.start, l.end, ref_dict.len(l.tid), padding)
    };
    let mut all_sites = Stratified::new(max_period, max_repeats);
    if !run_in_parallel {
        // collectCaseStatsSequencial
        let mut reads = Reads::open(&a.inputs, &a.reference)?;
        for l in &traversal {
            for c in collect(&mut reads, l)? { all_sites.add(c)?; }
        }
    } else {
        // collectCaseStatsParallel: the shards are independent; their results are merged in the order of GATK's
        // parallel reduction
        let shards = shard_intervals(&traversal, a.shard_size as i64);
        let next = std::sync::atomic::AtomicUsize::new(0);
        let failed = std::sync::atomic::AtomicBool::new(false);
        let results: Vec<std::sync::Mutex<Option<Res<Vec<Case>>>>> = (0..shards.len()).map(|_| std::sync::Mutex::new(None)).collect();
        let workers = threads.min(shards.len()).max(1);
        std::thread::scope(|s| {
            for _ in 0..workers {
                s.spawn(|| {
                    let mut reads = match Reads::open(&a.inputs, &a.reference) {
                        Ok(r) => r,
                        Err(e) => {
                            failed.store(true, std::sync::atomic::Ordering::Relaxed);
                            let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                            if let Some(slot) = results.get(i) { *slot.lock().unwrap() = Some(Err(e)); }
                            return;
                        }
                    };
                    loop {
                        if failed.load(std::sync::atomic::Ordering::Relaxed) { break; }
                        let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        if i >= shards.len() { break; }
                        let r = collect(&mut reads, &shards[i]);
                        if r.is_err() { failed.store(true, std::sync::atomic::Ordering::Relaxed); }
                        *results[i].lock().unwrap() = Some(r);
                    }
                });
            }
        });
        let mut per_shard: Vec<Vec<Case>> = Vec::with_capacity(shards.len());
        let mut first_error = None;
        for r in results {
            match r.into_inner().unwrap() {
                Some(Ok(v)) => per_shard.push(v),
                Some(Err(e)) => {
                    first_error.get_or_insert(e);
                    per_shard.push(Vec::new());
                }
                None => per_shard.push(Vec::new()),
            }
        }
        if let Some(e) = first_error { return Err(e); }
        // Utils.runInParallel(Math.min(threads, shards.size()), ..): 0 means a pool of all processors
        let pool = (a.threads as usize).min(shards.len());
        let pool = if pool == 0 { system_threads } else { pool };
        for i in parallel_merge_order(shards.len(), pool) {
            for c in std::mem::take(&mut per_shard[i]) { all_sites.add(c)?; }
        }
    }
    summary.all_sites = all_sites.size();

    // downSample(allSites, strTable, sitesOutputWriter)
    let decimation: &DecimationTable = &table.decimation;
    let mut sites_out = match &a.debug_sites_output {
        Some(p) => Some(std::io::BufWriter::new(std::fs::File::create(p).map_err(|e| format!("A USER ERROR has occurred: Couldn't write file {}: {e}", p.display()))?)),
        None => None,
    };
    let mut down_sampled = Stratified::new(max_period, max_repeats);
    for i in 1..=max_period {
        for j in 1..=max_repeats {
            let all = &all_sites.bins[i - 1][j - 1];
            let (kept, dropped) = down_sample(all, decimation.decimation_bit(i, j), a.down_sample_size as usize)?;
            if let Some(w) = &mut sites_out {
                for c in &dropped { w.write_all(site_details(c, "downsampled-out").as_bytes())?; }
            }
            for c in kept { down_sampled.add(c)?; }
        }
    }
    drop(all_sites);
    summary.down_sampled_sites = down_sampled.size();
    let final_sites = down_sampled.qualifying_only(hyper.min_depth, hyper.min_mq, 0);
    summary.qualifying_sites = final_sites.size();
    if let Some(w) = &mut sites_out {
        // outputDownSampledSiteDetails
        for c in down_sampled.bins.iter().flatten().flatten() {
            w.write_all(site_details(c, if c.qualifies(hyper.min_depth, hyper.min_mq, 0) { "used" } else { "skipped" }).as_bytes())?;
        }
        w.flush()?;
    }
    drop(down_sampled);

    // printOutput
    let failing = failing_combos(&final_sites, hyper);
    let enough_cases = failing.is_empty() || a.force_estimation;
    if !failing.is_empty() {
        if a.force_estimation {
            summary.warnings.push("there is not enough data to proceed to parameter empirical estimation but user requested to force it, so we go ahead".to_string());
            for (p, l, n, min) in &failing { summary.warnings.push(format!("(P={p}, L={l}) count {n} is less than minimum required {min} ")); }
        } else {
            summary.warnings.push("there is not enough data to proceed to parameter empirical estimation, using defaults instead".to_string());
        }
    }
    // `usingDefaults = !enoughCases && !forceEstimation`; with --force-estimation `isThereEnoughCases` is true, so
    // the status is "estimated" even when the estimation was forced
    let using_defaults = !enough_cases;
    summary.status = if using_defaults { "defaults" } else { "estimated" }.to_string();
    let params = if using_defaults {
        summary.warnings.push("Not enough cases to estimate parameters, using defaults".to_string());
        DragstrParams::default_params()
    } else {
        Estimator::new(hyper)?.estimate(&final_sites, if run_in_parallel { threads } else { system_threads })?
    };
    let read_groups = if summary.read_groups.is_empty() { "<unspecified>".to_string() } else { summary.read_groups.join(", ") };
    let text = params.to_text(&[
        ("sample", Some(summary.sample.as_deref().unwrap_or("<unspecified>"))),
        ("readGroups", Some(&read_groups)),
        ("estimatedOrDefaults", Some(&summary.status)),
        ("commandLine", Some(&a.command_line)),
    ]);
    std::fs::write(&a.output, text).map_err(|e| format!("A USER ERROR has occurred: Couldn't write file {}: {e}", a.output.display()))?;
    Ok(summary)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn double_sequences() {
        let d = DoubleSequence::new("10:1.0:50").unwrap();
        assert_eq!(d.values().len(), 41);
        assert_eq!((d.values()[0], d.values()[40], d.min(), d.max(), d.step()), (10.0, 50.0, 10.0, 50.0, 1.0));
        let g = DoubleSequence::new("10:.25:50").unwrap();
        assert_eq!((g.values().len(), g.values()[1], g.step()), (161, 10.25, 0.25));
        let one = DoubleSequence::new("5:1:5").unwrap();
        assert_eq!((one.values(), one.min(), one.max()), (&[5.0][..], 5.0, 5.0));
        assert!(one.step().is_nan());
        // two values: min and max are both the first (as in GATK)
        let two = DoubleSequence::new("1:1:2").unwrap();
        assert_eq!((two.min(), two.max(), two.step()), (1.0, 1.0, 1.0));
        // the last value snaps to the limit within the tolerance
        assert_eq!(*DoubleSequence::new("0:0.1:1").unwrap().values().last().unwrap(), 1.0);
        assert_eq!(DoubleSequence::new("1e1:-2.5E0:+0").unwrap().values(), &[10.0, 7.5, 5.0, 2.5, 0.0]);
        for bad in ["", "1:2", "1:2:3:4", "a:1:2", "1.:1:2", "1:1:2 ", "1::2", "1e:1:2"] {
            assert!(DoubleSequence::new(bad).is_err(), "{bad}");
        }
        assert!(DoubleSequence::new("1:-1:5").unwrap_err().to_string().contains("same sign"));
    }

    #[test]
    fn merge_order_of_the_parallel_run() {
        // no split below the threshold n / (4 * parallelism)
        assert_eq!(parallel_merge_order(5, 4), [3, 1, 2, 4, 0]);
        assert_eq!(parallel_merge_order(1, 4), [0]);
        assert_eq!(parallel_merge_order(0, 4), Vec::<usize>::new());
        assert_eq!(parallel_merge_order(8, 1), [3, 7, 1, 5, 2, 6, 0, 4]);
        // 16 shards, 2 threads: parts of two shards
        assert_eq!(parallel_merge_order(16, 2), [7, 15, 3, 11, 5, 13, 1, 9, 6, 14, 2, 10, 4, 12, 0, 8]);
        let mut o = parallel_merge_order(1000, 3);
        o.sort();
        assert_eq!(o, (0..1000).collect::<Vec<_>>());
    }

    #[test]
    fn shards() {
        let l = |s, e| Loc::new(0, s, e);
        assert_eq!(shard_intervals(&[l(1, 1499)], 1000), [l(1, 1499)]);
        assert_eq!(shard_intervals(&[l(1, 1500)], 1000), [l(1, 1500)]);
        assert_eq!(shard_intervals(&[l(1, 2600)], 1000), [l(1, 1000), l(1001, 2000), l(2001, 2600)]);
        // less than 1.5 shards left: no further split
        assert_eq!(shard_intervals(&[l(1, 3400), l(5000, 5010)], 1000), [l(1, 1000), l(1001, 2000), l(2001, 3400), l(5000, 5010)]);
    }

    fn case(mask: i64, depth: i32) -> Case {
        Case { locus: Locus { chr: 0, start: 1, period: 1, length: 1, mask }, depth, indels: 0, min_mq: 60, n_sup: 0 }
    }

    #[test]
    fn down_sampling_by_mask_bits() {
        // 16 cases, masks 0..16 (already decimated by 0 bits), target 5: bit 0 leaves 8, bit 1 leaves 4
        let cases: Vec<Case> = (0..16).map(|m| case(m, 10)).collect();
        let (kept, dropped) = down_sample(&cases, 0, 5).unwrap();
        assert_eq!(kept.iter().map(|c| c.locus.mask).collect::<Vec<_>>(), [0, 4, 8, 12]);
        assert_eq!(dropped.len(), 12);
        // nothing to do at or below the target
        assert_eq!(down_sample(&cases, 0, 16).unwrap().0.len(), 16);
        // cases without reads are dropped first and do not count
        let mut with_zero = cases.clone();
        with_zero[1].depth = 0;
        with_zero[3].depth = 0;
        let (kept, _) = down_sample(&with_zero, 0, 14).unwrap();
        assert_eq!(kept.len(), 14);
        // bits below the table's decimation bit are not looked at
        let shifted: Vec<Case> = (0..16).map(|m| case(m << 3 | 5, 10)).collect();
        let (kept, _) = down_sample(&shifted, 3, 8).unwrap();
        assert_eq!(kept.iter().map(|c| c.locus.mask >> 3).collect::<Vec<_>>(), [0, 2, 4, 6, 8, 10, 12, 14]);
    }

    fn lite(start: i32, cigar: &[(u32, u32)], mq: i32, supplementary: bool) -> LiteRead {
        let ref_len: u32 = cigar.iter().filter(|c| matches!(c.1, 0 | 2 | 3 | 7 | 8)).map(|c| c.0).sum();
        LiteRead { start, end: start + ref_len as i32 - 1, mq, supplementary, cigar: cigar.iter().map(|c| c.0 << 4 | c.1).collect(), count: 1 }
    }

    #[test]
    fn cases_from_reads() {
        // repeat at 100-109, padding 5: reads must span 95-114
        let locus = Locus::make(0, 100, 2, 10, 0).unwrap();
        let reads = vec![
            lite(90, &[(30, 0)], 60, false),                    // spans, no indel
            lite(96, &[(30, 0)], 50, false),                    // starts after the padded start
            lite(80, &[(34, 0)], 10, false),                    // ends before the padded end
            lite(90, &[(15, 0), (2, 1), (20, 0)], 40, false),   // insertion at 105
            lite(90, &[(20, 0), (2, 1), (20, 0)], 30, true),    // insertion right after the repeat (110) counts
            lite(90, &[(21, 0), (2, 1), (20, 0)], 60, false),   // insertion at 111 does not
            lite(90, &[(5, 0), (5, 2), (25, 0)], 60, false),    // deletion 95-99 ends before the repeat
            lite(90, &[(5, 0), (6, 2), (25, 0)], 60, false),    // deletion 95-100 touches it
            lite(90, &[(20, 0), (3, 2), (10, 0)], 60, false),   // deletion from 110 is outside
            lite(90, &[(12, 0), (1, 1), (4, 0), (2, 2), (20, 0)], 60, false), // two events: both count
        ];
        let c = compose_case(&locus, &reads, 5, 1000).unwrap();
        assert_eq!((c.depth, c.indels, c.min_mq, c.n_sup), (8, 5, 30, 1));
        // no reads
        let c = compose_case(&locus, &[], 5, 1000).unwrap();
        assert_eq!((c.depth, c.indels, c.min_mq, c.n_sup), (0, 0, 255, 0));
        // the padding is cut at the ends of the contig
        let c = compose_case(&locus, &[lite(95, &[(15, 0)], 60, false)], 5, 109).unwrap();
        assert_eq!(c.depth, 1);
        let c = compose_case(&Locus::make(0, 3, 1, 4, 0).unwrap(), &[lite(1, &[(11, 0)], 60, false)], 5, 1000).unwrap();
        assert_eq!(c.depth, 1);
    }

    #[test]
    fn read_buffer_joins_reads_by_hash() {
        let locus = Locus::make(0, 100, 2, 10, 0).unwrap();
        let case = |reads: Vec<LiteRead>| {
            let mut b = ReadBuffer::default();
            for r in reads { b.push(r); }
            let c = compose_case(&locus, b.live(), 5, 1000).unwrap();
            (c.depth, c.indels, c.min_mq, c.n_sup, b.live().len())
        };
        let m30 = [(30u32, 0u32)];
        let ins = [(15u32, 0u32), (2, 1), (15, 0)];
        // equal reads make one set
        assert_eq!(case(vec![lite(90, &m30, 60, false), lite(90, &m30, 60, false), lite(90, &m30, 60, false)]), (3, 0, 60, 0, 1));
        // 1231 + (q + 6) = 1237 + q: a supplementary read of quality 36 and a primary one of 30 share a hash; in a
        // node of one set the LAST read is the example of all of them
        assert_eq!(equivalence_hash(true, 36, &[30 << 4]), equivalence_hash(false, 30, &[30 << 4]));
        assert_eq!(case(vec![lite(90, &m30, 36, true), lite(90, &m30, 30, false)]), (2, 0, 30, 0, 1));
        assert_eq!(case(vec![lite(90, &m30, 30, false), lite(90, &m30, 36, true)]), (2, 0, 36, 2, 1));
        // once the node has two sets the examples stay: the insertion read came first here
        assert_eq!(case(vec![lite(90, &ins, 36, true), lite(90, &m30, 60, false), lite(90, &ins, 30, false)]), (3, 2, 36, 2, 2));
        // and here the set of one takes the newer example before the second set arrives
        assert_eq!(case(vec![lite(90, &ins, 36, true), lite(90, &ins, 30, false), lite(90, &m30, 60, false)]), (3, 2, 30, 0, 2));
        // another end is another node
        assert_eq!(case(vec![lite(90, &m30, 36, true), lite(90, &[(31, 0)], 30, false)]), (2, 0, 30, 1, 2));
        // 50M40D50M and 51M8D81M: same span, same operators, lengths that cancel in the hash
        let (a, b) = ([(50u32, 0u32), (40, 2), (50, 0)], [(51u32, 0u32), (8, 2), (81, 0)]);
        assert_eq!(equivalence_hash(false, 60, &lite(1, &a, 60, false).cigar), equivalence_hash(false, 60, &lite(1, &b, 60, false).cigar));
        // removal keeps the order and the hashes of the others
        let mut buf = ReadBuffer::default();
        for r in [lite(10, &[(5, 0)], 60, false), lite(11, &m30, 60, false), lite(12, &[(5, 0)], 60, false), lite(13, &m30, 50, false)] { buf.push(r); }
        buf.remove_upstream_from(20);
        assert_eq!(buf.live().iter().map(|r| r.start).collect::<Vec<_>>(), [11, 13]);
        buf.push(lite(13, &m30, 50, false));
        assert_eq!(buf.live().iter().map(|r| r.count).collect::<Vec<_>>(), [1, 2]);
    }

    #[test]
    fn java_binary_search_results() {
        let a = [10.0, 11.0, 12.0, 13.0];
        assert_eq!(java_binary_search(&a, 12.0), 2);
        assert_eq!(java_binary_search(&a, 9.0), -1);
        assert_eq!(java_binary_search(&a, 11.5), -3);
        assert_eq!(java_binary_search(&a, 99.0), -5);
    }

    #[test]
    fn minimum_cases() {
        let hyper = HyperParameters::default();
        let mut s = Stratified::new(8, 20);
        assert_eq!(failing_combos(&s, &hyper).len(), 9 + 4 + 3 + 2 + 4);
        for _ in 0..200 { s.add(case(0, 10)).unwrap(); }
        assert_eq!(failing_combos(&s, &hyper).len(), 9 + 4 + 3 + 2 + 4 - 1);
    }

    #[test]
    fn estimator_tables() {
        let hyper = HyperParameters::default();
        let e = Estimator::new(&hyper).unwrap();
        // ceil(-10 log10(1 - 0.5^(1 / (40 p)))) for p = 1..8: indices into 10..50
        assert_eq!(e.min_gp_index_by_period, [8, 11, 13, 14, 15, 16, 17, 17]);
        // a perfect homozygous-reference sample: the largest GP and API of the grids
        let mut s = Stratified::new(8, 20);
        for p in 1..=8i8 {
            for r in 1..=20i16 {
                for _ in 0..60 { s.add(Case { locus: Locus { chr: 0, start: 1, period: p, length: r * p as i16, mask: 0 }, depth: 30, indels: 0, min_mq: 60, n_sup: 0 }).unwrap(); }
            }
        }
        let params = e.estimate(&s, 2).unwrap();
        assert!(params.api.iter().flatten().all(|&v| v == 40.0));
        assert!((params.gcp[2][0] - 10.0 / 3.0).abs() < 1e-12);
        assert_eq!(params.gop.len(), 8);
        assert_eq!(params.gop[0].len(), 20);
    }
}
