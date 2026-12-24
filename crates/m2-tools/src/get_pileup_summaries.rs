//! GATK `GetPileupSummaries`: a `LocusWalker` over the `-L` intervals that tabulates ref / alt / other base
//! counts at the biallelic SNPs of the `-V` resource whose population allele frequency is in range.
//!
//! The pileups are those of `LocusIteratorByState` (deletions included, `N` skipped, bases inside the adaptor of
//! a short fragment excluded, no base-quality or overlapping-mate handling), optionally with the per-sample
//! downsampling of `--max-depth-per-sample` (`ReservoirDownsampler` per alignment start, then
//! `LevelingDownsampler` across alignment starts).

use crate::locus::LocusWalker;
use crate::pileup_summary::{self, PileupSummary};
use crate::{intervals, vcfio, Res};
use m2_active::bam_input::{MergedBamReader, RecordExtra};
use m2_active::filters::{cigar_is_good, is_wellformed};
use m2_active::local_util::{is_unmapped, mate_is_unmapped};
use m2_active::MergedHeader;
use m2_core::types::*;
use m2_filter::vcf::parse_java_double;
use std::io::BufRead;
use std::path::PathBuf;

/// The tool's default read filters, in GATK order.
pub const FILTER_NAMES: [&str; 11] = [
    "MappingQualityReadFilter",
    "MappingQualityAvailableReadFilter",
    "MappingQualityNotZeroReadFilter",
    "MappedReadFilter",
    "PrimaryLineReadFilter",
    "NotDuplicateReadFilter",
    "PassesVendorQualityCheckReadFilter",
    "NonZeroReferenceLengthAlignmentReadFilter",
    "MateOnSameContigOrNoMappedMateReadFilter",
    "GoodCigarReadFilter",
    "WellformedReadFilter",
];

#[derive(Clone, Debug)]
pub struct GpsArgs {
    /// `-I` (BAM or CRAM)
    pub inputs: Vec<PathBuf>,
    /// `-R` (needed for CRAM)
    pub reference: Option<PathBuf>,
    /// `-V`
    pub variants: PathBuf,
    /// `-L`
    pub intervals: Vec<String>,
    /// `-XL`
    pub exclude_intervals: Vec<String>,
    /// `--interval-padding`
    pub interval_padding: i64,
    /// `--interval-exclusion-padding`
    pub interval_exclusion_padding: i64,
    /// `--interval-set-rule`, `--interval-merging-rule`
    pub interval_rules: crate::intervals::IntervalRules,
    /// `-O`
    pub output: PathBuf,
    /// `--minimum-population-allele-frequency` (0.01)
    pub min_af: f64,
    /// `--maximum-population-allele-frequency` (0.2)
    pub max_af: f64,
    /// `--minimum-mapping-quality` (50)
    pub min_mapping_quality: i32,
    /// `--maximum-mapping-quality` (none)
    pub max_mapping_quality: Option<i32>,
    /// `--max-depth-per-sample` (0 = no downsampling)
    pub max_depth_per_sample: i32,
    /// `--disable-read-filter NAME`: bit i = `FILTER_NAMES[i]` off
    pub disabled_filters: u16,
    /// read-filter arguments that go beyond switching default filters off (`-RF`, `-XRF`, arguments of the
    /// filters, ...): the reads then go through the configurable chain with [`FILTER_NAMES`] as the tool defaults
    pub read_filters: Option<m2_active::read_filters::ToolReadFilters>,
}

impl Default for GpsArgs {
    fn default() -> Self {
        GpsArgs {
            inputs: Vec::new(),
            reference: None,
            variants: PathBuf::new(),
            intervals: Vec::new(),
            exclude_intervals: Vec::new(),
            interval_padding: 0,
            interval_exclusion_padding: 0,
            interval_rules: Default::default(),
            output: PathBuf::new(),
            min_af: 0.01,
            max_af: 0.2,
            min_mapping_quality: 50,
            max_mapping_quality: None,
            max_depth_per_sample: 0,
            disabled_filters: 0,
            read_filters: None,
        }
    }
}

/// What the run reports besides the table.
#[derive(Clone, Debug, Default)]
pub struct GpsSummary {
    pub sample: String,
    pub records: usize,
    pub filtered: [u64; 11],
    pub processed: u64,
    /// `--disable-read-filter` mask (disabled filters are not listed in the summary)
    pub disabled_filters: u16,
    /// the per-filter lines of a run with a read-filter chain ([`GpsArgs::read_filters`])
    pub chain_summary: Option<String>,
    pub warnings: Vec<String>,
}

impl GpsSummary {
    /// `CountingReadFilter.getSummaryLine()`
    pub fn filter_summary(&self) -> String {
        let mut s = String::new();
        if let Some(c) = &self.chain_summary {
            return format!("{c}{} total reads filtered out of {} reads processed", self.filtered.iter().sum::<u64>(), self.processed);
        }
        for (i, (n, c)) in FILTER_NAMES.iter().zip(self.filtered.iter()).enumerate() {
            if self.disabled_filters & (1 << i) != 0 {
                continue;
            }
            s.push_str(&format!("{c} read(s) filtered by: {n} \n"));
        }
        s.push_str(&format!("{} total reads filtered out of {} reads processed", self.filtered.iter().sum::<u64>(), self.processed));
        s
    }
}

/// index of the first failing filter
fn first_failing_filter(r: &Read, extra: &RecordExtra, header: &MergedHeader, a: &GpsArgs) -> Option<usize> {
    let on = |i: usize| a.disabled_filters & (1 << i) == 0;
    let mq = r.mapq as i32;
    if on(0) && (mq < a.min_mapping_quality || a.max_mapping_quality.is_some_and(|m| mq > m)) {
        return Some(0);
    }
    if on(1) && r.mapq == 255 {
        return Some(1);
    }
    if on(2) && r.mapq == 0 {
        return Some(2);
    }
    if on(3) && is_unmapped(r) {
        return Some(3);
    }
    if on(4) && (r.is_secondary() || r.is_supplementary()) {
        return Some(4);
    }
    if on(5) && r.is_duplicate() {
        return Some(5);
    }
    if on(6) && r.fails_vendor_qc() {
        return Some(6);
    }
    if on(7) && !r.cigar.iter().any(|e| e.op.consumes_ref() && e.len > 0) {
        return Some(7);
    }
    // ! read.isPaired() || read.mateIsUnmapped() || (! read.isUnmapped() && read.getContig().equals(read.getMateContig()))
    if on(8) && !(!r.is_paired() || mate_is_unmapped(r) || (!is_unmapped(r) && r.tid == r.mate_tid)) {
        return Some(8);
    }
    if on(9) && !cigar_is_good(&r.cigar) {
        return Some(9);
    }
    if on(10) && !is_wellformed(r, extra, header) {
        return Some(10);
    }
    None
}

/// A record of the `-V` resource that is the first record overlapping its own position and a biallelic SNP.
struct Site {
    pos: i64,
    ref_base: u8,
    alt_base: u8,
    /// raw AF attribute (`None` = no AF key)
    af: Option<String>,
    counts: [i32; 4],
    covered: bool,
}

/// Loads the candidate sites of the resource, per tid (sorted by position). Also checks the header for an AF INFO line.
fn load_sites(a: &GpsArgs, header: &MergedHeader, locs: &[Loc]) -> Res<Vec<Vec<Site>>> {
    let n_contigs = header.seq_dict.names.len();
    let mut out: Vec<Vec<Site>> = (0..n_contigs).map(|_| Vec::new()).collect();
    let mut af_in_header = false;
    // furthest end of the records seen so far on the current contig
    let mut cur_contig = String::new();
    let mut cur_tid: Option<i32> = None;
    let mut max_end = 0i64;
    let mut last_start = 0i64;
    for line in vcfio::open_text(&a.variants)?.lines() {
        let line = line?;
        if line.starts_with('#') {
            if line.starts_with("##INFO=<ID=AF,") || line.starts_with("##INFO=<ID=AF>") {
                af_in_header = true;
            }
            continue;
        }
        if line.is_empty() {
            continue;
        }
        let f: Vec<&str> = line.splitn(9, '\t').collect();
        if f.len() < 5 {
            return Err(format!("{}: malformed VCF line: {line}", a.variants.display()).into());
        }
        if f[0] != cur_contig {
            cur_contig = f[0].to_string();
            cur_tid = header.seq_dict.tid(f[0]);
            max_end = 0;
            last_start = 0;
        }
        let start: i64 = f[1].parse().map_err(|_| format!("{}: bad POS: {line}", a.variants.display()))?;
        if start < last_start {
            return Err(format!("{}: records are not sorted by position at {}:{start}", a.variants.display(), f[0]).into());
        }
        last_start = start;
        let info = f.get(7).copied().unwrap_or("");
        let end = vcfio::record_end(start, f[3], info);
        let first_overlapping = max_end < start;
        max_end = max_end.max(end);
        let Some(tid) = cur_tid else { continue };
        // vc.isBiallelic() && vc.isSNP()
        let (r, alt) = (f[3], f[4]);
        if !first_overlapping || alt == "." || alt.contains(',') || r.len() != 1 || alt.len() != 1 {
            continue;
        }
        // inside the traversal intervals?
        let i = locs.partition_point(|l| (l.tid, l.end) < (tid, start));
        if !(i < locs.len() && locs[i].tid == tid && locs[i].start <= start) {
            continue;
        }
        out[tid as usize].push(Site { pos: start, ref_base: r.as_bytes()[0], alt_base: alt.as_bytes()[0], af: vcfio::info_value(info, "AF").map(str::to_string), counts: [0; 4], covered: false });
    }
    if !af_in_header {
        return Err("Population vcf does not have an allele frequency (AF) info field in its header.".into());
    }
    Ok(out)
}

/// `BaseUtils.simpleBaseToBaseIndex`
#[inline]
fn base_index(b: u8) -> Option<usize> {
    match b {
        b'A' | b'a' | b'*' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// Runs the tool and writes the table.
pub fn run_get_pileup_summaries(a: &GpsArgs) -> Res<GpsSummary> {
    if a.max_depth_per_sample < 0 {
        return Err(format!("Argument max-depth-per-sample has a bad value: {} should be a positive number", a.max_depth_per_sample).into());
    }
    let (reader, header) = MergedBamReader::open_with_reference(&a.inputs, a.reference.as_deref()).map_err(|e| e.to_string())?;
    // ReadUtils.getSamplesFromHeader(header).stream().findFirst().get(): first of a TreeSet
    let sample = header.samples.first().cloned().ok_or("java.util.NoSuchElementException: No value present (the reads have no sample)")?;
    if a.intervals.is_empty() {
        return Err("Intervals are required if a tool requires them (GetPileupSummaries needs -L)".into());
    }
    let locs = intervals::resolve_with(&a.intervals, &a.exclude_intervals, a.interval_padding, a.interval_exclusion_padding, &header, a.interval_rules)?;
    let mut sites = load_sites(a, &header, &locs)?;
    let mut summary = GpsSummary { sample: sample.clone(), disabled_filters: a.disabled_filters, ..Default::default() };

    let mut site_cursor: Vec<usize> = vec![0; sites.len()];
    let mut saw_without_af = false;
    let mut saw_with_af = false;
    let (mut filtered, mut processed) = ([0u64; 11], 0u64);
    let chain = match &a.read_filters {
        Some(rf) => Some(rf.chain(&FILTER_NAMES, &mut |s| intervals::resolve(s, &[], 0, 0, &header).map_err(|e| e.to_string()))?),
        None => None,
    };
    let mut chain_counts: Vec<u64> = vec![0; chain.as_ref().map_or(0, |c| c.len())];
    {
        let filter = |read: &Read, extra: &RecordExtra, header: &MergedHeader| -> bool {
            processed += 1;
            let failing = match &chain {
                Some(c) => c.first_failing(read, extra, header).map(|i| { chain_counts[i] += 1; 0 }),
                None => first_failing_filter(read, extra, header, a),
            };
            match failing {
                Some(i) => {
                    filtered[i] += 1;
                    false
                }
                None => true,
            }
        };
        let mut walker = LocusWalker::new(reader, header.clone(), locs.clone(), a.max_depth_per_sample as usize, Box::new(filter))?;
        walker.walk(&mut |tid, pos, pileup| {
            let contig_sites = &mut sites[tid as usize];
            let cur = &mut site_cursor[tid as usize];
            while *cur < contig_sites.len() && contig_sites[*cur].pos < pos {
                *cur += 1;
            }
            if *cur < contig_sites.len() && contig_sites[*cur].pos == pos {
                let site = &mut contig_sites[*cur];
                pileup.for_each(|st| {
                    site.covered = true;
                    if st.op() != CigarOp::D {
                        if let Some(b) = base_index(st.read.bases[st.read_offset as usize]) {
                            site.counts[b] += 1;
                        }
                    }
                });
            }
            Ok(())
        })?;
    }
    summary.filtered = filtered;
    summary.processed = processed;
    if let Some(c) = &chain {
        summary.chain_summary = Some(c.summary(&chain_counts));
        summary.warnings.extend(c.warnings.iter().cloned());
    }

    // apply(): one record per covered locus whose variant has an in-range AF
    let mut records: Vec<PileupSummary> = Vec::new();
    for (tid, contig_sites) in sites.iter().enumerate() {
        for s in contig_sites.iter().filter(|s| s.covered) {
            let Some(af_str) = &s.af else {
                if !saw_without_af {
                    summary.warnings.push(format!("Variant context at {}:{} lacks allele frequency (AF) field.", header.seq_dict.names[tid], s.pos));
                    saw_without_af = true;
                }
                continue;
            };
            saw_with_af = true;
            let af = if af_str == "." { None } else { Some(parse_java_double(af_str).ok_or_else(|| format!("{}:{}: AF value '{af_str}' is not a single number", header.seq_dict.names[tid], s.pos))?) };
            // getAttributeAsDouble(AF, -1.0)
            let af_range = af.unwrap_or(-1.0);
            if !(a.min_af < af_range && af_range < a.max_af) {
                continue;
            }
            let (Some(ai), Some(ri)) = (base_index(s.alt_base), base_index(s.ref_base)) else {
                return Err(format!("java.lang.ArrayIndexOutOfBoundsException: Index -1 out of bounds for length 4 (alleles {}>{} at {}:{})", s.ref_base as char, s.alt_base as char, header.seq_dict.names[tid], s.pos).into());
            };
            let (alt_count, ref_count) = (s.counts[ai], s.counts[ri]);
            let total: i32 = s.counts.iter().sum();
            records.push(PileupSummary { contig: header.seq_dict.names[tid].clone(), position: s.pos as i32, ref_count, alt_count, other_alts_count: total - alt_count - ref_count, total_count: total, allele_frequency: af.unwrap_or(0.0) });
        }
    }
    // the table is written before onTraversalSuccess can fail, as in GATK
    std::fs::write(&a.output, pileup_summary::table_text(&sample, &records)).map_err(|e| format!("{}: {e}", a.output.display()))?;
    summary.records = records.len();
    if saw_without_af && !saw_with_af {
        return Err("No variants in population vcf had an allele frequency (AF) field.".into());
    }
    Ok(summary)
}
