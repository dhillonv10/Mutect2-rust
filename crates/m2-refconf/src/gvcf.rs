//! VCF output of reference-confidence mode: `SomaticGVCFWriter` (`GVCFWriter` + `SomaticGVCFBlockCombiner` /
//! `GVCFBlockCombiner` / `TLODBlock` / `GVCFBlock`) for `-ERC GVCF`, plain per-site records for
//! `-ERC BP_RESOLUTION`.

use crate::model::{RefConfItem, RefSite};
use crate::ReferenceConfidenceMode;
use m2_genotype::javafmt::format_vcf_double;
use m2_genotype::vcf::format_record;
use std::collections::BTreeMap;
use std::io::{self, Write};

/// Default `--gvcf-lod-band` values: `for (double i = -2.5; i <= 1; i += 0.5)`.
pub const DEFAULT_GVCF_LOD_BANDS: [f64; 8] = [-2.5, -2.0, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0];

/// `SomaticGVCFBlockCombiner.convertLODtoInt`
fn convert_lod_to_int(lod: f64, partition_precision: i32) -> i32 {
    // (int) Math.floor(LOD * Math.pow(10, precision)): Java's double -> int cast saturates, NaN -> 0
    (lod * 10f64.powi(partition_precision)).floor() as i32
}

/// The header lines reference-confidence mode adds to the Mutect2 header (`Mutect2Engine.writeHeader`,
/// `GVCFBlockCombiner.addRangesToHeader`). `bands`: the `--gvcf-lod-band` values (GVCF mode only).
pub fn erc_header_lines(mode: ReferenceConfidenceMode, bands: &[f64]) -> Result<Vec<String>, String> {
    let mut lines = Vec::new();
    if mode == ReferenceConfidenceMode::None { return Ok(lines); }
    lines.push(r##"##ALT=<ID=NON_REF,Description="Represents any possible alternative allele not already represented at this location by REF and ALT">"##.to_string());
    lines.push(r##"##FORMAT=<ID=TLOD,Number=A,Type=Float,Description="Log 10 likelihood ratio score of variant existing versus not existing">"##.to_string());
    if mode == ReferenceConfidenceMode::Gvcf {
        lines.push(r##"##INFO=<ID=END,Number=1,Type=Integer,Description="Stop position of the interval">"##.to_string());
        lines.push(r##"##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Minimum DP observed within the GVCF block">"##.to_string());
        let (partitions, _) = parse_partitions(bands)?;
        for (lo, hi) in partitions {
            lines.push(format!("##GVCFBlock{lo}-{hi}=minGQ={lo}(inclusive),maxGQ={hi}(exclusive)"));
        }
    }
    Ok(lines)
}

/// `SomaticGVCFBlockCombiner.parsePartitions` (+ `calculatePartitionPrecision`): the closed-open integer ranges
/// (TreeRangeMap semantics: an empty range is not stored, a later range overwrites what it overlaps - neither can
/// happen for strictly increasing thresholds apart from empty ranges) and the partition precision.
pub fn parse_partitions(bands: &[f64]) -> Result<(Vec<(i32, i32)>, i32), String> {
    if bands.is_empty() { return Err("The list of TLOD partitions is empty".to_string()); }
    let mut smallest_delta = f64::INFINITY;
    let mut last_lod = f64::NEG_INFINITY;
    for &value in bands {
        if value == last_lod { return Err(format!("The value {value:.6} appears more than once in the list of TLOD partitions.")); }
        if !(value > last_lod) { return Err(format!("The list of TLOD partitions is out of order. Previous value is {last_lod:.6} but the next is {value:.6}.")); }
        let delta = value - last_lod;
        if delta < smallest_delta { smallest_delta = delta; }
        last_lod = value;
    }
    let precision = (-smallest_delta.log10()).ceil() as i32;
    let mut out = Vec::new();
    let mut last_threshold = i32::MIN;
    for &value in bands {
        let int_threshold = convert_lod_to_int(value, precision);
        if last_threshold < int_threshold { out.push((last_threshold, int_threshold)); }
        last_threshold = int_threshold;
    }
    if last_threshold < i32::MAX { out.push((last_threshold, i32::MAX)); }
    Ok((out, precision))
}

/// `TLODBlock` (+ `GVCFBlock`)
#[derive(Clone, Debug)]
struct Block {
    tid: i32,
    start: i64,
    ref_base: u8,
    end: i64,
    lower: i32,
    upper: i32,
    min_block_lod: f64,
    /// `DPs` as a histogram (value -> count)
    dps: BTreeMap<i32, u64>,
    n_dps: u64,
}

impl Block {
    fn within_bounds(&self, binned: i32) -> bool { binned >= self.lower && binned < self.upper }
    fn kth(&self, k: u64) -> f64 {
        // k-th smallest DP, 0-based
        let mut seen = 0u64;
        for (&v, &c) in &self.dps {
            seen += c;
            if k < seen { return v as f64; }
        }
        unreachable!("rank beyond the DP histogram")
    }
    /// `(int) Math.round(MathUtils.median(DPs))`: commons-math `Median` (LEGACY percentile estimation)
    fn median_dp(&self) -> i64 {
        let n = self.n_dps;
        let m = if n == 1 {
            self.kth(0)
        } else {
            let pos = 0.5 * (n as f64 + 1.0);
            let fpos = pos.floor();
            let dif = pos - fpos;
            if pos >= n as f64 {
                self.kth(n - 1)
            } else {
                let lower = self.kth(fpos as u64 - 1);
                let upper = self.kth(fpos as u64);
                lower + dif * (upper - lower)
            }
        };
        (m + 0.5).floor() as i64
    }
    fn min_dp(&self) -> i32 { *self.dps.keys().next().expect("DPs") }
    fn add_dp(&mut self, dp: i32, count: u64) {
        *self.dps.entry(dp.max(0)).or_insert(0) += count;
        self.n_dps += count;
    }
    /// `GVCFBlock.toVariantContext` as VCF text
    fn format(&self, contig_name: &str) -> String {
        format!("{}\t{}\t.\t{}\t<NON_REF>\t.\t.\tEND={}\tGT:DP:MIN_DP:TLOD\t0/0:{}:{}:{}", contig_name, self.start, self.ref_base as char, self.end,
                self.median_dp(), self.min_dp(), format_vcf_double(self.min_block_lod))
    }
}

/// VCF text of one reference-confidence site as `-ERC BP_RESOLUTION` writes it.
pub fn format_ref_site(site: &RefSite, contig_name: &str) -> String {
    format!("{}\t{}\t.\t{}\t<NON_REF>\t.\t.\t.\tGT:AD:DP:TLOD\t0/0:{},{}:{}:{}", contig_name, site.pos, site.ref_base as char, site.ref_depth, site.non_ref_depth,
            site.dp(), format_vcf_double(site.tlod))
}

/// One output line (without the newline).
pub type OutputRecord = String;

/// `SomaticGVCFBlockCombiner` driven like `GVCFWriter.add` / `close`, producing VCF text lines. Also handles
/// `BP_RESOLUTION` (every item is written as is) so that callers have a single sink.
pub struct GvcfBlockCombiner {
    mode: ReferenceConfidenceMode,
    partitions: Vec<(i32, i32)>,
    partition_precision: i32,
    contig_names: Vec<String>,
    current_block: Option<Block>,
    /// `nextAvailableStart` / `contigOfNextAvailableStart`
    next_available_start: Option<(i32, i64)>,
    /// number of lines written
    pub records: u64,
}

impl GvcfBlockCombiner {
    pub fn new(mode: ReferenceConfidenceMode, bands: &[f64], contig_names: Vec<String>) -> Result<Self, String> {
        assert!(mode != ReferenceConfidenceMode::None);
        let (partitions, partition_precision) = if mode == ReferenceConfidenceMode::Gvcf { parse_partitions(bands)? } else { (Vec::new(), 0) };
        Ok(GvcfBlockCombiner { mode, partitions, partition_precision, contig_names, current_block: None, next_available_start: None, records: 0 })
    }

    fn emit_current_block<W: Write>(&mut self, out: &mut W) -> io::Result<()> {
        if let Some(b) = self.current_block.take() {
            self.records += 1;
            writeln!(out, "{}", b.format(&self.contig_names[b.tid as usize]))?;
        }
        Ok(())
    }

    /// `addHomRefSite` for `count` identical consecutive sites starting at `pos` (count > 1 only for empty runs).
    fn add_hom_ref_sites<W: Write>(&mut self, out: &mut W, tid: i32, mut pos: i64, ref_at: &dyn Fn(i64) -> u8, dp: i32, tlod: f64, mut count: u64) -> io::Result<()> {
        if let Some((ntid, nstart)) = self.next_available_start {
            if ntid == tid && pos <= nstart {
                // sites ending at or before nextAvailableStart are dropped
                let dropped = ((nstart - pos + 1) as u64).min(count);
                pos += dropped as i64;
                count -= dropped;
                if count == 0 { return Ok(()); }
            }
            self.next_available_start = None;
        }
        // submit(): a non-contiguous step finalizes the block
        if self.current_block.as_ref().is_some_and(|b| !(b.tid == tid && pos <= b.end + 1 && pos >= b.start - 1)) {
            self.emit_current_block(out)?;
        }
        let binned = convert_lod_to_int(tlod, self.partition_precision);
        match self.current_block.as_mut() {
            Some(b) if b.within_bounds(binned) => {
                // TLODBlock.add
                assert!(pos == b.end + 1, "adding genotype at pos {pos} isn't contiguous with previous end {}", b.end);
                if tlod < b.min_block_lod { b.min_block_lod = tlod; }
                b.end = pos + count as i64 - 1;
                b.add_dp(dp, count);
            }
            _ => {
                self.emit_current_block(out)?;
                let &(lower, upper) = self.partitions.iter().find(|&&(lo, hi)| binned >= lo && binned < hi)
                    .ok_or_else(|| io::Error::other(format!("LOD {tlod} at position {pos} didn't fit into any partition")))?;
                let mut b = Block { tid, start: pos, ref_base: ref_at(pos), end: pos + count as i64 - 1, lower, upper, min_block_lod: tlod, dps: BTreeMap::new(), n_dps: 0 };
                b.add_dp(dp, count);
                self.current_block = Some(b);
            }
        }
        Ok(())
    }

    /// `GVCFWriter.add(vc)` for every record of a region, in order. `contig` holds the bases of contig `tid`
    /// (index = position - 1), used for the reference bases of empty runs.
    pub fn submit<W: Write>(&mut self, out: &mut W, tid: i32, items: &[RefConfItem], contig: &[u8]) -> io::Result<()> {
        let name = self.contig_names[tid as usize].clone();
        let ref_at = |p: i64| contig[(p - 1) as usize];
        for item in items {
            match item {
                RefConfItem::Site(site) => {
                    if self.mode == ReferenceConfidenceMode::BpResolution {
                        self.records += 1;
                        writeln!(out, "{}", format_ref_site(site, &name))?;
                    } else {
                        let rb = site.ref_base;
                        self.add_hom_ref_sites(out, tid, site.pos, &|_| rb, site.dp(), site.tlod, 1)?;
                    }
                }
                RefConfItem::EmptyRun { start, end, tlod } => {
                    if self.mode == ReferenceConfidenceMode::BpResolution {
                        for p in *start..=*end {
                            self.records += 1;
                            writeln!(out, "{}", format_ref_site(&RefSite { pos: p, ref_base: ref_at(p), ref_depth: 0, non_ref_depth: 0, tlod: *tlod }, &name))?;
                        }
                    } else {
                        self.add_hom_ref_sites(out, tid, *start, &ref_at, 0, *tlod, (*end - *start + 1) as u64)?;
                    }
                }
                RefConfItem::Call(rec) => {
                    if self.mode == ReferenceConfidenceMode::Gvcf {
                        // g is variant, so flush the bands and emit vc
                        self.emit_current_block(out)?;
                        self.next_available_start = Some((rec.tid, rec.end));
                    }
                    self.records += 1;
                    writeln!(out, "{}", format_record(rec, &name))?;
                }
            }
        }
        Ok(())
    }

    /// `signalEndOfInput` (`GVCFWriter.close`)
    pub fn finish<W: Write>(&mut self, out: &mut W) -> io::Result<()> { self.emit_current_block(out) }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_partitions() {
        let (p, precision) = parse_partitions(&DEFAULT_GVCF_LOD_BANDS).unwrap();
        assert_eq!(precision, 1);
        assert_eq!(p, vec![(i32::MIN, -25), (-25, -20), (-20, -15), (-15, -10), (-10, -5), (-5, 0), (0, 5), (5, 10), (10, i32::MAX)]);
        let h = erc_header_lines(ReferenceConfidenceMode::Gvcf, &DEFAULT_GVCF_LOD_BANDS).unwrap();
        assert!(h.contains(&"##GVCFBlock-2147483648--25=minGQ=-2147483648(inclusive),maxGQ=-25(exclusive)".to_string()));
        assert!(h.contains(&"##GVCFBlock10-2147483647=minGQ=10(inclusive),maxGQ=2147483647(exclusive)".to_string()));
        assert!(parse_partitions(&[1.0, 1.0]).is_err());
        assert!(parse_partitions(&[1.0, 0.5]).is_err());
    }

    #[test]
    fn blocks() {
        let mut c = GvcfBlockCombiner::new(ReferenceConfidenceMode::Gvcf, &DEFAULT_GVCF_LOD_BANDS, vec!["20".to_string()]).unwrap();
        let contig = b"NNNNACGTACGT".to_vec();
        let mut out = Vec::new();
        let site = |pos, r, a, tlod| RefConfItem::Site(RefSite { pos, ref_base: contig[pos as usize - 1], ref_depth: r, non_ref_depth: a, tlod });
        c.submit(&mut out, 0, &[RefConfItem::EmptyRun { start: 1, end: 4, tlod: 0.0 }, site(5, 1, 0, -0.301), site(6, 3, 0, -0.33), site(7, 2, 0, -0.39), site(8, 9, 0, -1.0)], &contig).unwrap();
        c.finish(&mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        assert_eq!(text, "20\t1\t.\tN\t<NON_REF>\t.\t.\tEND=4\tGT:DP:MIN_DP:TLOD\t0/0:0:0:0.00\n\
                          20\t5\t.\tA\t<NON_REF>\t.\t.\tEND=7\tGT:DP:MIN_DP:TLOD\t0/0:2:1:-3.900e-01\n\
                          20\t8\t.\tT\t<NON_REF>\t.\t.\tEND=8\tGT:DP:MIN_DP:TLOD\t0/0:9:9:-1.000e+00\n");
    }
}
