//! F1R2 counts for the read-orientation model (`--f1r2-tar-gz`): ports of GATK 4.6.1.0
//! `F1R2CountsCollector` (`process`, `isPileupGood`, `writeHistograms`, `closeAndArchiveFiles`),
//! `DepthOneHistograms`, `AltSiteRecord` (+ its `TableWriter`), `F1R2FilterConstants` / `F1R2FilterUtils`,
//! the histogram section of htsjdk `MetricsFile.write` and `IOUtils.writeTarGz`.
//!
//! `Mutect2Engine.isActive` hands every non-empty pileup, restricted to the tumor samples, to the collector
//! (after the callable-site count, before the tumor LOD). The collector is therefore part of the
//! [`crate::mutect_active::MutectActivityEvaluator`]; the counts travel with the regions and are gathered by the
//! [`crate::Traversal`] in genomic order (see NOTES.md, "F1R2 collection").

use crate::local_util::simple_base_to_base_index;
use crate::mutect_active::Pileup;
use crate::{Error, Result};
use m2_core::types::*;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

/// `F1R2CountsCollector.ALT_TABLE_EXTENSION` etc.
pub const ALT_TABLE_EXTENSION: &str = ".alt_table";
pub const ALT_HIST_EXTENSION: &str = ".alt_histogram";
pub const REF_HIST_EXTENSION: &str = ".ref_histogram";
/// `PileupElement.DELETION_QUAL`
const DELETION_QUAL: i32 = 16;
/// `F1R2FilterConstants.NUM_KMERS` (k = 3)
pub const NUM_KMERS: usize = 64;
const BASES: [u8; 4] = *b"ACGT";

/// `CollectF1R2CountsArgumentCollection`
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct F1r2Params {
    /// `--f1r2-median-mq` (50): skip sites with median mapping quality below this value
    pub min_median_map_qual: i32,
    /// `--f1r2-min-bq` (20): bases with quality `<=` this value are excluded from the pileup (`pe.getQual() > minBaseQuality`)
    pub min_base_quality: i32,
    /// `--f1r2-max-depth` (200): sites with a higher depth are counted in the last bin
    pub max_depth: i32,
}

impl Default for F1r2Params {
    fn default() -> Self { F1r2Params { min_median_map_qual: 50, min_base_quality: 20, max_depth: 200 } }
}

/// One line of the `.alt_table` (`AltSiteRecord`); `depth` is `ref_count + alt_count`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct AltSiteRecord {
    /// index of the reference 3-mer (lexicographic over A, C, G, T: `16 * b0 + 4 * b1 + b2`)
    pub context: u8,
    /// base index of the alt allele (A, C, G, T = 0..3)
    pub alt: u8,
    pub ref_count: u32,
    pub alt_count: u32,
    pub ref_f1r2: u32,
    pub alt_f1r2: u32,
}

/// Counts of one tumor sample.
#[derive(Clone, Debug, PartialEq, Eq)]
struct SampleCounts {
    /// `refSiteHistograms`: `[context][depth - 1]`
    ref_hist: Vec<u32>,
    /// `DepthOneHistograms`: `[context][alt base][orientation (0 = F1R2, 1 = F2R1)][depth - 1]`
    depth_one: Vec<u32>,
    /// alt sites with alt depth > 1, in the order the loci were processed
    alt: Vec<AltSiteRecord>,
}

/// The counts accumulated over some stretch of loci. Counts of consecutive stretches are combined with
/// [`F1r2Sink::absorb`] in genomic order.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct F1r2Counts { max_depth: usize, samples: Vec<SampleCounts> }

impl F1r2Counts {
    fn new(n_samples: usize, max_depth: usize) -> F1r2Counts {
        F1r2Counts { max_depth, samples: (0..n_samples).map(|_| SampleCounts { ref_hist: vec![0; NUM_KMERS * max_depth], depth_one: vec![0; NUM_KMERS * 8 * max_depth], alt: Vec::new() }).collect() }
    }
}

/// `String.hashCode()` (UTF-16 code units)
pub(crate) fn java_string_hash(s: &str) -> i32 {
    let mut h: i32 = 0;
    for u in s.encode_utf16() { h = h.wrapping_mul(31).wrapping_add(u as i32); }
    h
}

/// `HashMap.hash`: the bits that select the bucket
fn java_hash_spread(h: i32) -> u32 { let h = h as u32; h ^ (h >> 16) }

/// Iteration order of a `java.util.HashMap<String, _>` (or `HashSet<String>`) with default load factor into
/// which `keys` were inserted in the given order, as indices into `keys`. `initial_capacity` is the table size
/// before the first resize (16 for `new HashMap<>()`). Buckets are visited in index order; within a bucket the
/// insertion order is kept (also across resizes). Tree bins (8+ colliding keys) are not modelled.
pub(crate) fn java_hash_order(keys: &[&str], initial_capacity: usize) -> Vec<usize> {
    let mut cap = initial_capacity.next_power_of_two().max(1);
    while keys.len() * 4 > cap * 3 { cap *= 2; }
    let mut idx: Vec<usize> = (0..keys.len()).collect();
    idx.sort_by_key(|&i| java_hash_spread(java_string_hash(keys[i])) as usize & (cap - 1)); // stable
    idx
}

/// The reference contexts in the order in which `F1R2CountsCollector.writeHistograms` writes their histograms:
/// the iteration order of a `HashMap<String, _>(64)` filled in `F1R2FilterConstants.ALL_KMERS` order
/// (htsjdk `SequenceUtil.generateAllKmers(3)`: lexicographic, except that `AAA` comes last).
fn contexts_in_java_order() -> Vec<usize> {
    let mut insertion: Vec<usize> = (1..NUM_KMERS).collect();
    insertion.push(0);
    let names: Vec<String> = insertion.iter().map(|&c| context_name(c)).collect();
    let refs: Vec<&str> = names.iter().map(|s| s.as_str()).collect();
    java_hash_order(&refs, NUM_KMERS).into_iter().map(|i| insertion[i]).collect()
}

fn context_name(c: usize) -> String {
    String::from_utf8(vec![BASES[c >> 4], BASES[(c >> 2) & 3], BASES[c & 3]]).unwrap()
}

/// `java.net.URLEncoder.encode(s, "UTF-8")` (`IOUtils.urlEncode`)
pub fn url_encode(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for &b in s.as_bytes() {
        match b {
            b'a'..=b'z' | b'A'..=b'Z' | b'0'..=b'9' | b'.' | b'-' | b'*' | b'_' => out.push(b as char),
            b' ' => out.push('+'),
            _ => out.push_str(&format!("%{:02X}", b)),
        }
    }
    out
}

/// Per-sample scratch of one locus (the base-quality filtered pileup of that sample).
#[derive(Clone, Debug, Default)]
struct Acc {
    /// sample has an element in the (unfiltered) tumor pileup
    present: bool,
    /// `samplePileup.size()`
    size: i32,
    /// `getBaseCounts()`
    counts: [i32; 4],
    /// elements per base whose read is F1R2
    f1r2: [i32; 4],
    /// `pe.isDeletion() || pe.isAfterInsertion() || pe.isBeforeDeletionStart()`
    indel: i32,
    mapqs: Vec<u8>,
}

impl Acc {
    fn clear(&mut self) { self.present = false; self.size = 0; self.counts = [0; 4]; self.f1r2 = [0; 4]; self.indel = 0; self.mapqs.clear(); }
}

/// `F1R2CountsCollector`
pub(crate) struct F1r2Collector {
    params: F1r2Params,
    /// sample index -> slot among the tumor samples (`usize::MAX` for normal samples)
    slot_of_sample: Vec<usize>,
    /// names of the tumor samples by slot
    names: Vec<String>,
    accs: Vec<Acc>,
    counts: F1r2Counts,
}

impl F1r2Collector {
    /// `samples`: all sample names in canonical order; the collector covers the tumor samples (`!is_normal`).
    pub(crate) fn new(params: F1r2Params, samples: &[String], is_normal: &[bool]) -> F1r2Collector {
        let mut slot_of_sample = vec![usize::MAX; samples.len()];
        let mut names = Vec::new();
        for (i, s) in samples.iter().enumerate() {
            if !is_normal[i] { slot_of_sample[i] = names.len(); names.push(s.clone()); }
        }
        let n = names.len();
        let max_depth = params.max_depth.max(1) as usize;
        F1r2Collector { params, slot_of_sample, names, accs: vec![Acc::default(); n], counts: F1r2Counts::new(n, max_depth) }
    }

    /// The counts collected since the last call.
    pub(crate) fn take(&mut self) -> F1r2Counts {
        let fresh = F1r2Counts::new(self.names.len(), self.counts.max_depth);
        std::mem::replace(&mut self.counts, fresh)
    }

    /// Move the alt-site records collected so far out (the histograms stay); used by the serial traversal to
    /// keep the memory bounded.
    pub(crate) fn drain_alt(&mut self) -> Vec<Vec<AltSiteRecord>> { self.counts.samples.iter_mut().map(|s| std::mem::take(&mut s.alt)).collect() }

    /// `F1R2CountsCollector.process(tumorPileup, referenceContext)`. `contig`: the normalised bases of the whole
    /// contig, `pos`: the 1-based locus.
    pub(crate) fn process<P: Pileup>(&mut self, pileup: &P, is_normal: &[bool], pos: i64, contig: &[u8]) {
        // referenceContext.getKmerAround(position, 1): null if the window is clipped by a contig end
        if pos < 2 || pos as usize + 1 > contig.len() { return; }
        let kmer = &contig[pos as usize - 2..=pos as usize];
        let (b0, b1, b2) = (simple_base_to_base_index(kmer[0]), simple_base_to_base_index(kmer[1]), simple_base_to_base_index(kmer[2]));
        // refContext.contains("N") (the reference is normalised to ACGTN)
        if b0 < 0 || b1 < 0 || b2 < 0 { return; }
        let context = (16 * b0 + 4 * b1 + b2) as usize;
        let ref_index = b1 as usize;

        for a in self.accs.iter_mut() { a.clear(); }
        let min_bq = self.params.min_base_quality;
        let (accs, slots) = (&mut self.accs, &self.slot_of_sample);
        pileup.for_each(is_normal, false, |read, pe| {
            let a = &mut accs[slots[read.sample as usize]];
            a.present = true;
            let is_deletion = pe.current.op == CigarOp::D;
            let offset = pe.offset as usize;
            // pe.getQual() > minBaseQuality
            let qual = if is_deletion { DELETION_QUAL } else { read.quals[offset] as i8 as i32 };
            if qual <= min_bq { return; }
            a.size += 1;
            a.mapqs.push(read.mapq);
            if is_deletion { a.indel += 1; return; }
            let ci = pe.cigar_index as usize;
            // isAfterInsertion: atStartOfCurrentCigar && the adjacent previous element is an insertion
            let after_insertion = pe.offset_in_cigar == 0 && ci > 0 && read.cigar[ci - 1].op == CigarOp::I;
            // isBeforeDeletionStart: atEndOfCurrentCigar && the next on-genome element is a deletion
            let before_deletion = pe.offset_in_cigar == pe.current.len - 1
                && read.cigar[ci + 1..].iter().find(|e| matches!(e.op, CigarOp::M | CigarOp::Eq | CigarOp::X | CigarOp::D)).is_some_and(|e| e.op == CigarOp::D);
            if after_insertion || before_deletion { a.indel += 1; }
            let index = simple_base_to_base_index(read.bases[offset]);
            if index >= 0 {
                a.counts[index as usize] += 1;
                // ReadUtils.isF1R2: read.isReverseStrand() != read.isFirstOfPair()
                let first_of_pair = read.flags & flag::PAIRED != 0 && read.flags & flag::FIRST != 0;
                if read.is_reverse() != first_of_pair { a.f1r2[index as usize] += 1; }
            }
        });

        let n = self.accs.len();
        if n == 1 {
            // "optimize the common case of a single tumor sample": Collections.singletonMap(onlySample, ...)
            self.process_sample(0, context, ref_index);
        } else {
            // pileup.splitBySample(header, null): a HashMap keyed by the samples present in the pileup, filled in
            // the iteration order of the HashSet returned by getSamples (elements arrive in sample order)
            let present: Vec<usize> = (0..n).filter(|&s| self.accs[s].present).collect();
            let names: Vec<&str> = present.iter().map(|&s| self.names[s].as_str()).collect();
            let set_order = java_hash_order(&names, 16);
            let inserted: Vec<&str> = set_order.iter().map(|&i| names[i]).collect();
            for i in java_hash_order(&inserted, 16) {
                // (sic) every outcome but an alt-site record ends the loop over the samples (`return`)
                if !self.process_sample(present[set_order[i]], context, ref_index) { break; }
            }
        }
    }

    /// The body of the per-sample loop of `process`; false = the Java code `return`s.
    fn process_sample(&mut self, slot: usize, context: usize, ref_index: usize) -> bool {
        let a = &mut self.accs[slot];
        let depth: i32 = a.counts.iter().sum();
        // isPileupGood
        let indel_threshold = depth / 100;
        let is_indel = a.indel > indel_threshold || (depth == 0 && a.size > 0);
        if depth <= 0 || is_indel { return false; }
        if median(&mut a.mapqs) < self.params.min_median_map_qual as f64 { return false; }

        // the alt base: the largest count once the ref count is set to -1 (MathUtils.maxElementIndex: first maximum)
        let mut copy = a.counts;
        copy[ref_index] = -1;
        let mut alt_index = 0;
        let mut current_max = i32::MIN;
        for (i, &c) in copy.iter().enumerate() { if c > current_max { alt_index = i; current_max = c; } }
        let d = self.counts.max_depth;
        let capped = (depth as usize).min(d);
        let out = &mut self.counts.samples[slot];
        if a.counts[alt_index] == 0 {
            out.ref_hist[context * d + capped - 1] += 1;
            return false;
        }
        let (ref_count, alt_count) = (a.counts[ref_index], a.counts[alt_index]);
        let (ref_f1r2, alt_f1r2) = (a.f1r2[ref_index], a.f1r2[alt_index]);
        if alt_count == 1 {
            let orientation = if alt_f1r2 == 1 { 0 } else { 1 };
            out.depth_one[((context * 4 + alt_index) * 2 + orientation) * d + capped - 1] += 1;
            return false;
        }
        out.alt.push(AltSiteRecord { context: context as u8, alt: alt_index as u8, ref_count: ref_count as u32, alt_count: alt_count as u32, ref_f1r2: ref_f1r2 as u32, alt_f1r2: alt_f1r2 as u32 });
        true
    }
}

/// `MathUtils.median` (commons-math `Median`, i.e. the 50th percentile with the legacy estimation type) of a
/// non-empty list of small integers.
fn median(v: &mut [u8]) -> f64 {
    v.sort_unstable();
    let n = v.len();
    if n % 2 == 1 { v[n / 2] as f64 } else {
        let (lower, upper) = (v[n / 2 - 1] as f64, v[n / 2] as f64);
        lower + 0.5 * (upper - lower)
    }
}

/// Gathers the counts of a traversal: histograms in memory, alt-site tables in temporary files (as GATK
/// does), and finally writes the `.tar.gz`.
pub struct F1r2Sink {
    params: F1r2Params,
    names: Vec<String>,
    ref_hist: Vec<Vec<u64>>,
    depth_one: Vec<Vec<u64>>,
    tmp_dir: PathBuf,
    alt_files: Vec<BufWriter<std::fs::File>>,
    alt_records: u64,
}

impl F1r2Sink {
    /// `samples`: all sample names in canonical order; `is_normal`: per sample.
    pub fn new(params: F1r2Params, samples: &[String], is_normal: &[bool]) -> Result<F1r2Sink> {
        if params.max_depth < 1 { return Err(Error::msg("--f1r2-max-depth must be at least 1")); }
        let names: Vec<String> = samples.iter().zip(is_normal).filter(|x| !*x.1).map(|x| x.0.clone()).collect();
        let d = params.max_depth as usize;
        let unique = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|t| t.as_nanos()).unwrap_or(0);
        let tmp_dir = std::env::temp_dir().join(format!("mutect2-rs-f1r2-{}-{}", std::process::id(), unique));
        std::fs::create_dir_all(&tmp_dir).map_err(|e| Error::msg(format!("cannot create temporary directory {}: {}", tmp_dir.display(), e)))?;
        let mut alt_files = Vec::new();
        for name in &names {
            let path = tmp_dir.join(format!("{}{}", url_encode(name), ALT_TABLE_EXTENSION));
            let mut w = BufWriter::new(std::fs::File::create(&path).map_err(|e| Error::msg(format!("cannot create {}: {}", path.display(), e)))?);
            // AltSiteRecordTableWriter: writeMetadata(SAMPLE, sample) + the column header
            write!(w, "#<METADATA>SAMPLE={}\ncontext\tref_count\talt_count\tref_f1r2\talt_f1r2\tdepth\talt\n", name).map_err(io_err)?;
            alt_files.push(w);
        }
        Ok(F1r2Sink { ref_hist: vec![vec![0; NUM_KMERS * d]; names.len()], depth_one: vec![vec![0; NUM_KMERS * 8 * d]; names.len()], params, names, tmp_dir, alt_files, alt_records: 0 })
    }

    /// Tumor sample names (one set of three files each).
    pub fn samples(&self) -> &[String] { &self.names }
    /// Number of alt-site records written so far (all samples).
    pub fn alt_records(&self) -> u64 { self.alt_records }

    fn write_alt(&mut self, slot: usize, records: &[AltSiteRecord]) -> Result<()> {
        let w = &mut self.alt_files[slot];
        for r in records {
            let c = r.context as usize;
            let line = [BASES[c >> 4], BASES[(c >> 2) & 3], BASES[c & 3]];
            w.write_all(&line).map_err(io_err)?;
            writeln!(w, "\t{}\t{}\t{}\t{}\t{}\t{}", r.ref_count, r.alt_count, r.ref_f1r2, r.alt_f1r2, r.ref_count + r.alt_count, BASES[r.alt as usize] as char).map_err(io_err)?;
        }
        self.alt_records += records.len() as u64;
        Ok(())
    }

    /// Add the counts of the next stretch of loci (must be called in genomic order).
    pub fn absorb(&mut self, counts: F1r2Counts) -> Result<()> {
        for (slot, s) in counts.samples.into_iter().enumerate() {
            for (t, v) in self.ref_hist[slot].iter_mut().zip(&s.ref_hist) { *t += *v as u64; }
            for (t, v) in self.depth_one[slot].iter_mut().zip(&s.depth_one) { *t += *v as u64; }
            self.write_alt(slot, &s.alt)?;
        }
        Ok(())
    }

    pub(crate) fn absorb_alt(&mut self, alt: Vec<Vec<AltSiteRecord>>) -> Result<()> {
        for (slot, v) in alt.iter().enumerate() { self.write_alt(slot, v)?; }
        Ok(())
    }

    /// htsjdk `MetricsFile.write` for a file with one `StringHeader` and histograms only.
    fn metrics_file(sample: &str, labels: &[String], columns: &[&[u64]], max_depth: usize) -> Vec<u8> {
        let mut out = Vec::with_capacity(64 + (max_depth + 1) * (labels.len() * 3 + 8));
        out.extend_from_slice(b"## htsjdk.samtools.metrics.StringHeader\n# ");
        out.extend_from_slice(sample.as_bytes());
        out.extend_from_slice(b"\n\n\n## HISTOGRAM\tjava.lang.Integer\ndepth");
        for l in labels { out.push(b'\t'); out.extend_from_slice(l.as_bytes()); }
        out.push(b'\n');
        for depth in 1..=max_depth {
            let _ = write!(out, "{}", depth);
            for c in columns { let _ = write!(out, "\t{}", c[depth - 1]); }
            out.push(b'\n');
        }
        out.push(b'\n');
        out
    }

    /// The content of `<sample>.ref_histogram` (`refSiteHistograms`, one column per reference context).
    pub fn ref_histogram_file(&self, slot: usize) -> Vec<u8> {
        let d = self.params.max_depth as usize;
        let order = contexts_in_java_order();
        let labels: Vec<String> = order.iter().map(|&c| context_name(c)).collect();
        let columns: Vec<&[u64]> = order.iter().map(|&c| &self.ref_hist[slot][c * d..(c + 1) * d]).collect();
        Self::metrics_file(&self.names[slot], &labels, &columns, d)
    }

    /// The content of `<sample>.alt_histogram` (`DepthOneHistograms.getHistograms()`): contexts in the same
    /// order as in the ref histogram; within a context GATK's column order is not reproducible (a `HashMap`
    /// keyed by enum identity hashes; it differs between runs of the same command), here it is alt base
    /// A, C, G, T (without the reference base) x F1R2, F2R1.
    pub fn alt_histogram_file(&self, slot: usize) -> Vec<u8> {
        let d = self.params.max_depth as usize;
        let mut labels = Vec::new();
        let mut columns: Vec<&[u64]> = Vec::new();
        for c in contexts_in_java_order() {
            for alt in 0..4 {
                if alt == (c >> 2) & 3 { continue; }
                for (o, name) in ["F1R2", "F2R1"].iter().enumerate() {
                    labels.push(format!("{}_{}_{}", context_name(c), BASES[alt] as char, name));
                    let i = ((c * 4 + alt) * 2 + o) * d;
                    columns.push(&self.depth_one[slot][i..i + d]);
                }
            }
        }
        Self::metrics_file(&self.names[slot], &labels, &columns, d)
    }

    /// `writeHistograms()` + `closeAndArchiveFiles()`: write `output` (a `.tar.gz` with, per tumor sample,
    /// `./<url-encoded sample>.alt_histogram`, `.alt_table` and `.ref_histogram`, in that order, samples in
    /// canonical order) and remove the temporary files.
    pub fn finish<P: AsRef<Path>>(mut self, output: P) -> Result<()> {
        let output = output.as_ref();
        for w in self.alt_files.iter_mut() { w.flush().map_err(io_err)?; }
        let file = std::fs::File::create(output).map_err(|e| Error::msg(format!("cannot create {}: {}", output.display(), e)))?;
        let mut gz = flate2::write::GzEncoder::new(BufWriter::new(file), flate2::Compression::default());
        let mtime = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|t| t.as_secs()).unwrap_or(0);
        for slot in 0..self.names.len() {
            let enc = url_encode(&self.names[slot]);
            let alt_hist = self.alt_histogram_file(slot);
            tar_entry(&mut gz, &format!("./{}{}", enc, ALT_HIST_EXTENSION), alt_hist.len() as u64, mtime, &mut alt_hist.as_slice())?;
            let path = self.tmp_dir.join(format!("{}{}", enc, ALT_TABLE_EXTENSION));
            let mut f = std::fs::File::open(&path).map_err(|e| Error::msg(format!("cannot open {}: {}", path.display(), e)))?;
            let size = f.metadata().map_err(io_err)?.len();
            tar_entry(&mut gz, &format!("./{}{}", enc, ALT_TABLE_EXTENSION), size, mtime, &mut f)?;
            let ref_hist = self.ref_histogram_file(slot);
            tar_entry(&mut gz, &format!("./{}{}", enc, REF_HIST_EXTENSION), ref_hist.len() as u64, mtime, &mut ref_hist.as_slice())?;
        }
        // end of archive: two zero blocks (padded to the usual 10k record)
        gz.write_all(&[0u8; 1024]).map_err(io_err)?;
        gz.finish().map_err(io_err)?.flush().map_err(io_err)?;
        Ok(())
    }
}

impl Drop for F1r2Sink {
    fn drop(&mut self) { let _ = std::fs::remove_dir_all(&self.tmp_dir); }
}

fn io_err(e: std::io::Error) -> Error { Error::msg(format!("F1R2 output: {}", e)) }

fn tar_header(name: &[u8], size: u64, mtime: u64, typeflag: u8) -> [u8; 512] {
    let mut h = [0u8; 512];
    h[..name.len().min(100)].copy_from_slice(&name[..name.len().min(100)]);
    h[100..108].copy_from_slice(b"0000644\0");
    h[108..116].copy_from_slice(b"0000000\0");
    h[116..124].copy_from_slice(b"0000000\0");
    h[124..136].copy_from_slice(format!("{:011o}\0", size).as_bytes());
    h[136..148].copy_from_slice(format!("{:011o}\0", mtime).as_bytes());
    h[148..156].copy_from_slice(b"        ");
    h[156] = typeflag;
    h[257..265].copy_from_slice(b"ustar  \0"); // GNU tar magic, as written by commons-compress in LONGFILE_GNU mode
    let sum: u32 = h.iter().map(|&b| b as u32).sum();
    h[148..156].copy_from_slice(format!("{:06o}\0 ", sum).as_bytes());
    h
}

/// One regular file of a tar archive (GNU `././@LongLink` entry first if the name exceeds 100 bytes, like
/// commons-compress with `LONGFILE_GNU`).
fn tar_entry<W: Write, R: std::io::Read>(out: &mut W, name: &str, size: u64, mtime: u64, data: &mut R) -> Result<()> {
    if size >= 1 << 33 { return Err(Error::msg(format!("F1R2 output: {} is too large for a tar entry", name))); }
    let pad = |out: &mut W, n: u64| -> Result<()> { out.write_all(&[0u8; 512][..((512 - n % 512) % 512) as usize]).map_err(io_err) };
    if name.len() > 100 {
        let mut long = name.as_bytes().to_vec();
        long.push(0);
        out.write_all(&tar_header(b"././@LongLink", long.len() as u64, 0, b'L')).map_err(io_err)?;
        out.write_all(&long).map_err(io_err)?;
        pad(out, long.len() as u64)?;
    }
    out.write_all(&tar_header(name.as_bytes(), size, mtime, b'0')).map_err(io_err)?;
    let mut buf = vec![0u8; 1 << 16];
    let mut left = size;
    while left > 0 {
        let want = (left as usize).min(buf.len());
        let n = data.read(&mut buf[..want]).map_err(io_err)?;
        if n == 0 { return Err(Error::msg(format!("F1R2 output: {} is shorter than expected", name))); }
        out.write_all(&buf[..n]).map_err(io_err)?;
        left -= n as u64;
    }
    pad(out, size)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn java_hashes() {
        assert_eq!(java_string_hash("ATT"), 65153);
        assert_eq!(java_string_hash("tumor sample"), "tumor sample".bytes().fold(0i32, |h, b| h.wrapping_mul(31).wrapping_add(b as i32)));
        assert_eq!(url_encode("tumor sample"), "tumor+sample");
        assert_eq!(url_encode("a/b%c~d*e_f-g.h"), "a%2Fb%25c%7Ed*e_f-g.h");
    }

    /// column order of the `.ref_histogram` written by GATK 4.6.1.0 (identical in every run)
    #[test]
    fn context_order_matches_gatk() {
        let expected = "ATT CTT GTT TAT AAA CAA AAC CAC GAA AAG CAG GAC GAG TGA TGC TCA AAT TCC TGG CAT TCG GAT TGT TTA TTC TCT TTG TTT AGA CGA AGC CGC ACA CCA GGA ACC AGG CCC CGG GGC GCA ACG CCG GCC GGG GCG AGT ATA ATC CGT CTA ACT CTC ATG CCT GGT GTA TAA CTG GTC TAC GCT GTG TAG";
        let got: Vec<String> = contexts_in_java_order().into_iter().map(context_name).collect();
        assert_eq!(got.join(" "), expected);
    }

    #[test]
    fn median_like_commons_math() {
        assert_eq!(median(&mut [60]), 60.0);
        assert_eq!(median(&mut [60, 20]), 40.0);
        assert_eq!(median(&mut [60, 20, 50]), 50.0);
        assert_eq!(median(&mut [60, 20, 49, 50]), 49.5);
    }

    #[test]
    fn hash_order_small() {
        // HashSet<String> of "a".."e": single characters hash to their code, buckets in code order
        assert_eq!(java_hash_order(&["e", "a", "c"], 16), vec![1, 2, 0]);
        // "Aa" and "BB" collide (hash 2112): insertion order is kept
        assert_eq!(java_hash_order(&["BB", "Aa"], 16), vec![0, 1]);
        assert_eq!(java_hash_order(&["Aa", "BB"], 16), vec![0, 1]);
    }

    #[test]
    fn tar_header_checksum() {
        let h = tar_header(b"./x.alt_table", 5, 0, b'0');
        assert_eq!(&h[124..136], b"00000000005\0");
        let sum: u32 = h.iter().enumerate().map(|(i, &b)| if (148..156).contains(&i) { 32 } else { b as u32 }).sum();
        assert_eq!(std::str::from_utf8(&h[148..154]).unwrap(), format!("{:06o}", sum));
    }
}
