//! N coordinate-sorted indexed BAMs -> one coordinate-ordered stream of `Read`s restricted to intervals.
//!
//! Equivalent of GATK `ReadsPathDataSource` (multi-interval overlap query on every reader, merged with
//! htsjdk `MergingSamRecordIterator`). The merge is a `java.util.PriorityQueue` of per-file iterators ordered
//! by their head record with `SAMRecordCoordinateComparator` (contig, start, strand, name, flags, mapq, mate
//! contig, mate start, insert size); we port the heap itself so ties between files resolve as in Java.

use crate::header::MergedHeader;
use crate::local_util::JavaPriorityQueue;
use crate::{Error, Result};
use m2_core::types::*;
use rust_htslib::bam::{self, Read as _, record::Aux};
use std::cmp::Ordering;
use std::path::Path;

/// Read-group index used for reads without an RG tag (they are removed by `WellformedReadFilter`).
pub const NO_READ_GROUP: u16 = u16::MAX;

/// Extra per-record facts needed by the read filters that are not representable in `m2_core::Read`.
#[derive(Clone, Copy, Debug, Default)]
pub struct RecordExtra {
    /// record has an RG tag (`GATKRead.getReadGroup() != null`)
    pub has_read_group: bool,
    /// result of `NonChimericOriginalAlignmentReadFilter` (OA / XM tags), evaluated at load time
    pub non_chimeric_original_alignment: bool,
}

/// BAM 4-bit sequence -> ASCII (same result as `rust_htslib::bam::record::Seq::as_bytes`, two bases per lookup).
fn decode_bases(encoded: &[u8], len: usize, out: &mut Vec<u8>) {
    const NT: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
    out.clear();
    out.reserve(len + 1);
    for &b in encoded.iter().take(len.div_ceil(2)) {
        out.push(NT[(b >> 4) as usize]);
        out.push(NT[(b & 0xf) as usize]);
    }
    out.truncate(len);
}

/// A read with no content (all buffers empty), to be filled by [`fill_light_read`] / [`fill_read`].
pub fn empty_read() -> Read {
    Read { name: String::new(), flags: 0, tid: -1, start: 0, mapq: 0, cigar: Cigar::new(), bases: Vec::new(), quals: Vec::new(), mate_tid: -1, mate_start: 0, tlen: 0,
           sample: u16::MAX, read_group: NO_READ_GROUP, base_ins_quals: None, base_del_quals: None, id: 0, _reserved: () }
}

/// Convert an htslib record into an `m2_core::Read` (local converter; candidate for de-duplication with m2-core).
/// `id` is left 0; it is assigned when the read enters the traversal.
pub fn record_to_read(rec: &bam::Record, file_index: usize, header: &MergedHeader) -> Result<(Read, RecordExtra)> {
    let mut read = empty_read();
    let extra = fill_read(rec, file_index, header, &mut read)?;
    Ok((read, extra))
}

/// The fixed-size fields and the name of a record only (empty cigar, bases and qualities): everything the
/// coordinate comparator and the flag / MAPQ read filters look at.
pub fn record_to_light_read(rec: &bam::Record) -> Read {
    let mut read = empty_read();
    fill_light_read(rec, &mut read);
    read
}

/// [`record_to_light_read`] into an existing `Read` (every field is overwritten; the buffers are reused).
pub fn fill_light_read(rec: &bam::Record, read: &mut Read) {
    read.name.clear();
    match std::str::from_utf8(rec.qname()) {
        Ok(s) => read.name.push_str(s),
        Err(_) => read.name.push_str(&String::from_utf8_lossy(rec.qname())),
    }
    read.flags = rec.flags();
    read.tid = rec.tid();
    read.start = rec.pos() + 1;
    read.mapq = rec.mapq();
    read.cigar.clear();
    read.bases.clear();
    read.quals.clear();
    read.mate_tid = rec.mtid();
    read.mate_start = rec.mpos() + 1;
    read.tlen = rec.insert_size() as i32;
    read.sample = u16::MAX;
    read.read_group = NO_READ_GROUP;
    read.base_ins_quals = None;
    read.base_del_quals = None;
    read.id = 0;
}

/// [`record_to_read`] into an existing `Read` (every field is overwritten; the buffers are reused).
pub fn fill_read(rec: &bam::Record, file_index: usize, header: &MergedHeader, read: &mut Read) -> Result<RecordExtra> {
    fill_light_read(rec, read);
    // one pass over the aux fields: RG, BI, BD (base indel quals) and OA, XM (NonChimericOriginalAlignmentReadFilter)
    let (mut rg, mut bi, mut bd, mut oa, mut xm) = (None, None, None, None, None);
    for item in rec.aux_iter() {
        let Ok((tag, value)) = item else { break };
        if let Aux::String(s) = value {
            match tag { b"RG" => rg = Some(s), b"BI" => bi = Some(s), b"BD" => bd = Some(s), b"OA" => oa = Some(s), b"XM" => xm = Some(s), _ => {} }
        }
    }
    let (read_group, sample) = match rg {
        None => (NO_READ_GROUP, u16::MAX),
        Some(id) => match header.rg_translation[file_index].get(id.as_bytes()) {
            Some(&i) => (i, header.read_groups[i as usize].sample_index.unwrap_or(u16::MAX)),
            None => (NO_READ_GROUP, u16::MAX),
        },
    };
    if rg.is_some() && sample == u16::MAX {
        // GATK: SamplePartitioner / splitReadsBySample throw for a read whose sample is not in the header
        return Err(Error::msg(format!("read {} has read group {:?} that is not in the header or has no SM", String::from_utf8_lossy(rec.qname()), rg.unwrap())));
    }
    let indel_quals = |v: Option<&str>| v.map(|s| s.bytes().map(|b| b.saturating_sub(33)).collect::<Vec<u8>>());
    // NonChimericOriginalAlignmentReadFilter
    let non_chimeric = match (oa, xm) {
        (Some(oa), Some(xm)) => oa.split(',').next().unwrap_or("") == xm,
        _ => true,
    };
    const OPS: [CigarOp; 9] = [CigarOp::M, CigarOp::I, CigarOp::D, CigarOp::N, CigarOp::S, CigarOp::H, CigarOp::P, CigarOp::Eq, CigarOp::X];
    read.cigar.extend(rec.raw_cigar().iter().map(|&v| CigarElement::new(v >> 4, OPS[((v & 0xf) as usize).min(8)])));
    decode_bases(rec.seq().encoded, rec.seq_len(), &mut read.bases);
    // BAM stores 0xFF for a missing quality string; htsjdk then reports an empty array
    let quals_raw = rec.qual();
    if quals_raw.first() != Some(&0xff) { read.quals.extend_from_slice(quals_raw); }
    read.sample = sample;
    read.read_group = read_group;
    read.base_ins_quals = indel_quals(bi);
    read.base_del_quals = indel_quals(bd);
    Ok(RecordExtra { has_read_group: rg.is_some(), non_chimeric_original_alignment: non_chimeric })
}

/// The fields `SAMRecordCoordinateComparator` looks at.
#[derive(Clone, Copy, Debug)]
pub struct SortKey<'a> { pub tid: i32, pub start: i64, pub flags: u16, pub name: &'a [u8], pub mapq: u8, pub mate_tid: i32, pub mate_start: i64, pub tlen: i32 }

impl<'a> SortKey<'a> {
    pub fn of(r: &'a Read) -> SortKey<'a> {
        SortKey { tid: r.tid, start: r.start, flags: r.flags, name: r.name.as_bytes(), mapq: r.mapq, mate_tid: r.mate_tid, mate_start: r.mate_start, tlen: r.tlen }
    }
}

/// htsjdk `SAMRecordCoordinateComparator.compare`
pub fn coordinate_compare(a: &Read, b: &Read) -> Ordering { coordinate_compare_keys(&SortKey::of(a), &SortKey::of(b)) }

/// htsjdk `SAMRecordCoordinateComparator.compare` on the sort keys of two records
pub fn coordinate_compare_keys(a: &SortKey, b: &SortKey) -> Ordering {
    // fileOrderCompare
    let (r1, r2) = (a.tid, b.tid);
    if r1 == -1 { if r2 != -1 { return Ordering::Greater; } }
    else if r2 == -1 { return Ordering::Less; }
    else {
        if r1 != r2 { return r1.cmp(&r2); }
        if a.start != b.start { return a.start.cmp(&b.start); }
    }
    let (a_reverse, b_reverse) = (a.flags & flag::REVERSE != 0, b.flags & flag::REVERSE != 0);
    if a_reverse == b_reverse {
        a.name.cmp(b.name)
            .then(a.flags.cmp(&b.flags))
            .then(a.mapq.cmp(&b.mapq))
            .then(a.mate_tid.cmp(&b.mate_tid))
            .then(a.mate_start.cmp(&b.mate_start))
            .then(a.tlen.cmp(&b.tlen))
    } else if a_reverse { Ordering::Greater } else { Ordering::Less }
}

/// Index files htslib / htsjdk look for next to an alignment file: `x.bam.bai`, `x.bai`, `.csi`, and for CRAM
/// `x.cram.crai`, `x.crai`.
fn index_candidates(path: &Path) -> Vec<std::path::PathBuf> {
    let mut v = Vec::new();
    for ext in ["bai", "csi", "crai"] {
        let mut s = path.as_os_str().to_os_string();
        s.push(".");
        s.push(ext);
        v.push(std::path::PathBuf::from(s));
        v.push(path.with_extension(ext));
    }
    v
}

/// Open a coordinate-sorted, indexed BAM or CRAM for interval queries. `reference` (the `-R` FASTA, plain or
/// bgzip-compressed) is what a CRAM is decoded against. The index may be `x.bam.bai` / `x.bai` / `.csi`
/// (BAM) or `x.cram.crai` / `x.crai` (CRAM), as accepted by GATK. All failures are reported as readable errors.
pub fn open_indexed(path: &Path, reference: Option<&Path>) -> Result<bam::IndexedReader> {
    let is_remote = path.to_str().is_some_and(|s| s.contains("://"));
    if !is_remote {
        if !path.is_file() { return Err(Error::msg(format!("input file {} does not exist or is not a file", path.display()))); }
        if !index_candidates(path).iter().any(|p| p.is_file()) {
            let sort_order = bam::Reader::from_path(path).ok().and_then(|r| {
                let text = String::from_utf8_lossy(r.header().as_bytes()).into_owned();
                text.lines().find(|l| l.starts_with("@HD")).and_then(|l| l.split('\t').find_map(|f| f.strip_prefix("SO:").map(|s| s.to_string())))
            });
            let so = match sort_order.as_deref() {
                Some("coordinate") => String::new(),
                Some(o) => format!(" Its header declares sort order '{}'.", o),
                None => " Its header declares no sort order.".to_string(),
            };
            return Err(Error::msg(format!("no index found for {} (looked for {} and {}).{} Inputs must be coordinate-sorted and indexed (samtools sort, samtools index)",
                                          path.display(), index_candidates(path)[0].display(), index_candidates(path)[1].display(), so)));
        }
    }
    let mut reader = bam::IndexedReader::from_path(path).map_err(|e| Error::msg(format!("cannot open {} with its index: {}", path.display(), e)))?;
    if let Some(r) = reference {
        // only CRAM decoding uses it; harmless for BAM
        reader.set_reference(r).map_err(|e| Error::msg(format!("cannot use reference {} for {}: {}", r.display(), path.display(), e)))?;
    }
    Ok(reader)
}

/// The inputs must be coordinate-sorted: within one index query the alignment starts never decrease.
#[inline]
pub(crate) fn check_sorted(path: &Path, rec: &bam::Record, last_pos: &mut i64) -> Result<()> {
    let pos = rec.pos();
    if pos < *last_pos {
        return Err(Error::msg(format!("{} is not coordinate-sorted: read {} at position {} follows a read at position {}. Sort and index the file (samtools sort, samtools index)",
                                      path.display(), String::from_utf8_lossy(rec.qname()), pos + 1, *last_pos + 1)));
    }
    *last_pos = pos;
    Ok(())
}

struct FileCursor {
    path: std::path::PathBuf,
    /// alignment start of the previous record of the current fetch
    last_pos: i64,
    reader: bam::IndexedReader,
    record: bam::Record,
    /// intervals still to fetch (index into the shared list)
    next_interval: usize,
    /// end of the previously fetched interval on this contig (reads starting at or before it were already returned)
    prev_end: i64,
    fetching: bool,
    head: Option<(Read, RecordExtra)>,
}

/// Merged, coordinate-ordered reader over several indexed BAMs.
pub struct MergedBamReader {
    files: Vec<FileCursor>,
    intervals: Vec<Loc>,
    pq: JavaPriorityQueue,
}

impl MergedBamReader {
    pub fn open<P: AsRef<Path>>(paths: &[P]) -> Result<(MergedBamReader, MergedHeader)> { Self::open_with_reference(paths, None) }

    /// Open BAM and/or CRAM files; `reference` is needed to decode CRAM.
    pub fn open_with_reference<P: AsRef<Path>>(paths: &[P], reference: Option<&Path>) -> Result<(MergedBamReader, MergedHeader)> {
        let mut files = Vec::new();
        let mut headers = Vec::new();
        for p in paths {
            let reader = open_indexed(p.as_ref(), reference)?;
            let hv = reader.header();
            let names: Vec<String> = hv.target_names().iter().map(|n| String::from_utf8_lossy(n).into_owned()).collect();
            let lengths: Vec<i64> = (0..names.len()).map(|i| hv.target_len(i as u32).unwrap_or(0) as i64).collect();
            headers.push((String::from_utf8_lossy(hv.as_bytes()).into_owned(), SeqDict { names, lengths }));
            files.push(FileCursor { path: p.as_ref().to_path_buf(), last_pos: -1, reader, record: bam::Record::new(), next_interval: 0, prev_end: 0, fetching: false, head: None });
        }
        let header = MergedHeader::from_headers(&headers)?;
        Ok((MergedBamReader { files, intervals: Vec::new(), pq: JavaPriorityQueue::new() }, header))
    }

    /// `ReadsDataSource.setTraversalBounds(intervals)` + `iterator()`: restart iteration over all reads overlapping
    /// the given sorted, non-overlapping intervals (all on one contig in practice).
    pub fn set_traversal_bounds(&mut self, intervals: &[Loc], header: &MergedHeader) -> Result<()> {
        self.intervals = intervals.to_vec();
        self.pq = JavaPriorityQueue::new();
        for f in self.files.iter_mut() { f.next_interval = 0; f.prev_end = 0; f.fetching = false; f.head = None; }
        for i in 0..self.files.len() {
            self.advance(i, header)?;
            // MergingSamRecordIterator: addIfNotEmpty in reader order
            if self.files[i].head.is_some() { self.offer(i); }
        }
        Ok(())
    }

    fn offer(&mut self, i: usize) {
        let files = &self.files;
        self.pq.offer(i, &mut |a, b| coordinate_compare(&files[a].head.as_ref().unwrap().0, &files[b].head.as_ref().unwrap().0));
    }

    /// load the next record of file `i` into its head slot
    fn advance(&mut self, i: usize, header: &MergedHeader) -> Result<()> {
        let intervals = &self.intervals;
        let f = &mut self.files[i];
        f.head = None;
        loop {
            if !f.fetching {
                if f.next_interval >= intervals.len() { return Ok(()); }
                let iv = intervals[f.next_interval];
                f.reader.fetch((iv.tid, iv.start - 1, iv.end)).map_err(|e| Error::msg(format!("query of {} failed: {}", f.path.display(), e)))?;
                f.fetching = true;
                f.last_pos = -1;
            }
            match f.reader.read(&mut f.record) {
                None => {
                    let iv = intervals[f.next_interval];
                    f.prev_end = if f.next_interval + 1 < intervals.len() && intervals[f.next_interval + 1].tid == iv.tid { iv.end } else { 0 };
                    f.next_interval += 1;
                    f.fetching = false;
                }
                Some(Err(e)) => return Err(Error::msg(format!("reading {} failed: {}", f.path.display(), e))),
                Some(Ok(())) => {
                    check_sorted(&f.path, &f.record, &mut f.last_pos)?;
                    // a read overlapping two query intervals is returned once by htsjdk's multi-interval query
                    if f.record.pos() + 1 <= f.prev_end { continue; }
                    f.head = Some(record_to_read(&f.record, i, header)?);
                    return Ok(());
                }
            }
        }
    }

    /// Next read of the merged stream.
    pub fn next_read(&mut self, header: &MergedHeader) -> Result<Option<(Read, RecordExtra)>> {
        let files = &self.files;
        let Some(i) = self.pq.poll(&mut |a, b| coordinate_compare(&files[a].head.as_ref().unwrap().0, &files[b].head.as_ref().unwrap().0)) else { return Ok(None) };
        let out = self.files[i].head.take();
        self.advance(i, header)?;
        if self.files[i].head.is_some() { self.offer(i); }
        Ok(out)
    }
}
