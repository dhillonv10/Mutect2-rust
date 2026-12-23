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

fn decode_cigar(raw: &[u32]) -> Cigar {
    const OPS: [CigarOp; 9] = [CigarOp::M, CigarOp::I, CigarOp::D, CigarOp::N, CigarOp::S, CigarOp::H, CigarOp::P, CigarOp::Eq, CigarOp::X];
    raw.iter().map(|&v| CigarElement::new(v >> 4, OPS[((v & 0xf) as usize).min(8)])).collect()
}

/// Convert an htslib record into an `m2_core::Read` (local converter; candidate for de-duplication with m2-core).
/// `id` is left 0; it is assigned when the read enters the traversal.
pub fn record_to_read(rec: &bam::Record, file_index: usize, header: &MergedHeader) -> Result<(Read, RecordExtra)> {
    let quals_raw = rec.qual();
    // BAM stores 0xFF for a missing quality string; htsjdk then reports an empty array
    let quals = if quals_raw.first() == Some(&0xff) { Vec::new() } else { quals_raw.to_vec() };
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
    let read = Read {
        name: String::from_utf8_lossy(rec.qname()).into_owned(),
        flags: rec.flags(),
        tid: rec.tid(),
        start: rec.pos() + 1,
        mapq: rec.mapq(),
        cigar: decode_cigar(rec.raw_cigar()),
        bases: rec.seq().as_bytes(),
        quals,
        mate_tid: rec.mtid(),
        mate_start: rec.mpos() + 1,
        tlen: rec.insert_size() as i32,
        sample,
        read_group,
        base_ins_quals: indel_quals(bi),
        base_del_quals: indel_quals(bd),
        id: 0,
        _reserved: (),
    };
    Ok((read, RecordExtra { has_read_group: rg.is_some(), non_chimeric_original_alignment: non_chimeric }))
}

/// htsjdk `SAMRecordCoordinateComparator.compare`
pub fn coordinate_compare(a: &Read, b: &Read) -> Ordering {
    // fileOrderCompare
    let (r1, r2) = (a.tid, b.tid);
    if r1 == -1 { if r2 != -1 { return Ordering::Greater; } }
    else if r2 == -1 { return Ordering::Less; }
    else {
        if r1 != r2 { return r1.cmp(&r2); }
        if a.start != b.start { return a.start.cmp(&b.start); }
    }
    if a.is_reverse() == b.is_reverse() {
        a.name.as_bytes().cmp(b.name.as_bytes())
            .then(a.flags.cmp(&b.flags))
            .then(a.mapq.cmp(&b.mapq))
            .then(a.mate_tid.cmp(&b.mate_tid))
            .then(a.mate_start.cmp(&b.mate_start))
            .then(a.tlen.cmp(&b.tlen))
    } else if a.is_reverse() { Ordering::Greater } else { Ordering::Less }
}

struct FileCursor {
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
    pub fn open<P: AsRef<Path>>(paths: &[P]) -> Result<(MergedBamReader, MergedHeader)> {
        let mut files = Vec::new();
        let mut headers = Vec::new();
        for p in paths {
            let reader = bam::IndexedReader::from_path(p.as_ref()).map_err(|e| Error::msg(format!("cannot open indexed BAM {}: {}", p.as_ref().display(), e)))?;
            let hv = reader.header();
            let names: Vec<String> = hv.target_names().iter().map(|n| String::from_utf8_lossy(n).into_owned()).collect();
            let lengths: Vec<i64> = (0..names.len()).map(|i| hv.target_len(i as u32).unwrap_or(0) as i64).collect();
            headers.push((String::from_utf8_lossy(hv.as_bytes()).into_owned(), SeqDict { names, lengths }));
            files.push(FileCursor { reader, record: bam::Record::new(), next_interval: 0, prev_end: 0, fetching: false, head: None });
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
                f.reader.fetch((iv.tid, iv.start - 1, iv.end)).map_err(|e| Error::msg(format!("BAM fetch failed: {}", e)))?;
                f.fetching = true;
            }
            match f.reader.read(&mut f.record) {
                None => {
                    let iv = intervals[f.next_interval];
                    f.prev_end = if f.next_interval + 1 < intervals.len() && intervals[f.next_interval + 1].tid == iv.tid { iv.end } else { 0 };
                    f.next_interval += 1;
                    f.fetching = false;
                }
                Some(Err(e)) => return Err(Error::msg(format!("BAM read failed: {}", e))),
                Some(Ok(())) => {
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
