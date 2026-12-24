//! N coordinate-sorted indexed BAMs -> one coordinate-ordered stream of `Read`s restricted to intervals.
//!
//! Equivalent of GATK `ReadsPathDataSource` (multi-interval overlap query on every reader, merged with
//! htsjdk `MergingSamRecordIterator`). The merge is a `java.util.PriorityQueue` of per-file iterators ordered
//! by their head record with `SAMRecordCoordinateComparator` (contig, start, strand, name, flags, mapq, mate
//! contig, mate start, insert size); we port the heap itself so ties between files resolve as in Java.

use crate::header::{MergedHeader, TidMap};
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
    let mut xm_other: Option<String> = None;
    let flow = flow_tags::enabled();
    let (mut tp, mut t0): (Option<Vec<u8>>, Option<&str>) = (None, None);
    // the vestigial flow matrix formats: `ti` (per base) and `kr` with `kh`, `kf`, `kd` (sparse)
    let (mut has_tp, mut ti, mut kr): (bool, Option<Vec<u8>>, Option<read_tags::KrTags>) = (false, None, None);
    let extra = read_tags::wanted();
    let mut extra_tags = read_tags::Tags::default();
    for item in rec.aux_iter() {
        let Ok((tag, value)) = item else { break };
        if flow {
            // [engine-b] the flow matrix tags (see `flow_tags`)
            if tag == b"tp" { has_tp = true; }
            if tag == b"ti" { match &value { Aux::ArrayI8(a) => ti = Some(a.iter().map(|v| v as u8).collect()), Aux::ArrayU8(a) => ti = Some(a.iter().collect()), _ => {} } continue; }
            if tag == b"kr" || tag == b"kh" || tag == b"kf" || tag == b"kd" {
                use read_tags::IntArrayTag;
                let v = match &value {
                    Aux::ArrayI8(a) => IntArrayTag::Values { values: a.iter().map(|v| v as i32).collect(), bytes: true },
                    Aux::ArrayU8(a) => IntArrayTag::Values { values: a.iter().map(|v| v as i8 as i32).collect(), bytes: true },
                    Aux::ArrayI16(a) => IntArrayTag::Values { values: a.iter().map(|v| v as i32).collect(), bytes: false },
                    Aux::ArrayU16(a) => IntArrayTag::Values { values: a.iter().map(|v| v as i16 as i32).collect(), bytes: false },
                    Aux::ArrayI32(a) => IntArrayTag::Values { values: a.iter().collect(), bytes: false },
                    Aux::ArrayU32(a) => IntArrayTag::Values { values: a.iter().map(|v| v as i32).collect(), bytes: false },
                    _ => IntArrayTag::WrongType,
                };
                let k = kr.get_or_insert_with(Default::default);
                match tag { b"kr" => k.kr = v, b"kh" => k.kh = v, b"kf" => k.kf = v, _ => k.kd = v }
                continue;
            }
            if tag == b"tp" { match &value { Aux::ArrayI8(a) => tp = Some(a.iter().map(|v| v as u8).collect()), Aux::ArrayU8(a) => tp = Some(a.iter().collect()), _ => {} } continue; }
            if tag == b"t0" { if let Aux::String(s) = value { t0 = Some(s); } continue; }
        }
        if extra != 0 {
            // [engine-b] the tags of `m2_core::read_tags`
            if extra & read_tags::ULTIMA != 0 && (tag == b"si" || tag == b"rq") || extra & read_tags::PILEUP != 0 && tag == b"NM" {
                // getAttributeAsInteger / getAttributeAsFloat: the value itself, or its text parsed
                let text = match &value {
                    Aux::I8(v) => v.to_string(), Aux::U8(v) => v.to_string(), Aux::I16(v) => v.to_string(), Aux::U16(v) => v.to_string(), Aux::I32(v) => v.to_string(), Aux::U32(v) => v.to_string(),
                    Aux::Float(v) => read_filters::aux::java_float_to_string(*v), Aux::Char(c) => (*c as char).to_string(), Aux::String(s) => s.to_string(),
                    _ => String::new(),
                };
                let int = || text.parse::<i32>().unwrap_or_else(|_| panic!("Attribute {} not of (or convertible to) type integer", String::from_utf8_lossy(tag)));
                match tag {
                    b"si" => extra_tags.si = Some(int()),
                    b"NM" => extra_tags.nm = Some(int()),
                    _ => extra_tags.rq = Some(match &value { Aux::Float(v) => *v, _ => text.parse::<f32>().unwrap_or_else(|_| panic!("Attribute rq not of (or convertible to) type integer")) }),
                }
                continue;
            }
            if tag == b"SA" { extra_tags.has_sa = true; continue; }
        }
        if let Aux::String(s) = value {
            match tag { b"RG" => rg = Some(s), b"BI" => bi = Some(s), b"BD" => bd = Some(s), b"OA" => oa = Some(s), b"XM" => xm = Some(s), _ => {} }
        }
        else if tag == b"XM" {
            // `getAttributeAsString("XM")` of a non-string tag (e.g. the integer XM of some aligners) is its toString()
            xm_other = match value {
                Aux::I8(v) => Some(v.to_string()), Aux::U8(v) => Some(v.to_string()), Aux::I16(v) => Some(v.to_string()), Aux::U16(v) => Some(v.to_string()),
                Aux::I32(v) => Some(v.to_string()), Aux::U32(v) => Some(v.to_string()), Aux::Char(c) => Some((c as char).to_string()),
                _ => None,
            };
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
    if let Some(oa) = oa {
        if original_alignment::tracking() && read.tid >= 0 {
            // AddOriginalAlignmentTags.getOAContig(read) != current contig
            let oa_contig = oa.split(',').next().unwrap_or("");
            original_alignment::record(&read.name, read.flags, oa_contig != header.seq_dict.name(read.tid));
        }
    }
    if crate::read_filters::aux::wanted() { crate::read_filters::aux::capture(rec, read); }
    // FlowBasedRead: `tp` wins, then `kr`, then `ti`
    let kr = kr.filter(|k| !has_tp && k.kr != read_tags::IntArrayTag::Absent);
    if kr.is_some() { extra_tags.kr = kr.map(std::sync::Arc::new); }
    if extra & (read_tags::ULTIMA | read_tags::PILEUP) != 0 || extra_tags.kr.is_some() { read_tags::record(&read.name, read.flags, read.tid, read.start, extra_tags); }
    let indel_quals = |v: Option<&str>| v.map(|s| s.bytes().map(|b| b.saturating_sub(33)).collect::<Vec<u8>>());
    // NonChimericOriginalAlignmentReadFilter
    let non_chimeric = match (oa, xm) {
        (Some(oa), Some(xm)) => oa.split(',').next().unwrap_or("") == xm,
        (Some(oa), None) => match &xm_other { Some(xm) => oa.split(',').next().unwrap_or("") == xm, None => true },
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
    if flow {
        // the per-base flow tags travel in the indel quality slots, which are clipped with the bases; a tag of
        // another length is not clipped by GATK either and cannot be used
        let n = read.bases.len();
        read.base_ins_quals = tp.filter(|t| t.len() == n);
        read.base_del_quals = read.base_ins_quals.as_ref().map(|_| match t0 { Some(s) if s.len() == n => s.bytes().map(|b| b.wrapping_sub(33)).collect(), _ => vec![flow_tags::NO_T0; n] });
        if !has_tp {
            if let Some(ti) = ti.filter(|t| t.len() == n && n > 0) {
                // a `ti` read: the tag travels where `tp` would, marked in the `t0` slot
                read.base_ins_quals = Some(ti);
                read.base_del_quals = Some(vec![flow_tags::TI_FORMAT; n]);
            }
        }
    }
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
    let is_remote = m2_core::remote::is_remote_path(path);
    if is_remote {
        // gs://, s3://, http(s)://: htslib reads the file with range requests; a copy of the index goes to the
        // temporary directory (htslib itself would save it into the working directory)
        let url = path.to_str().unwrap();
        let is_cram = m2_core::remote::base_name(url).to_ascii_lowercase().ends_with(".cram");
        let candidates = m2_core::remote::index_candidates(url, if is_cram { &["crai"] } else { &["bai", "csi"] });
        let index = m2_core::remote::localize_first(&candidates)
            .ok_or_else(|| Error::msg(format!("no index found for {url} (looked for {}), or the file cannot be reached", candidates.join(", "))))?;
        let mut reader = m2_core::remote::indexed_bam_reader(url, &index).map_err(|e| Error::msg(e.to_string()))?;
        if let Some(r) = reference {
            if !m2_core::remote::is_remote_path(r) {
                reader.set_reference(r).map_err(|e| Error::msg(format!("cannot use reference {} for {}: {}", r.display(), url, e)))?;
            } else if is_cram {
                return Err(Error::msg(format!("{url}: a CRAM input needs a local reference (-R {} is remote)", r.display())));
            }
        }
        return Ok(reader);
    }
    {
        if !path.is_file() { return Err(Error::msg(format!("input file {} does not exist or is not a file", path.display()))); }
        // a SAM text file cannot be indexed, whatever .bai lies next to it (htslib aborts when it seeks in one)
        let mut magic = [0u8; 4];
        let n = std::fs::File::open(path).and_then(|mut f| std::io::Read::read(&mut f, &mut magic)).map_err(|e| Error::msg(format!("cannot read {}: {}", path.display(), e)))?;
        if !(n >= 2 && magic[..2] == [0x1f, 0x8b]) && !(n == 4 && &magic == b"CRAM") {
            return Err(Error::msg(format!("{} is not a BAM or CRAM file (a SAM text file cannot be indexed): traversal by intervals needs indexed inputs (samtools view -b, samtools index)", path.display())));
        }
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
    let mut reader = match cram_without_crai(path, is_remote)? {
        Some(crai) => bam::IndexedReader::from_path_and_index(path, crai.as_path()),
        None => bam::IndexedReader::from_path(path),
    }.map_err(|e| Error::msg(format!("cannot open {} with its index: {}", path.display(), e)))?;
    if let Some(r) = reference.filter(|r| !m2_core::remote::is_remote_path(r)) {
        // only CRAM decoding uses it; harmless for BAM
        reader.set_reference(r).map_err(|e| Error::msg(format!("cannot use reference {} for {}: {}", r.display(), path.display(), e)))?;
    }
    Ok(reader)
}

/// htsjdk (GATK) reads a CRAM through a BAI index (`x.cram.bai`, which older GATK / Picard versions wrote); htslib
/// only reads `.crai`. For a local CRAM that has a BAI but no CRAI, a CRAI is built once by scanning the file and
/// kept in the temporary directory under a name derived from the file's path, size and modification time.
fn cram_without_crai(path: &Path, is_remote: bool) -> Result<Option<std::path::PathBuf>> {
    use std::hash::{Hash, Hasher};
    if is_remote { return Ok(None); }
    let mut magic = [0u8; 4];
    let is_cram = std::fs::File::open(path).and_then(|mut f| std::io::Read::read_exact(&mut f, &mut magic)).is_ok() && &magic == b"CRAM";
    if !is_cram || index_candidates(path).iter().any(|p| p.is_file() && p.extension().is_some_and(|e| e == "crai")) { return Ok(None); }
    let meta = std::fs::metadata(path).map_err(|e| Error::msg(format!("cannot read {}: {}", path.display(), e)))?;
    let mut h = std::collections::hash_map::DefaultHasher::new();
    (std::fs::canonicalize(path).unwrap_or_else(|_| path.to_path_buf()), meta.len(), meta.modified().ok()).hash(&mut h);
    let crai = std::env::temp_dir().join(format!("mutect2-rs-{:016x}.crai", h.finish()));
    static BUILD: std::sync::Mutex<()> = std::sync::Mutex::new(());
    let _guard = BUILD.lock().unwrap_or_else(|e| e.into_inner());
    if !crai.is_file() {
        eprintln!("mutect2-rs: warning: {} has a BAI index but no CRAI index; building one in {} (samtools index {} avoids this)", path.display(), crai.display(), path.display());
        let tmp = crai.with_extension(format!("{}.tmp", std::process::id()));
        if let Err(e) = bam::index::build(path, Some(&tmp.as_path()), bam::index::Type::Bai, 1) {
            std::fs::remove_file(&tmp).ok();
            return Err(Error::msg(format!("cannot build a CRAI index for {} ({}): htslib cannot read this CRAM with its BAI index; rewrite the file with a current samtools (samtools view -C) and index it", path.display(), e)));
        }
        std::fs::rename(&tmp, &crai).map_err(|e| Error::msg(format!("cannot write {}: {}", crai.display(), e)))?;
    }
    Ok(Some(crai))
}

/// One index query: all records overlapping `span`, minus those starting at or before `prev_end` (they were
/// returned by the query before; htsjdk's multi-interval query returns every record once) and - if `filter` -
/// minus those that overlap none of the intervals the query stands for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct FetchUnit { pub span: Loc, pub prev_end: i64, pub filter: bool }

/// Intervals closer than this are queried together in a CRAM without a readable `.crai`.
const CRAM_COALESCE_GAP: i64 = 100_000;

/// How to query one input file efficiently. BAM: one query per interval (the index is fine-grained). CRAM: a
/// query decodes whole slices (10,000 reads by default), so nearby intervals are fetched in one go and the
/// records between them are dropped by an overlap test - the resulting record sequence is the same.
#[derive(Clone, Debug, Default)]
pub(crate) struct FileLayout {
    pub is_cram: bool,
    /// CRAM: alignment starts of the slices per contig index (ascending), from the `.crai`
    pub slice_starts: Option<Vec<Vec<i64>>>,
}

impl FileLayout {
    /// `n_contigs`: size of the merged dictionary; `map`: the file's contig index translation, if it has one. The
    /// slice starts are kept by merged contig index.
    pub(crate) fn of(path: &Path, n_contigs: usize, map: Option<&TidMap>) -> FileLayout {
        use std::io::Read as _;
        let mut magic = [0u8; 4];
        let is_cram = std::fs::File::open(path).and_then(|mut f| f.read_exact(&mut magic)).is_ok() && &magic == b"CRAM";
        if !is_cram { return FileLayout::default(); }
        let crai = index_candidates(path).into_iter().find(|p| p.extension().is_some_and(|e| e == "crai") && p.is_file());
        let slice_starts = crai.and_then(|p| std::fs::File::open(p).ok()).and_then(|f| {
            let mut text = String::new();
            flate2::read::MultiGzDecoder::new(f).read_to_string(&mut text).ok()?;
            let mut starts = Self::parse_crai(&text, map.map_or(n_contigs, |m| m.to_merged.len()))?;
            if let Some(m) = map {
                let mut merged = vec![Vec::new(); n_contigs];
                for (f, v) in starts.drain(..).enumerate() { merged[m.to_merged[f] as usize] = v; }
                starts = merged;
            }
            Some(starts)
        });
        FileLayout { is_cram, slice_starts }
    }

    /// `.crai` lines: sequence id, alignment start, span, container offset, slice offset, slice size.
    fn parse_crai(text: &str, n_contigs: usize) -> Option<Vec<Vec<i64>>> {
        let mut starts = vec![Vec::new(); n_contigs];
        for line in text.lines() {
            let mut f = line.split('\t');
            let (seq, start) = (f.next()?.parse::<i64>().ok()?, f.next()?.parse::<i64>().ok()?);
            if seq >= 0 && (seq as usize) < n_contigs { starts[seq as usize].push(start); }
        }
        for v in starts.iter_mut() { v.sort_unstable(); v.dedup(); }
        Some(starts)
    }

    /// number of slices starting in `(a, b]` on contig `tid`
    pub(crate) fn slices_starting_in(&self, tid: i32, a: i64, b: i64) -> Option<usize> {
        let v = self.slice_starts.as_ref()?.get(tid as usize)?;
        Some(v.partition_point(|&s| s <= b) - v.partition_point(|&s| s <= a))
    }

    /// The queries for a list of sorted, non-overlapping intervals.
    pub(crate) fn fetch_units(&self, intervals: &[Loc]) -> Vec<FetchUnit> {
        let mut out: Vec<FetchUnit> = Vec::new();
        for iv in intervals {
            if let Some(last) = out.last_mut() {
                if self.is_cram && last.span.tid == iv.tid {
                    // two intervals that touch the same or adjacent slices cost no more when fetched together
                    let together = match self.slices_starting_in(iv.tid, last.span.end, iv.start) { Some(n) => n <= 1, None => iv.start - last.span.end <= CRAM_COALESCE_GAP };
                    if together { last.span.end = iv.end; last.filter = true; continue; }
                }
            }
            let prev_end = match out.last() { Some(l) if l.span.tid == iv.tid => l.span.end, _ => 0 };
            out.push(FetchUnit { span: *iv, prev_end, filter: false });
        }
        out
    }
}

/// Contig index to query in a file for merged contig `tid`; `None` if the file does not have the contig.
#[inline]
pub fn file_tid(map: Option<&TidMap>, tid: i32) -> Option<i32> {
    match map { None => Some(tid), Some(m) => Some(m.to_file[tid as usize]).filter(|&t| t >= 0) }
}

/// Rewrite the contig indices of a record just read from a file into those of the merged dictionary (what
/// htsjdk's `MergingSamRecordIterator` does by giving the record the merged header).
#[inline]
pub fn remap_record(rec: &mut bam::Record, map: Option<&TidMap>) {
    let Some(m) = map else { return };
    let (t, mt) = (rec.tid(), rec.mtid());
    if t >= 0 { rec.set_tid(m.to_merged[t as usize]); }
    if mt >= 0 { rec.set_mtid(m.to_merged[mt as usize]); }
}

/// Does the record overlap one of `intervals` (sorted, non-overlapping)? Record span as htslib / htsjdk queries
/// see it: an unmapped or cigar-less record occupies one base.
#[inline]
pub(crate) fn overlaps_any(intervals: &[Loc], rec: &bam::Record) -> bool {
    let tid = rec.tid();
    let start = rec.pos() + 1;
    let mut ref_len = 0i64;
    if !rec.is_unmapped() {
        for &c in rec.raw_cigar() { if matches!(c & 0xf, 0 | 2 | 3 | 7 | 8) { ref_len += (c >> 4) as i64; } }
    }
    let end = start + ref_len.max(1) - 1;
    let i = intervals.partition_point(|iv| (iv.tid, iv.end) < (tid, start));
    i < intervals.len() && intervals[i].tid == tid && intervals[i].start <= end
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
    layout: FileLayout,
    /// the index queries for the current traversal bounds
    units: Vec<FetchUnit>,
    /// queries still to make (index into `units`)
    next_interval: usize,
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
            files.push(FileCursor { path: p.as_ref().to_path_buf(), last_pos: -1, reader, record: bam::Record::new(), layout: FileLayout::default(), units: Vec::new(), next_interval: 0, fetching: false, head: None });
        }
        let header = MergedHeader::from_headers(&headers)?;
        for (i, f) in files.iter_mut().enumerate() { f.layout = FileLayout::of(&f.path, header.seq_dict.names.len(), header.tid_map(i)); }
        Ok((MergedBamReader { files, intervals: Vec::new(), pq: JavaPriorityQueue::new() }, header))
    }

    /// `ReadsDataSource.setTraversalBounds(intervals)` + `iterator()`: restart iteration over all reads overlapping
    /// the given sorted, non-overlapping intervals (all on one contig in practice).
    pub fn set_traversal_bounds(&mut self, intervals: &[Loc], header: &MergedHeader) -> Result<()> {
        self.intervals = intervals.to_vec();
        self.pq = JavaPriorityQueue::new();
        for f in self.files.iter_mut() { f.units = f.layout.fetch_units(intervals); f.next_interval = 0; f.fetching = false; f.head = None; }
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
                if f.next_interval >= f.units.len() { return Ok(()); }
                let iv = f.units[f.next_interval].span;
                let Some(tid) = file_tid(header.tid_map(i), iv.tid) else { f.next_interval += 1; continue };
                f.reader.fetch((tid, iv.start - 1, iv.end)).map_err(|e| Error::msg(format!("query of {} failed: {}", f.path.display(), e)))?;
                f.fetching = true;
                f.last_pos = -1;
            }
            match f.reader.read(&mut f.record) {
                None => {
                    f.next_interval += 1;
                    f.fetching = false;
                }
                Some(Err(e)) => return Err(Error::msg(format!("reading {} failed: {}", f.path.display(), e))),
                Some(Ok(())) => {
                    remap_record(&mut f.record, header.tid_map(i));
                    check_sorted(&f.path, &f.record, &mut f.last_pos)?;
                    // a read overlapping two query intervals is returned once by htsjdk's multi-interval query
                    let unit = f.units[f.next_interval];
                    if f.record.pos() + 1 <= unit.prev_end { continue; }
                    if unit.filter && !overlaps_any(intervals, &f.record) { continue; }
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

/// Side table for the `OriginalAlignment` annotation (INFO `OCM`): which reads carry an `OA` tag, and whether its
/// contig differs from the contig the read is aligned to now. [`m2_core::Read`] has no tag storage, so the reads
/// are remembered by name and flags. Nothing is recorded unless [`original_alignment::enable_tracking`] was called.
pub use m2_core::flow_tags;
use m2_core::read_tags;
use crate::read_filters; // [engine-b]

pub mod original_alignment {
    use std::collections::HashMap;
    use std::sync::atomic::{AtomicBool, Ordering};
    use std::sync::{OnceLock, RwLock};

    static TRACKING: AtomicBool = AtomicBool::new(false);
    static TABLE: OnceLock<RwLock<HashMap<(String, u16), bool>>> = OnceLock::new();
    /// flags that identify a record among the records of one read name
    const MASK: u16 = 0x40 | 0x80 | 0x100 | 0x800 | 0x10;

    fn table() -> &'static RwLock<HashMap<(String, u16), bool>> { TABLE.get_or_init(Default::default) }
    /// Start remembering `OA` tags of the reads loaded from now on.
    pub fn enable_tracking() { TRACKING.store(true, Ordering::Relaxed); }
    #[inline] pub fn tracking() -> bool { TRACKING.load(Ordering::Relaxed) }
    pub(crate) fn record(name: &str, flags: u16, contig_mismatch: bool) {
        let key = (name.to_string(), flags & MASK);
        if table().read().unwrap().get(&key) == Some(&contig_mismatch) { return; }
        table().write().unwrap().insert(key, contig_mismatch);
    }
    /// `read.hasAttribute("OA") && !getOAContig(read).equals(currentContig)`
    pub fn has_oa_with_other_contig(name: &str, flags: u16) -> bool {
        if !tracking() { return false; }
        table().read().unwrap().get(&(name.to_string(), flags & MASK)).copied().unwrap_or(false)
    }
}

#[cfg(test)]
mod sam_text_tests {
    /// A SAM text file next to a BAM index used to abort inside htslib (`free(): invalid pointer`).
    #[test]
    fn sam_text_with_a_bam_index_is_a_clean_error() {
        let dir = std::env::temp_dir().join(format!("m2rs_samtext_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let sam = dir.join("x.sam");
        std::fs::write(&sam, "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:1\tLN:1000\n@RG\tID:a\tSM:s\nr1\t0\t1\t10\t60\t4M\t*\t0\t0\tACGT\tIIII\tRG:Z:a\n").unwrap();
        std::fs::write(dir.join("x.bai"), b"BAI\x01\x01\0\0\0\0\0\0\0\0\0\0\0").unwrap();
        let e = super::open_indexed(&sam, None).err().expect("must fail").to_string();
        assert!(e.contains("not a BAM or CRAM file"), "{e}");
        std::fs::remove_dir_all(&dir).ok();
    }
}
