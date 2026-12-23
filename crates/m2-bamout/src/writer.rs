//! The output side: coordinate sorting as `SAMFileWriterImpl` does for an unsorted stream (stable with respect
//! to the order of `addAlignment`), BAM encoding through htslib and the `.bai` index.

use crate::header::BamoutHeader;
use crate::records::{cigar_op_code, AuxValue, OutRecord, RegionBam};
use m2_active::bam_input::{coordinate_compare_keys, SortKey};
use rust_htslib::bam::{self, record::{Aux, AuxArray, Cigar as HCigar, CigarString}};

/// Records are held back until no later region can produce a record that sorts before them: every record of a
/// region starts within this many bases before the start of the region's padded span.
const FLUSH_MARGIN: i64 = 1_000_000;

pub struct BamoutWriter {
    writer: bam::Writer,
    path: String,
    create_index: bool,
    /// `HaplotypeBAMWriter.uniqueNameCounter`
    unique_name_counter: u64,
    pending: Vec<OutRecord>,
    /// number of records written
    pub records: u64,
}

fn key(r: &OutRecord) -> SortKey<'_> {
    SortKey { tid: r.tid, start: r.start, flags: r.flags, name: r.name.as_bytes(), mapq: r.mapq, mate_tid: r.mate_tid, mate_start: r.mate_start, tlen: r.tlen }
}

/// `GenomicIndexUtil.regionToBin` (`SAMRecord.computeIndexingBin`)
fn reg2bin(beg: i64, end: i64) -> u16 {
    let end = end - 1;
    if beg >> 14 == end >> 14 { return (((1 << 15) - 1) / 7 + (beg >> 14)) as u16; }
    if beg >> 17 == end >> 17 { return (((1 << 12) - 1) / 7 + (beg >> 17)) as u16; }
    if beg >> 20 == end >> 20 { return (((1 << 9) - 1) / 7 + (beg >> 20)) as u16; }
    if beg >> 23 == end >> 23 { return (((1 << 6) - 1) / 7 + (beg >> 23)) as u16; }
    if beg >> 26 == end >> 26 { return (((1 << 3) - 1) / 7 + (beg >> 26)) as u16; }
    0
}

impl BamoutWriter {
    /// Creates the BAM at `path` (`create_index`: also `<path without .bam>.bai` when finished, as htsjdk names it).
    pub fn create(path: &str, header: &BamoutHeader, create_index: bool) -> Result<Self, String> {
        let view = bam::HeaderView::from_bytes(header.text.as_bytes());
        let h = bam::Header::from_template(&view);
        let writer = bam::Writer::from_path(path, &h, bam::Format::Bam).map_err(|e| format!("{path}: {e}"))?;
        Ok(BamoutWriter { writer, path: path.to_string(), create_index, unique_name_counter: 1, pending: Vec::new(), records: 0 })
    }

    fn write(&mut self, r: &OutRecord) -> Result<(), String> {
        let mut rec = bam::Record::new();
        let cigar = CigarString(r.cigar.iter().map(|e| match cigar_op_code(e.op) {
            0 => HCigar::Match(e.len), 1 => HCigar::Ins(e.len), 2 => HCigar::Del(e.len), 3 => HCigar::RefSkip(e.len), 4 => HCigar::SoftClip(e.len),
            5 => HCigar::HardClip(e.len), 6 => HCigar::Pad(e.len), 7 => HCigar::Equal(e.len), _ => HCigar::Diff(e.len),
        }).collect());
        let quals_missing;
        let quals: &[u8] = if r.quals.len() == r.bases.len() { &r.quals } else { quals_missing = vec![0xffu8; r.bases.len()]; &quals_missing };
        rec.set(r.name.as_bytes(), Some(&cigar), &r.bases, quals);
        rec.set_tid(r.tid);
        rec.set_pos(r.start - 1);
        rec.set_mapq(r.mapq);
        rec.set_flags(r.flags);
        rec.set_mtid(r.mate_tid);
        rec.set_mpos(r.mate_start - 1);
        rec.set_insert_size(r.tlen as i64);
        let ref_len: i64 = r.cigar.iter().filter(|e| matches!(e.op, m2_core::types::CigarOp::M | m2_core::types::CigarOp::D | m2_core::types::CigarOp::N | m2_core::types::CigarOp::Eq | m2_core::types::CigarOp::X)).map(|e| e.len as i64).sum();
        rec.set_bin(reg2bin(r.start - 1, r.start - 1 + ref_len.max(1)));
        for (tag, value) in &r.aux {
            let res = match value {
                AuxValue::Char(c) => rec.push_aux(tag, Aux::Char(*c)),
                // BinaryTagCodec.getIntegerType: the smallest type that holds the value
                AuxValue::Int(v) => {
                    let v = *v;
                    if v > i32::MAX as i64 { rec.push_aux(tag, Aux::U32(v as u32)) }
                    else if v > u16::MAX as i64 { rec.push_aux(tag, Aux::I32(v as i32)) }
                    else if v > i16::MAX as i64 { rec.push_aux(tag, Aux::U16(v as u16)) }
                    else if v > u8::MAX as i64 { rec.push_aux(tag, Aux::I16(v as i16)) }
                    else if v > i8::MAX as i64 { rec.push_aux(tag, Aux::U8(v as u8)) }
                    else if v >= i8::MIN as i64 { rec.push_aux(tag, Aux::I8(v as i8)) }
                    else if v >= i16::MIN as i64 { rec.push_aux(tag, Aux::I16(v as i16)) }
                    else { rec.push_aux(tag, Aux::I32(v as i32)) }
                }
                AuxValue::Float(v) => rec.push_aux(tag, Aux::Float(*v)),
                AuxValue::Double(v) => rec.push_aux(tag, Aux::Double(*v)),
                AuxValue::Str(s) => rec.push_aux(tag, Aux::String(s)),
                AuxValue::Hex(s) => {
                    // StringUtil.hexStringToBytes, then written as a signed byte array
                    let bytes: Vec<i8> = s.as_bytes().chunks(2).filter_map(|c| std::str::from_utf8(c).ok().and_then(|x| u8::from_str_radix(x, 16).ok())).map(|b| b as i8).collect();
                    rec.push_aux(tag, Aux::ArrayI8(AuxArray::from(&bytes)))
                }
                AuxValue::ArrayI8(a) => rec.push_aux(tag, Aux::ArrayI8(AuxArray::from(a))),
                AuxValue::ArrayU8(a) => rec.push_aux(tag, Aux::ArrayU8(AuxArray::from(a))),
                AuxValue::ArrayI16(a) => rec.push_aux(tag, Aux::ArrayI16(AuxArray::from(a))),
                AuxValue::ArrayU16(a) => rec.push_aux(tag, Aux::ArrayU16(AuxArray::from(a))),
                AuxValue::ArrayI32(a) => rec.push_aux(tag, Aux::ArrayI32(AuxArray::from(a))),
                AuxValue::ArrayU32(a) => rec.push_aux(tag, Aux::ArrayU32(AuxArray::from(a))),
                AuxValue::ArrayF32(a) => rec.push_aux(tag, Aux::ArrayFloat(AuxArray::from(a))),
            };
            res.map_err(|e| format!("bamout: cannot write attribute {} of {}: {e}", String::from_utf8_lossy(tag), r.name))?;
        }
        self.writer.write(&rec).map_err(|e| e.to_string())?;
        self.records += 1;
        Ok(())
    }

    fn flush(&mut self, before: Option<(i32, i64)>) -> Result<(), String> {
        // Arrays.sort / the merge of SortingCollection keep the insertion order of records that compare equal
        self.pending.sort_by(|a, b| coordinate_compare_keys(&key(a), &key(b)));
        let n = match before {
            None => self.pending.len(),
            Some((tid, start)) => self.pending.partition_point(|r| r.tid != -1 && (r.tid < tid || (r.tid == tid && r.start < start))),
        };
        let ready: Vec<OutRecord> = self.pending.drain(..n).collect();
        for r in &ready { self.write(r)?; }
        Ok(())
    }

    /// Adds the records of the next region (regions must arrive in traversal order). `region_start`: contig
    /// index and start of the region's padded span.
    pub fn add_region(&mut self, region: RegionBam, region_start: (i32, i64)) -> Result<(), String> {
        for mut r in region.records {
            if let Some(index) = r.haplotype_index {
                // output.getHaplotypeSampleTag() + "_" + uniqueNameCounter++ + "_" + haplotype_count
                r.name = format!("HC_{}_{}", self.unique_name_counter, index);
                self.unique_name_counter += 1;
            }
            self.pending.push(r);
        }
        if self.pending.len() >= 200_000 { self.flush(Some((region_start.0, region_start.1 - FLUSH_MARGIN)))?; }
        Ok(())
    }

    /// Writes what is left, closes the file and builds the index.
    pub fn finish(mut self) -> Result<u64, String> {
        self.flush(None)?;
        let BamoutWriter { writer, path, create_index, records, .. } = self;
        drop(writer);
        if create_index {
            // htsjdk: "x.bam" -> "x.bai"
            let idx = match path.strip_suffix(".bam") { Some(stem) => format!("{stem}.bai"), None => format!("{path}.bai") };
            bam::index::build(&path, Some(&idx), bam::index::Type::Bai, 1).map_err(|e| format!("{idx}: {e}"))?;
        }
        Ok(records)
    }
}
