//! Conversion of `rust_htslib::bam::Record` into `m2_core::Read`, following htsjdk `BAMRecord`/`SAMRecord`
//! conventions, plus read-group -> sample parsing from a BAM header.

use rust_htslib::bam::record::{Aux, Cigar as HtsCigar, Record};
use rust_htslib::bam::HeaderView;

use crate::types::{CigarElement, CigarOp, Read};

/// Convert a BAM record.
///
/// * `start` / `mate_start` are 1-based *assigned* positions, 0 when unset (`pos == -1`), like
///   `SAMRecord.getAlignmentStart()` / `getMateAlignmentStart()`; `tid` / `mate_tid` are -1 when unset.
///   (GATKRead-level semantics for unmapped reads/mates are provided by `read_utils::get_start` etc.)
/// * bases are the htslib/htsjdk decoding of the 4-bit sequence (`=ACMGRSVTWYHKDBN`, upper case).
/// * qualities: raw phred; a BAM "missing quality" array (first byte 0xFF) becomes an empty vector, as
///   htsjdk returns `NULL_QUALS`.
/// * `BI` / `BD` string tags (BQSR indel qualities, phred+33) are decoded into `base_ins_quals` / `base_del_quals`.
pub fn read_from_record(rec: &Record, sample: u16, read_group: u16, id: u64) -> Read {
    let cigar: Vec<CigarElement> = rec.cigar().iter().map(|c| match *c {
        HtsCigar::Match(l) => CigarElement::new(l, CigarOp::M),
        HtsCigar::Ins(l) => CigarElement::new(l, CigarOp::I),
        HtsCigar::Del(l) => CigarElement::new(l, CigarOp::D),
        HtsCigar::RefSkip(l) => CigarElement::new(l, CigarOp::N),
        HtsCigar::SoftClip(l) => CigarElement::new(l, CigarOp::S),
        HtsCigar::HardClip(l) => CigarElement::new(l, CigarOp::H),
        HtsCigar::Pad(l) => CigarElement::new(l, CigarOp::P),
        HtsCigar::Equal(l) => CigarElement::new(l, CigarOp::Eq),
        HtsCigar::Diff(l) => CigarElement::new(l, CigarOp::X),
    }).collect();
    let q = rec.qual();
    let quals = if q.first() == Some(&0xff) { Vec::new() } else { q.to_vec() };
    let fastq_to_phred = |tag: &[u8]| match rec.aux(tag) {
        Ok(Aux::String(s)) => Some(s.bytes().map(|b| b.wrapping_sub(33)).collect::<Vec<u8>>()),
        _ => None,
    };
    Read {
        name: String::from_utf8_lossy(rec.qname()).into_owned(),
        flags: rec.flags(),
        tid: rec.tid(),
        start: rec.pos() + 1,
        mapq: rec.mapq(),
        cigar,
        bases: rec.seq().as_bytes(),
        quals,
        mate_tid: rec.mtid(),
        mate_start: rec.mpos() + 1,
        tlen: rec.insert_size() as i32,
        sample,
        read_group,
        base_ins_quals: fastq_to_phred(b"BI"),
        base_del_quals: fastq_to_phred(b"BD"),
        id,
        _reserved: (),
    }
}

/// One `@RG` header line.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ReadGroupInfo { pub id: String, pub sample: Option<String>, pub platform: Option<String>, pub library: Option<String> }

/// The `@RG` lines of a header in header order, with a lookup from RG id.
#[derive(Clone, Debug, Default)]
pub struct ReadGroups {
    pub groups: Vec<ReadGroupInfo>,
    /// distinct sample names (SM) in order of first appearance in the header
    pub samples: Vec<String>,
}

impl ReadGroups {
    /// Parse the `@RG` lines out of SAM header text.
    pub fn from_header_text(text: &str) -> ReadGroups {
        let mut rg = ReadGroups::default();
        for line in text.lines() {
            if !line.starts_with("@RG") { continue; }
            let mut info = ReadGroupInfo { id: String::new(), sample: None, platform: None, library: None };
            for field in line.split('\t').skip(1) {
                if let Some(v) = field.strip_prefix("ID:") { info.id = v.to_string(); }
                else if let Some(v) = field.strip_prefix("SM:") { info.sample = Some(v.to_string()); }
                else if let Some(v) = field.strip_prefix("PL:") { info.platform = Some(v.to_string()); }
                else if let Some(v) = field.strip_prefix("LB:") { info.library = Some(v.to_string()); }
            }
            if let Some(s) = &info.sample { if !rg.samples.contains(s) { rg.samples.push(s.clone()); } }
            rg.groups.push(info);
        }
        rg
    }

    /// Parse the `@RG` lines of a BAM header.
    pub fn from_header(header: &HeaderView) -> ReadGroups {
        Self::from_header_text(&String::from_utf8_lossy(header.as_bytes()))
    }

    /// Index (header order) of the read group with this id.
    pub fn index_of(&self, id: &str) -> Option<usize> { self.groups.iter().position(|g| g.id == id) }

    /// Sample name (SM) of read group `idx`.
    pub fn sample_of(&self, idx: usize) -> Option<&str> { self.groups.get(idx).and_then(|g| g.sample.as_deref()) }

    /// Read-group index of a record from its `RG` tag (None if the tag is absent or unknown).
    pub fn index_for_record(&self, rec: &Record) -> Option<usize> {
        match rec.aux(b"RG") { Ok(Aux::String(s)) => self.index_of(s), _ => None }
    }

    /// Sample name of a record via its `RG` tag (GATK `ReadUtils.getSampleName`).
    pub fn sample_for_record(&self, rec: &Record) -> Option<&str> {
        self.index_for_record(rec).and_then(|i| self.sample_of(i))
    }
}
