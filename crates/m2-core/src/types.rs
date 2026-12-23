//! Frozen base types shared by every crate. Coordinates follow GATK/htsjdk conventions:
//! reference positions are 1-based and intervals are closed [start, end].

use std::fmt;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum CigarOp { M, I, D, N, S, H, P, Eq, X }

impl CigarOp {
    #[inline] pub fn consumes_read(self) -> bool { matches!(self, CigarOp::M | CigarOp::I | CigarOp::S | CigarOp::Eq | CigarOp::X) }
    #[inline] pub fn consumes_ref(self) -> bool { matches!(self, CigarOp::M | CigarOp::D | CigarOp::N | CigarOp::Eq | CigarOp::X) }
    /// htsjdk CigarOperator.isAlignment(): M, =, X
    #[inline] pub fn is_alignment(self) -> bool { matches!(self, CigarOp::M | CigarOp::Eq | CigarOp::X) }
    #[inline] pub fn is_clipping(self) -> bool { matches!(self, CigarOp::S | CigarOp::H) }
    #[inline] pub fn is_indel(self) -> bool { matches!(self, CigarOp::I | CigarOp::D) }
    pub fn to_char(self) -> char {
        match self { CigarOp::M=>'M', CigarOp::I=>'I', CigarOp::D=>'D', CigarOp::N=>'N', CigarOp::S=>'S', CigarOp::H=>'H', CigarOp::P=>'P', CigarOp::Eq=>'=', CigarOp::X=>'X' }
    }
    pub fn from_char(c: char) -> Option<CigarOp> {
        Some(match c { 'M'=>CigarOp::M, 'I'=>CigarOp::I, 'D'=>CigarOp::D, 'N'=>CigarOp::N, 'S'=>CigarOp::S, 'H'=>CigarOp::H, 'P'=>CigarOp::P, '='=>CigarOp::Eq, 'X'=>CigarOp::X, _=>return None })
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct CigarElement { pub len: u32, pub op: CigarOp }
impl CigarElement { #[inline] pub fn new(len: u32, op: CigarOp) -> Self { CigarElement { len, op } } }

/// A CIGAR is simply a vector of elements. Helper functions live in `crate::cigar`.
pub type Cigar = Vec<CigarElement>;

pub fn cigar_to_string(c: &[CigarElement]) -> String {
    if c.is_empty() { return "*".to_string(); }
    let mut s = String::new();
    for e in c { s.push_str(&e.len.to_string()); s.push(e.op.to_char()); }
    s
}
pub fn cigar_from_str(s: &str) -> Cigar {
    let mut out = Vec::new(); let mut n: u32 = 0;
    if s == "*" { return out; }
    for ch in s.chars() {
        if let Some(d) = ch.to_digit(10) { n = n * 10 + d; } else { out.push(CigarElement::new(n, CigarOp::from_char(ch).expect("bad cigar op"))); n = 0; }
    }
    out
}
/// Number of reference bases consumed (htsjdk Cigar.getReferenceLength()).
pub fn cigar_ref_len(c: &[CigarElement]) -> i64 { c.iter().filter(|e| e.op.consumes_ref()).map(|e| e.len as i64).sum() }
/// Number of read bases consumed (htsjdk Cigar.getReadLength()).
pub fn cigar_read_len(c: &[CigarElement]) -> usize { c.iter().filter(|e| e.op.consumes_read()).map(|e| e.len as usize).sum() }

/// Closed 1-based interval on a contig identified by its index in the sequence dictionary
/// (equivalent of GATK SimpleInterval).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Loc { pub tid: i32, pub start: i64, pub end: i64 }
impl Loc {
    pub fn new(tid: i32, start: i64, end: i64) -> Self { Loc { tid, start, end } }
    #[inline] pub fn size(&self) -> i64 { self.end - self.start + 1 }
    #[inline] pub fn overlaps(&self, o: &Loc) -> bool { self.tid == o.tid && self.start <= o.end && o.start <= self.end }
    #[inline] pub fn contains(&self, o: &Loc) -> bool { self.tid == o.tid && self.start <= o.start && self.end >= o.end }
    #[inline] pub fn contains_pos(&self, pos: i64) -> bool { self.start <= pos && pos <= self.end }
    /// SimpleInterval.expandWithinContig
    pub fn expand_within_contig(&self, padding: i64, contig_len: i64) -> Loc { Loc { tid: self.tid, start: (self.start - padding).max(1), end: (self.end + padding).min(contig_len) } }
    pub fn span_with(&self, o: &Loc) -> Loc { Loc { tid: self.tid, start: self.start.min(o.start), end: self.end.max(o.end) } }
    pub fn intersect(&self, o: &Loc) -> Loc { Loc { tid: self.tid, start: self.start.max(o.start), end: self.end.min(o.end) } }
}
impl fmt::Display for Loc { fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result { write!(f, "tid{}:{}-{}", self.tid, self.start, self.end) } }

/// Sequence dictionary (from the BAM header / .fai).
#[derive(Clone, Debug, Default)]
pub struct SeqDict { pub names: Vec<String>, pub lengths: Vec<i64> }
impl SeqDict {
    pub fn tid(&self, name: &str) -> Option<i32> { self.names.iter().position(|n| n == name).map(|i| i as i32) }
    pub fn name(&self, tid: i32) -> &str { &self.names[tid as usize] }
    pub fn len(&self, tid: i32) -> i64 { self.lengths[tid as usize] }
}

pub mod flag {
    pub const PAIRED: u16 = 0x1; pub const PROPER_PAIR: u16 = 0x2; pub const UNMAPPED: u16 = 0x4; pub const MATE_UNMAPPED: u16 = 0x8;
    pub const REVERSE: u16 = 0x10; pub const MATE_REVERSE: u16 = 0x20; pub const FIRST: u16 = 0x40; pub const SECOND: u16 = 0x80;
    pub const SECONDARY: u16 = 0x100; pub const QCFAIL: u16 = 0x200; pub const DUP: u16 = 0x400; pub const SUPPLEMENTARY: u16 = 0x800;
}

/// In-memory read; the equivalent of a GATKRead backed by a SAMRecord.
/// `start` is the 1-based alignment start (GATKRead.getStart()); `end()` is the inclusive alignment end.
/// `bases`/`quals` are stored in reference-forward orientation exactly as in the BAM.
#[derive(Clone, Debug)]
pub struct Read {
    pub name: String,
    pub flags: u16,
    pub tid: i32,
    pub start: i64,
    pub mapq: u8,
    pub cigar: Cigar,
    pub bases: Vec<u8>,
    pub quals: Vec<u8>,
    pub mate_tid: i32,
    /// 1-based mate alignment start (0 if unavailable)
    pub mate_start: i64,
    /// signed template length (SAM TLEN, GATKRead.getFragmentLength())
    pub tlen: i32,
    /// index into the caller's sample list
    pub sample: u16,
    /// index into the caller's read-group list (order of @RG lines in the merged header)
    pub read_group: u16,
    /// BI / BD tag qualities if present (raw phred, not ASCII); usually None
    pub base_ins_quals: Option<Vec<u8>>,
    pub base_del_quals: Option<Vec<u8>>,
    /// unique, monotonically increasing id in traversal order (useful for stable ordering / identity maps)
    pub id: u64,
    /// soft start/end transient cache etc. may be added by helper modules via extension structs, not here.
    /// "OA"-style flag used by NonChimericOriginalAlignmentReadFilter is evaluated at load time; nothing stored.
    pub _reserved: (),
}

impl Read {
    #[inline] pub fn len(&self) -> usize { self.bases.len() }
    #[inline] pub fn is_empty(&self) -> bool { self.bases.is_empty() }
    /// Inclusive alignment end. Like GATK SAMRecordToGATKReadAdapter.getEnd(): start + refLength - 1
    /// (for a read with zero reference length this equals start - 1).
    #[inline] pub fn end(&self) -> i64 { self.start + cigar_ref_len(&self.cigar) - 1 }
    #[inline] pub fn loc(&self) -> Loc { Loc { tid: self.tid, start: self.start, end: self.end() } }
    #[inline] pub fn is_paired(&self) -> bool { self.flags & flag::PAIRED != 0 }
    #[inline] pub fn is_proper_pair(&self) -> bool { self.is_paired() && self.flags & flag::PROPER_PAIR != 0 }
    #[inline] pub fn is_unmapped(&self) -> bool { self.flags & flag::UNMAPPED != 0 }
    #[inline] pub fn mate_is_unmapped(&self) -> bool { self.flags & flag::MATE_UNMAPPED != 0 }
    #[inline] pub fn is_reverse(&self) -> bool { self.flags & flag::REVERSE != 0 }
    #[inline] pub fn mate_is_reverse(&self) -> bool { self.flags & flag::MATE_REVERSE != 0 }
    #[inline] pub fn is_first_of_pair(&self) -> bool { self.is_paired() && self.flags & flag::FIRST != 0 }
    #[inline] pub fn is_second_of_pair(&self) -> bool { self.is_paired() && self.flags & flag::SECOND != 0 }
    #[inline] pub fn is_secondary(&self) -> bool { self.flags & flag::SECONDARY != 0 }
    #[inline] pub fn is_supplementary(&self) -> bool { self.flags & flag::SUPPLEMENTARY != 0 }
    #[inline] pub fn is_duplicate(&self) -> bool { self.flags & flag::DUP != 0 }
    #[inline] pub fn fails_vendor_qc(&self) -> bool { self.flags & flag::QCFAIL != 0 }
    /// htsjdk SAMRecord.getUnclippedStart(): alignment start minus leading S and H lengths
    pub fn unclipped_start(&self) -> i64 {
        let mut s = self.start;
        for e in &self.cigar { if e.op.is_clipping() { s -= e.len as i64 } else { break } }
        s
    }
    /// htsjdk SAMRecord.getUnclippedEnd(): alignment end plus trailing S and H lengths
    pub fn unclipped_end(&self) -> i64 {
        let mut s = self.end();
        for e in self.cigar.iter().rev() { if e.op.is_clipping() { s += e.len as i64 } else { break } }
        s
    }
}
