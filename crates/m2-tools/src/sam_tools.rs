//! The Picard tools (3.3.0, as bundled with GATK 4.6.1.0) that merge the bamouts of a scattered Mutect2 run in the
//! Broad `mutect2.wdl`: `GatherBamFiles` (block copying), `SortSam` and `BuildBamIndex`, for BAM files.
//!
//! The files are handled at the level htsjdk handles them: BGZF blocks, the BAM header and the bytes of each
//! record (htsjdk writes back the variable part of a record it did not change, and recomputes its bin), and the
//! `.bai` of `BAMIndexer`.

use crate::vcf_index::{bgzf_block, BGZF_BLOCK_INPUT, BGZF_EOF};
use crate::Res;
use m2_active::bam_input::{coordinate_compare_keys, SortKey};
use std::cmp::Ordering;
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

// ------------------------------------------------------------------------------------------------------------
// BGZF blocks and the BAM stream
// ------------------------------------------------------------------------------------------------------------

/// A BGZF file block by block.
pub struct BgzfBlocks<R: Read> {
    reader: R,
    /// file offset of the next block
    pos: u64,
    name: String,
}

pub struct Block {
    pub address: u64,
    /// the block as it is in the file
    pub raw: Vec<u8>,
    pub data: Vec<u8>,
}

impl<R: Read> BgzfBlocks<R> {
    pub fn new(reader: R, name: &str) -> Self {
        BgzfBlocks { reader, pos: 0, name: name.to_string() }
    }

    pub fn next_block(&mut self) -> Res<Option<Block>> {
        let mut head = [0u8; 12];
        let mut got = 0;
        while got < head.len() {
            let n = self.reader.read(&mut head[got..])?;
            if n == 0 {
                break;
            }
            got += n;
        }
        if got == 0 {
            return Ok(None);
        }
        if got < 12 || head[0] != 0x1f || head[1] != 0x8b || head[3] & 4 == 0 {
            return Err(format!("{}: not a BAM file (no BGZF block at offset {})", self.name, self.pos).into());
        }
        let xlen = u16::from_le_bytes([head[10], head[11]]) as usize;
        let mut raw = head.to_vec();
        raw.resize(12 + xlen, 0);
        self.reader.read_exact(&mut raw[12..]).map_err(|_| format!("{}: truncated BGZF block", self.name))?;
        let mut bsize = None;
        let mut x = 12;
        while x + 4 <= 12 + xlen {
            let slen = u16::from_le_bytes([raw[x + 2], raw[x + 3]]) as usize;
            if raw[x] == b'B' && raw[x + 1] == b'C' && slen == 2 && x + 6 <= raw.len() {
                bsize = Some(u16::from_le_bytes([raw[x + 4], raw[x + 5]]) as usize + 1);
            }
            x += 4 + slen;
        }
        let bsize = bsize.ok_or_else(|| format!("{}: gzip member without a BGZF block size", self.name))?;
        if bsize < 12 + xlen + 8 {
            return Err(format!("{}: bad BGZF block size", self.name).into());
        }
        raw.resize(bsize, 0);
        self.reader.read_exact(&mut raw[12 + xlen..]).map_err(|_| format!("{}: truncated BGZF block", self.name))?;
        let isize = u32::from_le_bytes([raw[bsize - 4], raw[bsize - 3], raw[bsize - 2], raw[bsize - 1]]) as usize;
        let mut data = Vec::with_capacity(isize);
        flate2::read::DeflateDecoder::new(&raw[12 + xlen..bsize - 8]).read_to_end(&mut data).map_err(|e| format!("{}: {e}", self.name))?;
        if data.len() != isize {
            return Err(format!("{}: corrupt BGZF block at offset {}", self.name, self.pos).into());
        }
        let address = self.pos;
        self.pos += bsize as u64;
        Ok(Some(Block { address, raw, data }))
    }
}

/// The uncompressed stream of a BAM with the virtual file pointers of htsjdk's `BlockCompressedInputStream`.
pub struct BamStream<R: Read> {
    blocks: BgzfBlocks<R>,
    address: u64,
    compressed_size: u64,
    data: Vec<u8>,
    offset: usize,
}

#[derive(Clone, Debug, Default)]
pub struct BamHeader {
    pub text: String,
    /// the binary sequence list
    pub references: Vec<(String, i64)>,
}

impl BamStream<BufReader<std::fs::File>> {
    pub fn open(path: &Path) -> Res<Self> {
        let f = std::fs::File::open(path).map_err(|_| format!("Cannot read non-existent file: {}", crate::merge_vcfs::absolute(path).display()))?;
        Ok(BamStream { blocks: BgzfBlocks::new(BufReader::with_capacity(1 << 20, f), &path.display().to_string()), address: 0, compressed_size: 0, data: Vec::new(), offset: 0 })
    }
}

impl<R: Read> BamStream<R> {
    /// `BlockCompressedInputStream.getFilePointer()`: at the end of a block, the start of the next one.
    pub fn pointer(&self) -> u64 {
        if self.offset == self.data.len() {
            (self.address + self.compressed_size) << 16
        } else {
            (self.address << 16) | self.offset as u64
        }
    }

    /// Loads the next block with data if the current one is used up; false at the end of the file.
    fn fill(&mut self) -> Res<bool> {
        while self.offset == self.data.len() {
            match self.blocks.next_block()? {
                None => return Ok(false),
                Some(b) => {
                    self.address = b.address;
                    self.compressed_size = b.raw.len() as u64;
                    self.data = b.data;
                    self.offset = 0;
                }
            }
        }
        Ok(true)
    }

    /// Appends `n` bytes to `out`; false if the stream ends before the first of them.
    fn read_into(&mut self, n: usize, out: &mut Vec<u8>) -> Res<bool> {
        let mut left = n;
        while left > 0 {
            if !self.fill()? {
                if left == n {
                    return Ok(false);
                }
                return Err(format!("{}: truncated BAM file", self.blocks.name).into());
            }
            let take = left.min(self.data.len() - self.offset);
            out.extend_from_slice(&self.data[self.offset..self.offset + take]);
            self.offset += take;
            left -= take;
        }
        Ok(true)
    }

    fn read_i32(&mut self) -> Res<i32> {
        let mut b = Vec::with_capacity(4);
        if !self.read_into(4, &mut b)? {
            return Err(format!("{}: truncated BAM file", self.blocks.name).into());
        }
        Ok(i32::from_le_bytes([b[0], b[1], b[2], b[3]]))
    }

    pub fn read_header(&mut self) -> Res<BamHeader> {
        let mut magic = Vec::new();
        if !self.read_into(4, &mut magic)? || magic != b"BAM\x01" {
            return Err(format!("{}: Invalid BAM file header", self.blocks.name).into());
        }
        let l_text = self.read_i32()? as usize;
        let mut text = Vec::with_capacity(l_text);
        if l_text > 0 && !self.read_into(l_text, &mut text)? {
            return Err(format!("{}: truncated BAM file", self.blocks.name).into());
        }
        let n_ref = self.read_i32()?;
        let mut references = Vec::with_capacity(n_ref as usize);
        for _ in 0..n_ref {
            let l_name = self.read_i32()? as usize;
            let mut name = Vec::with_capacity(l_name);
            self.read_into(l_name, &mut name)?;
            name.pop();
            references.push((String::from_utf8_lossy(&name).to_string(), self.read_i32()? as i64));
        }
        Ok(BamHeader { text: String::from_utf8_lossy(&text).to_string(), references })
    }

    /// Appends the next record (without its length field) to `out`; false at the end of the file.
    pub fn next_record(&mut self, out: &mut Vec<u8>) -> Res<bool> {
        let mut len = Vec::with_capacity(4);
        if !self.read_into(4, &mut len)? {
            return Ok(false);
        }
        let n = u32::from_le_bytes([len[0], len[1], len[2], len[3]]) as usize;
        if n < 32 {
            return Err(format!("{}: invalid BAM record length {n}", self.blocks.name).into());
        }
        if !self.read_into(n, out)? {
            return Err(format!("{}: truncated BAM file", self.blocks.name).into());
        }
        Ok(true)
    }
}

// ------------------------------------------------------------------------------------------------------------
// records
// ------------------------------------------------------------------------------------------------------------

/// The fixed fields of a BAM record (`r`: the record without its length field).
#[derive(Clone, Copy, Debug)]
pub struct Core {
    pub ref_id: i32,
    pub pos: i32,
    pub l_read_name: usize,
    pub mapq: u8,
    pub n_cigar: usize,
    pub flag: u16,
    pub l_seq: usize,
    pub next_ref_id: i32,
    pub next_pos: i32,
    pub tlen: i32,
}

pub fn core(r: &[u8]) -> Core {
    let i = |o: usize| i32::from_le_bytes([r[o], r[o + 1], r[o + 2], r[o + 3]]);
    Core {
        ref_id: i(0),
        pos: i(4),
        l_read_name: r[8] as usize,
        mapq: r[9],
        n_cigar: u16::from_le_bytes([r[12], r[13]]) as usize,
        flag: u16::from_le_bytes([r[14], r[15]]),
        l_seq: i(16) as usize,
        next_ref_id: i(20),
        next_pos: i(24),
        tlen: i(28),
    }
}

fn read_name<'a>(r: &'a [u8], c: &Core) -> &'a [u8] {
    &r[32..32 + c.l_read_name.saturating_sub(1)]
}

/// `Cigar.getReferenceLength()`
fn reference_length(r: &[u8], c: &Core) -> i64 {
    let start = 32 + c.l_read_name;
    let mut n = 0i64;
    for k in 0..c.n_cigar {
        let o = start + 4 * k;
        if o + 4 > r.len() {
            break;
        }
        let v = u32::from_le_bytes([r[o], r[o + 1], r[o + 2], r[o + 3]]);
        // M, D, N, =, X
        if matches!(v & 0xf, 0 | 2 | 3 | 7 | 8) {
            n += (v >> 4) as i64;
        }
    }
    n
}

/// `GenomicIndexUtil.regionToBin` (0-based, half open)
fn region_to_bin(beg: i64, end: i64) -> i32 {
    let end = end - 1;
    if beg >> 14 == end >> 14 {
        return (((1 << 15) - 1) / 7 + (beg >> 14)) as i32;
    }
    if beg >> 17 == end >> 17 {
        return (((1 << 12) - 1) / 7 + (beg >> 17)) as i32;
    }
    if beg >> 20 == end >> 20 {
        return (((1 << 9) - 1) / 7 + (beg >> 20)) as i32;
    }
    if beg >> 23 == end >> 23 {
        return (((1 << 6) - 1) / 7 + (beg >> 23)) as i32;
    }
    if beg >> 26 == end >> 26 {
        return (((1 << 3) - 1) / 7 + (beg >> 26)) as i32;
    }
    0
}

/// `SAMRecord.getAlignmentEnd()`: 0 for a read with the unmapped flag.
fn alignment_end(r: &[u8], c: &Core) -> i64 {
    if c.flag & 4 != 0 {
        0
    } else {
        c.pos as i64 + reference_length(r, c)
    }
}

/// `SAMRecord.computeIndexingBin()`
fn indexing_bin(r: &[u8], c: &Core) -> i32 {
    let start = c.pos as i64;
    let mut end = alignment_end(r, c);
    if end <= 0 {
        end = start + 1;
    }
    region_to_bin(start, end)
}

/// The integer value of the `HI` attribute, as `SAMRecord.getIntegerAttribute`.
fn hit_index(r: &[u8], c: &Core) -> Option<i64> {
    let mut o = 32 + c.l_read_name + 4 * c.n_cigar + c.l_seq.div_ceil(2) + c.l_seq;
    while o + 3 <= r.len() {
        let (tag, ty) = (&r[o..o + 2], r[o + 2]);
        o += 3;
        let size = match ty {
            b'A' | b'c' | b'C' => 1,
            b's' | b'S' => 2,
            b'i' | b'I' | b'f' => 4,
            b'd' => 8,
            b'Z' | b'H' => r[o..].iter().position(|b| *b == 0)? + 1,
            b'B' => {
                let el = match *r.get(o)? {
                    b'c' | b'C' => 1,
                    b's' | b'S' => 2,
                    _ => 4,
                };
                5 + el * u32::from_le_bytes([*r.get(o + 1)?, *r.get(o + 2)?, *r.get(o + 3)?, *r.get(o + 4)?]) as usize
            }
            _ => return None,
        };
        if o + size > r.len() {
            return None;
        }
        if tag == b"HI" {
            let v = &r[o..];
            return match ty {
                b'c' => Some(v[0] as i8 as i64),
                b'C' => Some(v[0] as i64),
                b's' => Some(i16::from_le_bytes([v[0], v[1]]) as i64),
                b'S' => Some(u16::from_le_bytes([v[0], v[1]]) as i64),
                b'i' => Some(i32::from_le_bytes([v[0], v[1], v[2], v[3]]) as i64),
                b'I' => Some(u32::from_le_bytes([v[0], v[1], v[2], v[3]]) as i64),
                _ => None,
            };
        }
        o += size;
    }
    None
}

/// htsjdk `SAMRecordQueryNameComparator.compare`
fn queryname_compare(a: &[u8], b: &[u8]) -> Ordering {
    let (ca, cb) = (core(a), core(b));
    let by_name = read_name(a, &ca).cmp(read_name(b, &cb));
    if by_name != Ordering::Equal {
        return by_name;
    }
    let (p1, p2) = (ca.flag & 1 != 0, cb.flag & 1 != 0);
    if p1 || p2 {
        if !p1 {
            return Ordering::Greater;
        } else if !p2 {
            return Ordering::Less;
        } else if ca.flag & 0x40 != 0 && cb.flag & 0x80 != 0 {
            return Ordering::Less;
        } else if ca.flag & 0x80 != 0 && cb.flag & 0x40 != 0 {
            return Ordering::Greater;
        }
    }
    let flag_order = |bit: u16| -> Option<Ordering> {
        let (x, y) = (ca.flag & bit != 0, cb.flag & bit != 0);
        (x != y).then_some(if x { Ordering::Greater } else { Ordering::Less })
    };
    if let Some(o) = flag_order(0x10).or_else(|| flag_order(0x100)).or_else(|| flag_order(0x800)) {
        return o;
    }
    match (hit_index(a, &ca), hit_index(b, &cb)) {
        (Some(x), Some(y)) => x.cmp(&y),
        (Some(_), None) => Ordering::Greater,
        (None, Some(_)) => Ordering::Less,
        (None, None) => Ordering::Equal,
    }
}

fn coordinate_compare(a: &[u8], b: &[u8]) -> Ordering {
    let (ca, cb) = (core(a), core(b));
    let key = |r: &'_ [u8], c: &Core| -> (i32, i64, u16, u8, i32, i64, i32, usize) { (c.ref_id, c.pos as i64 + 1, c.flag, c.mapq, c.next_ref_id, c.next_pos as i64 + 1, c.tlen, r.len()) };
    let (ka, kb) = (key(a, &ca), key(b, &cb));
    coordinate_compare_keys(
        &SortKey { tid: ka.0, start: ka.1, flags: ka.2, name: read_name(a, &ca), mapq: ka.3, mate_tid: ka.4, mate_start: ka.5, tlen: ka.6 },
        &SortKey { tid: kb.0, start: kb.1, flags: kb.2, name: read_name(b, &cb), mapq: kb.3, mate_tid: kb.4, mate_start: kb.5, tlen: kb.6 },
    )
}

// ------------------------------------------------------------------------------------------------------------
// the header text (`SAMTextHeaderCodec`)
// ------------------------------------------------------------------------------------------------------------

type Attrs = Vec<(String, String)>;

/// A SAM header as htsjdk holds it.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct SamHeader {
    /// the attributes of @HD; `VN` first
    pub hd: Attrs,
    pub sequences: Vec<(String, i64, Attrs)>,
    pub read_groups: Vec<(String, Attrs)>,
    pub programs: Vec<(String, Attrs)>,
    pub comments: Vec<String>,
}

const SORT_ORDERS: [&str; 5] = ["unsorted", "queryname", "coordinate", "duplicate", "unknown"];

fn set_attr(attrs: &mut Attrs, key: &str, value: &str) {
    match attrs.iter_mut().find(|(k, _)| k == key) {
        Some(e) => e.1 = value.to_string(),
        None => attrs.push((key.to_string(), value.to_string())),
    }
}

impl SamHeader {
    /// `SAMTextHeaderCodec.decode` (lenient: lines and fields htsjdk reports as invalid are skipped).
    pub fn decode(text: &str) -> Res<SamHeader> {
        let mut h = SamHeader { hd: vec![("VN".to_string(), "1.6".to_string())], ..Default::default() };
        for line in text.split('\n') {
            let line = line.strip_suffix('\r').unwrap_or(line);
            if !line.starts_with('@') {
                break;
            }
            let mut fields: Vec<&str> = line.split('\t').collect();
            if fields.len() > 1 && fields.last() == Some(&"") {
                fields.pop();
            }
            let kind = &fields[0][1..];
            if kind == "CO" {
                h.comments.push(line.to_string());
                continue;
            }
            if !matches!(kind, "HD" | "SQ" | "RG" | "PG") {
                continue;
            }
            let mut pairs: Attrs = Vec::new();
            for f in &fields[1..] {
                let Some((k, v)) = f.split_once(':') else { continue };
                if v.is_empty() {
                    continue;
                }
                if pairs.iter().any(|(pk, pv)| pk == k && pv != v) || k.len() != 2 {
                    continue;
                }
                let v = if k == "SO" && !SORT_ORDERS.contains(&v) { "unknown" } else { v };
                set_attr(&mut pairs, k, v);
            }
            fn take(pairs: &mut Attrs, key: &str) -> Option<String> {
                let i = pairs.iter().position(|(k, _)| k == key)?;
                Some(pairs.remove(i).1)
            }
            match kind {
                "HD" => {
                    if pairs.iter().any(|(k, _)| k == "VN") {
                        for (k, v) in &pairs {
                            set_attr(&mut h.hd, k, v);
                        }
                    }
                }
                "SQ" => {
                    if !pairs.iter().any(|(k, _)| k == "SN") || !pairs.iter().any(|(k, _)| k == "LN") {
                        continue;
                    }
                    let name = take(&mut pairs, "SN").unwrap();
                    let name = name.split(|c: char| c.is_ascii_whitespace()).next().unwrap_or("").to_string();
                    let ln = take(&mut pairs, "LN").unwrap();
                    let len: i64 = ln.parse::<i32>().map_err(|_| format!("java.lang.NumberFormatException: For input string: \"{ln}\""))? as i64;
                    h.sequences.push((name, len, pairs));
                }
                "RG" => {
                    let Some(id) = take(&mut pairs, "ID") else { continue };
                    for (k, v) in pairs.iter_mut() {
                        if k == "DT" {
                            *v = m2_bamout::header::normalize_iso8601_date(v);
                        }
                    }
                    h.read_groups.push((id, pairs));
                }
                _ => {
                    let Some(id) = take(&mut pairs, "ID") else { continue };
                    if h.programs.iter().any(|(p, _)| *p == id) {
                        return Err(format!("java.lang.IllegalArgumentException: Program record with group id {id} already exists in SAMFileHeader!").into());
                    }
                    h.programs.push((id, pairs));
                }
            }
        }
        Ok(h)
    }

    /// `SAMTextHeaderCodec.encode`: the version of the @HD line is the current one of htsjdk.
    pub fn encode(&self) -> String {
        let mut s = String::from("@HD\tVN:1.6");
        let tags = |s: &mut String, attrs: &Attrs| {
            for (k, v) in attrs {
                s.push('\t');
                s.push_str(k);
                s.push(':');
                s.push_str(v);
            }
        };
        let rest: Attrs = self.hd.iter().filter(|(k, _)| k != "VN").cloned().collect();
        tags(&mut s, &rest);
        s.push('\n');
        for (name, len, attrs) in &self.sequences {
            s.push_str(&format!("@SQ\tSN:{name}\tLN:{len}"));
            tags(&mut s, attrs);
            s.push('\n');
        }
        for (kind, records) in [("RG", &self.read_groups), ("PG", &self.programs)] {
            for (id, attrs) in records {
                s.push_str(&format!("@{kind}\tID:{id}"));
                tags(&mut s, attrs);
                s.push('\n');
            }
        }
        for c in &self.comments {
            s.push_str(c);
            s.push('\n');
        }
        s
    }

    pub fn sort_order(&self) -> &str {
        self.hd.iter().find(|(k, _)| k == "SO").map(|(_, v)| v.as_str()).unwrap_or("unsorted")
    }

    pub fn set_sort_order(&mut self, order: &str) {
        set_attr(&mut self.hd, "SO", order);
    }
}

/// The header of a BAM as `BAMFileReader.readHeader` builds it: the sequences of the text, checked against the
/// binary list, or the binary list where the text has none.
pub fn decode_bam_header(h: &BamHeader, source: &str) -> Res<SamHeader> {
    let mut sam = SamHeader::decode(&h.text)?;
    if sam.sequences.is_empty() {
        sam.sequences = h.references.iter().map(|(n, l)| (n.clone(), *l, Vec::new())).collect();
    } else {
        if sam.sequences.len() != h.references.len() {
            return Err(format!("htsjdk.samtools.SAMFormatException: Number of sequences in text header ({}) != number of sequences in binary header ({}) for file {source}", sam.sequences.len(), h.references.len()).into());
        }
        for (i, ((tn, tl, _), (bn, bl))) in sam.sequences.iter().zip(&h.references).enumerate() {
            if tn != bn {
                return Err(format!("htsjdk.samtools.SAMFormatException: For sequence {i}, text and binary have different names in file {source}").into());
            }
            if tl != bl {
                return Err(format!("htsjdk.samtools.SAMFormatException: For sequence {i}, text and binary have different lengths in file {source}").into());
            }
        }
    }
    Ok(sam)
}

fn write_bam_header(w: &mut dyn Write, header: &SamHeader) -> Res<()> {
    let text = header.encode();
    w.write_all(b"BAM\x01")?;
    w.write_all(&(text.len() as i32).to_le_bytes())?;
    w.write_all(text.as_bytes())?;
    w.write_all(&(header.sequences.len() as i32).to_le_bytes())?;
    for (name, len, _) in &header.sequences {
        w.write_all(&(name.len() as i32 + 1).to_le_bytes())?;
        w.write_all(name.as_bytes())?;
        w.write_all(&[0])?;
        w.write_all(&(*len as i32).to_le_bytes())?;
    }
    Ok(())
}

// ------------------------------------------------------------------------------------------------------------
// the index (`BAMIndexer`)
// ------------------------------------------------------------------------------------------------------------

/// `GenomicIndexUtil.MAX_BINS`
const MAX_BINS: i32 = 37450;

#[derive(Default)]
struct ReferenceIndex {
    /// bin -> chunks (start, end)
    bins: std::collections::BTreeMap<i32, Vec<(u64, u64)>>,
    linear: Vec<i64>,
    first_offset: Option<u64>,
    last_offset: u64,
    aligned: u64,
    unaligned: u64,
}

impl ReferenceIndex {
    fn add(&mut self, r: &[u8], c: &Core, start: u64, end: u64) {
        // BAMIndexMetaData.recordMetaData
        if c.flag & 4 != 0 {
            self.unaligned += 1;
        } else {
            self.aligned += 1;
        }
        if self.first_offset.is_none_or(|f| start <= f) {
            self.first_offset = Some(start);
        }
        if self.last_offset <= end {
            self.last_offset = end;
        }
        // BinningIndexBuilder.processFeature
        let chunks = self.bins.entry(indexing_bin(r, c)).or_default();
        match chunks.last_mut() {
            // BlockCompressedFilePointerUtil.areInSameOrAdjacentBlocks
            Some(last) if last.1 >> 16 == start >> 16 || (last.1 >> 16) + 1 == start >> 16 => last.1 = end,
            _ => chunks.push((start, end)),
        }
        let window = |pos: i64| ((if pos <= 0 { 0 } else { pos - 1 }) >> 14) as usize;
        let feature_start = c.pos as i64 + 1;
        let feature_end = alignment_end(r, c);
        let (start_window, end_window) = if feature_end == 0 { (window(feature_start - 1), window(feature_start - 1)) } else { (window(feature_start), window(feature_end)) };
        if self.linear.len() <= end_window {
            self.linear.resize(end_window + 1, -1);
        }
        for w in start_window..=end_window {
            if self.linear[w] == -1 || (start as i64) < self.linear[w] {
                self.linear[w] = start as i64;
            }
        }
    }

    fn write(&self, out: &mut Vec<u8>) {
        if self.bins.is_empty() {
            out.extend_from_slice(&0u64.to_le_bytes());
            return;
        }
        out.extend_from_slice(&(self.bins.len() as i32 + 1).to_le_bytes());
        for (bin, chunks) in &self.bins {
            out.extend_from_slice(&bin.to_le_bytes());
            out.extend_from_slice(&(chunks.len() as i32).to_le_bytes());
            for (s, e) in chunks {
                out.extend_from_slice(&s.to_le_bytes());
                out.extend_from_slice(&e.to_le_bytes());
            }
        }
        out.extend_from_slice(&MAX_BINS.to_le_bytes());
        out.extend_from_slice(&2i32.to_le_bytes());
        out.extend_from_slice(&(self.first_offset.map(|x| x as i64).unwrap_or(-1)).to_le_bytes());
        out.extend_from_slice(&self.last_offset.to_le_bytes());
        out.extend_from_slice(&self.aligned.to_le_bytes());
        out.extend_from_slice(&self.unaligned.to_le_bytes());
        out.extend_from_slice(&(self.linear.len() as i32).to_le_bytes());
        // generateIndexContent: windows no record starts in take the offset of the window before
        let mut last = 0i64;
        for v in &self.linear {
            if *v != -1 {
                last = *v;
            }
            out.extend_from_slice(&last.to_le_bytes());
        }
    }
}

/// The `.bai` htsjdk's `BAMIndexer` writes for a BAM. `require_coordinate`: `BuildBamIndex` accepts only a header
/// that says `SO:coordinate`; the indexer itself also takes `unsorted`.
pub fn bai_bytes(bam: &Path, require_coordinate: bool) -> Res<Vec<u8>> {
    let mut stream = BamStream::open(bam)?;
    let header = decode_bam_header(&stream.read_header()?, &bam.display().to_string())?;
    match header.sort_order() {
        "coordinate" => {}
        "unsorted" if !require_coordinate => {}
        _ if require_coordinate => return Err("htsjdk.samtools.SAMException: Input bam file must be sorted by coordinate".into()),
        _ => return Err("htsjdk.samtools.SAMException: Indexing requires a coordinate-sorted input BAM.".into()),
    }
    let n_ref = header.sequences.len();
    let mut out = Vec::new();
    out.extend_from_slice(b"BAI\x01");
    out.extend_from_slice(&(n_ref as i32).to_le_bytes());
    let mut current = 0usize;
    let mut index = ReferenceIndex::default();
    let mut no_coordinate = 0u64;
    let mut rec = Vec::new();
    loop {
        let start = stream.pointer();
        rec.clear();
        if !stream.next_record(&mut rec)? {
            break;
        }
        let end = stream.pointer();
        let c = core(&rec);
        if c.ref_id >= 0 && c.ref_id as usize != current {
            let reference = c.ref_id as usize;
            if reference < current || reference >= n_ref {
                return Err(format!("htsjdk.samtools.SAMException: Exception creating BAM index for record {}", String::from_utf8_lossy(read_name(&rec, &c))).into());
            }
            while current < reference {
                index.write(&mut out);
                index = ReferenceIndex::default();
                current += 1;
            }
        }
        if c.pos < 0 {
            no_coordinate += 1;
            continue;
        }
        if c.ref_id < 0 {
            return Err(format!("htsjdk.samtools.SAMException: Exception creating BAM index for record {}", String::from_utf8_lossy(read_name(&rec, &c))).into());
        }
        index.add(&rec, &c, start, end);
    }
    while current < n_ref {
        index.write(&mut out);
        index = ReferenceIndex::default();
        current += 1;
    }
    out.extend_from_slice(&no_coordinate.to_le_bytes());
    Ok(out)
}

/// htsjdk's name of the index written with a BAM: `x.bai` for `x.bam`.
pub fn bai_path_of(bam: &Path) -> PathBuf {
    let s = bam.to_string_lossy();
    match s.strip_suffix(".bam") {
        Some(stem) => PathBuf::from(format!("{stem}.bai")),
        None => PathBuf::from(format!("{s}.bai")),
    }
}

fn finish_bam(path: &Path, create_index: bool, create_md5: bool) -> Res<()> {
    if create_index {
        let bytes = bai_bytes(path, false)?;
        let idx = bai_path_of(path);
        std::fs::write(&idx, bytes).map_err(|e| format!("{}: {e}", idx.display()))?;
    }
    if create_md5 {
        crate::vcf_index::write_md5(path)?;
    }
    Ok(())
}

fn require_bam(path: &Path, what: &str) -> Res<()> {
    if !path.to_string_lossy().ends_with(".bam") {
        return Err(format!("{what} {}: only BAM files are ported (SAM and CRAM are not)", path.display()).into());
    }
    Ok(())
}

// ------------------------------------------------------------------------------------------------------------
// BuildBamIndex
// ------------------------------------------------------------------------------------------------------------

/// Picard `BuildBamIndex`: writes `output`, or, as Picard, `x.bai` in the working directory for an input `x.bam`.
pub fn run_build_bam_index(input: &Path, output: Option<&Path>) -> Res<PathBuf> {
    let output = match output {
        Some(o) => o.to_path_buf(),
        None => {
            let base = input.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default();
            match base.strip_suffix(".bam") {
                Some(stem) => PathBuf::from(format!("{stem}.bai")),
                None => PathBuf::from(format!("{base}.bai")),
            }
        }
    };
    let bytes = bai_bytes(input, true)?;
    std::fs::write(&output, bytes).map_err(|e| format!("{}: {e}", output.display()))?;
    Ok(output)
}

// ------------------------------------------------------------------------------------------------------------
// SortSam
// ------------------------------------------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SortOrder {
    Coordinate,
    Queryname,
}

impl SortOrder {
    pub fn name(self) -> &'static str {
        match self {
            SortOrder::Coordinate => "coordinate",
            SortOrder::Queryname => "queryname",
        }
    }
}

/// Picard `SortSam` of a BAM: the records sorted (ties keep their input order), the header rewritten by htsjdk's
/// codec with the new `SO`. Returns the number of records. The records are sorted in memory.
pub fn run_sort_sam(input: &Path, output: &Path, order: SortOrder, create_index: bool, create_md5: bool) -> Res<usize> {
    require_bam(input, "INPUT")?;
    require_bam(output, "OUTPUT")?;
    let mut stream = BamStream::open(input)?;
    let bam_header = stream.read_header()?;
    let mut header = decode_bam_header(&bam_header, &input.display().to_string())?;
    header.set_sort_order(order.name());
    // all records in one buffer
    let mut arena: Vec<u8> = Vec::new();
    let mut spans: Vec<(usize, usize)> = Vec::new();
    loop {
        let at = arena.len();
        if !stream.next_record(&mut arena)? {
            break;
        }
        spans.push((at, arena.len()));
    }
    drop(stream);
    let rec = |s: &(usize, usize)| &arena[s.0..s.1];
    match order {
        SortOrder::Coordinate => spans.sort_by(|a, b| coordinate_compare(rec(a), rec(b))),
        SortOrder::Queryname => spans.sort_by(|a, b| queryname_compare(rec(a), rec(b))),
    }
    let file = std::fs::File::create(output).map_err(|e| format!("{}: {e}", output.display()))?;
    let mut w = ParallelBgzf::new(BufWriter::with_capacity(1 << 20, file));
    write_bam_header(&mut w, &header)?;
    for s in &spans {
        let r = rec(s);
        let c = core(r);
        if let Some(bad) = [c.ref_id, c.next_ref_id].into_iter().find(|i| *i >= header.sequences.len() as i32) {
            return Err(format!("java.lang.IllegalArgumentException: Reference name for '{bad}' not found in sequence dictionary.").into());
        }
        // BAMRecordCodec.encode: the bin is computed again, the rest is the record as read
        let too_large = c.ref_id >= 0 && header.sequences.get(c.ref_id as usize).is_some_and(|q| q.1 > (1 << 29) - 1);
        let bin = if c.pos >= 0 && !too_large { indexing_bin(r, &c) } else { 0 };
        w.write_all(&(r.len() as u32).to_le_bytes())?;
        w.write_all(&r[..10])?;
        w.write_all(&(bin as u16).to_le_bytes())?;
        w.write_all(&r[12..])?;
    }
    w.finish()?;
    finish_bam(output, create_index && order == SortOrder::Coordinate, create_md5)?;
    Ok(spans.len())
}

/// A BGZF writer with the block layout of [`BgzfWriter`] (full blocks of htsjdk's size) that compresses batches
/// of blocks on all cores.
struct ParallelBgzf<W: Write> {
    inner: W,
    buf: Vec<u8>,
}

impl<W: Write> ParallelBgzf<W> {
    const BATCH: usize = 256 * BGZF_BLOCK_INPUT;

    fn new(inner: W) -> Self {
        ParallelBgzf { inner, buf: Vec::with_capacity(Self::BATCH) }
    }

    /// Compresses and writes the full blocks of the buffer (`all`: also the last, partial one).
    fn write_blocks(&mut self, all: bool) -> std::io::Result<()> {
        let full = if all { self.buf.len() } else { self.buf.len() / BGZF_BLOCK_INPUT * BGZF_BLOCK_INPUT };
        if full == 0 {
            return Ok(());
        }
        let blocks: Vec<&[u8]> = self.buf[..full].chunks(BGZF_BLOCK_INPUT).collect();
        let threads = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1).min(blocks.len()).max(1);
        let per = blocks.len().div_ceil(threads);
        let compressed: Vec<std::io::Result<Vec<u8>>> = std::thread::scope(|scope| {
            let handles: Vec<_> = blocks
                .chunks(per)
                .map(|part| {
                    scope.spawn(move || -> std::io::Result<Vec<u8>> {
                        let mut out = Vec::new();
                        for b in part {
                            out.extend_from_slice(&bgzf_block(b)?);
                        }
                        Ok(out)
                    })
                })
                .collect();
            handles.into_iter().map(|h| h.join().unwrap_or_else(|_| Err(std::io::Error::other("compression thread failed")))).collect()
        });
        for c in compressed {
            self.inner.write_all(&c?)?;
        }
        self.buf.drain(..full);
        Ok(())
    }

    fn finish(mut self) -> std::io::Result<()> {
        self.write_blocks(true)?;
        self.inner.write_all(&BGZF_EOF)?;
        self.inner.flush()
    }
}

impl<W: Write> Write for ParallelBgzf<W> {
    fn write(&mut self, data: &[u8]) -> std::io::Result<usize> {
        self.buf.extend_from_slice(data);
        if self.buf.len() >= Self::BATCH {
            self.write_blocks(false)?;
        }
        Ok(data.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

// ------------------------------------------------------------------------------------------------------------
// GatherBamFiles
// ------------------------------------------------------------------------------------------------------------

/// `IOUtil.unrollFiles`: an input that is not a .bam / .sam / .cram is a list of inputs, one per line.
pub fn unroll_bam_inputs(inputs: &[String]) -> Res<Vec<String>> {
    let mut out = Vec::new();
    for i in inputs {
        if [".bam", ".sam", ".cram"].iter().any(|e| i.ends_with(e)) {
            out.push(i.clone());
        } else {
            let text = std::fs::read_to_string(i).map_err(|_| format!("Cannot read non-existent file: {}", crate::merge_vcfs::absolute(Path::new(i)).display()))?;
            let inner: Vec<String> = text.lines().map(str::trim).filter(|l| !l.is_empty()).map(str::to_string).collect();
            if inner.is_empty() {
                return Err(format!("htsjdk.samtools.SAMException: No files found in list {i}").into());
            }
            out.extend(unroll_bam_inputs(&inner)?);
        }
    }
    Ok(out)
}

fn has_terminator(path: &Path) -> Res<bool> {
    use std::io::{Seek, SeekFrom};
    let mut f = std::fs::File::open(path).map_err(|_| format!("Cannot read non-existent file: {}", crate::merge_vcfs::absolute(path).display()))?;
    let len = f.metadata()?.len();
    if len < BGZF_EOF.len() as u64 {
        return Ok(false);
    }
    f.seek(SeekFrom::Start(len - BGZF_EOF.len() as u64))?;
    let mut tail = [0u8; 28];
    f.read_exact(&mut tail)?;
    Ok(tail == BGZF_EOF)
}

/// Picard `GatherBamFiles` with block copying (`BamFileIoUtils.gatherWithBlockCopying`): the first file as it is,
/// then the records of the others; only the block that holds the first record of a later file is compressed
/// again. The header is the header of the first file. Returns the number of inputs.
pub fn run_gather_bam_files(inputs: &[String], output: &Path, create_index: bool, create_md5: bool) -> Res<usize> {
    let inputs = unroll_bam_inputs(inputs)?;
    if inputs.is_empty() {
        return Err("GatherBamFiles: at least one INPUT is required".into());
    }
    for i in &inputs {
        require_bam(Path::new(i), "INPUT")?;
        if !Path::new(i).is_file() {
            return Err(format!("Cannot read non-existent file: {}", crate::merge_vcfs::absolute(Path::new(i)).display()).into());
        }
    }
    let file = std::fs::File::create(output).map_err(|e| format!("{}: {e}", output.display()))?;
    let mut out = BufWriter::with_capacity(1 << 20, file);
    for (n, input) in inputs.iter().enumerate() {
        let path = Path::new(input);
        let terminated = has_terminator(path)?;
        let size = std::fs::metadata(path)?.len();
        let copy_end = if terminated { size - BGZF_EOF.len() as u64 } else { size };
        let mut copy_from = 0u64;
        if n > 0 {
            // the virtual offset of the first record; the rest of its block goes through a new BGZF block
            let mut stream = BamStream::open(path)?;
            stream.read_header()?;
            if stream.fill()? {
                let rest = &stream.data[stream.offset..];
                for part in rest.chunks(BGZF_BLOCK_INPUT) {
                    out.write_all(&bgzf_block(part)?)?;
                }
                copy_from = stream.address + stream.compressed_size;
            } else {
                copy_from = size;
            }
        }
        if copy_from < copy_end {
            use std::io::{Seek, SeekFrom};
            let mut f = std::fs::File::open(path)?;
            f.seek(SeekFrom::Start(copy_from))?;
            std::io::copy(&mut f.take(copy_end - copy_from), &mut out)?;
        }
    }
    out.write_all(&BGZF_EOF)?;
    out.flush()?;
    drop(out);
    finish_bam(output, create_index, create_md5)?;
    Ok(inputs.len())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn header_codec() {
        let text = "@HD\tVN:1.4\tGO:none\tSO:coordinate\n@SQ\tSN:chr1 extra\tLN:100\tM5:abc\tUR:file:/x\n@CO\tfirst\n@RG\tID:a\tSM:s\tDT:2016-02-04T00:00:00-0500\n@PG\tID:p\tPN:x\tCL:a:b\n@XX\tID:1\n@RG\tSM:noid\n@CO\tsecond\nnot a header line\n@CO\tignored\n";
        let mut h = SamHeader::decode(text).unwrap();
        assert_eq!(h.sort_order(), "coordinate");
        h.set_sort_order("queryname");
        assert_eq!(
            h.encode(),
            "@HD\tVN:1.6\tGO:none\tSO:queryname\n@SQ\tSN:chr1\tLN:100\tM5:abc\tUR:file:/x\n@RG\tID:a\tSM:s\tDT:2016-02-04T05:00:00+0000\n@PG\tID:p\tPN:x\tCL:a:b\n@CO\tfirst\n@CO\tsecond\n"
        );
        // no @HD line: htsjdk writes one
        let mut h = SamHeader::decode("@SQ\tSN:1\tLN:5\n").unwrap();
        assert_eq!(h.sort_order(), "unsorted");
        h.set_sort_order("coordinate");
        assert_eq!(h.encode(), "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:1\tLN:5\n");
        // an @HD line without VN is ignored; an unknown sort order reads as unknown
        assert_eq!(SamHeader::decode("@HD\tSO:coordinate\n").unwrap().sort_order(), "unsorted");
        assert_eq!(SamHeader::decode("@HD\tVN:1.0\tSO:sideways\n").unwrap().sort_order(), "unknown");
    }

    #[test]
    fn bins() {
        assert_eq!(region_to_bin(0, 1), 4681);
        assert_eq!(region_to_bin(16383, 16385), 585);
        assert_eq!(region_to_bin(0, 1 << 29), 0);
    }
}
