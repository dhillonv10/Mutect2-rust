//! The STR table file of the DRAGstr tools (GATK 4.6.1.0): `tools/dragstr/STRDecimationTable`, `DragstrLocus`,
//! `DragstrLocusUtils` (binary sites file + index), `utils/dragstr/STRTableFileBuilder`, `STRTableFile` and the
//! part of `utils/ZipUtils` they use.
//!
//! The file is a zip with `sites.bin` (23-byte big-endian records: `int` contig index, `long` start, `byte` period,
//! `short` length in bases, `long` decimation mask), `sites.idx` (16-byte records: `int` contig index, `int` start,
//! `long` byte offset into `sites.bin`; one per contig and then one every 64 KiB), `summary.txt`, `reference.dict`,
//! `decimation.txt` and, on request, `sites.txt`.

use crate::Res;
use m2_core::types::SeqDict;
use std::collections::HashMap;
use std::io::{BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

pub const SITES_FILE_NAME: &str = "sites.bin";
pub const SITES_INDEX_FILE_NAME: &str = "sites.idx";
pub const SITES_TEXT_FILE_NAME: &str = "sites.txt";
pub const SUMMARY_FILE_NAME: &str = "summary.txt";
pub const REF_DICTIONARY_FILE_NAME: &str = "reference.dict";
pub const DECIMATION_TABLE_FILE_NAME: &str = "decimation.txt";

/// `DragstrHyperParameters.DEFAULT_MAX_PERIOD` / `DEFAULT_MAX_REPEAT_LENGTH`
pub const DEFAULT_MAX_PERIOD: usize = 8;
pub const DEFAULT_MAX_REPEAT_LENGTH: usize = 20;

/// Size of a `sites.bin` record.
pub const LOCUS_BYTES: usize = 23;
/// `DragstrLocusUtils.INDEX_BYTE_INTERVAL`
const INDEX_BYTE_INTERVAL: i64 = 1 << 16;

fn err(e: impl std::fmt::Display) -> Box<dyn std::error::Error + Send + Sync> {
    e.to_string().into()
}

// ------------------------------------------------------------------------------------------------------------
// STRDecimationTable
// ------------------------------------------------------------------------------------------------------------

/// `STRDecimationTable`: how often a (period, repeat count) combination is sampled. A site is kept when its
/// running number (per contig, period and repeat count; the "mask") has none of the low `matrix[period][repeats]`
/// bits set.
#[derive(Clone, Debug, PartialEq)]
pub struct DecimationTable {
    description: String,
    matrix: Vec<Vec<i32>>,
    mask: Vec<Vec<i64>>,
}

const DEFAULT_DECIMATION_MATRIX: &[&[i32]] = &[
    &[0],
    &[0, 10, 10, 9, 8, 7, 5, 3, 1, 0],
    &[0, 0, 9, 6, 3, 0],
    &[0, 0, 8, 4, 1, 0],
    &[0, 0, 6, 0],
    &[0, 0, 5, 0],
    &[0, 0, 4, 0],
    &[0, 0, 1, 0],
    &[0],
];

impl DecimationTable {
    /// `new STRDecimationTable(spec)`: `NONE`, `DEFAULT` (either case) or the path of a matrix file.
    pub fn new(spec: &str) -> Res<DecimationTable> {
        let matrix = if spec.eq_ignore_ascii_case("NONE") {
            vec![vec![0]]
        } else if spec.eq_ignore_ascii_case("DEFAULT") {
            DEFAULT_DECIMATION_MATRIX.iter().map(|r| r.to_vec()).collect()
        } else {
            let bytes = std::fs::read(spec).map_err(|e| format!("A USER ERROR has occurred: Couldn't read file {spec}. Error was: {e}"))?;
            // IOUtils.makeReaderMaybeGzipped
            let text = if bytes.starts_with(&[0x1f, 0x8b]) {
                let mut s = String::new();
                flate2::read::MultiGzDecoder::new(&bytes[..]).read_to_string(&mut s).map_err(|e| format!("A USER ERROR has occurred: Couldn't read file {spec}. Error was: {e}"))?;
                s
            } else {
                String::from_utf8(bytes).map_err(|_| format!("A USER ERROR has occurred: Couldn't read file {spec}. Error was: not a text file"))?
            };
            Self::parse_matrix(&text, spec)?
        };
        Ok(Self::from_matrix(spec, matrix))
    }

    /// The table of a matrix in the text form `print` writes (`decimation.txt` of an STR table file).
    pub fn from_text(text: &str, name: &str) -> Res<DecimationTable> {
        Ok(Self::from_matrix(name, Self::parse_matrix(text, name)?))
    }

    fn from_matrix(description: &str, matrix: Vec<Vec<i32>>) -> DecimationTable {
        // `(1 << row[j]) - 1` in int arithmetic (the shift count is taken modulo 32), widened to long
        let mask = matrix.iter().map(|row| row.iter().map(|&v| 1i32.wrapping_shl(v as u32).wrapping_sub(1) as i64).collect()).collect();
        DecimationTable { description: description.to_string(), matrix, mask }
    }

    /// `parseDecimationMatrixFromPath` + `coerceStringMatrix`
    fn parse_matrix(text: &str, path: &str) -> Res<Vec<Vec<i32>>> {
        let mut result = Vec::new();
        let mut total = 0usize;
        for (i, line) in text.lines().filter(|l| !l.starts_with('#') && !l.trim().is_empty()).enumerate() {
            // String.split("\\s+"): a leading separator gives a leading empty string, trailing ones are dropped
            let mut parts: Vec<&str> = line.split(|c: char| c.is_ascii_whitespace() || c == '\u{b}').collect();
            let mut merged: Vec<&str> = Vec::with_capacity(parts.len());
            for (k, p) in parts.drain(..).enumerate() {
                if p.is_empty() && k != 0 { continue; }
                merged.push(p);
            }
            let mut row = Vec::with_capacity(merged.len());
            for (j, s) in merged.iter().enumerate() {
                let bad = |details: &str| -> Box<dyn std::error::Error + Send + Sync> {
                    format!("A USER ERROR has occurred: Bad input: bad decimation value found in {path} for period and repeats ({i}, {j}) with string ({s}): {details}").into()
                };
                let v = java_parse_int(s).ok_or_else(|| bad("not a valid double literal"))?;
                if v < 0 { return Err(bad("negatives are not allowed")); }
                row.push(v);
                total += 1;
            }
            result.push(row);
        }
        if result.is_empty() {
            // GATK warns and proceeds without decimation
            return Ok(Vec::new());
        }
        if total == 0 {
            return Err(format!("A USER ERROR has occurred: Bad input: the input decimation matrix does contain any values:{path}").into());
        }
        Ok(result)
    }

    /// True when the matrix file had no rows (GATK warns: "we will proceed without any decimation").
    pub fn is_empty(&self) -> bool { self.matrix.is_empty() }

    /// `print(writer)`: one tab-separated line per period.
    pub fn print(&self) -> String {
        let mut s = String::new();
        for row in &self.matrix {
            s.push_str(&row.iter().map(|v| v.to_string()).collect::<Vec<_>>().join("\t"));
            s.push('\n');
        }
        s
    }

    /// `decimate(mask, bestPeriod, bestPeriodRepeats)`: true if the site with this running number is dropped.
    #[inline]
    pub fn decimate(&self, mask: i64, period: usize, repeats: i64) -> bool {
        let Some(row) = self.mask.get(period) else { return false };
        if repeats >= row.len() as i64 { return false; }
        let right = row[repeats as usize];
        ((mask as i32) & (right as i32)) != 0 || ((mask >> 32) & (right >> 32)) != 0
    }

    /// `decimationBit(period, repeatCount)`
    pub fn decimation_bit(&self, period: usize, repeats: usize) -> i32 {
        self.matrix.get(period).and_then(|r| r.get(repeats)).copied().unwrap_or(0)
    }

    pub fn description(&self) -> &str { &self.description }
}

/// `Integer.parseInt` (decimal, optional sign, ASCII digits).
fn java_parse_int(s: &str) -> Option<i32> {
    let digits = s.strip_prefix(['+', '-']).unwrap_or(s);
    if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) { return None; }
    s.parse::<i32>().ok()
}

// ------------------------------------------------------------------------------------------------------------
// DragstrLocus
// ------------------------------------------------------------------------------------------------------------

/// `DragstrLocus`: one sampled STR site.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Locus {
    pub chr: i32,
    /// 1-based start
    pub start: i64,
    pub period: i8,
    /// length in bases (a Java `short`)
    pub length: i16,
    pub mask: i64,
}

impl Locus {
    /// `DragstrLocus.make`
    pub fn make(chr: i32, start: i64, period: i8, length: i16, mask: i64) -> Res<Locus> {
        let positive = |ok: bool, what: &str, v: i64| -> Res<()> {
            if ok { Ok(()) } else { Err(format!("{what} must be positive: {v}").into()) }
        };
        if chr < 0 { return Err(format!("chromosome index must be positive or zero: {chr}").into()); }
        positive(start > 0, "start position", start)?;
        positive(period > 0, "period", period as i64)?;
        positive(length > 0, "length", length as i64)?;
        Ok(Locus { chr, start, period, length, mask })
    }
    #[inline] pub fn end(&self) -> i64 { self.start + self.length as i64 - 1 }
    #[inline] pub fn period(&self) -> i32 { self.period as i32 }
    #[inline] pub fn repeats(&self) -> i32 { if self.period == 0 { 0 } else { self.length as i32 / self.period as i32 } }

    pub fn to_bytes(&self) -> [u8; LOCUS_BYTES] {
        let mut b = [0u8; LOCUS_BYTES];
        b[0..4].copy_from_slice(&self.chr.to_be_bytes());
        b[4..12].copy_from_slice(&self.start.to_be_bytes());
        b[12] = self.period as u8;
        b[13..15].copy_from_slice(&self.length.to_be_bytes());
        b[15..23].copy_from_slice(&self.mask.to_be_bytes());
        b
    }

    /// The raw fields of a record (not validated).
    #[inline]
    pub fn raw_from_bytes(b: &[u8; LOCUS_BYTES]) -> Locus {
        Locus {
            chr: i32::from_be_bytes(b[0..4].try_into().unwrap()),
            start: i64::from_be_bytes(b[4..12].try_into().unwrap()),
            period: b[12] as i8,
            length: i16::from_be_bytes(b[13..15].try_into().unwrap()),
            mask: i64::from_be_bytes(b[15..23].try_into().unwrap()),
        }
    }
}

// ------------------------------------------------------------------------------------------------------------
// zip
// ------------------------------------------------------------------------------------------------------------

const ZIP64_MAGIC: u64 = 0xFFFF_FFFF;

struct ZipEntryInfo {
    name: String,
    crc: u32,
    csize: u64,
    usize_: u64,
    offset: u64,
}

/// A writer for the kind of zip `java.util.zip.ZipOutputStream` produces from streams: deflated entries, sizes
/// and CRC in a data descriptor after the data, Zip64 records where the classic fields overflow.
pub struct ZipWriter<W: Write> {
    out: W,
    pos: u64,
    entries: Vec<ZipEntryInfo>,
    dos_time: u16,
    dos_date: u16,
    /// sizes from which the Zip64 forms are used (`0xFFFFFFFF`; lower in tests)
    zip64_from: u64,
}

struct CountingWriter<'a, W: Write> {
    inner: &'a mut W,
    count: u64,
}

impl<W: Write> Write for CountingWriter<'_, W> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        let n = self.inner.write(buf)?;
        self.count += n as u64;
        Ok(n)
    }
    fn flush(&mut self) -> std::io::Result<()> { self.inner.flush() }
}

/// MS-DOS time and date of a Unix time stamp (UTC; Java uses the default time zone).
fn dos_time_date(unix: u64) -> (u16, u16) {
    let days = (unix / 86400) as i64;
    let secs = unix % 86400;
    // civil from days (Howard Hinnant)
    let z = days + 719468;
    let era = z.div_euclid(146097);
    let doe = z.rem_euclid(146097);
    let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
    let y = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = if m <= 2 { y + 1 } else { y };
    if y < 1980 { return (0, (1 << 5) | 1); }
    let time = ((secs / 3600) << 11 | ((secs % 3600) / 60) << 5 | (secs % 60) / 2) as u16;
    let date = (((y - 1980) as u16) << 9) | ((m as u16) << 5) | d as u16;
    (time, date)
}

impl<W: Write> ZipWriter<W> {
    pub fn new(out: W) -> ZipWriter<W> {
        let now = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0);
        let (dos_time, dos_date) = dos_time_date(now);
        ZipWriter { out, pos: 0, entries: Vec::new(), dos_time, dos_date, zip64_from: ZIP64_MAGIC }
    }

    #[cfg(test)]
    fn with_zip64_from(mut self, n: u64) -> Self {
        self.zip64_from = n;
        self
    }

    fn put(&mut self, bytes: &[u8]) -> std::io::Result<()> {
        self.out.write_all(bytes)?;
        self.pos += bytes.len() as u64;
        Ok(())
    }

    /// Adds an entry with the content of `data`.
    pub fn add(&mut self, name: &str, data: &mut dyn Read) -> std::io::Result<()> {
        let offset = self.pos;
        let mut h = Vec::with_capacity(30 + name.len());
        h.extend_from_slice(&0x04034b50u32.to_le_bytes());
        h.extend_from_slice(&20u16.to_le_bytes());
        h.extend_from_slice(&0x0808u16.to_le_bytes()); // data descriptor, UTF-8 names
        h.extend_from_slice(&8u16.to_le_bytes());
        h.extend_from_slice(&self.dos_time.to_le_bytes());
        h.extend_from_slice(&self.dos_date.to_le_bytes());
        h.extend_from_slice(&[0u8; 12]); // crc and sizes follow the data
        h.extend_from_slice(&(name.len() as u16).to_le_bytes());
        h.extend_from_slice(&0u16.to_le_bytes());
        h.extend_from_slice(name.as_bytes());
        self.put(&h)?;
        let mut crc = flate2::Crc::new();
        let mut usize_ = 0u64;
        let csize;
        {
            let counting = CountingWriter { inner: &mut self.out, count: 0 };
            let mut enc = flate2::write::DeflateEncoder::new(counting, flate2::Compression::default());
            let mut buf = vec![0u8; 1 << 16];
            loop {
                let n = data.read(&mut buf)?;
                if n == 0 { break; }
                crc.update(&buf[..n]);
                usize_ += n as u64;
                enc.write_all(&buf[..n])?;
            }
            csize = enc.finish()?.count;
        }
        self.pos += csize;
        let mut d = Vec::with_capacity(24);
        d.extend_from_slice(&0x08074b50u32.to_le_bytes());
        d.extend_from_slice(&crc.sum().to_le_bytes());
        if csize >= self.zip64_from || usize_ >= self.zip64_from {
            d.extend_from_slice(&csize.to_le_bytes());
            d.extend_from_slice(&usize_.to_le_bytes());
        } else {
            d.extend_from_slice(&(csize as u32).to_le_bytes());
            d.extend_from_slice(&(usize_ as u32).to_le_bytes());
        }
        self.put(&d)?;
        self.entries.push(ZipEntryInfo { name: name.to_string(), crc: crc.sum(), csize, usize_, offset });
        Ok(())
    }

    /// Writes the central directory and returns the underlying writer.
    pub fn finish(mut self) -> std::io::Result<W> {
        let cd_offset = self.pos;
        let entries = std::mem::take(&mut self.entries);
        let z = self.zip64_from;
        for e in &entries {
            let mut extra = Vec::new();
            if e.usize_ >= z { extra.extend_from_slice(&e.usize_.to_le_bytes()); }
            if e.csize >= z { extra.extend_from_slice(&e.csize.to_le_bytes()); }
            if e.offset >= z { extra.extend_from_slice(&e.offset.to_le_bytes()); }
            let zip64 = !extra.is_empty();
            let clip = |v: u64| if v >= z { ZIP64_MAGIC as u32 } else { v as u32 };
            let mut h = Vec::with_capacity(46 + e.name.len() + 4 + extra.len());
            h.extend_from_slice(&0x02014b50u32.to_le_bytes());
            let version: u16 = if zip64 { 45 } else { 20 };
            h.extend_from_slice(&version.to_le_bytes());
            h.extend_from_slice(&version.to_le_bytes());
            h.extend_from_slice(&0x0808u16.to_le_bytes());
            h.extend_from_slice(&8u16.to_le_bytes());
            h.extend_from_slice(&self.dos_time.to_le_bytes());
            h.extend_from_slice(&self.dos_date.to_le_bytes());
            h.extend_from_slice(&e.crc.to_le_bytes());
            h.extend_from_slice(&clip(e.csize).to_le_bytes());
            h.extend_from_slice(&clip(e.usize_).to_le_bytes());
            h.extend_from_slice(&(e.name.len() as u16).to_le_bytes());
            h.extend_from_slice(&(if zip64 { extra.len() as u16 + 4 } else { 0 }).to_le_bytes());
            h.extend_from_slice(&[0u8; 10]); // comment length, disk, internal and external attributes
            h.extend_from_slice(&clip(e.offset).to_le_bytes());
            h.extend_from_slice(e.name.as_bytes());
            if zip64 {
                h.extend_from_slice(&1u16.to_le_bytes());
                h.extend_from_slice(&(extra.len() as u16).to_le_bytes());
                h.extend_from_slice(&extra);
            }
            self.put(&h)?;
        }
        let cd_size = self.pos - cd_offset;
        let n = entries.len() as u64;
        if n >= 0xFFFF || cd_size >= z || cd_offset >= z {
            let z64_offset = self.pos;
            let mut r = Vec::with_capacity(76);
            r.extend_from_slice(&0x06064b50u32.to_le_bytes());
            r.extend_from_slice(&44u64.to_le_bytes());
            r.extend_from_slice(&45u16.to_le_bytes());
            r.extend_from_slice(&45u16.to_le_bytes());
            r.extend_from_slice(&[0u8; 8]);
            r.extend_from_slice(&n.to_le_bytes());
            r.extend_from_slice(&n.to_le_bytes());
            r.extend_from_slice(&cd_size.to_le_bytes());
            r.extend_from_slice(&cd_offset.to_le_bytes());
            r.extend_from_slice(&0x07064b50u32.to_le_bytes());
            r.extend_from_slice(&0u32.to_le_bytes());
            r.extend_from_slice(&z64_offset.to_le_bytes());
            r.extend_from_slice(&1u32.to_le_bytes());
            self.put(&r)?;
        }
        let mut t = Vec::with_capacity(22);
        t.extend_from_slice(&0x06054b50u32.to_le_bytes());
        t.extend_from_slice(&[0u8; 4]);
        let n16 = n.min(0xFFFF) as u16;
        t.extend_from_slice(&n16.to_le_bytes());
        t.extend_from_slice(&n16.to_le_bytes());
        t.extend_from_slice(&(if cd_size >= z { ZIP64_MAGIC as u32 } else { cd_size as u32 }).to_le_bytes());
        t.extend_from_slice(&(if cd_offset >= z { ZIP64_MAGIC as u32 } else { cd_offset as u32 }).to_le_bytes());
        t.extend_from_slice(&0u16.to_le_bytes());
        self.put(&t)?;
        self.out.flush()?;
        Ok(self.out)
    }
}

/// An entry of a zip's central directory.
#[derive(Clone, Debug)]
pub struct ZipDirEntry {
    pub name: String,
    pub method: u16,
    pub csize: u64,
    pub usize_: u64,
    pub offset: u64,
}

/// The central directory of a zip file.
pub fn zip_directory<R: Read + Seek>(f: &mut R) -> Res<Vec<ZipDirEntry>> {
    let u16_at = |b: &[u8], i: usize| u16::from_le_bytes([b[i], b[i + 1]]);
    let u32_at = |b: &[u8], i: usize| u32::from_le_bytes(b[i..i + 4].try_into().unwrap());
    let u64_at = |b: &[u8], i: usize| u64::from_le_bytes(b[i..i + 8].try_into().unwrap());
    let len = f.seek(SeekFrom::End(0))?;
    let tail_len = len.min(22 + 65535 + 20);
    f.seek(SeekFrom::Start(len - tail_len))?;
    let mut tail = vec![0u8; tail_len as usize];
    f.read_exact(&mut tail)?;
    let eocd = (0..tail.len().saturating_sub(21)).rev().find(|&i| tail[i..i + 4] == 0x06054b50u32.to_le_bytes()).ok_or("not a zip file (no end of central directory record)")?;
    let mut count = u16_at(&tail, eocd + 10) as u64;
    let mut cd_size = u32_at(&tail, eocd + 12) as u64;
    let mut cd_offset = u32_at(&tail, eocd + 16) as u64;
    if eocd >= 20 && tail[eocd - 20..eocd - 16] == 0x07064b50u32.to_le_bytes() {
        let z64 = u64_at(&tail, eocd - 20 + 8);
        f.seek(SeekFrom::Start(z64))?;
        let mut r = [0u8; 56];
        f.read_exact(&mut r)?;
        if r[0..4] != 0x06064b50u32.to_le_bytes() { return Err("bad Zip64 end of central directory record".into()); }
        count = u64_at(&r, 32);
        cd_size = u64_at(&r, 40);
        cd_offset = u64_at(&r, 48);
    }
    f.seek(SeekFrom::Start(cd_offset))?;
    let mut cd = vec![0u8; cd_size as usize];
    f.read_exact(&mut cd)?;
    let mut out = Vec::new();
    let mut p = 0usize;
    for _ in 0..count {
        if p + 46 > cd.len() || cd[p..p + 4] != 0x02014b50u32.to_le_bytes() { return Err("bad zip central directory".into()); }
        let method = u16_at(&cd, p + 10);
        let mut csize = u32_at(&cd, p + 20) as u64;
        let mut usize_ = u32_at(&cd, p + 24) as u64;
        let (nlen, xlen, clen) = (u16_at(&cd, p + 28) as usize, u16_at(&cd, p + 30) as usize, u16_at(&cd, p + 32) as usize);
        let mut offset = u32_at(&cd, p + 42) as u64;
        if p + 46 + nlen + xlen + clen > cd.len() { return Err("bad zip central directory".into()); }
        let name = String::from_utf8_lossy(&cd[p + 46..p + 46 + nlen]).into_owned();
        let extra = &cd[p + 46 + nlen..p + 46 + nlen + xlen];
        let mut x = 0usize;
        while x + 4 <= extra.len() {
            let (id, sz) = (u16_at(extra, x), u16_at(extra, x + 2) as usize);
            if id == 1 && x + 4 + sz <= extra.len() {
                let mut q = x + 4;
                let mut take = |field: &mut u64| {
                    if *field == ZIP64_MAGIC && q + 8 <= x + 4 + sz {
                        *field = u64_at(extra, q);
                        q += 8;
                    }
                };
                take(&mut usize_);
                take(&mut csize);
                take(&mut offset);
            }
            x += 4 + sz;
        }
        out.push(ZipDirEntry { name, method, csize, usize_, offset });
        p += 46 + nlen + xlen + clen;
    }
    Ok(out)
}

/// Copies the uncompressed content of a zip entry to `dest`.
pub fn zip_extract<R: Read + Seek>(f: &mut R, e: &ZipDirEntry, dest: &mut dyn Write) -> Res<()> {
    f.seek(SeekFrom::Start(e.offset))?;
    let mut h = [0u8; 30];
    f.read_exact(&mut h)?;
    if h[0..4] != 0x04034b50u32.to_le_bytes() { return Err(format!("bad zip local header of {}", e.name).into()); }
    let skip = u16::from_le_bytes([h[26], h[27]]) as i64 + u16::from_le_bytes([h[28], h[29]]) as i64;
    f.seek(SeekFrom::Current(skip))?;
    let mut data = BufReader::with_capacity(1 << 16, f.take(e.csize));
    let n = match e.method {
        0 => std::io::copy(&mut data, dest)?,
        8 => std::io::copy(&mut flate2::read::DeflateDecoder::new(data), dest)?,
        m => return Err(format!("zip entry {} uses the unsupported compression method {m}", e.name).into()),
    };
    if n != e.usize_ { return Err(format!("zip entry {} is truncated ({n} of {} bytes)", e.name, e.usize_).into()); }
    Ok(())
}

// ------------------------------------------------------------------------------------------------------------
// temporary directory
// ------------------------------------------------------------------------------------------------------------

/// A directory that is removed when the value is dropped.
pub struct TempDir {
    path: PathBuf,
}

impl TempDir {
    pub fn new(prefix: &str) -> Res<TempDir> {
        static COUNTER: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
        let nanos = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_nanos()).unwrap_or(0);
        for _ in 0..100 {
            let n = COUNTER.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            let path = std::env::temp_dir().join(format!("{prefix}{}-{nanos:x}-{n}", std::process::id()));
            match std::fs::create_dir(&path) {
                Ok(()) => return Ok(TempDir { path }),
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(format!("Unable to create temp directory {}: {e}", path.display()).into()),
            }
        }
        Err("Unable to create a temp directory".into())
    }
    pub fn path(&self) -> &Path { &self.path }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.path);
    }
}

// ------------------------------------------------------------------------------------------------------------
// reference.dict
// ------------------------------------------------------------------------------------------------------------

/// `SAMSequenceDictionaryCodec.encode` of the dictionary next to a FASTA: `@HD VN:1.6` and the `@SQ` lines with
/// `SN` and `LN` first and the other attributes in the order of the file. Without a `.dict` file (which GATK
/// requires) the lines are made from the names and lengths of the index.
pub fn encode_reference_dictionary(dict_text: Option<&str>, dict: &SeqDict) -> String {
    let mut out = String::from("@HD\tVN:1.6\n");
    let mut lines: HashMap<&str, Vec<(&str, &str)>> = HashMap::new();
    if let Some(text) = dict_text {
        for l in text.lines().filter(|l| l.starts_with("@SQ\t")) {
            let fields: Vec<(&str, &str)> = l.split('\t').skip(1).filter_map(|f| f.split_once(':')).collect();
            if let Some(&(_, name)) = fields.iter().find(|f| f.0 == "SN") { lines.insert(name, fields); }
        }
    }
    for (name, len) in dict.names.iter().zip(&dict.lengths) {
        out.push_str(&format!("@SQ\tSN:{name}\tLN:{len}"));
        if let Some(fields) = lines.get(name.as_str()) {
            for (k, v) in fields.iter().filter(|f| f.0 != "SN" && f.0 != "LN") {
                out.push_str(&format!("\t{k}:{v}"));
            }
        }
        out.push('\n');
    }
    out
}

/// Names and lengths of the `@SQ` lines of a SAM header text.
pub fn parse_dictionary(text: &str) -> SeqDict {
    let mut d = SeqDict { names: Vec::new(), lengths: Vec::new() };
    for l in text.lines().filter(|l| l.starts_with("@SQ")) {
        let (mut name, mut len) = (None, 0i64);
        for f in l.split('\t').skip(1) {
            if let Some(v) = f.strip_prefix("SN:") { name = Some(v.to_string()); }
            if let Some(v) = f.strip_prefix("LN:") { len = v.parse().unwrap_or(0); }
        }
        if let Some(n) = name {
            d.names.push(n);
            d.lengths.push(len);
        }
    }
    d
}

// ------------------------------------------------------------------------------------------------------------
// STRTableFileBuilder
// ------------------------------------------------------------------------------------------------------------

/// `STRTableFileBuilder`: collects the sampled sites in a staging directory and zips it.
pub struct StrTableBuilder {
    dir: TempDir,
    max_period: usize,
    max_repeat_length: usize,
    dict: SeqDict,
    decimation: DecimationTable,
    annotations: Vec<(String, String)>,
    sites: BufWriter<std::fs::File>,
    index: BufWriter<std::fs::File>,
    text: Option<BufWriter<std::fs::File>>,
    offset: i64,
    last_chr: i32,
    last_entry_offset: i64,
    seen_chr: std::collections::HashSet<i32>,
    emitted: Vec<Vec<i64>>,
    total: Vec<Vec<i64>>,
    pub records: u64,
}

impl StrTableBuilder {
    /// `STRTableFileBuilder.newInstance`; `dictionary_text` is the content of `reference.dict`.
    pub fn new(dict: SeqDict, dictionary_text: &str, decimation: DecimationTable, generate_text: bool, max_period: usize, max_repeat_length: usize) -> Res<StrTableBuilder> {
        if max_period < 1 { return Err("max period must be positive".into()); }
        if max_repeat_length < 1 { return Err("max repeat length must be positive".into()); }
        let dir = TempDir::new("STRTableFileBuilder")?;
        let create = |name: &str| -> Res<BufWriter<std::fs::File>> {
            Ok(BufWriter::with_capacity(1 << 16, std::fs::File::create(dir.path().join(name)).map_err(|e| format!("cannot write {name} in {}: {e}", dir.path().display()))?))
        };
        let sites = create(SITES_FILE_NAME)?;
        let index = create(SITES_INDEX_FILE_NAME)?;
        let text = if generate_text {
            let mut w = create(SITES_TEXT_FILE_NAME)?;
            w.write_all(b"chridx\tchrid\tstart\tend\tperiod\tmask\tmask_bin\tlength_bp\tlength_rp\n")?;
            Some(w)
        } else {
            None
        };
        std::fs::write(dir.path().join(REF_DICTIONARY_FILE_NAME), dictionary_text)?;
        std::fs::write(dir.path().join(DECIMATION_TABLE_FILE_NAME), decimation.print())?;
        Ok(StrTableBuilder {
            dir, max_period, max_repeat_length, dict, decimation, annotations: Vec::new(), sites, index, text, offset: 0, last_chr: -1, last_entry_offset: 0,
            seen_chr: Default::default(), emitted: vec![vec![0; max_repeat_length + 1]; max_period + 1], total: vec![vec![0; max_repeat_length + 1]; max_period + 1], records: 0,
        })
    }

    /// `annotate(name, value)`: a `# name = value` line of the summary (a later value replaces an earlier one).
    pub fn annotate(&mut self, name: &str, value: &str) {
        match self.annotations.iter_mut().find(|a| a.0 == name) {
            Some(a) => a.1 = value.to_string(),
            None => self.annotations.push((name.to_string(), value.to_string())),
        }
    }

    /// `decimate(period, repeatLength)`: counts a site that is not written.
    #[inline]
    pub fn decimate(&mut self, period: usize, repeats: usize) {
        self.total[period.min(self.max_period)][repeats.min(self.max_repeat_length)] += 1;
    }

    /// `emit(locus)`
    pub fn emit(&mut self, locus: &Locus) -> Res<()> {
        let len = *self.dict.lengths.get(locus.chr as usize).ok_or("the locus chr idx is out of range")?;
        if locus.start < 1 { return Err("the start coordinate must be positive".into()); }
        if locus.end() > len { return Err("the end position is beyond the seq's end".into()); }
        let (p, r) = ((locus.period() as usize).min(self.max_period), (locus.repeats() as usize).min(self.max_repeat_length));
        self.total[p][r] += 1;
        self.emitted[p][r] += 1;
        // DragstrLocusUtils.binaryWriter: an index entry at the first site of a contig and then every 64 KiB
        if self.last_chr != locus.chr {
            if !self.seen_chr.insert(locus.chr) {
                return Err(format!("cannot index the output when not sorted; chromosome index {} appears in more than one piece ", locus.chr).into());
            }
            self.last_chr = locus.chr;
            self.write_index_entry(locus)?;
        } else if self.offset - self.last_entry_offset >= INDEX_BYTE_INTERVAL {
            self.write_index_entry(locus)?;
        }
        self.sites.write_all(&locus.to_bytes())?;
        self.offset += LOCUS_BYTES as i64;
        self.records += 1;
        if let Some(t) = &mut self.text {
            let mask_bin = format!("{:b}", locus.mask as u64);
            writeln!(t, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", locus.chr, self.dict.names[locus.chr as usize], locus.start, locus.start + locus.length as i64 - 1, locus.period(), locus.mask,
                     mask_bin, locus.length, locus.length as i32 / locus.period())?;
        }
        Ok(())
    }

    fn write_index_entry(&mut self, locus: &Locus) -> Res<()> {
        self.index.write_all(&self.last_chr.to_be_bytes())?;
        self.index.write_all(&(locus.start as i32).to_be_bytes())?;
        self.index.write_all(&self.offset.to_be_bytes())?;
        self.last_entry_offset = self.offset;
        Ok(())
    }

    /// `writeSummary()` as text.
    pub fn summary(&self) -> String {
        use m2_filter::jmath;
        let bar = "##########################################################################################\n";
        let mut s = String::from(bar);
        s.push_str("# STRTableSummary\n# ---------------------------------------\n");
        s.push_str(&format!("# maxPeriod = {}\n# maxRepeatLength = {}\n", self.max_period, self.max_repeat_length));
        for (k, v) in &self.annotations { s.push_str(&format!("# {k} = {v}\n")); }
        s.push_str(bar);
        s.push_str("period\trepeatLength\ttotalCounts\temittedCounts\tintendedDecimation\tactualDecimation\n");
        // MathUtils.INV_LOG_2 = 1.0 / Math.log(2.0)
        let inv_log_2 = 1.0 / jmath::log(2.0);
        for period in 1..=self.max_period {
            for repeats in (if period == 1 { 1 } else { 2 })..=self.max_repeat_length {
                let (total, emitted) = (self.total[period][repeats], self.emitted[period][repeats]);
                let actual = if total > 0 { inv_log_2 * (jmath::log(total as f64) - jmath::log(emitted as f64)) } else { 0.0 };
                // Math.round(actualDecimation * 100) / 100.0
                let rounded = jmath::round(actual * 100.0) as f64 / 100.0;
                s.push_str(&format!("{period}\t{repeats}\t{total}\t{emitted}\t{}\t{}\n", self.decimation.decimation_bit(period, repeats), jmath::double_to_string(rounded)));
            }
        }
        s
    }

    /// `store(path)`: flushes the staging files, writes the summary and zips the directory to `path`.
    pub fn store(mut self, path: &Path) -> Res<()> {
        self.sites.flush()?;
        self.index.flush()?;
        if let Some(t) = &mut self.text { t.flush()?; }
        std::fs::write(self.dir.path().join(SUMMARY_FILE_NAME), self.summary())?;
        let out = std::fs::File::create(path).map_err(|e| format!("A USER ERROR has occurred: Couldn't write file {}: {e}", path.display()))?;
        let mut zip = ZipWriter::new(BufWriter::with_capacity(1 << 16, out));
        // GATK zips `File.listFiles()` in the order the file system gives; this is the order ext4 gave in the reference runs
        let mut names = vec![SITES_FILE_NAME, SITES_INDEX_FILE_NAME, SUMMARY_FILE_NAME, REF_DICTIONARY_FILE_NAME, DECIMATION_TABLE_FILE_NAME];
        if self.text.is_some() { names.insert(2, SITES_TEXT_FILE_NAME); }
        for name in names {
            let mut f = std::fs::File::open(self.dir.path().join(name))?;
            zip.add(name, &mut f).map_err(|e| format!("problems flushing the str-table-file content from {} to {}: {e}", self.dir.path().display(), path.display()))?;
        }
        zip.finish().map_err(|e| format!("problems flushing the str-table-file content from {} to {}: {e}", self.dir.path().display(), path.display()))?;
        Ok(())
    }
}

// ------------------------------------------------------------------------------------------------------------
// STRTableFile
// ------------------------------------------------------------------------------------------------------------

/// `DragstrLocusUtils.BinaryTableIndex`
#[derive(Clone, Debug, Default)]
pub struct BinaryTableIndex {
    /// per contig index: (position, offset) in file order
    entries: HashMap<i32, Vec<(i32, i64)>>,
}

impl BinaryTableIndex {
    pub fn load(bytes: &[u8]) -> BinaryTableIndex {
        let mut entries: HashMap<i32, Vec<(i32, i64)>> = HashMap::new();
        // a truncated last record ends the stream (EOFException)
        for r in bytes.chunks_exact(16) {
            let chr = i32::from_be_bytes(r[0..4].try_into().unwrap());
            let pos = i32::from_be_bytes(r[4..8].try_into().unwrap());
            let offset = i64::from_be_bytes(r[8..16].try_into().unwrap());
            entries.entry(chr).or_default().push((pos, offset));
        }
        BinaryTableIndex { entries }
    }

    /// `offset(chrIdx, start, end)`: where to start reading for the sites of an interval; -1 if there are none.
    pub fn offset(&self, chr: i32, start: i32, end: i32) -> i64 {
        let Some(e) = self.entries.get(&chr).filter(|e| !e.is_empty()) else { return -1 };
        if e[0].0 > end { return -1; }
        let (mut i, mut j) = (0usize, e.len() - 1);
        while i < j {
            let k = (i + j) / 2;
            let cand = e[k];
            if cand.0 < start {
                i = (k + 1).min(j);
            } else if cand.0 > start {
                j = k.saturating_sub(1).max(i);
            } else {
                return cand.1;
            }
        }
        while i > 0 && e[i].0 > start { i -= 1; }
        e[i].1
    }
}

/// `STRTableFile`: an STR table zip unpacked into a temporary directory.
pub struct StrTable {
    dir: TempDir,
    pub dictionary: SeqDict,
    pub decimation: DecimationTable,
    index: BinaryTableIndex,
}

impl StrTable {
    /// `STRTableFile.open(path)`
    pub fn open(path: &Path) -> Res<StrTable> {
        let local = match path.to_str().filter(|s| m2_core::remote::is_remote(s)) {
            Some(url) => m2_core::remote::localize(url).map_err(|e| format!("issues loading str-table-file at {url}: {e}"))?,
            None => path.to_path_buf(),
        };
        let fail = |e: Box<dyn std::error::Error + Send + Sync>| -> Box<dyn std::error::Error + Send + Sync> { format!("issues loading str-table-file at {}: {e}", path.display()).into() };
        let mut f = std::fs::File::open(&local).map_err(|e| fail(err(e)))?;
        let directory = zip_directory(&mut f).map_err(fail)?;
        let dir = TempDir::new("STRTableFile")?;
        let mut small: HashMap<&str, Vec<u8>> = HashMap::new();
        for name in [SITES_FILE_NAME, SITES_INDEX_FILE_NAME, REF_DICTIONARY_FILE_NAME, DECIMATION_TABLE_FILE_NAME] {
            // the last entry of a name is the one an unzip leaves behind
            let Some(e) = directory.iter().rev().find(|e| e.name == name) else {
                return Err(format!("missing files in the str-table zip: e.g. {name}").into());
            };
            if name == SITES_FILE_NAME {
                let mut w = BufWriter::with_capacity(1 << 16, std::fs::File::create(dir.path().join(name))?);
                zip_extract(&mut f, e, &mut w).map_err(fail)?;
                w.flush()?;
            } else {
                let mut v = Vec::with_capacity(e.usize_ as usize);
                zip_extract(&mut f, e, &mut v).map_err(fail)?;
                small.insert(name, v);
            }
        }
        let dictionary = parse_dictionary(&String::from_utf8_lossy(&small[REF_DICTIONARY_FILE_NAME]));
        let decimation = DecimationTable::from_text(&String::from_utf8_lossy(&small[DECIMATION_TABLE_FILE_NAME]), DECIMATION_TABLE_FILE_NAME)?;
        let index = BinaryTableIndex::load(&small[SITES_INDEX_FILE_NAME]);
        Ok(StrTable { dir, dictionary, decimation, index })
    }

    /// `locusReader(interval)`: the sites of contig `chr` (index in the table's dictionary) that start in
    /// `[start, end]`, as GATK reads them: from the index entry at or before `start` until the first site of
    /// another contig or with a start beyond `end`.
    pub fn locus_reader(&self, chr: i32, start: i32, end: i32) -> Res<LocusReader> {
        let offset = self.index.offset(chr, start, end);
        if offset < 0 { return Ok(LocusReader { input: None, chr, start: start as i64, end: end as i64 }); }
        let mut f = std::fs::File::open(self.dir.path().join(SITES_FILE_NAME))?;
        f.seek(SeekFrom::Start(offset as u64))?;
        Ok(LocusReader { input: Some(BufReader::with_capacity(1 << 16, f)), chr, start: start as i64, end: end as i64 })
    }

    /// `locusReader()`: every site of the table.
    pub fn all_loci(&self) -> Res<Vec<Locus>> {
        let bytes = std::fs::read(self.dir.path().join(SITES_FILE_NAME))?;
        bytes.chunks_exact(LOCUS_BYTES).map(|c| {
            let l = Locus::raw_from_bytes(c.try_into().unwrap());
            Locus::make(l.chr, l.start, l.period, l.length, l.mask)
        }).collect()
    }
}

/// The sites of one interval (`DragstrLocusUtils.binaryReader(path, index, chrIdx, start, end)`).
pub struct LocusReader {
    input: Option<BufReader<std::fs::File>>,
    chr: i32,
    start: i64,
    end: i64,
}

impl LocusReader {
    pub fn next_locus(&mut self) -> Res<Option<Locus>> {
        let Some(input) = &mut self.input else { return Ok(None) };
        let mut b = [0u8; LOCUS_BYTES];
        loop {
            match input.read_exact(&mut b) {
                Ok(()) => {}
                Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => {
                    self.input = None;
                    return Ok(None);
                }
                Err(e) => return Err(err(e)),
            }
            let l = Locus::raw_from_bytes(&b);
            if l.chr != self.chr || l.start > self.end {
                self.input = None;
                return Ok(None);
            }
            if l.start >= self.start {
                return Locus::make(l.chr, l.start, l.period, l.length, l.mask).map(Some);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn decimation_table() {
        let t = DecimationTable::new("default").unwrap();
        assert_eq!(t.print(), "0\n0\t10\t10\t9\t8\t7\t5\t3\t1\t0\n0\t0\t9\t6\t3\t0\n0\t0\t8\t4\t1\t0\n0\t0\t6\t0\n0\t0\t5\t0\n0\t0\t4\t0\n0\t0\t1\t0\n0\n");
        assert_eq!(t.decimation_bit(1, 1), 10);
        assert_eq!(t.decimation_bit(1, 30), 0);
        assert_eq!(t.decimation_bit(12, 1), 0);
        // period 1, 1 repeat: one site in 1024
        assert!(!t.decimate(0, 1, 1));
        assert!(t.decimate(1, 1, 1));
        assert!(t.decimate(1023, 1, 1));
        assert!(!t.decimate(1024, 1, 1));
        // beyond the matrix nothing is dropped
        assert!(!t.decimate(5, 1, 10));
        assert!(!t.decimate(5, 9, 2));
        assert!(!t.decimate(5, 8, 2));
        let n = DecimationTable::new("NONE").unwrap();
        assert_eq!(n.print(), "0\n");
        assert!(!n.decimate(7, 1, 1));
        // the round trip through decimation.txt
        assert_eq!(DecimationTable::from_text(&t.print(), "x").unwrap().matrix, t.matrix);
        // comments, blank lines, runs of blanks; a leading blank gives an empty first value as in Java's split
        let p = DecimationTable::from_text("# c\n\n0\n0  3\t2\n", "x").unwrap();
        assert_eq!(p.matrix, vec![vec![0], vec![0, 3, 2]]);
        assert!(DecimationTable::from_text(" 1 2\n", "x").unwrap_err().to_string().contains("not a valid double literal"));
        assert!(DecimationTable::from_text("1 -2\n", "x").unwrap_err().to_string().contains("negatives are not allowed"));
        assert!(DecimationTable::from_text("# nothing\n", "x").unwrap().is_empty());
        // int shifts wrap at 32
        let w = DecimationTable::from_text("0\n0 32 31\n", "x").unwrap();
        assert_eq!(w.mask[1], vec![0, 0, i32::MAX as i64]);
    }

    #[test]
    fn locus_bytes_round_trip() {
        let l = Locus::make(3, 123_456_789_012, 7, 300, -5).unwrap();
        let b = l.to_bytes();
        assert_eq!(b.len(), 23);
        assert_eq!(Locus::raw_from_bytes(&b), l);
        assert_eq!(l.end(), 123_456_789_311);
        assert_eq!(l.repeats(), 42);
        assert!(Locus::make(0, 0, 1, 1, 0).is_err());
        assert!(Locus::make(0, 1, 1, -3, 0).is_err());
    }

    #[test]
    fn index_offsets() {
        let mut bytes = Vec::new();
        for (chr, pos, off) in [(0i32, 10i32, 0i64), (0, 500, 230), (0, 900, 460), (2, 5, 690)] {
            bytes.extend_from_slice(&chr.to_be_bytes());
            bytes.extend_from_slice(&pos.to_be_bytes());
            bytes.extend_from_slice(&off.to_be_bytes());
        }
        let ix = BinaryTableIndex::load(&bytes);
        assert_eq!(ix.offset(1, 1, 100), -1);
        assert_eq!(ix.offset(0, 1, 5), -1);
        assert_eq!(ix.offset(0, 1, 50), 0);
        assert_eq!(ix.offset(0, 500, 600), 230);
        assert_eq!(ix.offset(0, 600, 700), 230);
        assert_eq!(ix.offset(0, 950, 990), 460);
        assert_eq!(ix.offset(2, 1, 100), 690);
    }

    fn zip_round_trip(zip64_from: u64) {
        let big: Vec<u8> = (0..200_000u32).flat_map(|i| (i % 251).to_le_bytes()).collect();
        let mut z = ZipWriter::new(std::io::Cursor::new(Vec::new())).with_zip64_from(zip64_from);
        z.add("a.txt", &mut &b"hello\n"[..]).unwrap();
        z.add("big.bin", &mut &big[..]).unwrap();
        z.add("empty", &mut &b""[..]).unwrap();
        let mut c = z.finish().unwrap();
        let dir = zip_directory(&mut c).unwrap();
        assert_eq!(dir.iter().map(|e| e.name.as_str()).collect::<Vec<_>>(), ["a.txt", "big.bin", "empty"]);
        assert_eq!(dir[1].usize_, big.len() as u64);
        for (e, want) in dir.iter().zip([&b"hello\n"[..], &big[..], &b""[..]]) {
            let mut v = Vec::new();
            zip_extract(&mut c, e, &mut v).unwrap();
            assert_eq!(v, want);
        }
    }

    #[test]
    fn zip_classic_and_zip64() {
        zip_round_trip(ZIP64_MAGIC);
        // Zip64 data descriptors, extra fields and end records
        zip_round_trip(1000);
        zip_round_trip(1);
    }

    #[test]
    fn dos_time() {
        // 2026-12-24 19:13:44 UTC
        let (t, d) = dos_time_date(1_798_139_624);
        assert_eq!((d >> 9) + 1980, 2026);
        assert_eq!((d >> 5) & 15, 12);
        assert_eq!(d & 31, 24);
        assert_eq!((t >> 11, (t >> 5) & 63, (t & 31) * 2), (19, 13, 44));
    }

    #[test]
    fn dictionary_text() {
        let d = SeqDict { names: vec!["20".into(), "21".into()], lengths: vec![100, 50] };
        let text = "@HD\tVN:1.5\tSO:unsorted\n@SQ\tLN:100\tSN:20\tM5:abc\tUR:file:/x\n@SQ\tSN:21\tLN:50\n";
        assert_eq!(encode_reference_dictionary(Some(text), &d), "@HD\tVN:1.6\n@SQ\tSN:20\tLN:100\tM5:abc\tUR:file:/x\n@SQ\tSN:21\tLN:50\n");
        assert_eq!(encode_reference_dictionary(None, &d), "@HD\tVN:1.6\n@SQ\tSN:20\tLN:100\n@SQ\tSN:21\tLN:50\n");
        let p = parse_dictionary(&encode_reference_dictionary(Some(text), &d));
        assert_eq!((p.names, p.lengths), (d.names, d.lengths));
    }
}
