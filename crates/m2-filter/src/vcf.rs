//! A small in-memory VCF text model with the htsjdk semantics FilterMutectCalls relies on
//! (`AbstractVCFCodec.parseInfo` / `createGenotypeMap`, `CommonInfo.getAttributeAs*`, GATK
//! `VariantContextGetters`, `VCFEncoder` INFO re-encoding, `VCFHeader` sorted header output).
//!
//! Records keep their original columns; on output only FILTER and INFO are rewritten (INFO keys sorted as
//! the `TreeMap` in `VCFEncoder.write`), so every untouched field is preserved byte for byte.

use std::collections::{HashMap, HashSet};
use std::io::{self, BufRead, BufReader, Read, Write};
use std::path::Path;

pub type Res<T> = Result<T, Box<dyn std::error::Error + Send + Sync>>;

/// Opens a possibly gzip/bgzip-compressed text file.
pub fn open_text(path: &Path) -> io::Result<Box<dyn BufRead>> {
    let mut f = std::fs::File::open(path).map_err(|e| io::Error::new(e.kind(), format!("{}: {e}", path.display())))?;
    let mut magic = [0u8; 2];
    let n = f.read(&mut magic)?;
    use std::io::Seek;
    f.seek(io::SeekFrom::Start(0))?;
    if n == 2 && magic == [0x1f, 0x8b] {
        Ok(Box::new(BufReader::with_capacity(1 << 16, flate2::read::MultiGzDecoder::new(f))))
    } else {
        Ok(Box::new(BufReader::with_capacity(1 << 16, f)))
    }
}

/// Block-gzip (BGZF) writer, so that `.vcf.gz` outputs can be indexed with tabix like GATK's.
struct BgzfWriter<W: Write> {
    inner: Option<W>,
    buf: Vec<u8>,
}

const BGZF_BLOCK_INPUT: usize = 0xff00;

impl<W: Write> BgzfWriter<W> {
    fn write_block(inner: &mut W, data: &[u8]) -> io::Result<()> {
        let mut enc = flate2::write::DeflateEncoder::new(Vec::with_capacity(data.len() / 2 + 64), flate2::Compression::default());
        enc.write_all(data)?;
        let compressed = enc.finish()?;
        let mut crc = flate2::Crc::new();
        crc.update(data);
        let bsize = compressed.len() + 25; // total block size - 1
        if bsize > 0xffff {
            return Err(io::Error::new(io::ErrorKind::Other, "BGZF block too large"));
        }
        inner.write_all(&[0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, b'B', b'C', 2, 0])?;
        inner.write_all(&(bsize as u16).to_le_bytes())?;
        inner.write_all(&compressed)?;
        inner.write_all(&crc.sum().to_le_bytes())?;
        inner.write_all(&(data.len() as u32).to_le_bytes())
    }

    fn finish(&mut self) -> io::Result<()> {
        if let Some(mut inner) = self.inner.take() {
            if !self.buf.is_empty() {
                Self::write_block(&mut inner, &self.buf)?;
                self.buf.clear();
            }
            Self::write_block(&mut inner, &[])?; // the BGZF end-of-file marker is an empty block
            inner.flush()?;
        }
        Ok(())
    }
}

impl<W: Write> Write for BgzfWriter<W> {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        self.buf.extend_from_slice(data);
        while self.buf.len() >= BGZF_BLOCK_INPUT {
            let rest = self.buf.split_off(BGZF_BLOCK_INPUT);
            Self::write_block(self.inner.as_mut().expect("write after finish"), &self.buf)?;
            self.buf = rest;
        }
        Ok(data.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

impl<W: Write> Drop for BgzfWriter<W> {
    fn drop(&mut self) {
        let _ = self.finish();
    }
}

/// Creates a text output; `.gz`/`.bgz` names are written block-gzipped (BGZF).
pub fn create_text(path: &Path) -> io::Result<Box<dyn Write>> {
    let f = std::fs::File::create(path).map_err(|e| io::Error::new(e.kind(), format!("{}: {e}", path.display())))?;
    let name = path.to_string_lossy();
    if name.ends_with(".gz") || name.ends_with(".bgz") {
        Ok(Box::new(BgzfWriter { inner: Some(io::BufWriter::new(f)), buf: Vec::with_capacity(BGZF_BLOCK_INPUT + 4096) }))
    } else {
        Ok(Box::new(io::BufWriter::with_capacity(1 << 16, f)))
    }
}

/// `Double.parseDouble` for the strings found in VCF fields (leading/trailing whitespace is trimmed as Java does).
pub fn parse_java_double(s: &str) -> Option<f64> {
    let t = s.trim();
    match t {
        "NaN" | "+NaN" | "-NaN" => Some(f64::NAN),
        "Infinity" | "+Infinity" => Some(f64::INFINITY),
        "-Infinity" => Some(f64::NEG_INFINITY),
        _ => {
            let t = t.strip_suffix(['d', 'D', 'f', 'F']).unwrap_or(t);
            // Rust also accepts "inf"/"nan"/"infinity", which Java rejects
            if t.is_empty() || t.chars().any(|c| !(c.is_ascii_digit() || matches!(c, '.' | '-' | '+' | 'e' | 'E'))) {
                return None;
            }
            t.parse::<f64>().ok()
        }
    }
}

#[derive(Clone, Debug)]
pub struct InfoMeta {
    pub is_flag: bool,
    /// `Number=0`
    pub count_is_zero: bool,
}

#[derive(Clone, Debug, Default)]
pub struct VcfHeader {
    /// all `##` lines of the input, in input order (including `##fileformat`)
    pub meta_lines: Vec<String>,
    /// the `#CHROM` line
    pub chrom_line: String,
    pub samples: Vec<String>,
    pub info: HashMap<String, InfoMeta>,
}

impl VcfHeader {
    /// Values of all unstructured `##key=value` lines with the given key, in input order.
    pub fn values_of(&self, key: &str) -> Vec<String> {
        let prefix = format!("##{key}=");
        self.meta_lines.iter().filter_map(|l| l.strip_prefix(&prefix).map(|v| v.to_string())).collect()
    }

    pub fn parse_info_line(&mut self, line: &str) {
        let Some(body) = line.strip_prefix("##INFO=<") else { return };
        let mut id = None;
        let mut number = None;
        let mut typ = None;
        // ID, Number and Type precede the quoted Description in every htsjdk-written line
        for part in body.split(',') {
            if let Some(v) = part.strip_prefix("ID=") {
                id.get_or_insert(v.trim_end_matches('>').to_string());
            } else if let Some(v) = part.strip_prefix("Number=") {
                number.get_or_insert(v.trim_end_matches('>').to_string());
            } else if let Some(v) = part.strip_prefix("Type=") {
                typ.get_or_insert(v.trim_end_matches('>').to_string());
            } else if part.starts_with("Description=") {
                break;
            }
        }
        if let Some(id) = id {
            self.info.insert(id, InfoMeta { is_flag: typ.as_deref() == Some("Flag"), count_is_zero: number.as_deref() == Some("0") });
        }
    }
}

/// One sample column, decoded as `AbstractVCFCodec.createGenotypeMap` does.
#[derive(Clone, Debug, Default)]
pub struct Genotype {
    pub sample: String,
    /// GT allele indices; `None` = no-call (`.`). Empty when there is no GT key.
    pub gt: Vec<Option<usize>>,
    pub ad: Option<Vec<i32>>,
    /// extended attributes (everything except GT, AD, DP, GQ, PL, FT) with non-missing values
    pub attrs: Vec<(String, String)>,
}

impl Genotype {
    pub fn attr(&self, key: &str) -> Option<&str> {
        self.attrs.iter().find(|(k, _)| k == key).map(|(_, v)| v.as_str())
    }

    /// `Genotype.isHomRef()`
    pub fn is_hom_ref(&self) -> bool {
        !self.gt.is_empty() && self.gt.iter().all(|a| *a == Some(0))
    }

    /// `VariantContextGetters.getAttributeAsDoubleArray(g, key, () -> default, missing)`
    pub fn attr_as_double_array(&self, key: &str, default: Option<&[f64]>, missing: f64) -> Res<Option<Vec<f64>>> {
        match self.attr(key) {
            None => Ok(default.map(|d| d.to_vec())),
            Some(v) => Ok(Some(string_to_double_array(v, key, missing)?)),
        }
    }

    /// `VariantContextGetters.getAttributeAsIntArray(g, key, () -> null, missing)`
    pub fn attr_as_int_array(&self, key: &str, missing: i32) -> Res<Option<Vec<i32>>> {
        match self.attr(key) {
            None => Ok(None),
            Some(v) => Ok(Some(string_to_int_array(v, key, missing)?)),
        }
    }
}

fn string_to_double_array(v: &str, key: &str, missing: f64) -> Res<Vec<f64>> {
    v.trim()
        .split(',')
        .map(|s| if s == "." { Ok(missing) } else { parse_java_double(s).ok_or_else(|| format!("annotation '{key}' contains a non-double value '{s}'").into()) })
        .collect()
}

fn string_to_int_array(v: &str, key: &str, missing: i32) -> Res<Vec<i32>> {
    v.trim()
        .split(',')
        .map(|s| {
            let s = s.trim();
            if s == "." { Ok(missing) } else { s.parse::<i32>().map_err(|_| format!("annotation '{key}' contains a non-int value '{s}'").into()) }
        })
        .collect()
}

/// A VCF data line.
#[derive(Clone, Debug)]
pub struct Record {
    /// the original tab-separated columns
    pub cols: Vec<String>,
    pub contig: String,
    /// 1-based start
    pub pos: i64,
    /// alleles, reference first (non-symbolic alleles upper-cased as `Allele.create` does)
    pub alleles: Vec<String>,
    /// INFO as htsjdk's attribute map: key -> `Some(value)` or `None` for a flag (`Boolean.TRUE`)
    pub info: Vec<(String, Option<String>)>,
    pub genotypes: Vec<Genotype>,
}

/// `Allele.wouldBeSymbolicAllele`
pub fn is_symbolic(allele: &str) -> bool {
    let b = allele.as_bytes();
    if b.len() <= 1 {
        return false;
    }
    b[0] == b'<' || b[b.len() - 1] == b'>' || b.iter().any(|&c| c == b'[' || c == b']') || b[0] == b'.' || b[b.len() - 1] == b'.'
}

/// `VariantContext.Type` (the values FilterMutectCalls distinguishes)
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum VariantType {
    NoVariation,
    Snp,
    Mnp,
    Indel,
    Symbolic,
    Mixed,
}

impl Record {
    pub fn parse(line: &str, header: &VcfHeader) -> Res<Record> {
        let mut cols: Vec<String> = line.split('\t').map(|s| s.to_string()).collect();
        if cols.len() < 8 {
            return Err(format!("malformed VCF record (fewer than 8 columns): {line}").into());
        }
        // htsjdk reads as many genotype columns as the header has samples
        if !header.samples.is_empty() && cols.len() > 9 + header.samples.len() {
            cols.truncate(9 + header.samples.len());
        }
        let pos: i64 = cols[1].parse().map_err(|_| format!("bad POS in VCF record: {line}"))?;
        let norm = |a: &str| if is_symbolic(a) { a.to_string() } else { a.to_ascii_uppercase() };
        let mut alleles = vec![cols[3].to_ascii_uppercase()];
        if cols[4] != "." {
            alleles.extend(cols[4].split(',').map(norm));
        }
        let info = parse_info(&cols[7], header);
        let mut genotypes = Vec::new();
        if cols.len() > 9 {
            let keys: Vec<&str> = cols[8].split(':').collect();
            for (i, col) in cols[9..].iter().enumerate() {
                let sample = header.samples.get(i).cloned().ok_or_else(|| format!("more sample columns than header samples at {}:{}", cols[0], cols[1]))?;
                let values: Vec<&str> = col.split(':').collect();
                if keys.len() < values.len() {
                    return Err(format!("There are too many keys for the sample {sample}, keys = {}, values = {col}", cols[8]).into());
                }
                let mut g = Genotype { sample, ..Default::default() };
                for (k, key) in keys.iter().enumerate() {
                    if *key == "GT" {
                        if k != 0 {
                            return Err(format!("Saw GT field at position {k}, but it must be at the first position for genotypes when present ({}:{})", cols[0], cols[1]).into());
                        }
                        let v = values.first().copied().unwrap_or(".");
                        for tok in v.split(['/', '|']).filter(|t| !t.is_empty()) {
                            if tok == "." {
                                g.gt.push(None);
                            } else {
                                let idx: usize = tok.parse().map_err(|_| format!("bad GT '{v}' at {}:{}", cols[0], cols[1]))?;
                                if idx >= alleles.len() {
                                    return Err(format!("GT allele index {idx} out of range at {}:{}", cols[0], cols[1]).into());
                                }
                                g.gt.push(Some(idx));
                            }
                        }
                    } else if k >= values.len() || values[k] == "." {
                        // truly missing or the missing value: not added
                    } else if *key == "AD" {
                        g.ad = Some(decode_ints(values[k]).ok_or_else(|| format!("bad AD '{}' at {}:{}", values[k], cols[0], cols[1]))?);
                    } else if matches!(*key, "FT" | "GQ" | "PL" | "GL" | "DP") {
                        // typed core fields; not used by the filters
                    } else {
                        g.attrs.push((key.to_string(), values[k].to_string()));
                    }
                }
                genotypes.push(g);
            }
        }
        Ok(Record { contig: cols[0].clone(), pos, alleles, info, genotypes, cols })
    }

    pub fn n_alleles(&self) -> usize {
        self.alleles.len()
    }

    pub fn reference(&self) -> &str {
        &self.alleles[0]
    }

    pub fn alt_alleles(&self) -> &[String] {
        &self.alleles[1..]
    }

    /// `vc.hasAttribute(key)`
    pub fn has_attribute(&self, key: &str) -> bool {
        self.info.iter().any(|(k, _)| k == key)
    }

    /// The attribute rendered as a comma-joined string (`None` if absent; flags give `"true"`).
    pub fn attribute(&self, key: &str) -> Option<&str> {
        self.info.iter().rev().find(|(k, _)| k == key).map(|(_, v)| v.as_deref().unwrap_or("true"))
    }

    /// `vc.getAttributeAsIntList(key, default)`. A `.` element yields the default (htsjdk would fail on it).
    pub fn attribute_as_int_list(&self, key: &str, default: i32) -> Res<Vec<i32>> {
        match self.attribute(key) {
            None => Ok(Vec::new()),
            Some(v) => v
                .split(',')
                .map(|s| if s == "." { Ok(default) } else { s.parse::<i32>().map_err(|_| format!("INFO annotation '{key}' contains a non-int value '{s}' at {}:{}", self.contig, self.pos).into()) })
                .collect(),
        }
    }

    /// `vc.getAttributeAsInt(key, default)`
    pub fn attribute_as_int(&self, key: &str, default: i32) -> Res<i32> {
        match self.attribute(key) {
            None | Some(".") => Ok(default),
            Some(v) => v.parse::<i32>().map_err(|_| format!("INFO annotation '{key}' contains a non-int value '{v}' at {}:{}", self.contig, self.pos).into()),
        }
    }

    /// `VariantContextGetters.getAttributeAsDoubleArray(vc, key, () -> null, missing)`
    pub fn attribute_as_double_array(&self, key: &str, missing: f64) -> Res<Option<Vec<f64>>> {
        match self.attribute(key) {
            None => Ok(None),
            Some(v) => Ok(Some(string_to_double_array(v, key, missing)?)),
        }
    }

    /// `VariantContext.getType()`
    pub fn variant_type(&self) -> VariantType {
        if self.alleles.len() <= 1 {
            return VariantType::NoVariation;
        }
        let r = self.reference();
        let mut t: Option<VariantType> = None;
        for a in self.alt_alleles() {
            let bt = if is_symbolic(a) {
                VariantType::Symbolic
            } else if a.len() == r.len() {
                if a.len() == 1 { VariantType::Snp } else { VariantType::Mnp }
            } else {
                VariantType::Indel
            };
            match t {
                None => t = Some(bt),
                Some(prev) if prev != bt => return VariantType::Mixed,
                _ => {}
            }
        }
        t.unwrap_or(VariantType::NoVariation)
    }

    pub fn is_snp(&self) -> bool {
        self.variant_type() == VariantType::Snp
    }

    pub fn is_mnp(&self) -> bool {
        self.variant_type() == VariantType::Mnp
    }

    /// `vc.getIndelLengths()`: alt length minus ref length per alt allele; `None` unless INDEL or MIXED.
    pub fn indel_lengths(&self) -> Option<Vec<i32>> {
        match self.variant_type() {
            VariantType::Indel | VariantType::Mixed => Some(self.alt_alleles().iter().map(|a| a.len() as i32 - self.reference().len() as i32).collect()),
            _ => None,
        }
    }

    /// `vc.hasSymbolicAlleles()`
    pub fn has_symbolic_alleles(&self) -> bool {
        self.alleles.iter().any(|a| is_symbolic(a))
    }

    /// Indices (into the alt list) of symbolic alt alleles.
    pub fn symbolic_alt_indices(&self) -> Vec<usize> {
        self.alt_alleles().iter().enumerate().filter(|(_, a)| is_symbolic(a)).map(|(i, _)| i).collect()
    }
}

/// `AbstractVCFCodec.decodeInts`
fn decode_ints(s: &str) -> Option<Vec<i32>> {
    s.split(',').map(|t| t.parse::<i32>().ok()).collect()
}

/// `AbstractVCFCodec.parseInfo`
fn parse_info(field: &str, header: &VcfHeader) -> Vec<(String, Option<String>)> {
    let mut out: Vec<(String, Option<String>)> = Vec::new();
    if field == "." {
        return out;
    }
    for item in field.split(';') {
        let (key, value) = match item.find('=') {
            Some(eq) => {
                let key = &item[..eq];
                let v = &item[eq + 1..];
                if !v.contains(',') && v == "0" && header.info.get(key).is_some_and(|m| m.is_flag) {
                    continue;
                }
                (key, Some(if v.is_empty() { ".".to_string() } else { v.to_string() }))
            }
            None => match header.info.get(item) {
                Some(m) if !m.is_flag => (item, Some(".".to_string())),
                _ => (item, None),
            },
        };
        // HashMap.put semantics: a repeated key replaces the earlier value
        if let Some(e) = out.iter_mut().find(|(k, _)| k == key) {
            e.1 = value;
        } else {
            out.push((key.to_string(), value));
        }
    }
    out
}

/// `VCFEncoder.write` for the INFO column: keys in `TreeMap` (code unit) order; a value is omitted when
/// empty (flags) or when the header declares `Number=0`.
pub fn encode_info(info: &[(String, Option<String>)], header_info: &HashMap<String, InfoMeta>) -> String {
    if info.is_empty() {
        return ".".to_string();
    }
    let mut sorted: Vec<&(String, Option<String>)> = info.iter().collect();
    sorted.sort_by(|a, b| a.0.as_bytes().cmp(b.0.as_bytes()));
    let mut s = String::new();
    for (i, (k, v)) in sorted.into_iter().enumerate() {
        if i > 0 {
            s.push(';');
        }
        s.push_str(k);
        if let Some(v) = v {
            if !v.is_empty() && !header_info.get(k).is_some_and(|m| m.count_is_zero) {
                s.push('=');
                s.push_str(v);
            }
        }
    }
    s
}

/// A fully loaded VCF.
pub struct VcfFile {
    pub header: VcfHeader,
    pub records: Vec<Record>,
}

pub fn read_vcf(path: &Path) -> Res<VcfFile> {
    let mut r = open_text(path)?;
    let mut header = VcfHeader::default();
    let mut records = Vec::new();
    let mut line = String::new();
    let mut seen_chrom = false;
    loop {
        line.clear();
        if r.read_line(&mut line)? == 0 {
            break;
        }
        let l = line.trim_end_matches(['\n', '\r']);
        if l.is_empty() {
            continue;
        }
        if let Some(rest) = l.strip_prefix("##") {
            let _ = rest;
            header.parse_info_line(l);
            header.meta_lines.push(l.to_string());
        } else if l.starts_with('#') {
            header.chrom_line = l.to_string();
            header.samples = l.split('\t').skip(9).map(|s| s.to_string()).collect();
            seen_chrom = true;
        } else {
            if !seen_chrom {
                return Err(format!("{}: data line before the #CHROM header line", path.display()).into());
            }
            records.push(Record::parse(l, &header)?);
        }
    }
    if !seen_chrom {
        return Err(format!("{}: no #CHROM header line; not a VCF?", path.display()).into());
    }
    Ok(VcfFile { header, records })
}

/// Header lines of the output in htsjdk order: `##fileformat` first, then every other line sorted by its
/// text (`VCFHeaderLine.compareTo` compares `toString()`); contig lines stay in their input order.
/// `remove_keys`: unstructured keys to drop; `add`: lines to add (exact duplicates collapse, as in a `Set`).
pub fn merged_sorted_header(input: &[String], remove_keys: &[&str], add: &[String]) -> Vec<String> {
    let mut fileformat = "##fileformat=VCFv4.2".to_string();
    let mut seen: HashSet<String> = HashSet::new();
    let mut plain: Vec<String> = Vec::new();
    let mut contigs: Vec<String> = Vec::new();
    for l in input.iter().chain(add.iter()) {
        if l.starts_with("##fileformat=") {
            if l.contains("VCFv4.3") {
                fileformat = l.clone();
            }
            continue;
        }
        if remove_keys.iter().any(|k| l.strip_prefix("##").and_then(|r| r.strip_prefix(k)).is_some_and(|r| r.starts_with('='))) && input.contains(l) && !add.contains(l) {
            continue;
        }
        if !seen.insert(l.clone()) {
            continue;
        }
        if l.starts_with("##contig=") {
            contigs.push(l.clone());
        } else {
            plain.push(l.clone());
        }
    }
    plain.sort_by(|a, b| a.as_bytes().cmp(b.as_bytes()));
    let at = plain.partition_point(|l| l.as_bytes() < b"##contig=".as_slice());
    let mut out = Vec::with_capacity(plain.len() + contigs.len() + 1);
    out.push(fileformat);
    out.extend(plain[..at].iter().cloned());
    out.extend(contigs);
    out.extend(plain[at..].iter().cloned());
    out
}
