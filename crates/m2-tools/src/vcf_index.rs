//! Output plumbing shared by the tools: block-gzipped VCF output, the tabix index of a block-gzipped VCF
//! (htsjdk `TabixIndexCreator`), `--sites-only-vcf-output`, and the `.md5` side files of
//! `--create-output-variant-md5` / `--create-output-bam-md5`.

use crate::Res;
use flate2::write::DeflateEncoder;
use flate2::{Compression, Crc};
use std::io::{self, Read, Write};
use std::path::{Path, PathBuf};

// ------------------------------------------------------------------------------------------------
// BGZF
// ------------------------------------------------------------------------------------------------

/// htsjdk `BlockCompressedStreamConstants.DEFAULT_UNCOMPRESSED_BLOCK_SIZE`
pub(crate) const BGZF_BLOCK_INPUT: usize = 64 * 1024 - (18 + 8 + 10);
pub(crate) const BGZF_EOF: [u8; 28] = [0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, 0x42, 0x43, 2, 0, 0x1b, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0];

pub(crate) fn bgzf_block(data: &[u8]) -> io::Result<Vec<u8>> {
    let mut enc = DeflateEncoder::new(Vec::with_capacity(data.len() / 3 + 64), Compression::new(5));
    enc.write_all(data)?;
    let deflated = enc.finish()?;
    let total = deflated.len() + 26;
    if total > 65536 {
        return Err(io::Error::new(io::ErrorKind::Other, "BGZF block does not fit"));
    }
    let mut crc = Crc::new();
    crc.update(data);
    let mut b = Vec::with_capacity(total);
    b.extend_from_slice(&[0x1f, 0x8b, 8, 4, 0, 0, 0, 0, 0, 0xff, 6, 0, 0x42, 0x43, 2, 0]);
    b.extend_from_slice(&((total - 1) as u16).to_le_bytes());
    b.extend_from_slice(&deflated);
    b.extend_from_slice(&crc.sum().to_le_bytes());
    b.extend_from_slice(&(data.len() as u32).to_le_bytes());
    Ok(b)
}

/// Block-gzip writer; the stream is completed (last block + EOF marker) by `flush_all` or on drop.
pub struct BgzfWriter<W: Write> {
    inner: Option<W>,
    buf: Vec<u8>,
}

impl<W: Write> BgzfWriter<W> {
    pub fn new(inner: W) -> Self {
        BgzfWriter { inner: Some(inner), buf: Vec::with_capacity(BGZF_BLOCK_INPUT) }
    }
    fn write_block(&mut self) -> io::Result<()> {
        if !self.buf.is_empty() {
            let b = bgzf_block(&self.buf)?;
            self.inner.as_mut().unwrap().write_all(&b)?;
            self.buf.clear();
        }
        Ok(())
    }
    /// Writes the pending block and the EOF marker and closes the stream.
    pub fn finish(&mut self) -> io::Result<()> {
        if self.inner.is_some() {
            self.write_block()?;
            let mut w = self.inner.take().unwrap();
            w.write_all(&BGZF_EOF)?;
            w.flush()?;
        }
        Ok(())
    }
}

impl<W: Write> Write for BgzfWriter<W> {
    fn write(&mut self, mut data: &[u8]) -> io::Result<usize> {
        let n = data.len();
        while !data.is_empty() {
            let take = (BGZF_BLOCK_INPUT - self.buf.len()).min(data.len());
            self.buf.extend_from_slice(&data[..take]);
            data = &data[take..];
            if self.buf.len() == BGZF_BLOCK_INPUT {
                self.write_block()?;
            }
        }
        Ok(n)
    }
    /// Does not end the block (a flush in the middle of the stream keeps the blocks full).
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

impl<W: Write> Drop for BgzfWriter<W> {
    fn drop(&mut self) {
        let _ = self.finish();
    }
}

pub fn is_block_compressed_name(path: &Path) -> bool {
    let n = path.to_string_lossy();
    n.ends_with(".gz") || n.ends_with(".bgz") || n.ends_with(".bgzf")
}

/// `--sites-only-vcf-output`: keeps the first eight columns of every record and of the `#CHROM` line
/// (htsjdk `Options.DO_NOT_WRITE_GENOTYPES`; the `##` lines are written unchanged).
struct SitesOnly<W: Write> {
    inner: W,
    line: Vec<u8>,
}

impl<W: Write> SitesOnly<W> {
    fn emit(&mut self) -> io::Result<()> {
        if self.line.starts_with(b"##") {
            self.inner.write_all(&self.line)?;
        } else {
            let mut tabs = 0;
            let mut end = self.line.len();
            for (i, &c) in self.line.iter().enumerate() {
                if c == b'\t' {
                    tabs += 1;
                    if tabs == 8 {
                        end = i;
                        break;
                    }
                }
            }
            self.inner.write_all(&self.line[..end])?;
            if end < self.line.len() {
                self.inner.write_all(b"\n")?;
            }
        }
        self.line.clear();
        Ok(())
    }
}

impl<W: Write> Write for SitesOnly<W> {
    fn write(&mut self, data: &[u8]) -> io::Result<usize> {
        for chunk in data.split_inclusive(|&c| c == b'\n') {
            self.line.extend_from_slice(chunk);
            if chunk.ends_with(b"\n") {
                self.emit()?;
            }
        }
        Ok(data.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

impl<W: Write> Drop for SitesOnly<W> {
    fn drop(&mut self) {
        if !self.line.is_empty() {
            let _ = self.emit();
        }
        let _ = self.inner.flush();
    }
}

/// Opens a VCF output: block-gzipped for `.gz` / `.bgz` names, sites only on request.
pub fn create_vcf(path: &Path, sites_only: bool) -> io::Result<Box<dyn Write + Send>> {
    let f = std::fs::File::create(path).map_err(|e| io::Error::new(e.kind(), format!("{}: {e}", path.display())))?;
    let f = io::BufWriter::with_capacity(1 << 16, f);
    let w: Box<dyn Write + Send> = if is_block_compressed_name(path) { Box::new(BgzfWriter::new(f)) } else { Box::new(f) };
    Ok(if sites_only { Box::new(SitesOnly { inner: w, line: Vec::new() }) } else { w })
}

// ------------------------------------------------------------------------------------------------
// tabix
// ------------------------------------------------------------------------------------------------

/// The uncompressed blocks of a BGZF file with their file offsets; an error if the file is not BGZF.
fn read_bgzf_blocks(path: &Path) -> Res<Vec<(u64, Vec<u8>)>> {
    let data = std::fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let mut blocks = Vec::new();
    let mut pos = 0usize;
    while pos < data.len() {
        let h = &data[pos..];
        if h.len() < 18 || h[0] != 0x1f || h[1] != 0x8b || h[3] & 4 == 0 {
            return Err(format!("{}: not a block-gzipped file", path.display()).into());
        }
        let xlen = u16::from_le_bytes([h[10], h[11]]) as usize;
        let mut bsize = None;
        let mut x = 12;
        while x + 4 <= 12 + xlen {
            let slen = u16::from_le_bytes([h[x + 2], h[x + 3]]) as usize;
            if h[x] == b'B' && h[x + 1] == b'C' && slen == 2 {
                bsize = Some(u16::from_le_bytes([h[x + 4], h[x + 5]]) as usize + 1);
            }
            x += 4 + slen;
        }
        let bsize = bsize.ok_or_else(|| format!("{}: gzip member without a BGZF block size", path.display()))?;
        if bsize > h.len() {
            return Err(format!("{}: truncated BGZF block", path.display()).into());
        }
        let mut out = Vec::new();
        flate2::read::DeflateDecoder::new(&h[12 + xlen..bsize - 8]).read_to_end(&mut out).map_err(|e| format!("{}: {e}", path.display()))?;
        blocks.push((pos as u64, out));
        pos += bsize;
    }
    Ok(blocks)
}

/// The decompressed content of a BGZF file.
pub fn read_bgzf(path: &Path) -> Res<Vec<u8>> {
    Ok(read_bgzf_blocks(path)?.into_iter().flat_map(|b| b.1).collect())
}

/// UCSC binning scheme of tabix / BAI (`[beg, end)`, 0-based)
fn reg2bin(beg: i64, end: i64) -> u32 {
    let end = end - 1;
    if beg >> 14 == end >> 14 {
        return (((1 << 15) - 1) / 7 + (beg >> 14)) as u32;
    }
    if beg >> 17 == end >> 17 {
        return (((1 << 12) - 1) / 7 + (beg >> 17)) as u32;
    }
    if beg >> 20 == end >> 20 {
        return (((1 << 9) - 1) / 7 + (beg >> 20)) as u32;
    }
    if beg >> 23 == end >> 23 {
        return (((1 << 6) - 1) / 7 + (beg >> 23)) as u32;
    }
    if beg >> 26 == end >> 26 {
        return (((1 << 3) - 1) / 7 + (beg >> 26)) as u32;
    }
    0
}

#[derive(Default)]
struct RefIndex {
    name: String,
    /// bin -> chunks, in order of first use
    bins: Vec<(u32, Vec<(u64, u64)>)>,
    linear: Vec<u64>,
}

/// Builds the tabix index (uncompressed bytes) of a block-gzipped VCF.
pub fn tabix_index_bytes(vcf_gz: &Path) -> Res<Vec<u8>> {
    let blocks = read_bgzf_blocks(vcf_gz)?;
    let mut refs: Vec<RefIndex> = Vec::new();
    let mut line: Vec<u8> = Vec::new();
    let mut line_start: u64 = 0;
    let mut previous: Option<(i64, i64)> = None;
    let mut prev_ref = 0usize;
    // the virtual offset after the last byte of a block is the start of the next block (as htsjdk reports it)
    for (bi, (file_off, data)) in blocks.iter().enumerate() {
        let mut i = 0usize;
        while i < data.len() {
            if line.is_empty() {
                line_start = (file_off << 16) | i as u64;
            }
            let nl = data[i..].iter().position(|&c| c == b'\n');
            let stop = nl.map_or(data.len(), |n| i + n);
            line.extend_from_slice(&data[i..stop]);
            let Some(_) = nl else { break };
            i = stop + 1;
            let line_end = if i < data.len() {
                (file_off << 16) | i as u64
            } else {
                // first following block that holds data
                match blocks[bi + 1..].iter().find(|b| !b.1.is_empty()) {
                    Some(b) => b.0 << 16,
                    None => blocks.last().map_or(0, |b| b.0 << 16),
                }
            };
            if !line.starts_with(b"#") && !line.is_empty() {
                let text = String::from_utf8_lossy(&line);
                let mut f = text.splitn(9, '\t');
                let (Some(chrom), Some(pos), _, Some(r)) = (f.next(), f.next(), f.next(), f.next()) else { return Err(format!("{}: malformed VCF line", vcf_gz.display()).into()) };
                let pos: i64 = pos.parse().map_err(|_| format!("{}: bad POS '{pos}'", vcf_gz.display()))?;
                let info = f.nth(3).unwrap_or("");
                let end = crate::vcfio::record_end(pos, r, info);
                if refs.last().map(|x| x.name.as_str()) != Some(chrom) {
                    if refs.iter().any(|x| x.name == chrom) {
                        return Err(format!("{}: records of contig {chrom} are not contiguous; cannot index", vcf_gz.display()).into());
                    }
                    refs.push(RefIndex { name: chrom.to_string(), ..Default::default() });
                }
                // TabixIndexCreator.addFeature
                if let Some((prev_start, prev_end)) = previous.filter(|p| refs.len() == prev_ref && p.0 > pos) {
                    return Err(format!(
                        "java.lang.IllegalArgumentException: Features added out of order: previous (TabixFeature{{referenceIndex={r}, start={prev_start}, end={prev_end}}}) > next (TabixFeature{{referenceIndex={r}, start={pos}, end={end}}}) in {}: the records are not sorted, GATK cannot index such an output either",
                        vcf_gz.display(),
                        r = refs.len() - 1
                    )
                    .into());
                }
                previous = Some((pos, end));
                prev_ref = refs.len();
                let ri = refs.last_mut().unwrap();
                let (beg0, end0) = (pos - 1, end.max(pos));
                let bin = reg2bin(beg0, end0);
                match ri.bins.iter_mut().find(|b| b.0 == bin) {
                    Some(b) => {
                        let last = b.1.last_mut().unwrap();
                        if last.1 == line_start {
                            last.1 = line_end;
                        } else {
                            b.1.push((line_start, line_end));
                        }
                    }
                    None => ri.bins.push((bin, vec![(line_start, line_end)])),
                }
                let (w0, w1) = ((beg0 >> 14) as usize, ((end0 - 1) >> 14) as usize);
                if ri.linear.len() <= w1 {
                    ri.linear.resize(w1 + 1, 0);
                }
                for w in w0..=w1 {
                    if ri.linear[w] == 0 || line_start < ri.linear[w] {
                        ri.linear[w] = line_start;
                    }
                }
            }
            line.clear();
        }
    }
    let mut out: Vec<u8> = Vec::new();
    out.extend_from_slice(b"TBI\x01");
    let names: Vec<u8> = refs.iter().flat_map(|r| r.name.bytes().chain(std::iter::once(0u8))).collect();
    for v in [refs.len() as i32, 2, 1, 2, 0, b'#' as i32, 0, names.len() as i32] {
        out.extend_from_slice(&v.to_le_bytes());
    }
    out.extend_from_slice(&names);
    for r in &mut refs {
        // empty windows point at the previous one
        let mut last = 0u64;
        for v in r.linear.iter_mut() {
            if *v == 0 {
                *v = last;
            } else {
                last = *v;
            }
        }
        r.bins.sort_by_key(|b| b.0);
        out.extend_from_slice(&(r.bins.len() as i32).to_le_bytes());
        for (bin, chunks) in &r.bins {
            out.extend_from_slice(&bin.to_le_bytes());
            out.extend_from_slice(&(chunks.len() as i32).to_le_bytes());
            for (b, e) in chunks {
                out.extend_from_slice(&b.to_le_bytes());
                out.extend_from_slice(&e.to_le_bytes());
            }
        }
        out.extend_from_slice(&(r.linear.len() as i32).to_le_bytes());
        for v in &r.linear {
            out.extend_from_slice(&v.to_le_bytes());
        }
    }
    Ok(out)
}

/// Writes `<vcf_gz>.tbi`.
pub fn write_tabix_index(vcf_gz: &Path) -> Res<PathBuf> {
    let bytes = tabix_index_bytes(vcf_gz)?;
    let tbi = PathBuf::from(format!("{}.tbi", vcf_gz.display()));
    let f = std::fs::File::create(&tbi).map_err(|e| format!("{}: {e}", tbi.display()))?;
    let mut w = BgzfWriter::new(io::BufWriter::new(f));
    w.write_all(&bytes)?;
    w.finish()?;
    Ok(tbi)
}

// ------------------------------------------------------------------------------------------------
// MD5
// ------------------------------------------------------------------------------------------------

/// MD5 digest (RFC 1321) as lowercase hex.
pub fn md5_hex(data: &[u8]) -> String {
    const S: [u32; 64] = [7, 12, 17, 22, 7, 12, 17, 22, 7, 12, 17, 22, 7, 12, 17, 22, 5, 9, 14, 20, 5, 9, 14, 20, 5, 9, 14, 20, 5, 9, 14, 20, 4, 11, 16, 23, 4, 11, 16, 23, 4, 11, 16, 23, 4, 11, 16, 23, 6, 10, 15, 21, 6, 10, 15, 21, 6, 10, 15, 21, 6, 10, 15, 21];
    let k: Vec<u32> = (0..64).map(|i| ((i as f64 + 1.0).sin().abs() * 4294967296.0) as u32).collect();
    let (mut a0, mut b0, mut c0, mut d0) = (0x67452301u32, 0xefcdab89u32, 0x98badcfeu32, 0x10325476u32);
    let mut msg = data.to_vec();
    msg.push(0x80);
    while msg.len() % 64 != 56 {
        msg.push(0);
    }
    msg.extend_from_slice(&((data.len() as u64).wrapping_mul(8)).to_le_bytes());
    for chunk in msg.chunks(64) {
        let m: Vec<u32> = chunk.chunks(4).map(|w| u32::from_le_bytes([w[0], w[1], w[2], w[3]])).collect();
        let (mut a, mut b, mut c, mut d) = (a0, b0, c0, d0);
        for i in 0..64 {
            let (f, g) = match i / 16 {
                0 => ((b & c) | (!b & d), i),
                1 => ((d & b) | (!d & c), (5 * i + 1) % 16),
                2 => (b ^ c ^ d, (3 * i + 5) % 16),
                _ => (c ^ (b | !d), (7 * i) % 16),
            };
            let f2 = f.wrapping_add(a).wrapping_add(k[i]).wrapping_add(m[g]);
            a = d;
            d = c;
            c = b;
            b = b.wrapping_add(f2.rotate_left(S[i]));
        }
        a0 = a0.wrapping_add(a);
        b0 = b0.wrapping_add(b);
        c0 = c0.wrapping_add(c);
        d0 = d0.wrapping_add(d);
    }
    [a0, b0, c0, d0].iter().flat_map(|v| v.to_le_bytes()).map(|b| format!("{b:02x}")).collect()
}

/// Writes `<path>.md5` with the hex digest of the file (htsjdk `Md5CalculatingOutputStream`: no newline).
pub fn write_md5(path: &Path) -> Res<PathBuf> {
    let data = std::fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let out = PathBuf::from(format!("{}.md5", path.display()));
    std::fs::write(&out, md5_hex(&data)).map_err(|e| format!("{}: {e}", out.display()))?;
    Ok(out)
}

/// After a VCF was written and closed: the index (`--create-output-variant-index`: a tabix index for a
/// block-gzipped output, a Tribble `.idx` for an uncompressed one) and the md5 file (`--create-output-variant-md5`).
/// The sequence dictionary of the Tribble index is that of the `##contig` lines.
pub fn finish_vcf_output(path: &Path, create_index: bool, create_md5: bool) -> Res<()> {
    finish_vcf_output_with_dict(path, create_index, create_md5, None, None)
}

/// [`finish_vcf_output`] with the sequence dictionary of the Tribble index given (`dict`) or, if the VCF has no
/// `##contig` lines, a fallback; see [`crate::tribble_index::tribble_index_bytes`].
pub fn finish_vcf_output_with_dict(path: &Path, create_index: bool, create_md5: bool, dict: Option<&[(String, i64)]>, fallback_dict: Option<&[(String, i64)]>) -> Res<()> {
    if create_index {
        if is_block_compressed_name(path) {
            write_tabix_index(path)?;
        } else {
            crate::tribble_index::write_tribble_index(path, dict, fallback_dict)?;
        }
    }
    if create_md5 {
        write_md5(path)?;
    }
    Ok(())
}

/// `assembly=` attribute of the `##contig` lines: the `AS` tag of the `@SQ` lines of the SAM header texts (the first
/// input that has the contig decides, as in the merged sequence dictionary). `None` if no contig has one.
pub fn contig_assemblies(header_texts: &[String], contig_names: &[String]) -> Option<Vec<Option<String>>> {
    let mut map: std::collections::HashMap<&str, Option<&str>> = std::collections::HashMap::new();
    for text in header_texts {
        for line in text.lines().filter(|l| l.starts_with("@SQ")) {
            let (mut sn, mut asm) = (None, None);
            for f in line.split('\t').skip(1) {
                if let Some(v) = f.strip_prefix("SN:") {
                    sn = Some(v);
                } else if let Some(v) = f.strip_prefix("AS:") {
                    asm = Some(v);
                }
            }
            if let Some(sn) = sn {
                map.entry(sn).or_insert(asm);
            }
        }
    }
    let v: Vec<Option<String>> = contig_names.iter().map(|n| map.get(n.as_str()).copied().flatten().map(str::to_string)).collect();
    if v.iter().any(Option::is_some) {
        Some(v)
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn md5_vectors() {
        assert_eq!(md5_hex(b""), "d41d8cd98f00b204e9800998ecf8427e");
        assert_eq!(md5_hex(b"abc"), "900150983cd24fb0d6963f7d28e17f72");
        assert_eq!(md5_hex(b"The quick brown fox jumps over the lazy dog"), "9e107d9d372bb6826bd81d3542a419d6");
        assert_eq!(md5_hex(&vec![b'a'; 1000]), "cabe45dcc9ae5b66ba86600cca6b8ba8");
    }

    #[test]
    fn sites_only_cuts_columns() {
        let mut out = Vec::new();
        {
            let mut w = SitesOnly { inner: &mut out, line: Vec::new() };
            w.write_all(b"##FORMAT=<ID=GT>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n20\t5\t.\tA\tC\t.\t.\tDP=3\tGT\t0/1\n").unwrap();
        }
        assert_eq!(String::from_utf8(out).unwrap(), "##FORMAT=<ID=GT>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n20\t5\t.\tA\tC\t.\t.\tDP=3\n");
    }

    #[test]
    fn bins() {
        assert_eq!(reg2bin(0, 1), 4681);
        assert_eq!(reg2bin(16383, 16385), 585);
        assert_eq!(reg2bin(0, 1 << 29), 0);
    }
}
