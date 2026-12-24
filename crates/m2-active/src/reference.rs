//! Minimal indexed-FASTA access (one whole contig in memory at a time), normalised like GATK's
//! `CachingIndexedFastaSequenceFile` (upper case, IUPAC ambiguity codes -> N).
//!
//! Two kinds of files are accepted, as by GATK / htsjdk:
//! * a plain FASTA with its `.fai` index (read directly);
//! * a bgzip-compressed FASTA (`.fa.gz` / `.fasta.gz` / `.bgz`) with `.fai` and `.gzi` (read through htslib).

use crate::local_util::normalize_reference_base;
use crate::{Error, Result};
use m2_core::types::SeqDict;
use std::io::{Read as _, Seek, SeekFrom};
use std::path::{Path, PathBuf};
use std::sync::Arc;

#[derive(Clone, Debug)]
struct FaiEntry { name: String, len: u64, offset: u64, line_bases: u64, line_width: u64 }

/// Reference reader backed by `<fasta>` + `<fasta>.fai` (+ `<fasta>.gzi` for a bgzip-compressed FASTA).
pub struct Reference {
    path: PathBuf,
    entries: Vec<FaiEntry>,
    dict: SeqDict,
    compressed: bool,
    /// the contig handed out last by [`Reference::contig`]
    cached: Option<(i32, Arc<Vec<u8>>)>,
}

fn with_suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut s = path.as_os_str().to_os_string();
    s.push(suffix);
    PathBuf::from(s)
}

impl Reference {
    pub fn open<P: AsRef<Path>>(fasta: P) -> Result<Reference> {
        let path = fasta.as_ref().to_path_buf();
        if let Some(url) = path.to_str().filter(|s| m2_core::remote::is_remote(s)) {
            // gs://, s3://, http(s)://: the index is fetched, contigs are read with range requests when needed
            let fai_url = m2_core::remote::index_candidates(url, &["fai"]).remove(0);
            let text = m2_core::remote::read_all(&fai_url).map_err(|e| Error::msg(format!("reference index: {e} (the reference must be indexed: samtools faidx)")))?;
            let text = String::from_utf8(text).map_err(|_| Error::msg(format!("{fai_url} is not text")))?;
            let mut magic = [0u8; 2];
            let n = m2_core::remote::RawFile::open(url).and_then(|mut f| f.read(&mut magic)).map_err(|e| Error::msg(e.to_string()))?;
            return Self::from_fai_text(path.clone(), &text, &fai_url, n == 2 && magic == [0x1f, 0x8b]);
        }
        if !path.is_file() { return Err(Error::msg(format!("reference FASTA {} does not exist or is not a file", path.display()))); }
        let fai = with_suffix(&path, ".fai");
        if !fai.is_file() {
            return Err(Error::msg(format!("reference index {} not found: the reference must be indexed (samtools faidx {})", fai.display(), path.display())));
        }
        let mut magic = [0u8; 2];
        let n = std::fs::File::open(&path).and_then(|mut f| f.read(&mut magic)).map_err(|e| Error::msg(format!("cannot read {}: {}", path.display(), e)))?;
        let compressed = n == 2 && magic == [0x1f, 0x8b];
        if compressed {
            let gzi = with_suffix(&path, ".gzi");
            if !gzi.is_file() {
                return Err(Error::msg(format!("{} is compressed but its block index {} was not found: a compressed reference must be bgzip-compressed and indexed (bgzip + samtools faidx create .fai and .gzi)", path.display(), gzi.display())));
            }
        }
        let text = std::fs::read_to_string(&fai).map_err(|e| Error::msg(format!("cannot read {}: {}", fai.display(), e)))?;
        Self::from_fai_text(path, &text, &fai.display().to_string(), compressed)
    }

    fn from_fai_text(path: PathBuf, text: &str, fai: &str, compressed: bool) -> Result<Reference> {
        let mut entries = Vec::new();
        for line in text.lines() {
            let f: Vec<&str> = line.split('\t').collect();
            if f.len() < 5 { continue; }
            let p = |s: &str| s.parse::<u64>().map_err(|_| Error::msg(format!("bad .fai line: {}", line)));
            entries.push(FaiEntry { name: f[0].to_string(), len: p(f[1])?, offset: p(f[2])?, line_bases: p(f[3])?, line_width: p(f[4])? });
        }
        if entries.is_empty() { return Err(Error::msg(format!("reference index {} lists no sequences", fai))); }
        let dict = SeqDict { names: entries.iter().map(|e| e.name.clone()).collect(), lengths: entries.iter().map(|e| e.len as i64).collect() };
        Ok(Reference { path, entries, dict, compressed, cached: None })
    }

    pub fn path(&self) -> &Path { &self.path }
    /// Sequence dictionary in `.fai` order.
    pub fn dict(&self) -> &SeqDict { &self.dict }
    /// Whether the FASTA is bgzip-compressed.
    pub fn is_compressed(&self) -> bool { self.compressed }

    pub fn contig_len(&self, name: &str) -> Option<i64> { self.entries.iter().find(|e| e.name == name).map(|e| e.len as i64) }

    /// Normalised bases of contig `tid` of [`Reference::dict`], shared; the contig handed out last is kept.
    pub fn contig(&mut self, tid: i32) -> Result<Arc<Vec<u8>>> {
        if let Some((t, c)) = &self.cached { if *t == tid { return Ok(c.clone()); } }
        let name = self.dict.names.get(tid as usize).ok_or_else(|| Error::msg(format!("contig index {} is not in the reference", tid)))?.clone();
        let c = Arc::new(self.load_contig(&name)?);
        self.cached = Some((tid, c.clone()));
        Ok(c)
    }

    /// Normalised bases of a whole contig (index 0 = position 1).
    pub fn load_contig(&self, name: &str) -> Result<Vec<u8>> {
        let e = self.entries.iter().find(|e| e.name == name).ok_or_else(|| Error::msg(format!("contig {} not in reference index", name)))?.clone();
        let mut table = [0u8; 256];
        for (i, t) in table.iter_mut().enumerate() { *t = normalize_reference_base(i as u8); }
        if self.compressed {
            if e.len == 0 { return Ok(Vec::new()); }
            let reader = match self.path.to_str().filter(|s| m2_core::remote::is_remote(s)) {
                Some(url) => m2_core::remote::faidx_reader(url).map_err(|x| Error::msg(x.to_string()))?,
                None => rust_htslib::faidx::Reader::from_path(&self.path).map_err(|x| Error::msg(format!("cannot open compressed reference {}: {}", self.path.display(), x)))?,
            };
            let mut seq = reader.fetch_seq(name, 0, e.len as usize - 1).map_err(|x| Error::msg(format!("cannot read contig {} from {}: {}", name, self.path.display(), x)))?;
            if seq.len() as u64 != e.len { return Err(Error::msg(format!("reference contig {} is truncated", name))); }
            for b in seq.iter_mut() { *b = table[*b as usize]; }
            return Ok(seq);
        }
        let mut f: Box<dyn std::io::Read> = match self.path.to_str().filter(|s| m2_core::remote::is_remote(s)) {
            Some(url) => {
                let mut f = m2_core::remote::RawFile::open(url).map_err(|x| Error::msg(x.to_string()))?;
                f.seek_to(e.offset).map_err(|x| Error::msg(x.to_string()))?;
                Box::new(f)
            }
            None => {
                let mut f = std::fs::File::open(&self.path).map_err(|x| Error::msg(format!("cannot open {}: {}", self.path.display(), x)))?;
                f.seek(SeekFrom::Start(e.offset)).map_err(|x| Error::msg(x.to_string()))?;
                Box::new(f)
            }
        };
        let n_lines = if e.line_bases == 0 { 0 } else { e.len.div_ceil(e.line_bases) };
        let raw_len = e.len + n_lines * (e.line_width.saturating_sub(e.line_bases));
        let mut raw = vec![0u8; raw_len as usize];
        let mut got = 0;
        while got < raw.len() {
            let n = f.read(&mut raw[got..]).map_err(|x| Error::msg(x.to_string()))?;
            if n == 0 { break; }
            got += n;
        }
        raw.truncate(got);
        let mut seq = Vec::with_capacity(e.len as usize);
        let (lb, lw) = (e.line_bases.max(1) as usize, e.line_width.max(1) as usize);
        for line in raw.chunks(lw) {
            let take = lb.min(line.len()).min(e.len as usize - seq.len());
            seq.extend(line[..take].iter().map(|&b| table[b as usize]));
        }
        if seq.len() as u64 != e.len { return Err(Error::msg(format!("reference contig {} is truncated", name))); }
        Ok(seq)
    }

    /// GATK's reads-vs-reference dictionary validation, reduced to what can go wrong downstream
    /// (`SequenceDictionaryUtils.validateDictionaries`: no common contigs; a common contig with different
    /// lengths). `needed`: contigs (indices into `reads`) that will be traversed and must be in the reference.
    pub fn check_compatible(&self, reads: &SeqDict, needed: &[i32]) -> Result<()> {
        let mut common = 0usize;
        for (name, &len) in reads.names.iter().zip(&reads.lengths) {
            if let Some(ref_len) = self.contig_len(name) {
                common += 1;
                if ref_len != len {
                    return Err(Error::msg(format!("input files reference and reads have incompatible contigs: contig {} has length {} in the reads and {} in the reference {}. Use the reference the reads were aligned to",
                                                  name, len, ref_len, self.path.display())));
                }
            }
        }
        if common == 0 && !reads.names.is_empty() {
            return Err(Error::msg(format!("input files reference and reads have incompatible contigs: no overlapping contigs found (reads: {}{}; reference {}: {}{})",
                                          reads.names.iter().take(3).cloned().collect::<Vec<_>>().join(", "), if reads.names.len() > 3 { ", ..." } else { "" }, self.path.display(),
                                          self.dict.names.iter().take(3).cloned().collect::<Vec<_>>().join(", "), if self.dict.names.len() > 3 { ", ..." } else { "" })));
        }
        for &tid in needed {
            let name = reads.name(tid);
            if self.contig_len(name).is_none() {
                return Err(Error::msg(format!("contig {} of the reads is not in the reference {}", name, self.path.display())));
            }
        }
        Ok(())
    }
}
