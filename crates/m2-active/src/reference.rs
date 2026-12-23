//! Minimal indexed-FASTA access (one whole contig in memory at a time), normalised like GATK's
//! `CachingIndexedFastaSequenceFile` (upper case, IUPAC ambiguity codes -> N).

use crate::local_util::normalize_reference_base;
use crate::{Error, Result};
use std::io::{Read as _, Seek, SeekFrom};
use std::path::{Path, PathBuf};

#[derive(Clone, Debug)]
struct FaiEntry { name: String, len: u64, offset: u64, line_bases: u64, line_width: u64 }

/// Reference reader backed by `<fasta>` + `<fasta>.fai` (uncompressed FASTA only).
pub struct Reference {
    path: PathBuf,
    entries: Vec<FaiEntry>,
}

impl Reference {
    pub fn open<P: AsRef<Path>>(fasta: P) -> Result<Reference> {
        let path = fasta.as_ref().to_path_buf();
        let fai = PathBuf::from(format!("{}.fai", path.display()));
        let text = std::fs::read_to_string(&fai).map_err(|e| Error::msg(format!("cannot read {}: {}", fai.display(), e)))?;
        let mut entries = Vec::new();
        for line in text.lines() {
            let f: Vec<&str> = line.split('\t').collect();
            if f.len() < 5 { continue; }
            let p = |s: &str| s.parse::<u64>().map_err(|_| Error::msg(format!("bad .fai line: {}", line)));
            entries.push(FaiEntry { name: f[0].to_string(), len: p(f[1])?, offset: p(f[2])?, line_bases: p(f[3])?, line_width: p(f[4])? });
        }
        Ok(Reference { path, entries })
    }

    pub fn contig_len(&self, name: &str) -> Option<i64> { self.entries.iter().find(|e| e.name == name).map(|e| e.len as i64) }

    /// Normalised bases of a whole contig (index 0 = position 1).
    pub fn load_contig(&self, name: &str) -> Result<Vec<u8>> {
        let e = self.entries.iter().find(|e| e.name == name).ok_or_else(|| Error::msg(format!("contig {} not in reference index", name)))?.clone();
        let mut f = std::fs::File::open(&self.path).map_err(|x| Error::msg(format!("cannot open {}: {}", self.path.display(), x)))?;
        f.seek(SeekFrom::Start(e.offset)).map_err(|x| Error::msg(x.to_string()))?;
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
        let mut table = [0u8; 256];
        for (i, t) in table.iter_mut().enumerate() { *t = normalize_reference_base(i as u8); }
        let mut seq = Vec::with_capacity(e.len as usize);
        let (lb, lw) = (e.line_bases.max(1) as usize, e.line_width.max(1) as usize);
        for line in raw.chunks(lw) {
            let take = lb.min(line.len()).min(e.len as usize - seq.len());
            seq.extend(line[..take].iter().map(|&b| table[b as usize]));
        }
        if seq.len() as u64 != e.len { return Err(Error::msg(format!("reference contig {} is truncated", name))); }
        Ok(seq)
    }
}
