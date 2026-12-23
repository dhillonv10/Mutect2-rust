//! Minimal indexed FASTA reader (`.fai`), mirroring GATK `CachingIndexedFastaSequenceFile` default normalisation:
//! bases are upper-cased and IUPAC ambiguity codes (R Y M K W S B D H V, either case) are converted to `N`
//! (`preserveCase = false`, `preserveIUPAC = false`). Any other non-ACGTN byte is an error in GATK
//! (`UserException.BadInput`); here it is reported as an `io::Error` of kind `InvalidData`.
//!
//! Whole contigs are loaded into memory on first use; at most `MAX_CACHED_CONTIGS` are kept (LRU).

use std::fs::File;
use std::io::{self, BufRead, BufReader, Read as IoRead, Seek, SeekFrom};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::types::{Loc, SeqDict};

const MAX_CACHED_CONTIGS: usize = 2;

#[derive(Clone, Debug)]
struct FaiEntry { len: u64, offset: u64, line_bases: u64, line_width: u64 }

/// Build a `SeqDict` from a `.fai` file (contig order as in the index).
pub fn seq_dict_from_fai<P: AsRef<Path>>(fai: P) -> io::Result<SeqDict> {
    let (dict, _) = read_fai(fai.as_ref())?;
    Ok(dict)
}

fn read_fai(path: &Path) -> io::Result<(SeqDict, Vec<FaiEntry>)> {
    let bad = |l: &str| io::Error::new(io::ErrorKind::InvalidData, format!("malformed .fai line: {l}"));
    let mut dict = SeqDict::default();
    let mut entries = Vec::new();
    for line in BufReader::new(File::open(path)?).lines() {
        let line = line?;
        if line.is_empty() { continue; }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 5 { return Err(bad(&line)); }
        let p = |s: &str| s.parse::<u64>().map_err(|_| bad(&line));
        let e = FaiEntry { len: p(f[1])?, offset: p(f[2])?, line_bases: p(f[3])?, line_width: p(f[4])? };
        dict.names.push(f[0].to_string());
        dict.lengths.push(e.len as i64);
        entries.push(e);
    }
    Ok((dict, entries))
}

/// GATK `BaseUtils.convertIUPACtoN` after `StringUtil.toUpperCase`. Returns false on a non-IUPAC byte.
fn normalize(bases: &mut [u8]) -> bool {
    let mut ok = true;
    for b in bases.iter_mut() {
        *b = match b.to_ascii_uppercase() {
            c @ (b'A' | b'C' | b'G' | b'T' | b'N') => c,
            b'R' | b'Y' | b'M' | b'K' | b'W' | b'S' | b'B' | b'D' | b'H' | b'V' => b'N',
            c => { ok = false; c }
        };
    }
    ok
}

/// Indexed FASTA with whole-contig caching.
pub struct Reference {
    path: PathBuf,
    file: File,
    dict: SeqDict,
    entries: Vec<FaiEntry>,
    /// most recently used last
    cache: Vec<(i32, Arc<Vec<u8>>)>,
}

impl Reference {
    /// Open `fasta` using the index `fasta + ".fai"`.
    pub fn open<P: AsRef<Path>>(fasta: P) -> io::Result<Reference> {
        let path = fasta.as_ref().to_path_buf();
        let mut fai = path.clone().into_os_string();
        fai.push(".fai");
        let (dict, entries) = read_fai(Path::new(&fai))?;
        Ok(Reference { file: File::open(&path)?, path, dict, entries, cache: Vec::new() })
    }

    pub fn path(&self) -> &Path { &self.path }
    /// Sequence dictionary in `.fai` order.
    pub fn dict(&self) -> &SeqDict { &self.dict }

    /// The whole (normalised) contig, loaded on first use.
    pub fn contig(&mut self, tid: i32) -> io::Result<Arc<Vec<u8>>> {
        if let Some(i) = self.cache.iter().position(|(t, _)| *t == tid) {
            let e = self.cache.remove(i);
            let seq = e.1.clone();
            self.cache.push(e);
            return Ok(seq);
        }
        let e = self.entries.get(tid as usize).ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, format!("no contig with index {tid}")))?.clone();
        let n_full_lines = if e.line_bases == 0 { 0 } else { e.len / e.line_bases };
        let rem = if e.line_bases == 0 { 0 } else { e.len % e.line_bases };
        let raw_len = n_full_lines * e.line_width + rem;
        let mut raw = vec![0u8; raw_len as usize];
        self.file.seek(SeekFrom::Start(e.offset))?;
        // the final line terminator may be absent: read what is there
        let mut got = 0usize;
        while got < raw.len() {
            let n = self.file.read(&mut raw[got..])?;
            if n == 0 { break; }
            got += n;
        }
        raw.truncate(got);
        let mut seq = Vec::with_capacity(e.len as usize);
        if e.line_width > 0 {
            for chunk in raw.chunks(e.line_width as usize) {
                let take = chunk.len().min(e.line_bases as usize);
                seq.extend_from_slice(&chunk[..take]);
            }
        }
        seq.truncate(e.len as usize);
        if seq.len() as u64 != e.len {
            return Err(io::Error::new(io::ErrorKind::UnexpectedEof, format!("FASTA truncated for contig {}", self.dict.names[tid as usize])));
        }
        if !normalize(&mut seq) {
            return Err(io::Error::new(io::ErrorKind::InvalidData, format!("We encountered a non-standard non-IUPAC base in the provided input sequence (contig {})", self.dict.names[tid as usize])));
        }
        let seq = Arc::new(seq);
        if self.cache.len() >= MAX_CACHED_CONTIGS { self.cache.remove(0); }
        self.cache.push((tid, seq.clone()));
        Ok(seq)
    }

    /// Upper-case, IUPAC->N normalised bases of the closed 1-based interval `[start, end]` on contig `tid`.
    /// Panics if the interval is not within the contig (GATK throws for queries past the contig end).
    pub fn get(&mut self, tid: i32, start: i64, end: i64) -> Vec<u8> {
        let seq = self.contig(tid).unwrap_or_else(|e| panic!("cannot read reference {}: {e}", self.path.display()));
        assert!(start >= 1 && end <= seq.len() as i64 && start <= end + 1, "Query asks for data outside contig: tid {tid} start:{start} stop:{end} contigLength:{}", seq.len());
        seq[(start - 1) as usize..end as usize].to_vec()
    }

    /// `get` by contig name; `None` if the contig is unknown.
    pub fn get_by_name(&mut self, name: &str, start: i64, end: i64) -> Option<Vec<u8>> {
        let tid = self.dict.tid(name)?;
        Some(self.get(tid, start, end))
    }

    /// `get` for a `Loc`.
    pub fn get_loc(&mut self, loc: Loc) -> Vec<u8> { self.get(loc.tid, loc.start, loc.end) }
}
