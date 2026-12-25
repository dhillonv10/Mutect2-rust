//! Indexed FASTA (`.fai`) read by position, with GATK's `CachingIndexedFastaSequenceFile` normalisation (upper
//! case, IUPAC codes to `N`). Used for the genome reference and for the GENCODE transcript FASTA, whose sequence
//! names are the whole header lines (`ENST...|ENSG...|...|CDS:158-3364|`).

use crate::{FErr, FRes};
use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

#[derive(Clone, Copy, Debug)]
struct Entry {
    len: u64,
    offset: u64,
    line_bases: u64,
    line_width: u64,
}

pub struct Fasta {
    path: PathBuf,
    file: File,
    /// sequence names in index order
    pub names: Vec<String>,
    pub lengths: Vec<i64>,
    index: HashMap<String, usize>,
    entries: Vec<Entry>,
    /// one cached stretch: (sequence, 1-based start, bases)
    cache: Option<(usize, i64, Vec<u8>)>,
}

const CHUNK: i64 = 1 << 16;

impl Fasta {
    pub fn open(path: &Path) -> FRes<Fasta> {
        let mut fai = path.as_os_str().to_os_string();
        fai.push(".fai");
        let fai = PathBuf::from(fai);
        let r = BufReader::new(File::open(&fai).map_err(|e| FErr::Fatal(format!("A USER ERROR has occurred: Fasta index file {} for reference {} does not exist ({e}).", fai.display(), path.display())))?);
        let (mut names, mut lengths, mut entries, mut index) = (Vec::new(), Vec::new(), Vec::new(), HashMap::new());
        for line in r.lines() {
            let line = line?;
            if line.is_empty() {
                continue;
            }
            let f: Vec<&str> = line.split('\t').collect();
            let p = |i: usize| f.get(i).and_then(|s| s.parse::<u64>().ok()).ok_or_else(|| FErr::Fatal(format!("malformed .fai line in {}: {line}", fai.display())));
            let e = Entry { len: p(1)?, offset: p(2)?, line_bases: p(3)?, line_width: p(4)? };
            index.insert(f[0].to_string(), names.len());
            names.push(f[0].to_string());
            lengths.push(e.len as i64);
            entries.push(e);
        }
        Ok(Fasta { file: File::open(path)?, path: path.to_path_buf(), names, lengths, index, entries, cache: None })
    }

    pub fn length(&self, name: &str) -> Option<i64> {
        self.index.get(name).map(|&i| self.lengths[i])
    }

    fn read_raw(&mut self, i: usize, start: i64, end: i64) -> FRes<Vec<u8>> {
        let e = self.entries[i];
        let pos = |p0: u64| e.offset + p0 / e.line_bases * e.line_width + p0 % e.line_bases;
        let (a, b) = (pos(start as u64 - 1), pos(end as u64 - 1) + 1);
        let mut raw = vec![0u8; (b - a) as usize];
        self.file.seek(SeekFrom::Start(a))?;
        self.file.read_exact(&mut raw).map_err(|e| FErr::Fatal(format!("{}: {e}", self.path.display())))?;
        let mut seq = Vec::with_capacity((end - start + 1) as usize);
        for &c in &raw {
            if c == b'\n' || c == b'\r' {
                continue;
            }
            seq.push(match c.to_ascii_uppercase() {
                u @ (b'A' | b'C' | b'G' | b'T' | b'N') => u,
                b'R' | b'Y' | b'M' | b'K' | b'W' | b'S' | b'B' | b'D' | b'H' | b'V' => b'N',
                _ => return Err(FErr::Fatal(format!("A USER ERROR has occurred: We encountered a non-standard non-IUPAC base in the provided input sequence: '{}'", c as char))),
            });
        }
        Ok(seq)
    }

    /// The bases of the closed 1-based interval; outside the sequence is an error, as in htsjdk.
    pub fn fetch(&mut self, name: &str, start: i64, end: i64) -> FRes<Vec<u8>> {
        let Some(&i) = self.index.get(name) else { return Err(FErr::Fatal(format!("A USER ERROR has occurred: Contig {name} not present in the sequence dictionary of {}", self.path.display()))) };
        let len = self.lengths[i];
        if start < 1 || end > len || start > end + 1 {
            return Err(FErr::Fatal(format!("htsjdk.samtools.SAMException: Query asks for data past end of contig. Query contig {name} start:{start} stop:{end} contigLength:{len}")));
        }
        if start > end {
            return Ok(Vec::new());
        }
        if let Some((ci, cs, bases)) = &self.cache {
            if *ci == i && start >= *cs && end < *cs + bases.len() as i64 {
                return Ok(bases[(start - cs) as usize..=(end - cs) as usize].to_vec());
            }
        }
        if end - start + 1 >= CHUNK {
            return self.read_raw(i, start, end);
        }
        let cs = (start - CHUNK / 4).max(1);
        let ce = (cs + CHUNK - 1).max(end).min(len);
        let bases = self.read_raw(i, cs, ce)?;
        let out = bases[(start - cs) as usize..=(end - cs) as usize].to_vec();
        self.cache = Some((i, cs, bases));
        Ok(out)
    }
}
