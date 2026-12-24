//! Reading a Tribble index (`x.vcf.idx`, htsjdk `LinearIndex` and `IntervalTreeIndex`, version 3): which byte
//! ranges of an uncompressed VCF hold the records overlapping an interval. GATK reads every uncompressed resource
//! through this index; here it serves the files that are too large to load (see `resources.rs`).

use std::collections::HashMap;
use std::io;

enum ChrIndex {
    /// `LinearIndex.ChrIndex`: adjacent blocks of `bin_width` bases; `positions` has one more entry than there are
    /// bins (the end of the last block)
    Linear { bin_width: i64, longest_feature: i64, positions: Vec<i64> },
    /// `IntervalTreeIndex.ChrIndex`: `(start, end, position, size)` per block
    Intervals(Vec<(i64, i64, i64, i64)>),
}

pub struct TribbleIndex {
    /// the size the indexed file had when the index was written
    pub indexed_file_size: i64,
    chromosomes: HashMap<String, ChrIndex>,
}

struct Cursor<'a> { data: &'a [u8], at: usize }

impl Cursor<'_> {
    fn bad() -> io::Error { io::Error::new(io::ErrorKind::InvalidData, "truncated or malformed Tribble index") }
    fn bytes(&mut self, n: usize) -> io::Result<&[u8]> {
        let s = self.data.get(self.at..self.at + n).ok_or_else(Self::bad)?;
        self.at += n;
        Ok(s)
    }
    fn i32(&mut self) -> io::Result<i32> { Ok(i32::from_le_bytes(self.bytes(4)?.try_into().unwrap())) }
    fn i64(&mut self) -> io::Result<i64> { Ok(i64::from_le_bytes(self.bytes(8)?.try_into().unwrap())) }
    /// NUL-terminated
    fn string(&mut self) -> io::Result<String> {
        let rest = self.data.get(self.at..).ok_or_else(Self::bad)?;
        let n = rest.iter().position(|&b| b == 0).ok_or_else(Self::bad)?;
        let s = String::from_utf8_lossy(&rest[..n]).into_owned();
        self.at += n + 1;
        Ok(s)
    }
}

impl TribbleIndex {
    pub fn parse(data: &[u8]) -> io::Result<TribbleIndex> {
        let mut c = Cursor { data, at: 0 };
        if c.bytes(4)? != b"TIDX" { return Err(io::Error::new(io::ErrorKind::InvalidData, "not a Tribble index")); }
        let (kind, version) = (c.i32()?, c.i32()?);
        if !(kind == 1 || kind == 2) || version != 3 { return Err(io::Error::new(io::ErrorKind::InvalidData, format!("Tribble index of type {kind}, version {version} is not supported"))); }
        let _path = c.string()?;
        let indexed_file_size = c.i64()?;
        let (_ts, _md5, _flags) = (c.i64()?, c.string()?, c.i32()?);
        for _ in 0..c.i32()? { let (_k, _v) = (c.string()?, c.string()?); }
        let n = c.i32()?;
        let mut chromosomes = HashMap::new();
        for _ in 0..n {
            let name = c.string()?;
            let chr = if kind == 1 {
                let (bin_width, n_bins, longest_feature, _largest_block, _n_features) = (c.i32()? as i64, c.i32()?, c.i32()? as i64, c.i32()?, c.i32()?);
                if bin_width <= 0 || n_bins < 0 { return Err(Cursor::bad()); }
                let mut positions = Vec::with_capacity(n_bins as usize + 1);
                for _ in 0..=n_bins { positions.push(c.i64()?); }
                ChrIndex::Linear { bin_width, longest_feature, positions }
            } else {
                let n_intervals = c.i32()?;
                let mut v = Vec::with_capacity(n_intervals.max(0) as usize);
                for _ in 0..n_intervals { v.push((c.i32()? as i64, c.i32()? as i64, c.i64()?, c.i32()? as i64)); }
                ChrIndex::Intervals(v)
            };
            chromosomes.insert(name, chr);
        }
        Ok(TribbleIndex { indexed_file_size, chromosomes })
    }

    /// The byte ranges `(position, size)` holding every record of `contig` that overlaps `[start, end]` (1-based,
    /// closed), in file order, adjacent ranges merged (`ChrIndex.getBlocks`). They can hold other records too.
    pub fn blocks(&self, contig: &str, start: i64, end: i64) -> Vec<(i64, i64)> {
        match self.chromosomes.get(contig) {
            None => Vec::new(),
            Some(ChrIndex::Linear { bin_width, longest_feature, positions }) => {
                let n_bins = positions.len() as i64 - 1;
                if n_bins <= 0 { return Vec::new(); }
                // features that start before the bin but extend into it
                let start_bin = (start - longest_feature).max(0) / bin_width;
                if start_bin >= n_bins { return Vec::new(); }
                let end_bin = ((end - 1).max(0) / bin_width).min(n_bins - 1).max(start_bin);
                let (from, to) = (positions[start_bin as usize], positions[end_bin as usize + 1]);
                if to > from { vec![(from, to - from)] } else { Vec::new() }
            }
            Some(ChrIndex::Intervals(intervals)) => {
                let mut v: Vec<(i64, i64)> = intervals.iter().filter(|i| i.0 <= end && i.1 >= start && i.3 > 0).map(|i| (i.2, i.3)).collect();
                v.sort();
                let mut merged: Vec<(i64, i64)> = Vec::with_capacity(v.len());
                for (pos, size) in v {
                    match merged.last_mut() {
                        Some(l) if pos <= l.0 + l.1 => l.1 = l.1.max(pos + size - l.0),
                        _ => merged.push((pos, size)),
                    }
                }
                merged
            }
        }
    }
}
