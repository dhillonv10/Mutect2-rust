//! Site loader for `--germline-resource` (AF INFO field), `--panel-of-normals` and `--alleles` VCFs.
//!
//! Three ways of holding a file, all answering every query identically:
//! * the whole file in memory ([`VcfSites::open`] on a small or unindexed file);
//! * only the records near the traversal intervals ([`VcfSites::open_within`] on a small or unindexed file,
//!   through the tabix index if there is one);
//! * nothing up front: a large block-gzipped file with a tabix index is read in chunks of [`CHUNK_BP`] bases on
//!   demand, and the least recently used chunks are dropped. This is what lets a genome-wide gnomAD be used
//!   without `-L` (GATK reads its resources through the index in the same way).

use crate::params::{GermlineResource, GermlineVariant, PanelOfNormals};
use m2_active::{GermlineAllele, LocusResources};
use m2_core::types::SeqDict;
use std::collections::HashMap;
use std::io::{self, BufRead, BufReader, Read};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

#[derive(Clone, Debug)]
struct Site {
    start: i64,
    end: i64,
    variant: GermlineVariant,
    /// htsjdk `VariantContext.isFiltered()`: FILTER is neither `.` nor `PASS`
    filtered: bool,
}

/// Records held in memory, grouped by contig and sorted by start.
#[derive(Clone, Debug, Default)]
struct Table {
    /// per tid, sorted by start (stable = file order)
    by_tid: HashMap<i32, Vec<Site>>,
    /// per tid, the longest reference span (bounds the overlap scan)
    max_span: HashMap<i32, i64>,
}

/// The records of a VCF: all of them, those near some windows, or chunks read on demand (see the module text).
#[derive(Clone, Debug, Default)]
pub struct VcfSites {
    table: Table,
    /// set for a file that is read on demand; `table` is empty then
    lazy: Option<Arc<Lazy>>,
}

/// Genomic size of the chunks of a file read on demand (`M2_RESOURCE_CHUNK_BP` overrides it; the number of chunks
/// kept is 4 per core, at least 32, or `M2_RESOURCE_CACHE_CHUNKS`). None of these changes the output.
pub const CHUNK_BP: i64 = 1 << 18;
/// A tabix-indexed file of at least this many (compressed) bytes is read on demand instead of loaded whole;
/// whether or not there are intervals. `M2_RESOURCE_LAZY_MIN_BYTES` overrides it (0: every indexed file, used by
/// the tests).
pub const LAZY_MIN_BYTES: u64 = 32 << 20;
fn env_number(key: &str) -> Option<u64> { std::env::var(key).ok().and_then(|v| v.parse().ok()) }

fn parse_af(info: &str) -> Vec<Option<f64>> {
    for field in info.split(';') {
        if let Some(v) = field.strip_prefix("AF=") {
            // htsjdk keeps the strings; Mutect2Engine.getAttributeAsDoubleList maps "." to the default
            return v.split(',').map(|x| if x == "." { None } else { x.parse::<f64>().ok() }).collect();
        }
    }
    Vec::new()
}

/// One data line of a VCF: `(tid, site)`, `None` for a contig missing from the dictionary.
fn parse_line(line: &str, seq_dict: &SeqDict, tid_cache: &mut (String, Option<i32>)) -> io::Result<Option<(i32, Site)>> {
    let mut f = line.split('\t');
    let (Some(chrom), Some(pos), Some(_id), Some(r), Some(alt)) = (f.next(), f.next(), f.next(), f.next(), f.next()) else {
        return Err(io::Error::new(io::ErrorKind::InvalidData, format!("malformed VCF line: {line}")));
    };
    let _qual = f.next();
    let filter = f.next().unwrap_or(".");
    let filtered = !(filter == "." || filter == "PASS" || filter.is_empty());
    let info = f.next().unwrap_or("");
    if tid_cache.0 != chrom {
        *tid_cache = (chrom.to_string(), seq_dict.tid(chrom));
    }
    let Some(tid) = tid_cache.1 else { return Ok(None) };
    let start: i64 = pos.parse().map_err(|_| io::Error::new(io::ErrorKind::InvalidData, format!("bad POS in VCF line: {line}")))?;
    let ref_allele = r.to_ascii_uppercase().into_bytes();
    let alt_alleles: Vec<Vec<u8>> = if alt == "." { Vec::new() } else { alt.split(',').map(|a| a.to_ascii_uppercase().into_bytes()).collect() };
    // htsjdk: END INFO key overrides the reference length (symbolic records); otherwise start + len - 1
    let end = info.split(';').find_map(|x| x.strip_prefix("END=")).and_then(|x| x.parse::<i64>().ok()).unwrap_or(start + ref_allele.len() as i64 - 1);
    Ok(Some((tid, Site { start, end, variant: GermlineVariant { ref_allele, alt_alleles, af: parse_af(info) }, filtered })))
}

/// Windows of interest per tid: sorted, disjoint, 1-based closed `(start, end)`.
struct Windows(HashMap<i32, Vec<(i64, i64)>>);

impl Windows {
    fn new(windows: &[(i32, i64, i64)]) -> Windows {
        let mut m: HashMap<i32, Vec<(i64, i64)>> = HashMap::new();
        for &(tid, s, e) in windows { m.entry(tid).or_default().push((s, e)); }
        for v in m.values_mut() {
            v.sort();
            let mut merged: Vec<(i64, i64)> = Vec::with_capacity(v.len());
            for &(s, e) in v.iter() {
                match merged.last_mut() { Some(l) if s <= l.1 + 1 => l.1 = l.1.max(e), _ => merged.push((s, e)) }
            }
            *v = merged;
        }
        Windows(m)
    }
    fn overlaps(&self, tid: i32, start: i64, end: i64) -> bool {
        let Some(v) = self.0.get(&tid) else { return false };
        // first window ending at or after `start`
        let i = v.partition_point(|w| w.1 < start);
        i < v.len() && v[i].0 <= end
    }
}

/// Records of a start-sorted slice that start at `pos`.
fn slice_starting_at(v: &[Site], pos: i64) -> &[Site] {
    let lo = v.partition_point(|s| s.start < pos);
    let hi = v.partition_point(|s| s.start <= pos);
    &v[lo..hi]
}

/// Records of a start-sorted slice that overlap `pos`; `span` bounds the reference length of its records.
fn slice_overlapping(v: &[Site], span: i64, pos: i64) -> impl Iterator<Item = &Site> {
    let lo = v.partition_point(|s| s.start < pos - span + 1);
    let hi = v.partition_point(|s| s.start <= pos);
    v[lo..hi].iter().filter(move |s| s.end >= pos)
}

impl Table {
    fn push(&mut self, tid: i32, site: Site) {
        let span = self.max_span.entry(tid).or_insert(1);
        *span = (*span).max(site.end - site.start + 1);
        self.by_tid.entry(tid).or_default().push(site);
    }

    fn finish(mut self) -> Table {
        for v in self.by_tid.values_mut() {
            v.sort_by_key(|s| s.start);
            v.shrink_to_fit();
        }
        self
    }

    fn from_reader_filtered<R: Read>(reader: R, seq_dict: &SeqDict, windows: Option<&Windows>) -> io::Result<Table> {
        let mut sites = Table::default();
        let mut tid_cache: (String, Option<i32>) = (String::new(), None);
        for line in BufReader::new(reader).lines() {
            let line = line?;
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let Some((tid, site)) = parse_line(&line, seq_dict, &mut tid_cache)? else { continue };
            if windows.is_some_and(|w| !w.overlaps(tid, site.start, site.end)) { continue; }
            sites.push(tid, site);
        }
        Ok(sites.finish())
    }

    /// Indexed read of the records overlapping the windows; `None` if the index cannot be used.
    fn from_tabix(p: &Path, seq_dict: &SeqDict, windows: &Windows) -> io::Result<Option<Table>> {
        use rust_htslib::tbx::{self, Read as TbxRead};
        let Ok(mut reader) = tbx::Reader::from_path(p) else { return Ok(None) };
        let mut sites = Table::default();
        let mut tids: Vec<i32> = windows.0.keys().copied().collect();
        tids.sort();
        let mut tid_cache: (String, Option<i32>) = (String::new(), None);
        let mut line = Vec::new();
        for tid in tids {
            let Ok(tbx_tid) = reader.tid(seq_dict.name(tid)) else { continue };
            let mut prev_end = 0i64;
            for &(start, end) in &windows.0[&tid] {
                if reader.fetch(tbx_tid, (start - 1).max(0) as u64, end as u64).is_err() { return Ok(None); }
                loop {
                    line.clear();
                    match reader.read(&mut line) {
                        Ok(true) => {}
                        Ok(false) => break,
                        Err(e) => return Err(io::Error::other(format!("{}: {e}", p.display()))),
                    }
                    let text = std::str::from_utf8(&line).map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "VCF line is not UTF-8"))?;
                    if text.is_empty() || text.starts_with('#') { continue; }
                    let Some((t, site)) = parse_line(text, seq_dict, &mut tid_cache)? else { continue };
                    // the index answers by bins: keep true overlaps only, and nothing an earlier window delivered
                    if t != tid || site.end < start || site.start > end || site.start <= prev_end { continue; }
                    sites.push(tid, site);
                }
                prev_end = end;
            }
        }
        Ok(Some(sites.finish()))
    }

    fn len(&self) -> usize { self.by_tid.values().map(Vec::len).sum() }

    fn slice(&self, tid: i32) -> (&[Site], i64) {
        (self.by_tid.get(&tid).map_or(&[], |v| v.as_slice()), self.max_span.get(&tid).copied().unwrap_or(1))
    }
}

/// The records overlapping one chunk of a contig, sorted by start (stable = file order).
#[derive(Debug)]
struct Chunk {
    tid: i32,
    /// 1-based closed
    start: i64,
    end: i64,
    sites: Vec<Site>,
    /// the longest reference span among `sites`
    span: i64,
}

impl Chunk {
    fn covers(&self, tid: i32, pos: i64) -> bool { self.tid == tid && self.start <= pos && pos <= self.end }
}

#[derive(Debug, Default)]
struct ChunkCache {
    chunks: HashMap<(i32, i64), (Arc<Chunk>, u64)>,
    tick: u64,
}

/// A tabix-indexed file read on demand.
struct Lazy {
    path: PathBuf,
    /// for a remote file: the local copy of its index
    remote_index: Option<PathBuf>,
    /// an uncompressed file with a Tribble index (`.idx`) instead of a block-gzipped one with a tabix index
    tribble: Option<crate::tribble::TribbleIndex>,
    /// idle handles of an uncompressed file
    raw_files: Mutex<Vec<m2_core::remote::RawFile>>,
    seq_dict: SeqDict,
    /// idle readers; every load takes one (or opens another) and puts it back
    readers: Mutex<Vec<rust_htslib::tbx::Reader>>,
    cache: Mutex<ChunkCache>,
    /// genomic size of a chunk
    chunk_bp: i64,
    /// number of chunks kept
    capacity: usize,
}

impl std::fmt::Debug for Lazy {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result { write!(f, "Lazy({})", self.path.display()) }
}

impl Lazy {
    fn new_reader(path: &Path, remote_index: Option<&Path>) -> io::Result<rust_htslib::tbx::Reader> {
        match remote_index {
            Some(index) => m2_core::remote::tabix_reader(&path.to_string_lossy(), index),
            None => rust_htslib::tbx::Reader::from_path(path).map_err(|e| io::Error::other(format!("{}: {e}", path.display()))),
        }
    }

    /// An uncompressed VCF (local or remote) with its Tribble index.
    fn open_tribble(p: &Path, index: crate::tribble::TribbleIndex, seq_dict: &SeqDict, chunk_bp: Option<i64>, capacity: Option<usize>) -> Lazy {
        let (chunk_bp, capacity) = Self::tuning(chunk_bp, capacity);
        Lazy { chunk_bp, capacity, remote_index: None, tribble: Some(index), raw_files: Mutex::new(Vec::new()), path: p.to_path_buf(),
               seq_dict: SeqDict { names: seq_dict.names.clone(), lengths: seq_dict.lengths.clone() }, readers: Mutex::new(Vec::new()), cache: Mutex::new(ChunkCache::default()) }
    }

    fn tuning(chunk_bp: Option<i64>, capacity: Option<usize>) -> (i64, usize) {
        let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
        (chunk_bp.or(env_number("M2_RESOURCE_CHUNK_BP").map(|n| n as i64)).unwrap_or(CHUNK_BP).max(1),
         capacity.or(env_number("M2_RESOURCE_CACHE_CHUNKS").map(|n| n as usize)).unwrap_or((4 * threads).max(32)).max(1))
    }

    /// Passes the records of the byte ranges the Tribble index names for `[start, end]` to `visit`.
    fn scan_tribble(&self, index: &crate::tribble::TribbleIndex, tid: i32, start: i64, end: i64, visit: &mut dyn FnMut(Site) -> bool) -> io::Result<()> {
        let blocks = index.blocks(self.seq_dict.name(tid), start, end);
        if blocks.is_empty() { return Ok(()); }
        let idle = self.raw_files.lock().unwrap().pop();
        let mut file = match idle { Some(f) => f, None => m2_core::remote::RawFile::open(&self.path.to_string_lossy())? };
        let mut tid_cache: (String, Option<i32>) = (String::new(), None);
        let mut buf = vec![0u8; 1 << 18];
        'blocks: for (pos, size) in blocks {
            file.seek_to(pos as u64)?;
            // blocks begin and end at line boundaries; `pending` carries a line across two reads
            let (mut left, mut pending) = (size as usize, Vec::new());
            while left > 0 {
                let want = left.min(buf.len());
                let n = file.read(&mut buf[..want])?;
                if n == 0 { break; }
                left -= n;
                pending.extend_from_slice(&buf[..n]);
                let complete = if left == 0 { pending.len() } else { pending.iter().rposition(|&b| b == b'\n').map_or(0, |i| i + 1) };
                for line in pending[..complete].split(|&b| b == b'\n') {
                    let text = std::str::from_utf8(line).map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "VCF line is not UTF-8"))?;
                    let text = text.strip_suffix('\r').unwrap_or(text);
                    if text.is_empty() || text.starts_with('#') { continue; }
                    let Some((t, site)) = parse_line(text, &self.seq_dict, &mut tid_cache)? else { continue };
                    if t != tid || site.end < start || site.start > end { continue; }
                    if !visit(site) { break 'blocks; }
                }
                pending.drain(..complete);
            }
        }
        self.raw_files.lock().unwrap().push(file);
        Ok(())
    }

    fn open(p: &Path, remote_index: Option<PathBuf>, seq_dict: &SeqDict, chunk_bp: Option<i64>, capacity: Option<usize>) -> Option<Lazy> {
        let reader = Self::new_reader(p, remote_index.as_deref()).ok()?;
        let threads = std::thread::available_parallelism().map_or(1, |n| n.get());
        let capacity = capacity.or(env_number("M2_RESOURCE_CACHE_CHUNKS").map(|n| n as usize)).unwrap_or((4 * threads).max(32)).max(1);
        let chunk_bp = chunk_bp.or(env_number("M2_RESOURCE_CHUNK_BP").map(|n| n as i64)).unwrap_or(CHUNK_BP).max(1);
        Some(Lazy { chunk_bp, remote_index, tribble: None, raw_files: Mutex::new(Vec::new()), path: p.to_path_buf(), seq_dict: SeqDict { names: seq_dict.names.clone(), lengths: seq_dict.lengths.clone() }, readers: Mutex::new(vec![reader]),
                    cache: Mutex::new(ChunkCache::default()), capacity })
    }

    fn with_reader<R>(&self, f: impl FnOnce(&mut rust_htslib::tbx::Reader) -> io::Result<R>) -> R {
        let idle = self.readers.lock().unwrap().pop();
        let mut reader = match idle {
            Some(r) => r,
            None => Self::new_reader(&self.path, self.remote_index.as_deref()).unwrap_or_else(|e| panic!("{e}")),
        };
        // a read error in the middle of a run cannot be returned through the query interfaces: stop, as GATK does
        let r = f(&mut reader).unwrap_or_else(|e| panic!("cannot read {}: {e}", self.path.display()));
        self.readers.lock().unwrap().push(reader);
        r
    }

    /// Passes the records of contig `tid` overlapping `[start, end]` to `visit`, in file order, until it returns
    /// false.
    fn scan(&self, tid: i32, start: i64, end: i64, mut visit: impl FnMut(Site) -> bool) {
        use rust_htslib::tbx::Read as TbxRead;
        if tid < 0 || tid as usize >= self.seq_dict.names.len() || end < start { return; }
        if let Some(index) = &self.tribble {
            // a read error in the middle of a run cannot be returned through the query interfaces: stop, as GATK does
            self.scan_tribble(index, tid, start, end, &mut visit).unwrap_or_else(|e| panic!("cannot read {}: {e}", self.path.display()));
            return;
        }
        self.with_reader(|reader| {
            let Ok(tbx_tid) = reader.tid(self.seq_dict.name(tid)) else { return Ok(()) };
            reader.fetch(tbx_tid, (start - 1).max(0) as u64, end.max(1) as u64).map_err(|e| io::Error::other(e.to_string()))?;
            let mut tid_cache: (String, Option<i32>) = (String::new(), None);
            let mut line = Vec::new();
            loop {
                line.clear();
                if !reader.read(&mut line).map_err(|e| io::Error::other(e.to_string()))? { break; }
                let text = std::str::from_utf8(&line).map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "VCF line is not UTF-8"))?;
                if text.is_empty() || text.starts_with('#') { continue; }
                let Some((t, site)) = parse_line(text, &self.seq_dict, &mut tid_cache)? else { continue };
                // the index answers by bins: true overlaps only
                if t != tid || site.end < start || site.start > end { continue; }
                if !visit(site) { break; }
            }
            Ok(())
        })
    }

    fn load(&self, tid: i32, index: i64) -> Chunk {
        let (start, end) = (index * self.chunk_bp + 1, (index + 1) * self.chunk_bp);
        let mut sites = Vec::new();
        if index >= 0 { self.scan(tid, start, end, |s| { sites.push(s); true }); }
        sites.sort_by_key(|s| s.start);
        sites.shrink_to_fit();
        let span = sites.iter().map(|s| s.end - s.start + 1).max().unwrap_or(1).max(1);
        Chunk { tid, start, end, sites, span }
    }

    /// The chunk containing `pos`.
    fn chunk(&self, tid: i32, pos: i64) -> Arc<Chunk> {
        let key = (tid, (pos - 1).div_euclid(self.chunk_bp));
        {
            let mut cache = self.cache.lock().unwrap();
            cache.tick += 1;
            let tick = cache.tick;
            if let Some(entry) = cache.chunks.get_mut(&key) {
                entry.1 = tick;
                return entry.0.clone();
            }
        }
        // not under the lock: other threads keep working; two threads may load the same chunk, which is harmless
        let chunk = Arc::new(self.load(key.0, key.1));
        let mut cache = self.cache.lock().unwrap();
        cache.tick += 1;
        let tick = cache.tick;
        cache.chunks.insert(key, (chunk.clone(), tick));
        while cache.chunks.len() > self.capacity {
            let oldest = *cache.chunks.iter().min_by_key(|(_, v)| v.1).unwrap().0;
            cache.chunks.remove(&oldest);
        }
        chunk
    }

    /// The chunk containing `pos`, through the caller's own last chunk (no lock while it stays inside one chunk).
    fn chunk_through<'a>(&self, cursor: &'a mut Cursor, tid: i32, pos: i64) -> &'a Chunk {
        if !cursor.0.as_ref().is_some_and(|c| c.covers(tid, pos)) { cursor.0 = Some(self.chunk(tid, pos)); }
        cursor.0.as_ref().unwrap()
    }
}

/// The last chunk a caller used of a file read on demand (see [`Lazy::chunk_through`]).
#[derive(Clone, Debug, Default)]
struct Cursor(Option<Arc<Chunk>>);

impl VcfSites {
    /// Parses VCF text. Records on contigs missing from `seq_dict` are skipped.
    pub fn from_reader<R: Read>(reader: R, seq_dict: &SeqDict) -> io::Result<VcfSites> {
        Ok(VcfSites { table: Table::from_reader_filtered(reader, seq_dict, None)?, lazy: None })
    }

    /// Opens a `.vcf` or `.vcf.gz` (gzip / bgzip) file. A block-gzipped file of [`LAZY_MIN_BYTES`] or more with a
    /// tabix index is not loaded: its records are read on demand. Anything else is read into memory.
    pub fn open<P: AsRef<Path>>(path: P, seq_dict: &SeqDict) -> io::Result<VcfSites> {
        Self::open_impl(path.as_ref(), seq_dict, None)
    }

    /// Like [`VcfSites::open`], but keeps only the records overlapping one of `windows` (`(tid, start, end)`,
    /// 1-based closed, any order, may overlap). The caller passes the traversal intervals padded by more than
    /// any query can reach beyond them, so every query answers as with the whole file. A block-gzipped file with
    /// a tabix index (`.tbi`) is read through the index (GATK always does that); any other file is streamed once.
    /// A large indexed file is read on demand as in `open`, and the windows are not needed.
    pub fn open_within<P: AsRef<Path>>(path: P, seq_dict: &SeqDict, windows: &[(i32, i64, i64)]) -> io::Result<VcfSites> {
        Self::open_impl(path.as_ref(), seq_dict, Some(&Windows::new(windows)))
    }

    fn open_impl(p: &Path, seq_dict: &SeqDict, windows: Option<&Windows>) -> io::Result<VcfSites> {
        if let Some(url) = p.to_str().filter(|s| m2_core::remote::is_remote(s)) {
            // gs://, s3://, http(s)://: with a tabix index the records are read on demand with range requests
            // whatever the size; any other file is copied and then read like a local one
            let tbi = m2_core::remote::index_candidates(url, &["tbi"]).remove(0);
            if let Some(index) = m2_core::remote::localize_first(&[tbi]) {
                if let Some(lazy) = Lazy::open(p, Some(index), seq_dict, None, None) { return Ok(VcfSites { table: Table::default(), lazy: Some(Arc::new(lazy)) }); }
            }
            // an uncompressed file with a Tribble index (the b37 best-practices resources): the index says how
            // large the file is; a large one is read on demand as well
            let idx = m2_core::remote::index_candidates(url, &["idx"]).remove(0);
            if let Some(index) = m2_core::remote::localize_first(&[idx]).and_then(|p| std::fs::read(p).ok()).and_then(|d| crate::tribble::TribbleIndex::parse(&d).ok()) {
                if index.indexed_file_size as u64 >= env_number("M2_RESOURCE_LAZY_MIN_BYTES").unwrap_or(LAZY_MIN_BYTES) {
                    return Ok(VcfSites { table: Table::default(), lazy: Some(Arc::new(Lazy::open_tribble(p, index, seq_dict, None, None))) });
                }
            }
            let local = m2_core::remote::localize(url)?;
            return Self::open_impl(&local, seq_dict, windows);
        }
        let mut magic = [0u8; 2];
        let mut file = std::fs::File::open(p)?;
        let n = file.read(&mut magic)?;
        let table = if n == 2 && magic == [0x1f, 0x8b] {
            let mut tbi = p.as_os_str().to_os_string();
            tbi.push(".tbi");
            let has_index = Path::new(&tbi).exists();
            // with or without intervals: on the hg38 gnomAD, reading on demand is also faster than loading the
            // records near a few megabases of intervals up front
            if has_index && file.metadata()?.len() >= env_number("M2_RESOURCE_LAZY_MIN_BYTES").unwrap_or(LAZY_MIN_BYTES) {
                if let Some(lazy) = Lazy::open(p, None, seq_dict, None, None) { return Ok(VcfSites { table: Table::default(), lazy: Some(Arc::new(lazy)) }); }
            }
            if let (Some(w), true) = (windows, has_index) {
                if let Some(sites) = Table::from_tabix(p, seq_dict, w)? { return Ok(VcfSites { table: sites, lazy: None }); }
            }
            let reader = rust_htslib::bgzf::Reader::from_path(p).map_err(|e| io::Error::other(e.to_string()))?;
            Table::from_reader_filtered(reader, seq_dict, windows)?
        } else {
            // uncompressed with a Tribble index written for the file as it is now: a large one is read on demand
            let size = file.metadata()?.len();
            if size >= env_number("M2_RESOURCE_LAZY_MIN_BYTES").unwrap_or(LAZY_MIN_BYTES) {
                let mut idx = p.as_os_str().to_os_string();
                idx.push(".idx");
                if let Some(index) = std::fs::read(&idx).ok().and_then(|d| crate::tribble::TribbleIndex::parse(&d).ok()).filter(|i| i.indexed_file_size as u64 == size) {
                    return Ok(VcfSites { table: Table::default(), lazy: Some(Arc::new(Lazy::open_tribble(p, index, seq_dict, None, None))) });
                }
            }
            Table::from_reader_filtered(std::fs::File::open(p)?, seq_dict, windows)?
        };
        Ok(VcfSites { table, lazy: None })
    }

    /// Opens a block-gzipped file with a tabix index, or an uncompressed one with a Tribble index (`.idx`), for
    /// reading on demand whatever its size, with chunks of
    /// `chunk_bp` bases of which `capacity` are kept (`None`: the defaults). For tests and experiments; `open`
    /// decides by itself.
    pub fn open_on_demand<P: AsRef<Path>>(path: P, seq_dict: &SeqDict, chunk_bp: Option<i64>, capacity: Option<usize>) -> io::Result<VcfSites> {
        let p = path.as_ref();
        let mut idx = p.as_os_str().to_os_string();
        idx.push(".idx");
        if let Ok(data) = std::fs::read(&idx) {
            let index = crate::tribble::TribbleIndex::parse(&data)?;
            return Ok(VcfSites { table: Table::default(), lazy: Some(Arc::new(Lazy::open_tribble(p, index, seq_dict, chunk_bp, capacity))) });
        }
        let lazy = Lazy::open(p, None, seq_dict, chunk_bp, capacity).ok_or_else(|| io::Error::other(format!("{}: not a block-gzipped file with a tabix index", p.display())))?;
        Ok(VcfSites { table: Table::default(), lazy: Some(Arc::new(lazy)) })
    }

    /// true if the records are read on demand through the index rather than held in memory
    pub fn is_on_demand(&self) -> bool { self.lazy.is_some() }

    /// Number of records held in memory (for a file read on demand: in the chunks kept at this moment).
    pub fn len(&self) -> usize {
        match &self.lazy {
            Some(l) => l.cache.lock().unwrap().chunks.values().map(|c| c.0.sites.len()).sum(),
            None => self.table.len(),
        }
    }
    pub fn is_empty(&self) -> bool { self.len() == 0 }

    /// "N records", or how the file is read
    pub fn describe(&self) -> String {
        match &self.lazy {
            Some(_) => "read on demand through its index".to_string(),
            None => format!("{} records", self.table.len()),
        }
    }

    fn starting_at(&self, tid: i32, pos: i64) -> Vec<Site> {
        match &self.lazy {
            Some(l) => slice_starting_at(&l.chunk(tid, pos).sites, pos).to_vec(),
            None => slice_starting_at(self.table.slice(tid).0, pos).to_vec(),
        }
    }

    fn any_starting_at(&self, tid: i32, pos: i64) -> bool {
        match &self.lazy {
            Some(l) => !slice_starting_at(&l.chunk(tid, pos).sites, pos).is_empty(),
            None => !slice_starting_at(self.table.slice(tid).0, pos).is_empty(),
        }
    }

    /// Calls `f` with the records overlapping `pos` (ascending start, file order among equal starts).
    fn with_overlapping<R>(&self, cursor: &mut Cursor, tid: i32, pos: i64, f: impl FnOnce(&mut dyn Iterator<Item = &Site>) -> R) -> R {
        match &self.lazy {
            Some(l) => {
                let c = l.chunk_through(cursor, tid, pos);
                f(&mut slice_overlapping(&c.sites, c.span, pos))
            }
            None => {
                let (v, span) = self.table.slice(tid);
                f(&mut slice_overlapping(v, span, pos))
            }
        }
    }
}

/// A record of a [`VcfSites`] as the force-calling code (`--alleles`) sees it.
#[derive(Clone, Copy, Debug)]
pub struct SiteRecord<'a> {
    pub start: i64,
    pub end: i64,
    pub ref_allele: &'a [u8],
    pub alt_alleles: &'a [Vec<u8>],
    pub filtered: bool,
}

/// The answer of [`VcfSites::records_overlapping`].
#[derive(Clone, Debug, Default)]
pub struct RecordSet(Vec<Site>);

impl RecordSet {
    pub fn iter(&self) -> impl Iterator<Item = SiteRecord<'_>> {
        self.0.iter().map(Site::record)
    }
    pub fn len(&self) -> usize { self.0.len() }
    pub fn is_empty(&self) -> bool { self.0.is_empty() }
}

impl Site {
    fn record(&self) -> SiteRecord<'_> {
        SiteRecord { start: self.start, end: self.end, ref_allele: &self.variant.ref_allele, alt_alleles: &self.variant.alt_alleles, filtered: self.filtered }
    }
}

impl VcfSites {
    /// Records overlapping `[start, end]` on `tid` (`FeatureContext.getValues(input, interval)`): ascending start,
    /// file order among equal starts.
    pub fn records_overlapping(&self, tid: i32, start: i64, end: i64) -> RecordSet {
        let Some(l) = &self.lazy else {
            let (v, span) = self.table.slice(tid);
            let lo = v.partition_point(|s| s.start < start - span + 1);
            let hi = v.partition_point(|s| s.start <= end);
            return RecordSet(v[lo..hi].iter().filter(|s| s.end >= start).cloned().collect());
        };
        let mut out = Vec::new();
        let mut pos = start;
        while pos <= end {
            let c = l.chunk(tid, pos);
            // a chunk holds every record overlapping it: those that began in an earlier chunk were taken there
            out.extend(c.sites.iter().filter(|s| s.end >= start && s.start <= end && (pos == start || s.start >= c.start)).cloned());
            pos = c.end + 1;
        }
        RecordSet(out)
    }

    /// The smallest locus `>= pos` on `tid` covered by a record accepted by `accept`.
    pub fn next_covered_locus(&self, tid: i32, pos: i64, accept: impl Fn(&SiteRecord) -> bool) -> Option<i64> {
        let Some(l) = &self.lazy else {
            let v: &[Site] = self.table.by_tid.get(&tid)?;
            let span = self.table.max_span.get(&tid).copied().unwrap_or(1);
            let lo = v.partition_point(|s| s.start < pos - span + 1);
            for s in &v[lo..] {
                if s.end < pos { continue; }
                if !accept(&s.record()) { continue; }
                // sorted by start: records starting at or before `pos` cover `pos` itself, the first later one is the minimum
                return Some(s.start.max(pos));
            }
            return None;
        };
        if tid < 0 || tid as usize >= l.seq_dict.names.len() { return None; }
        // the chunk of `pos` (usually in memory), then the rest of the contig straight from the file
        let c = l.chunk(tid, pos);
        if let Some(s) = c.sites.iter().find(|s| s.end >= pos && accept(&s.record())) { return Some(s.start.max(pos)); }
        let mut found = None;
        l.scan(tid, c.end + 1, l.seq_dict.len(tid).max(1 << 29), |s| {
            // records that began inside the chunk were looked at above
            if s.start <= c.end || !accept(&s.record()) { return true; }
            found = Some(s.start);
            false
        });
        found
    }
}

impl GermlineResource for VcfSites {
    fn variants_starting_at(&self, tid: i32, pos: i64) -> Vec<GermlineVariant> {
        self.starting_at(tid, pos).into_iter().map(|s| s.variant).collect()
    }
}

impl PanelOfNormals for VcfSites {
    fn has_site(&self, tid: i32, pos: i64) -> bool { self.any_starting_at(tid, pos) }
}

/// Adapter for the active-region side (`m2_active::Traversal::set_locus_resources`): germline resource and/or
/// panel of normals as `Mutect2Engine.isActive` queries them (records OVERLAPPING the locus).
#[derive(Clone, Default)]
pub struct ActiveRegionResources {
    pub germline_resource: Option<Arc<VcfSites>>,
    pub panel_of_normals: Option<Arc<VcfSites>>,
    /// `--alleles` (force-calling): loci overlapped by one of its records are always active
    pub given_alleles: Option<Arc<VcfSites>>,
    /// `--force-call-filtered-alleles`: filtered records of the alleles VCF count as well
    pub force_call_filtered: bool,
    /// this traversal's last chunk of each file that is read on demand
    cursors: [Cursor; 3],
    /// the last answer of `next_forced_active`: `(tid, from, answer)`. It also answers every later question
    /// between `from` and the answer (a pure function of the alleles file).
    next_forced_memo: Option<(i32, i64, Option<i64>)>,
}

impl LocusResources for ActiveRegionResources {
    fn try_clone(&self) -> Option<Box<dyn LocusResources>> { Some(Box::new(self.clone())) }
    fn is_forced_active(&mut self, tid: i32, pos: i64) -> bool {
        let fcf = self.force_call_filtered;
        let Some(g) = &self.given_alleles else { return false };
        g.with_overlapping(&mut self.cursors[2], tid, pos, |mut it| Iterator::any(&mut it, |s| fcf || !s.filtered))
    }
    fn next_forced_active(&mut self, tid: i32, pos: i64) -> Option<i64> {
        let fcf = self.force_call_filtered;
        let g = self.given_alleles.as_ref()?;
        if !g.is_on_demand() { return g.next_covered_locus(tid, pos, |r| fcf || !r.filtered); }
        if let Some((t, from, answer)) = self.next_forced_memo {
            if t == tid && from <= pos && answer.is_none_or(|a| pos <= a) { return answer; }
        }
        let answer = g.next_covered_locus(tid, pos, |r| fcf || !r.filtered);
        self.next_forced_memo = Some((tid, pos, answer));
        answer
    }
    fn germline_alleles(&mut self, tid: i32, pos: i64) -> Vec<GermlineAllele> {
        let Some(g) = &self.germline_resource else { return Vec::new() };
        g.with_overlapping(&mut self.cursors[0], tid, pos, |it| {
            let mut out = Vec::new();
            for s in it {
                // getAttributeAsDoubleList(germlineVC, AF, 0.0); isActive walks the AF list and takes the ALT at
                // the same index (Java would throw if AF had more entries than ALT alleles)
                for (i, af) in s.variant.af.iter().enumerate() {
                    let Some(alt) = s.variant.alt_alleles.get(i) else { break };
                    out.push(GermlineAllele { af: af.unwrap_or(0.0), ref_len: s.variant.ref_allele.len(), alt_len: alt.len(), ref_first_base: s.variant.ref_allele[0] });
                }
            }
            out
        })
    }
    fn in_pon(&mut self, tid: i32, pos: i64) -> bool {
        let Some(p) = &self.panel_of_normals else { return false };
        p.with_overlapping(&mut self.cursors[1], tid, pos, |it| it.next().is_some())
    }
}
