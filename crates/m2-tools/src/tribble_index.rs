//! The Tribble index (`<file>.idx`) htsjdk writes next to an uncompressed VCF output when
//! `--create-output-variant-index` is on (`IndexingVariantContextWriter` with a
//! `DynamicIndexCreator(path, IndexBalanceApproach.FOR_SEEK_TIME)`): a `LinearIndex` with adaptively merged bins
//! or, for dense files, an `IntervalTreeIndex`.
//!
//! The index is derived from the finished file: the byte offset of every record line, its contig, start and
//! end, the file's size and modification time (both are stored in the index header, as htsjdk reads them after
//! it has closed the VCF), and the `##contig` lines (the `DICT:` properties of the sequence dictionary).

use crate::Res;
use m2_filter::jmath::double_to_string;
use std::path::{Path, PathBuf};

/// `LinearIndexCreator` bin width of `FOR_SEEK_TIME`: `max(200, DEFAULT_BIN_WIDTH / 4)`
const LINEAR_BIN_WIDTH: i32 = 2000;
/// `IntervalIndexCreator` features per interval of `FOR_SEEK_TIME`: `max(20, DEFAULT_FEATURE_COUNT / 8)`
const FEATURES_PER_INTERVAL: i32 = 75;
/// `LinearIndex.MAX_FEATURES_PER_BIN`
const MAX_FEATURES_PER_BIN: f64 = 100.0;
const MAX_BIN_WIDTH: i32 = 1_000_000_000;
const MAX_BIN_WIDTH_FOR_OCCUPIED_CHR_INDEX: i64 = 1_024_000;

/// One record of the indexed file.
#[derive(Clone, Debug)]
pub struct Feature<'a> {
    pub contig: &'a str,
    pub start: i32,
    pub end: i32,
    /// offset of the first byte of the record's line
    pub file_position: i64,
}

#[derive(Clone, Debug, PartialEq)]
struct Block {
    start: i64,
    size: i64,
}

// ---- LinearIndex ----

#[derive(Clone, Debug)]
struct LinearChr {
    name: String,
    bin_width: i32,
    longest_feature: i32,
    n_features: i32,
    blocks: Vec<Block>,
}

impl LinearChr {
    fn optimize_score(&self) -> f64 {
        let total: i64 = self.blocks.iter().map(|b| b.size).sum();
        let feature_size = (1.0 * total as f64) / self.n_features as f64;
        let mut m = -1.0f64;
        for b in &self.blocks {
            let n = b.size as f64 / feature_size;
            if m == -1.0 || n > m {
                m = n;
            }
        }
        m
    }

    fn bad_bin_width(&self) -> bool {
        if self.bin_width > MAX_BIN_WIDTH || self.bin_width < 0 {
            return true;
        }
        self.n_features > 1 && self.bin_width as i64 > MAX_BIN_WIDTH_FOR_OCCUPIED_CHR_INDEX
    }

    fn merge_blocks(&self) -> LinearChr {
        let mut merged = LinearChr { name: self.name.clone(), bin_width: self.bin_width.wrapping_mul(2), longest_feature: self.longest_feature, n_features: self.n_features, blocks: Vec::with_capacity(self.blocks.len() / 2 + 1) };
        for pair in self.blocks.chunks(2) {
            merged.blocks.push(Block { start: pair[0].start, size: pair.iter().map(|b| b.size).sum() });
        }
        merged
    }

    /// `ChrIndex.optimize(threshold)`: double the bin width while the densest bin holds at most `threshold` features
    fn optimize(self, threshold: f64) -> LinearChr {
        let mut idx = self.clone();
        let mut best = self;
        loop {
            let score = idx.optimize_score();
            if score > threshold || idx.blocks.len() == 1 || idx.bad_bin_width() {
                break;
            }
            best = idx.clone();
            idx = idx.merge_blocks();
        }
        best
    }

    fn write(&self, out: &mut Vec<u8>) {
        write_string(out, &self.name);
        out.extend_from_slice(&self.bin_width.to_le_bytes());
        out.extend_from_slice(&(self.blocks.len() as i32).to_le_bytes());
        out.extend_from_slice(&self.longest_feature.to_le_bytes());
        out.extend_from_slice(&0i32.to_le_bytes());
        out.extend_from_slice(&self.n_features.to_le_bytes());
        let (mut pos, mut size) = (0i64, 0i64);
        for b in &self.blocks {
            pos = b.start;
            size = b.size;
            out.extend_from_slice(&pos.to_le_bytes());
        }
        out.extend_from_slice(&(pos + size).to_le_bytes());
    }
}

/// `LinearIndexCreator` (`addFeature` for every feature, then `finalizeIndex` without `optimize`)
fn linear_chromosomes(features: &[Feature], final_position: i64, bin_width: i32) -> Vec<LinearChr> {
    let mut chrs: Vec<LinearChr> = Vec::new();
    let mut blocks: Vec<Block> = Vec::new();
    let mut longest = 0i32;
    let close = |chr: &mut LinearChr, blocks: &mut Vec<Block>, end: i64| {
        for x in 0..blocks.len() {
            let stop = if x + 1 == blocks.len() { end } else { blocks[x + 1].start };
            blocks[x].size = stop - blocks[x].start;
        }
        chr.blocks.append(blocks);
    };
    for f in features {
        if chrs.last().map(|c| c.name.as_str()) != Some(f.contig) {
            if let Some(last) = chrs.last_mut() {
                close(last, &mut blocks, f.file_position);
            }
            chrs.push(LinearChr { name: f.contig.to_string(), bin_width, longest_feature: 0, n_features: 0, blocks: Vec::new() });
            blocks.clear();
            blocks.push(Block { start: f.file_position, size: 0 });
            longest = 0;
        }
        while f.start > (blocks.len() as i32).wrapping_mul(bin_width) {
            blocks.push(Block { start: f.file_position, size: 0 });
        }
        let chr = chrs.last_mut().expect("chromosome");
        if (f.end - f.start) + 1 > longest {
            longest = (f.end - f.start) + 1;
            chr.longest_feature = chr.longest_feature.max(longest);
        }
        chr.n_features += 1;
    }
    if let Some(last) = chrs.last_mut() {
        close(last, &mut blocks, final_position);
    }
    chrs
}

// ---- IntervalTreeIndex ----

#[derive(Clone, Debug)]
struct Interval {
    start: i32,
    end: i32,
    block: Block,
}

/// htsjdk's `IntervalTree` (a red-black tree keyed by interval start) as far as the index needs it: insertion
/// and the pre-order listing `getIntervals()` that `ChrIndex.write` stores.
struct IntervalTree {
    /// node 0 is the NIL sentinel
    nodes: Vec<Node>,
    root: usize,
}

struct Node {
    interval: Interval,
    left: usize,
    right: usize,
    parent: usize,
    red: bool,
}

const NIL: usize = 0;

impl IntervalTree {
    fn new() -> IntervalTree {
        IntervalTree { nodes: vec![Node { interval: Interval { start: 0, end: 0, block: Block { start: 0, size: 0 } }, left: NIL, right: NIL, parent: NIL, red: false }], root: NIL }
    }

    fn left_rotate(&mut self, x: usize) {
        let y = self.nodes[x].right;
        let yl = self.nodes[y].left;
        self.nodes[x].right = yl;
        if yl != NIL {
            self.nodes[yl].parent = x;
        }
        let xp = self.nodes[x].parent;
        self.nodes[y].parent = xp;
        if xp == NIL {
            self.root = y;
        } else if self.nodes[xp].left == x {
            self.nodes[xp].left = y;
        } else {
            self.nodes[xp].right = y;
        }
        self.nodes[y].left = x;
        self.nodes[x].parent = y;
    }

    fn right_rotate(&mut self, x: usize) {
        let y = self.nodes[x].left;
        let yr = self.nodes[y].right;
        self.nodes[x].left = yr;
        if yr != NIL {
            self.nodes[yr].parent = x;
        }
        let xp = self.nodes[x].parent;
        self.nodes[y].parent = xp;
        if xp == NIL {
            self.root = y;
        } else if self.nodes[xp].right == x {
            self.nodes[xp].right = y;
        } else {
            self.nodes[xp].left = y;
        }
        self.nodes[y].right = x;
        self.nodes[x].parent = y;
    }

    fn insert(&mut self, interval: Interval) {
        let start = interval.start;
        self.nodes.push(Node { interval, left: NIL, right: NIL, parent: NIL, red: true });
        let mut x = self.nodes.len() - 1;
        // treeInsert
        let mut node = self.root;
        let mut y = NIL;
        while node != NIL {
            y = node;
            node = if start <= self.nodes[node].interval.start { self.nodes[node].left } else { self.nodes[node].right };
        }
        self.nodes[x].parent = y;
        if y == NIL {
            self.root = x;
        } else if start <= self.nodes[y].interval.start {
            self.nodes[y].left = x;
        } else {
            self.nodes[y].right = x;
        }
        // red-black fix-up
        self.nodes[x].red = true;
        while x != self.root && self.nodes[self.nodes[x].parent].red {
            let p = self.nodes[x].parent;
            let g = self.nodes[p].parent;
            if p == self.nodes[g].left {
                let uncle = self.nodes[g].right;
                if self.nodes[uncle].red {
                    self.nodes[p].red = false;
                    self.nodes[uncle].red = false;
                    self.nodes[g].red = true;
                    x = g;
                } else {
                    if x == self.nodes[p].right {
                        x = p;
                        self.left_rotate(x);
                    }
                    let p = self.nodes[x].parent;
                    let g = self.nodes[p].parent;
                    self.nodes[p].red = false;
                    self.nodes[g].red = true;
                    self.right_rotate(g);
                }
            } else {
                let uncle = self.nodes[g].left;
                if self.nodes[uncle].red {
                    self.nodes[p].red = false;
                    self.nodes[uncle].red = false;
                    self.nodes[g].red = true;
                    x = g;
                } else {
                    if x == self.nodes[p].left {
                        x = p;
                        self.right_rotate(x);
                    }
                    let p = self.nodes[x].parent;
                    let g = self.nodes[p].parent;
                    self.nodes[p].red = false;
                    self.nodes[g].red = true;
                    self.left_rotate(g);
                }
            }
        }
        let root = self.root;
        self.nodes[root].red = false;
        // the sentinel may have been coloured by the fix-up of a tree of height one; Java's NIL is shared and black
        self.nodes[NIL].red = false;
    }

    /// `getIntervals()`: node, left subtree, right subtree
    fn intervals(&self) -> Vec<&Interval> {
        let mut out = Vec::with_capacity(self.nodes.len() - 1);
        let mut stack = Vec::new();
        if self.root != NIL {
            stack.push(self.root);
        }
        while let Some(n) = stack.pop() {
            out.push(&self.nodes[n].interval);
            if self.nodes[n].right != NIL {
                stack.push(self.nodes[n].right);
            }
            if self.nodes[n].left != NIL {
                stack.push(self.nodes[n].left);
            }
        }
        out
    }
}

/// `IntervalIndexCreator`: per chromosome the intervals in insertion order
fn interval_chromosomes(features: &[Feature], final_position: i64) -> Vec<(String, IntervalTree)> {
    struct Mutable {
        start: i32,
        stop: i32,
        start_pos: i64,
        end_pos: i64,
    }
    let mut chrs: Vec<(String, IntervalTree)> = Vec::new();
    let mut intervals: Vec<Mutable> = Vec::new();
    let mut feature_count = 0i32;
    let dump = |chr: &mut (String, IntervalTree), intervals: &mut Vec<Mutable>, pos: i64| {
        let n = intervals.len();
        for (x, i) in intervals.iter_mut().enumerate() {
            if x == n - 1 {
                i.end_pos = pos;
            }
            chr.1.insert(Interval { start: i.start, end: i.stop, block: Block { start: i.start_pos, size: i.end_pos - i.start_pos } });
        }
    };
    for f in features {
        if chrs.last().map(|c| c.0.as_str()) != Some(f.contig) {
            if let Some(last) = chrs.last_mut() {
                dump(last, &mut intervals, f.file_position);
            }
            chrs.push((f.contig.to_string(), IntervalTree::new()));
            intervals.clear();
        }
        if feature_count >= FEATURES_PER_INTERVAL || intervals.is_empty() {
            if let Some(last) = intervals.last_mut() {
                last.end_pos = f.file_position;
            }
            feature_count = 0;
            intervals.push(Mutable { start: f.start, stop: 0, start_pos: f.file_position, end_pos: 0 });
        }
        let last = intervals.last_mut().expect("interval");
        last.stop = f.end.max(last.stop);
        feature_count += 1;
    }
    if let Some(last) = chrs.last_mut() {
        dump(last, &mut intervals, final_position);
    }
    chrs
}

fn write_string(out: &mut Vec<u8>, s: &str) {
    out.extend_from_slice(s.as_bytes());
    out.push(0);
}

/// `Path.toUri().toString()` of a local file (`sun.nio.fs.UnixUriUtils.toUri`): the absolute path, not normalised,
/// with every byte outside the URI path characters percent-encoded.
pub fn java_file_uri(path: &Path) -> String {
    let abs = if path.is_absolute() { path.to_path_buf() } else { std::env::current_dir().map(|d| d.join(path)).unwrap_or_else(|_| path.to_path_buf()) };
    let text = abs.to_string_lossy();
    // Java's Path drops a leading "./" component of a relative path only through normalize(), which is not applied;
    // but UnixPath itself removes redundant slashes and a trailing slash
    let mut cleaned = String::with_capacity(text.len());
    for part in text.split('/').filter(|p| !p.is_empty()) {
        cleaned.push('/');
        cleaned.push_str(part);
    }
    let mut uri = String::from("file://");
    for &b in cleaned.as_bytes() {
        let keep = b.is_ascii_alphanumeric() || b"-_.!~*'():@&=+$,;/".contains(&b);
        if keep {
            uri.push(b as char);
        } else {
            uri.push_str(&format!("%{b:02X}"));
        }
    }
    uri
}

/// Which index creator htsjdk / GATK use.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IndexKind {
    /// `DynamicIndexCreator(FOR_SEEK_TIME)`: on-the-fly indexing of a VCF output, and `IndexFeatureFile`
    Dynamic,
    /// `IndexFactory.createLinearIndex(path, codec, binSize)`: `IndexFeatureFile` on a `.g.vcf`
    Linear(i32),
}

/// The index of a file with the given features. `dict`: the sequence dictionary stored as `DICT:<contig>`
/// properties (on-the-fly indexing only); `indexed_path_uri`, `file_size`, `file_ts_millis`: what
/// `AbstractIndex.finalizeIndex` reads from the file.
pub fn index_bytes(kind: IndexKind, features: &[Feature], final_position: i64, dict: &[(String, i64)], indexed_path_uri: &str, file_size: i64, file_ts_millis: i64) -> Vec<u8> {
    // DynamicIndexCreator.addFeature: the statistics
    let mut longest = 0i32;
    let mut bases_seen = 0i64;
    let (mut n, mut mean, mut s) = (0i64, 0.0f64, 0.0f64);
    let mut last_start: Option<i32> = None;
    for f in features {
        bases_seen = match last_start {
            None => bases_seen + f.start as i64,
            Some(l) if f.start - l >= 0 => bases_seen + (f.start - l) as i64,
            Some(_) => bases_seen + f.start as i64,
        };
        longest = longest.max((f.end - f.start) + 1);
        // RunningStat.push(longestFeatureLength)
        let x = longest as f64;
        n += 1;
        if n == 1 {
            mean = x;
            s = 0.0;
        } else {
            let old_mean = mean;
            mean = old_mean + (x - old_mean) / n as f64;
            s += (x - old_mean) * (x - mean);
        }
        last_start = Some(f.start);
    }
    let feature_count = features.len() as i64;
    let variance = if n > 1 { s / (n - 1) as f64 } else { 0.0 };
    // scoreIndexes / getMinIndex: features returned by a one-base query
    let density = feature_count as f64 / bases_seen as f64;
    let bin = LINEAR_BIN_WIDTH as f64;
    let linear_score = bin * density * (longest as f64 / bin).ceil();
    // TreeMap<Double, ...>.firstKey(): NaN (no features) sorts last
    let (use_linear, bin_width) = match kind {
        IndexKind::Dynamic => (!linear_score.is_nan() && linear_score <= FEATURES_PER_INTERVAL as f64, LINEAR_BIN_WIDTH),
        IndexKind::Linear(bin) => (true, bin),
    };

    let mut properties: Vec<(String, String)> = dict.iter().map(|(name, len)| (format!("DICT:{name}"), len.to_string())).collect();
    if kind == IndexKind::Dynamic {
        properties.push(("FEATURE_LENGTH_MEAN".to_string(), double_to_string(if n > 0 { mean } else { 0.0 })));
        properties.push(("FEATURE_LENGTH_STD_DEV".to_string(), double_to_string(variance.sqrt())));
        properties.push(("MEAN_FEATURE_VARIANCE".to_string(), double_to_string(variance)));
        properties.push(("FEATURE_COUNT".to_string(), feature_count.to_string()));
    }
    // LinkedHashMap: a repeated key keeps its first position and takes the last value
    let mut unique: Vec<(String, String)> = Vec::with_capacity(properties.len());
    for (k, v) in properties {
        match unique.iter_mut().find(|e| e.0 == k) {
            Some(e) => e.1 = v,
            None => unique.push((k, v)),
        }
    }

    let mut out = Vec::new();
    out.extend_from_slice(b"TIDX");
    out.extend_from_slice(&(if use_linear { 1i32 } else { 2i32 }).to_le_bytes());
    out.extend_from_slice(&3i32.to_le_bytes());
    write_string(&mut out, indexed_path_uri);
    out.extend_from_slice(&file_size.to_le_bytes());
    out.extend_from_slice(&file_ts_millis.to_le_bytes());
    write_string(&mut out, "");
    out.extend_from_slice(&0i32.to_le_bytes());
    out.extend_from_slice(&(unique.len() as i32).to_le_bytes());
    for (k, v) in &unique {
        write_string(&mut out, k);
        write_string(&mut out, v);
    }
    if use_linear {
        // chrIndices is a LinkedHashMap by name: a contig that comes back later replaces its first entry
        let mut chrs: Vec<LinearChr> = Vec::new();
        for c in linear_chromosomes(features, final_position, bin_width) {
            let c = c.optimize(MAX_FEATURES_PER_BIN);
            match chrs.iter_mut().find(|e| e.name == c.name) {
                Some(e) => *e = c,
                None => chrs.push(c),
            }
        }
        out.extend_from_slice(&(chrs.len() as i32).to_le_bytes());
        for c in &chrs {
            c.write(&mut out);
        }
    } else {
        let mut chrs: Vec<(String, IntervalTree)> = Vec::new();
        for c in interval_chromosomes(features, final_position) {
            match chrs.iter_mut().find(|e| e.0 == c.0) {
                Some(e) => *e = c,
                None => chrs.push(c),
            }
        }
        out.extend_from_slice(&(chrs.len() as i32).to_le_bytes());
        for (name, tree) in &chrs {
            write_string(&mut out, name);
            let intervals = tree.intervals();
            out.extend_from_slice(&(intervals.len() as i32).to_le_bytes());
            for i in intervals {
                out.extend_from_slice(&i.start.to_le_bytes());
                out.extend_from_slice(&i.end.to_le_bytes());
                out.extend_from_slice(&i.block.start.to_le_bytes());
                out.extend_from_slice(&(i.block.size as i32).to_le_bytes());
            }
        }
    }
    out
}

/// The `##contig=<ID=..,length=..>` lines of a VCF header text, in order.
fn contig_dict(header: &str) -> Vec<(String, i64)> {
    let mut out = Vec::new();
    for l in header.lines().filter(|l| l.starts_with("##contig=<")) {
        let body = l.trim_start_matches("##contig=<").trim_end_matches('>');
        let (mut id, mut len) = (None, None);
        for kv in body.split(',') {
            if let Some(v) = kv.strip_prefix("ID=") {
                id = Some(v.to_string());
            } else if let Some(v) = kv.strip_prefix("length=") {
                len = v.parse::<i64>().ok();
            }
        }
        if let Some(id) = id {
            out.push((id, len.unwrap_or(0)));
        }
    }
    out
}

/// The features of an uncompressed VCF: (header text, records, file size, modification time in ms).
fn read_features(path: &Path, data: &[u8]) -> Res<(usize, Vec<(String, i32, i32, i64)>)> {
    let mut features = Vec::new();
    let mut header_end = 0usize;
    let mut pos = 0usize;
    while pos < data.len() {
        let end = data[pos..].iter().position(|&b| b == b'\n').map_or(data.len(), |i| pos + i);
        let line = &data[pos..end];
        if line.first() == Some(&b'#') {
            header_end = end;
        } else if !line.is_empty() {
            let mut cols = line.splitn(9, |&b| b == b'\t');
            let contig = std::str::from_utf8(cols.next().unwrap_or(b"")).map_err(|_| format!("{}: contig name is not UTF-8", path.display()))?;
            let start: i32 = cols.next().and_then(|c| std::str::from_utf8(c).ok()).and_then(|c| c.parse().ok()).ok_or_else(|| format!("{}: bad POS at byte {pos}", path.display()))?;
            let _id = cols.next();
            let reference = cols.next().unwrap_or(b"");
            let (_alt, _qual, _filter) = (cols.next(), cols.next(), cols.next());
            let info = cols.next().unwrap_or(b"");
            // VariantContext.getEnd(): the END attribute, else start + length of the reference allele - 1
            let end_attr = info.split(|&b| b == b';').find_map(|kv| kv.strip_prefix(b"END=")).and_then(|v| std::str::from_utf8(v).ok()).and_then(|v| v.parse::<i32>().ok());
            let stop = end_attr.unwrap_or(start + reference.len() as i32 - 1);
            features.push((contig.to_string(), start, stop, pos as i64));
        }
        pos = end + 1;
    }
    Ok((header_end, features))
}

fn file_index_bytes(path: &Path, kind: IndexKind, on_the_fly: bool, dict: Option<&[(String, i64)]>, fallback_dict: Option<&[(String, i64)]>) -> Res<Option<Vec<u8>>> {
    let data = std::fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let meta = std::fs::metadata(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let ts = meta.modified().ok().and_then(|t| t.duration_since(std::time::UNIX_EPOCH).ok()).map_or(-1, |d| d.as_millis() as i64);
    let (header_end, owned) = read_features(path, &data)?;
    let features: Vec<Feature> = owned.iter().map(|f| Feature { contig: &f.0, start: f.1, end: f.2, file_position: f.3 }).collect();
    let mut used = Vec::new();
    if on_the_fly {
        used = match dict {
            Some(d) => d.to_vec(),
            None => contig_dict(&String::from_utf8_lossy(&data[..header_end])),
        };
        if used.is_empty() {
            match fallback_dict {
                Some(d) if !d.is_empty() => used = d.to_vec(),
                _ => return Ok(None),
            }
        }
    }
    Ok(Some(index_bytes(kind, &features, data.len() as i64, &used, &java_file_uri(path), data.len() as i64, ts)))
}

/// The Tribble index of the uncompressed VCF at `path` as htsjdk writes it on the fly.
///
/// The sequence dictionary stored in the index is the tool's `getBestAvailableSequenceDictionary()`:
/// * `dict`: that dictionary where it is not the one of the VCF header (Mutect2: `--sequence-dictionary`, else the
///   reference, while the `##contig` lines come from the reads);
/// * `None`: the `##contig` lines of the file (the variant walkers: the dictionary of the driving variants), and if
///   there are none, `fallback_dict` (the reference).
///
/// Returns `None` if no dictionary is found: GATK then writes no index ("A variant index will not be created - a
/// sequence dictionary is required").
pub fn tribble_index_bytes(path: &Path, dict: Option<&[(String, i64)]>, fallback_dict: Option<&[(String, i64)]>) -> Res<Option<Vec<u8>>> {
    file_index_bytes(path, IndexKind::Dynamic, true, dict, fallback_dict)
}

/// The index GATK `IndexFeatureFile` builds for an uncompressed VCF: no sequence dictionary; a linear index with
/// 128 kb bins for a name ending in `.g.vcf`, else the dynamic choice.
pub fn index_feature_file_bytes(path: &Path) -> Res<Vec<u8>> {
    let kind = if path.to_string_lossy().ends_with(".g.vcf") { IndexKind::Linear(128_000) } else { IndexKind::Dynamic };
    Ok(file_index_bytes(path, kind, false, None, None)?.expect("index"))
}

/// Writes `<path>.idx` (see [`tribble_index_bytes`]). Nothing is written for something that is not a regular file
/// (`Index.writeBasedOnFeaturePath`) or without a sequence dictionary.
pub fn write_tribble_index(path: &Path, dict: Option<&[(String, i64)]>, fallback_dict: Option<&[(String, i64)]>) -> Res<Option<PathBuf>> {
    if !std::fs::metadata(path).map(|m| m.is_file()).unwrap_or(false) {
        return Ok(None);
    }
    let Some(bytes) = tribble_index_bytes(path, dict, fallback_dict)? else { return Ok(None) };
    let out = PathBuf::from(format!("{}.idx", path.display()));
    std::fs::write(&out, bytes).map_err(|e| format!("{}: {e}", out.display()))?;
    Ok(Some(out))
}
