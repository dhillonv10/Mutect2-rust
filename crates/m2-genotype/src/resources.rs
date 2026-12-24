//! Minimal site loader for `--germline-resource` (AF INFO field) and `--panel-of-normals` VCFs.
//! Reads a plain or gzip/bgzip compressed VCF into memory (sites only): the whole file, or with
//! [`VcfSites::open_within`] only the records near the traversal intervals (through the tabix index if there is one).

use crate::params::{GermlineResource, GermlineVariant, PanelOfNormals};
use m2_active::{GermlineAllele, LocusResources};
use m2_core::types::SeqDict;
use std::collections::HashMap;
use std::io::{self, BufRead, BufReader, Read};
use std::path::Path;
use std::sync::Arc;

#[derive(Clone, Debug)]
struct Site {
    start: i64,
    end: i64,
    variant: GermlineVariant,
    /// htsjdk `VariantContext.isFiltered()`: FILTER is neither `.` nor `PASS`
    filtered: bool,
}

/// All records of a VCF, grouped by contig and sorted by start.
#[derive(Clone, Debug, Default)]
pub struct VcfSites {
    /// per tid, sorted by start (stable = file order)
    by_tid: HashMap<i32, Vec<Site>>,
    /// per tid, the longest reference span (bounds the overlap scan)
    max_span: HashMap<i32, i64>,
}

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

impl VcfSites {
    fn push(&mut self, tid: i32, site: Site) {
        let span = self.max_span.entry(tid).or_insert(1);
        *span = (*span).max(site.end - site.start + 1);
        self.by_tid.entry(tid).or_default().push(site);
    }

    fn finish(mut self) -> VcfSites {
        for v in self.by_tid.values_mut() {
            v.sort_by_key(|s| s.start);
            v.shrink_to_fit();
        }
        self
    }

    fn from_reader_filtered<R: Read>(reader: R, seq_dict: &SeqDict, windows: Option<&Windows>) -> io::Result<VcfSites> {
        let mut sites = VcfSites::default();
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

    /// Parses VCF text. Records on contigs missing from `seq_dict` are skipped.
    pub fn from_reader<R: Read>(reader: R, seq_dict: &SeqDict) -> io::Result<VcfSites> {
        Self::from_reader_filtered(reader, seq_dict, None)
    }

    /// Opens a `.vcf` or `.vcf.gz` (gzip / bgzip) file.
    pub fn open<P: AsRef<Path>>(path: P, seq_dict: &SeqDict) -> io::Result<VcfSites> {
        Self::open_impl(path.as_ref(), seq_dict, None)
    }

    /// Like [`VcfSites::open`], but keeps only the records overlapping one of `windows` (`(tid, start, end)`,
    /// 1-based closed, any order, may overlap). The caller passes the traversal intervals padded by more than
    /// any query can reach beyond them, so every query answers as with the whole file. A block-gzipped file with
    /// a tabix index (`.tbi`) is read through the index (GATK always does that); any other file is streamed once.
    /// This bounds the memory of a run restricted with `-L` on a genome-wide resource such as gnomAD.
    pub fn open_within<P: AsRef<Path>>(path: P, seq_dict: &SeqDict, windows: &[(i32, i64, i64)]) -> io::Result<VcfSites> {
        Self::open_impl(path.as_ref(), seq_dict, Some(&Windows::new(windows)))
    }

    fn open_impl(p: &Path, seq_dict: &SeqDict, windows: Option<&Windows>) -> io::Result<VcfSites> {
        let mut magic = [0u8; 2];
        let n = std::fs::File::open(p)?.read(&mut magic)?;
        if n == 2 && magic == [0x1f, 0x8b] {
            if let Some(w) = windows {
                let mut tbi = p.as_os_str().to_os_string();
                tbi.push(".tbi");
                if Path::new(&tbi).exists() {
                    if let Some(sites) = Self::from_tabix(p, seq_dict, w)? { return Ok(sites); }
                }
            }
            let reader = rust_htslib::bgzf::Reader::from_path(p).map_err(|e| io::Error::other(e.to_string()))?;
            Self::from_reader_filtered(reader, seq_dict, windows)
        } else {
            Self::from_reader_filtered(std::fs::File::open(p)?, seq_dict, windows)
        }
    }

    /// Indexed read of the records overlapping the windows; `None` if the index cannot be used.
    fn from_tabix(p: &Path, seq_dict: &SeqDict, windows: &Windows) -> io::Result<Option<VcfSites>> {
        use rust_htslib::tbx::{self, Read as TbxRead};
        let Ok(mut reader) = tbx::Reader::from_path(p) else { return Ok(None) };
        let mut sites = VcfSites::default();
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

    pub fn len(&self) -> usize { self.by_tid.values().map(Vec::len).sum() }
    pub fn is_empty(&self) -> bool { self.len() == 0 }

    fn starting_at(&self, tid: i32, pos: i64) -> &[Site] {
        let Some(v) = self.by_tid.get(&tid) else { return &[] };
        let lo = v.partition_point(|s| s.start < pos);
        let hi = v.partition_point(|s| s.start <= pos);
        &v[lo..hi]
    }

    fn overlapping(&self, tid: i32, pos: i64) -> impl Iterator<Item = &Site> {
        let v: &[Site] = self.by_tid.get(&tid).map_or(&[], |v| v.as_slice());
        let span = self.max_span.get(&tid).copied().unwrap_or(1);
        let lo = v.partition_point(|s| s.start < pos - span + 1);
        let hi = v.partition_point(|s| s.start <= pos);
        v[lo..hi].iter().filter(move |s| s.end >= pos)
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

impl VcfSites {
    /// Records overlapping `[start, end]` on `tid` (`FeatureContext.getValues(input, interval)`): ascending start,
    /// file order among equal starts.
    pub fn records_overlapping(&self, tid: i32, start: i64, end: i64) -> impl Iterator<Item = SiteRecord<'_>> {
        let v: &[Site] = self.by_tid.get(&tid).map_or(&[], |v| v.as_slice());
        let span = self.max_span.get(&tid).copied().unwrap_or(1);
        let lo = v.partition_point(|s| s.start < start - span + 1);
        let hi = v.partition_point(|s| s.start <= end);
        v[lo..hi].iter().filter(move |s| s.end >= start).map(|s| SiteRecord { start: s.start, end: s.end, ref_allele: &s.variant.ref_allele, alt_alleles: &s.variant.alt_alleles, filtered: s.filtered })
    }

    /// The smallest locus `>= pos` on `tid` covered by a record accepted by `accept`.
    pub fn next_covered_locus(&self, tid: i32, pos: i64, accept: impl Fn(&SiteRecord) -> bool) -> Option<i64> {
        let v: &[Site] = self.by_tid.get(&tid)?;
        let span = self.max_span.get(&tid).copied().unwrap_or(1);
        let lo = v.partition_point(|s| s.start < pos - span + 1);
        for s in &v[lo..] {
            if s.end < pos { continue; }
            let rec = SiteRecord { start: s.start, end: s.end, ref_allele: &s.variant.ref_allele, alt_alleles: &s.variant.alt_alleles, filtered: s.filtered };
            if !accept(&rec) { continue; }
            // sorted by start: records starting at or before `pos` cover `pos` itself, the first later one is the minimum
            return Some(s.start.max(pos));
        }
        None
    }
}

impl GermlineResource for VcfSites {
    fn variants_starting_at(&self, tid: i32, pos: i64) -> Vec<GermlineVariant> {
        self.starting_at(tid, pos).iter().map(|s| s.variant.clone()).collect()
    }
}

impl PanelOfNormals for VcfSites {
    fn has_site(&self, tid: i32, pos: i64) -> bool { !self.starting_at(tid, pos).is_empty() }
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
}

impl LocusResources for ActiveRegionResources {
    fn try_clone(&self) -> Option<Box<dyn LocusResources>> { Some(Box::new(self.clone())) }
    fn is_forced_active(&mut self, tid: i32, pos: i64) -> bool {
        let fcf = self.force_call_filtered;
        self.given_alleles.as_ref().is_some_and(|g| g.overlapping(tid, pos).any(|s| fcf || !s.filtered))
    }
    fn next_forced_active(&mut self, tid: i32, pos: i64) -> Option<i64> {
        let fcf = self.force_call_filtered;
        self.given_alleles.as_ref().and_then(|g| g.next_covered_locus(tid, pos, |r| fcf || !r.filtered))
    }
    fn germline_alleles(&mut self, tid: i32, pos: i64) -> Vec<GermlineAllele> {
        let Some(g) = &self.germline_resource else { return Vec::new() };
        let mut out = Vec::new();
        for s in g.overlapping(tid, pos) {
            // getAttributeAsDoubleList(germlineVC, AF, 0.0); isActive walks the AF list and takes the ALT at
            // the same index (Java would throw if AF had more entries than ALT alleles)
            for (i, af) in s.variant.af.iter().enumerate() {
                let Some(alt) = s.variant.alt_alleles.get(i) else { break };
                out.push(GermlineAllele { af: af.unwrap_or(0.0), ref_len: s.variant.ref_allele.len(), alt_len: alt.len(), ref_first_base: s.variant.ref_allele[0] });
            }
        }
        out
    }
    fn in_pon(&mut self, tid: i32, pos: i64) -> bool {
        self.panel_of_normals.as_ref().is_some_and(|p| p.overlapping(tid, pos).next().is_some())
    }
}
