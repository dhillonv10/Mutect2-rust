//! Minimal site loader for `--germline-resource` (AF INFO field) and `--panel-of-normals` VCFs.
//! Reads a plain or gzip/bgzip compressed VCF fully into memory (sites only).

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

impl VcfSites {
    /// Parses VCF text. Records on contigs missing from `seq_dict` are skipped.
    pub fn from_reader<R: Read>(reader: R, seq_dict: &SeqDict) -> io::Result<VcfSites> {
        let mut sites = VcfSites::default();
        let mut tid_cache: (String, Option<i32>) = (String::new(), None);
        for line in BufReader::new(reader).lines() {
            let line = line?;
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let mut f = line.split('\t');
            let (Some(chrom), Some(pos), Some(_id), Some(r), Some(alt)) = (f.next(), f.next(), f.next(), f.next(), f.next()) else {
                return Err(io::Error::new(io::ErrorKind::InvalidData, format!("malformed VCF line: {line}")));
            };
            let _qual = f.next();
            let filter = f.next().unwrap_or(".");
            let filtered = !(filter == "." || filter == "PASS" || filter.is_empty());
            let info = f.next().unwrap_or("");
            if tid_cache.0 != chrom {
                tid_cache = (chrom.to_string(), seq_dict.tid(chrom));
            }
            let Some(tid) = tid_cache.1 else { continue };
            let start: i64 = pos.parse().map_err(|_| io::Error::new(io::ErrorKind::InvalidData, format!("bad POS in VCF line: {line}")))?;
            let ref_allele = r.to_ascii_uppercase().into_bytes();
            let alt_alleles: Vec<Vec<u8>> = if alt == "." { Vec::new() } else { alt.split(',').map(|a| a.to_ascii_uppercase().into_bytes()).collect() };
            // htsjdk: END INFO key overrides the reference length (symbolic records); otherwise start + len - 1
            let end = info.split(';').find_map(|x| x.strip_prefix("END=")).and_then(|x| x.parse::<i64>().ok()).unwrap_or(start + ref_allele.len() as i64 - 1);
            let span = sites.max_span.entry(tid).or_insert(1);
            *span = (*span).max(end - start + 1);
            sites.by_tid.entry(tid).or_default().push(Site { start, end, variant: GermlineVariant { ref_allele, alt_alleles, af: parse_af(info) }, filtered });
        }
        for v in sites.by_tid.values_mut() {
            v.sort_by_key(|s| s.start);
        }
        Ok(sites)
    }

    /// Opens a `.vcf` or `.vcf.gz` (gzip / bgzip) file.
    pub fn open<P: AsRef<Path>>(path: P, seq_dict: &SeqDict) -> io::Result<VcfSites> {
        let p = path.as_ref();
        let mut magic = [0u8; 2];
        let n = std::fs::File::open(p)?.read(&mut magic)?;
        if n == 2 && magic == [0x1f, 0x8b] {
            let reader = rust_htslib::bgzf::Reader::from_path(p).map_err(|e| io::Error::other(e.to_string()))?;
            Self::from_reader(reader, seq_dict)
        } else {
            Self::from_reader(std::fs::File::open(p)?, seq_dict)
        }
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
    // With forced loci the parallel traversal's "no reads => probability 0" chunking argument does not hold,
    // so a traversal with `--alleles` stays on the single-threaded reference implementation.
    fn try_clone(&self) -> Option<Box<dyn LocusResources>> { if self.given_alleles.is_some() { None } else { Some(Box::new(self.clone())) } }
    fn is_forced_active(&mut self, tid: i32, pos: i64) -> bool {
        let fcf = self.force_call_filtered;
        self.given_alleles.as_ref().is_some_and(|g| g.overlapping(tid, pos).any(|s| fcf || !s.filtered))
    }
    fn next_forced_locus(&mut self, tid: i32, pos: i64) -> Option<i64> {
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
