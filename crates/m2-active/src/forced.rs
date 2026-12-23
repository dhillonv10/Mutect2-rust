//! Given alleles (`--alleles`) as far as the traversal is concerned: the set of loci at which
//! `Mutect2Engine.isActive` returns "active" before looking at the pileup. [`ForcedSites`] is a small
//! ready-made implementation of the two force-calling methods of [`LocusResources`]; a caller that already has
//! the VCF in memory (the genotyping side needs the alleles themselves) can build one from its records with
//! [`ForcedSites::new`] or implement the two methods on its own resource type.

use crate::mutect_active::{GermlineAllele, LocusResources};
use crate::{Error, Result};
use m2_core::types::{Loc, SeqDict};
use std::io::{BufRead, BufReader, Read as _};
use std::path::Path;
use std::sync::Arc;

/// Loci covered by the records of a given-alleles VCF that count for `isActive`
/// (`MTAC.forceCallFiltered || vc.isNotFiltered()`), as disjoint closed spans per contig.
#[derive(Clone, Debug, Default)]
pub struct ForcedSites { spans: Arc<Vec<Vec<(i64, i64)>>> }

impl ForcedSites {
    /// `spans`: one `Loc` per counting record (`start ..= end` as htsjdk computes it: `POS .. POS + len(REF) - 1`,
    /// or `END` for a symbolic allele), any order, overlaps allowed.
    pub fn new<I: IntoIterator<Item = Loc>>(n_contigs: usize, spans: I) -> ForcedSites {
        let mut by_tid: Vec<Vec<(i64, i64)>> = vec![Vec::new(); n_contigs];
        for l in spans {
            if l.tid >= 0 && (l.tid as usize) < n_contigs && l.end >= l.start { by_tid[l.tid as usize].push((l.start, l.end)); }
        }
        for v in by_tid.iter_mut() {
            v.sort_unstable();
            let mut merged: Vec<(i64, i64)> = Vec::with_capacity(v.len());
            for &(s, e) in v.iter() {
                match merged.last_mut() { Some(last) if s <= last.1 + 1 => last.1 = last.1.max(e), _ => merged.push((s, e)) }
            }
            *v = merged;
        }
        ForcedSites { spans: Arc::new(by_tid) }
    }

    /// Read the sites of a VCF (plain text or gzip/bgzip). Records on contigs that are not in `dict` are an
    /// error. A record is skipped if it is filtered (FILTER neither `.` nor `PASS`) unless `force_call_filtered`
    /// (`--force-call-filtered-alleles`).
    pub fn from_vcf<P: AsRef<Path>>(path: P, dict: &SeqDict, force_call_filtered: bool) -> Result<ForcedSites> {
        let path = path.as_ref();
        let err = |m: String| Error::msg(format!("{}: {}", path.display(), m));
        let mut file = std::fs::File::open(path).map_err(|e| err(e.to_string()))?;
        let mut magic = [0u8; 2];
        let n = file.read(&mut magic).map_err(|e| err(e.to_string()))?;
        let file = std::fs::File::open(path).map_err(|e| err(e.to_string()))?;
        let reader: Box<dyn BufRead> = if n == 2 && magic == [0x1f, 0x8b] { Box::new(BufReader::new(flate2::read::MultiGzDecoder::new(file))) } else { Box::new(BufReader::new(file)) };
        let mut spans = Vec::new();
        for line in reader.lines() {
            let line = line.map_err(|e| err(e.to_string()))?;
            if line.starts_with('#') || line.trim().is_empty() { continue; }
            let f: Vec<&str> = line.split('\t').collect();
            if f.len() < 5 { return Err(err(format!("malformed VCF line: {}", line))); }
            let tid = dict.tid(f[0]).ok_or_else(|| err(format!("contig {} is not in the sequence dictionary", f[0])))?;
            let pos: i64 = f[1].parse().map_err(|_| err(format!("bad POS in VCF line: {}", line)))?;
            let filtered = f.get(6).is_some_and(|x| !matches!(*x, "." | "PASS" | ""));
            if filtered && !force_call_filtered { continue; }
            let mut end = pos + f[3].len() as i64 - 1;
            if f[4].contains('<') {
                if let Some(e) = f.get(7).and_then(|info| info.split(';').find_map(|kv| kv.strip_prefix("END="))).and_then(|e| e.parse::<i64>().ok()) { end = e; }
            }
            spans.push(Loc::new(tid, pos, end));
        }
        Ok(ForcedSites::new(dict.names.len(), spans))
    }

    pub fn is_empty(&self) -> bool { self.spans.iter().all(|v| v.is_empty()) }

    /// Is `pos` covered by a record?
    pub fn contains(&self, tid: i32, pos: i64) -> bool {
        let Some(v) = self.spans.get(tid as usize) else { return false };
        let i = v.partition_point(|s| s.1 < pos);
        i < v.len() && v[i].0 <= pos
    }

    /// The smallest covered locus `>= from`.
    pub fn next_at_or_after(&self, tid: i32, from: i64) -> Option<i64> {
        let v = self.spans.get(tid as usize)?;
        let i = v.partition_point(|s| s.1 < from);
        v.get(i).map(|s| s.0.max(from))
    }
}

/// On its own a `ForcedSites` is a complete (cloneable) resource set without germline resource and panel of normals.
impl LocusResources for ForcedSites {
    fn germline_alleles(&mut self, _tid: i32, _pos: i64) -> Vec<GermlineAllele> { Vec::new() }
    fn in_pon(&mut self, _tid: i32, _pos: i64) -> bool { false }
    fn try_clone(&self) -> Option<Box<dyn LocusResources>> { Some(Box::new(self.clone())) }
    fn is_forced_active(&mut self, tid: i32, pos: i64) -> bool { self.contains(tid, pos) }
    fn next_forced_active(&mut self, tid: i32, from: i64) -> Option<i64> { self.next_at_or_after(tid, from) }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn spans() {
        let f = ForcedSites::new(2, vec![Loc::new(0, 10, 12), Loc::new(0, 5, 5), Loc::new(0, 12, 14), Loc::new(1, 7, 7)]);
        assert!(f.contains(0, 5) && !f.contains(0, 6) && f.contains(0, 10) && f.contains(0, 14) && !f.contains(0, 15) && !f.contains(1, 5));
        assert_eq!(f.next_at_or_after(0, 1), Some(5));
        assert_eq!(f.next_at_or_after(0, 6), Some(10));
        assert_eq!(f.next_at_or_after(0, 11), Some(11));
        assert_eq!(f.next_at_or_after(0, 15), None);
        assert_eq!(f.next_at_or_after(1, 1), Some(7));
        assert_eq!(f.next_at_or_after(5, 1), None);
    }
}
