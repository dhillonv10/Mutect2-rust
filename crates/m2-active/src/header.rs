//! Merged view of the headers of all input BAMs: sequence dictionary, read groups, samples.
//!
//! Ports the parts of htsjdk `SamFileHeaderMerger` (read-group id collision handling, merged @RG order)
//! and GATK `ReadUtils.getSamplesFromHeader` that Mutect2 depends on.

use crate::{Error, Result};
use m2_core::types::*;
use std::collections::{BTreeSet, HashMap, HashSet};

/// One @RG record of the merged header.
#[derive(Clone, Debug)]
pub struct ReadGroup {
    /// id in the merged header (may differ from the id in the file if ids collided, see `SamFileHeaderMerger`)
    pub id: String,
    /// index of the input BAM this record came from (first one if identical records were collapsed)
    pub file_index: usize,
    /// id as written in the input file / RG tags of that file
    pub original_id: String,
    /// SM attribute
    pub sample: Option<String>,
    /// index into [`MergedHeader::samples`]
    pub sample_index: Option<u16>,
    /// all other attributes in file order
    pub attributes: Vec<(String, String)>,
}

/// Header information for the merged read stream.
#[derive(Clone, Debug)]
pub struct MergedHeader {
    pub seq_dict: SeqDict,
    /// Merged read groups, sorted by merged id (htsjdk sorts the merged list by record id).
    /// `Read::read_group` indexes this list.
    pub read_groups: Vec<ReadGroup>,
    /// Sample names in GATK's canonical order: `ReadUtils.getSamplesFromHeader` returns a `TreeSet<String>`
    /// (natural String order), and `Mutect2Engine.samplesList` / the VCF sample columns use exactly that order.
    /// `Read::sample` indexes this list.
    pub samples: Vec<String>,
    /// per input file: RG id in that file -> index into `read_groups`
    pub(crate) rg_translation: Vec<HashMap<Vec<u8>, u16>>,
    /// `AS` attribute of each `@SQ` line of the first input (htsjdk keeps the first header's dictionary when all
    /// inputs have the same one); GATK copies it to `assembly=` of the VCF `##contig` lines. Indexed by tid.
    pub contig_assemblies: Vec<Option<String>>,
}

/// `AS` attributes of the `@SQ` lines of a SAM header text, by sequence name.
fn parse_sq_assemblies(text: &str) -> HashMap<String, String> {
    let mut m = HashMap::new();
    for line in text.lines() {
        if !line.starts_with("@SQ") { continue; }
        let (mut name, mut asm) = (None, None);
        for f in line.split('\t').skip(1) {
            if let Some(v) = f.strip_prefix("SN:") { name = Some(v); } else if let Some(v) = f.strip_prefix("AS:") { asm = Some(v); }
        }
        if let (Some(n), Some(a)) = (name, asm) { m.insert(n.to_string(), a.to_string()); }
    }
    m
}

struct RawRg { id: String, attrs: Vec<(String, String)> }

fn parse_header_text(text: &str) -> Vec<RawRg> {
    let mut rgs = Vec::new();
    for line in text.lines() {
        if !line.starts_with("@RG") { continue; }
        let mut id = None;
        let mut attrs = Vec::new();
        for f in line.split('\t').skip(1) {
            if f.len() < 3 || f.as_bytes()[2] != b':' { continue; }
            let (k, v) = (&f[..2], &f[3..]);
            if k == "ID" { id = Some(v.to_string()); } else { attrs.push((k.to_string(), v.to_string())); }
        }
        if let Some(id) = id { rgs.push(RawRg { id, attrs }); }
    }
    rgs
}

/// htsjdk `SamFileHeaderMerger.positiveFourDigitBase36Str`
fn positive_four_digit_base36_str(mut left_over: i32) -> String {
    const D: &[u8] = b"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ";
    if left_over == 0 { return "0".to_string(); }
    let mut v = Vec::new();
    while left_over > 0 { v.push(D[(left_over % 36) as usize]); left_over /= 36; }
    v.reverse();
    String::from_utf8(v).unwrap()
}

impl MergedHeader {
    /// Build from the header text + sequence dictionary of each input BAM (in command-line order).
    pub fn from_headers(headers: &[(String, SeqDict)]) -> Result<MergedHeader> {
        if headers.is_empty() { return Err(Error::msg("no input BAMs")); }
        let seq_dict = headers[0].1.clone();
        for (i, (_, d)) in headers.iter().enumerate().skip(1) {
            // DEVIATION: htsjdk can merge differing sequence dictionaries; we require identical ones.
            if d.names != seq_dict.names || d.lengths != seq_dict.lengths {
                return Err(Error::msg(format!("input BAM #{} has a different sequence dictionary than the first BAM; merging dictionaries is not supported", i + 1)));
            }
        }
        // --- SamFileHeaderMerger.mergeReadGroups / mergeHeaderRecords ---
        // idToRecord: id -> list of (record with unique attributes, files that have it), insertion ordered
        struct Uniq { attrs: Vec<(String, String)>, sorted_attrs: Vec<(String, String)>, files: Vec<usize> }
        let mut id_order: Vec<String> = Vec::new();
        let mut id_to_records: HashMap<String, Vec<Uniq>> = HashMap::new();
        for (fi, (text, _)) in headers.iter().enumerate() {
            let mut seen = HashSet::new();
            for rg in parse_header_text(text) {
                if !seen.insert(rg.id.clone()) {
                    return Err(Error::msg(format!("input BAM #{} contains more than one RG with the same id ({})", fi + 1, rg.id)));
                }
                let mut sorted = rg.attrs.clone();
                sorted.sort();
                let list = id_to_records.entry(rg.id.clone()).or_insert_with(|| { id_order.push(rg.id.clone()); Vec::new() });
                if let Some(u) = list.iter_mut().find(|u| u.sorted_attrs == sorted) { u.files.push(fi); }
                else { list.push(Uniq { attrs: rg.attrs, sorted_attrs: sorted, files: vec![fi] }); }
            }
        }
        let mut taken: HashSet<String> = HashSet::new();
        let mut record_counter: i32 = 0;
        let mut merged: Vec<(ReadGroup, Vec<usize>)> = Vec::new();
        for id in &id_order {
            for u in &id_to_records[id] {
                let new_id = if !taken.contains(id) {
                    record_counter += 1;
                    id.clone()
                } else {
                    loop {
                        let cand = format!("{}.{}", id, positive_four_digit_base36_str(record_counter));
                        record_counter += 1;
                        if !taken.contains(&cand) { break cand; }
                    }
                };
                taken.insert(new_id.clone());
                let sample = u.attrs.iter().find(|(k, _)| k == "SM").map(|(_, v)| v.clone());
                merged.push((ReadGroup { id: new_id, file_index: u.files[0], original_id: id.clone(), sample, sample_index: None, attributes: u.attrs.clone() }, u.files.clone()));
            }
        }
        // Collections.sort(result, RECORD_ID_COMPARATOR) (stable, by id)
        merged.sort_by(|a, b| a.0.id.as_bytes().cmp(b.0.id.as_bytes()));
        // ReadUtils.getSamplesFromHeader: TreeSet of non-null SM
        let samples: Vec<String> = merged.iter().filter_map(|(rg, _)| rg.sample.clone()).collect::<BTreeSet<_>>().into_iter().collect();
        if merged.len() > u16::MAX as usize - 1 { return Err(Error::msg("too many read groups")); }
        let mut rg_translation = vec![HashMap::new(); headers.len()];
        let mut read_groups = Vec::with_capacity(merged.len());
        for (i, (mut rg, files)) in merged.into_iter().enumerate() {
            rg.sample_index = rg.sample.as_ref().map(|s| samples.iter().position(|x| x == s).unwrap() as u16);
            for f in files { rg_translation[f].insert(rg.original_id.as_bytes().to_vec(), i as u16); }
            read_groups.push(rg);
        }
        let asm = parse_sq_assemblies(&headers[0].0);
        let contig_assemblies = seq_dict.names.iter().map(|n| asm.get(n.as_str()).cloned()).collect();
        Ok(MergedHeader { seq_dict, read_groups, samples, rg_translation, contig_assemblies })
    }

    pub fn sample_index(&self, name: &str) -> Option<u16> { self.samples.iter().position(|s| s == name).map(|i| i as u16) }

    /// Parse a GATK-style interval string (`contig`, `contig:start-end`, `contig:pos`, commas allowed in numbers)
    /// against this dictionary. A bare name that is a contig always means the whole contig.
    pub fn parse_interval(&self, s: &str) -> Result<Loc> {
        if let Some(tid) = self.seq_dict.tid(s) { return Ok(Loc::new(tid, 1, self.seq_dict.len(tid))); }
        let bad = || Error::msg(format!("cannot parse interval '{}'", s));
        let colon = s.rfind(':').ok_or_else(bad)?;
        let tid = self.seq_dict.tid(&s[..colon]).ok_or_else(bad)?;
        let rest: String = s[colon + 1..].chars().filter(|c| *c != ',').collect();
        let len = self.seq_dict.len(tid);
        let (a, b) = if let Some(plus) = rest.strip_suffix('+') {
            (plus.parse::<i64>().map_err(|_| bad())?, len)
        } else if let Some((a, b)) = rest.split_once('-') {
            (a.parse::<i64>().map_err(|_| bad())?, b.parse::<i64>().map_err(|_| bad())?)
        } else {
            let p = rest.parse::<i64>().map_err(|_| bad())?;
            (p, p)
        };
        if a < 1 || b < a || b > len { return Err(bad()); }
        Ok(Loc::new(tid, a, b))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn base36() {
        assert_eq!(positive_four_digit_base36_str(0), "0");
        assert_eq!(positive_four_digit_base36_str(1), "1");
        assert_eq!(positive_four_digit_base36_str(35), "Z");
        assert_eq!(positive_four_digit_base36_str(36), "10");
    }
    #[test]
    fn rg_collisions() {
        let d = SeqDict { names: vec!["20".into()], lengths: vec![100] };
        let h1 = "@HD\tVN:1.4\n@RG\tID:a\tSM:tumor\n@RG\tID:b\tSM:tumor\n".to_string();
        let h2 = "@HD\tVN:1.4\n@RG\tID:a\tSM:normal\n@RG\tID:b\tSM:normal\n".to_string();
        let m = MergedHeader::from_headers(&[(h1, d.clone()), (h2, d)]).unwrap();
        let ids: Vec<_> = m.read_groups.iter().map(|r| r.id.as_str()).collect();
        // a (counter->1), a.1 (counter->2), b (counter->3), b.3
        assert_eq!(ids, vec!["a", "a.1", "b", "b.3"]);
        assert_eq!(m.samples, vec!["normal", "tumor"]);
        assert_eq!(m.rg_translation[1][&b"b"[..].to_vec()], 3);
        assert_eq!(m.read_groups[3].sample_index, Some(0));
    }
}
