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
    /// per input file: contig index translation, `None` when the file's dictionary is the merged one
    pub(crate) tid_maps: Vec<Option<TidMap>>,
}

/// Contig indices of one input file against the merged sequence dictionary (`SamFileHeaderMerger`'s
/// `samSeqDictionaryIdTranslationViaHeader`). The merge keeps the contigs of every file in their order, so both
/// directions are monotonic.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TidMap {
    /// contig index in the file -> index in the merged dictionary
    pub to_merged: Vec<i32>,
    /// index in the merged dictionary -> contig index in the file, -1 if the file does not have the contig
    pub to_file: Vec<i32>,
}

/// htsjdk `SamFileHeaderMerger.mergeSequences`: the contigs of `from` that `into` lacks are inserted before the
/// next contig both have (at the end if there is none); contigs are matched by name only.
fn merge_sequences(into: &SeqDict, from: &SeqDict) -> Result<SeqDict> {
    let mut result: Vec<(String, i64)> = into.names.iter().cloned().zip(into.lengths.iter().copied()).collect();
    let mut holder: Vec<(String, i64)> = Vec::new();
    let mut prev: Option<(usize, String)> = None;
    for (name, &len) in from.names.iter().zip(&from.lengths) {
        match result.iter().position(|(n, _)| n == name) {
            None => holder.push((name.clone(), len)),
            Some(loc) => {
                if let Some((prevloc, prev_name)) = &prev {
                    if *prevloc > loc {
                        return Err(Error::msg(format!("Cannot merge sequence dictionaries because sequence {} and {} are in different orders in two input sequence dictionaries.", name, prev_name)));
                    }
                }
                let n = holder.len();
                result.splice(loc..loc, holder.drain(..));
                prev = Some((loc + n, name.clone()));
            }
        }
    }
    result.extend(holder);
    Ok(SeqDict { names: result.iter().map(|(n, _)| n.clone()).collect(), lengths: result.iter().map(|&(_, l)| l).collect() })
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
        // SamFileHeaderMerger(sortOrder, headers, mergeDictionaries = true): the dictionary of the first file if all are
        // equal, otherwise the merge of all of them and a contig index translation per file
        let mut seq_dict = headers[0].1.clone();
        let mut tid_maps: Vec<Option<TidMap>> = vec![None; headers.len()];
        if headers.iter().any(|(_, d)| d.names != seq_dict.names || d.lengths != seq_dict.lengths) {
            seq_dict = SeqDict { names: Vec::new(), lengths: Vec::new() };
            for (_, d) in headers { seq_dict = merge_sequences(&seq_dict, d)?; }
            for (map, (_, d)) in tid_maps.iter_mut().zip(headers) {
                if d.names == seq_dict.names { continue; }
                let to_merged: Vec<i32> = d.names.iter().map(|n| seq_dict.tid(n).expect("merged dictionary has every contig")).collect();
                let mut to_file = vec![-1i32; seq_dict.names.len()];
                for (f, &m) in to_merged.iter().enumerate() { to_file[m as usize] = f as i32; }
                *map = Some(TidMap { to_merged, to_file });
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
        Ok(MergedHeader { seq_dict, read_groups, samples, rg_translation, tid_maps })
    }

    /// contig index translation of input file `file_index` (`None`: the file uses the merged dictionary)
    pub fn tid_map(&self, file_index: usize) -> Option<&TidMap> { self.tid_maps.get(file_index).and_then(|m| m.as_ref()) }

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
        assert!(m.tid_map(0).is_none() && m.tid_map(1).is_none());
    }
    #[test]
    fn merged_dictionaries() {
        let d = |names: &[&str]| SeqDict { names: names.iter().map(|s| s.to_string()).collect(), lengths: names.iter().map(|s| s.len() as i64 * 100).collect() };
        let h = |x: &SeqDict| ("@HD\tVN:1.4\n@RG\tID:a\tSM:s\n".to_string(), x.clone());
        // htsjdk: contigs missing from the merge so far go in front of the next shared contig, the rest at the end
        let m = MergedHeader::from_headers(&[h(&d(&["20", "21"])), h(&d(&["1", "2", "20", "X", "21", "MT"]))]).unwrap();
        assert_eq!(m.seq_dict.names, vec!["1", "2", "20", "X", "21", "MT"]);
        assert_eq!(m.tid_map(0), Some(&TidMap { to_merged: vec![2, 4], to_file: vec![-1, -1, 0, -1, 1, -1] }));
        assert!(m.tid_map(1).is_none());
        let m = MergedHeader::from_headers(&[h(&d(&["1", "20", "21"])), h(&d(&["20", "GL1", "21", "Y"])), h(&d(&["1", "20", "21"]))]).unwrap();
        assert_eq!(m.seq_dict.names, vec!["1", "20", "GL1", "21", "Y"]);
        assert_eq!(m.tid_map(0).unwrap().to_merged, vec![0, 1, 3]);
        assert_eq!(m.tid_map(1).unwrap().to_file, vec![-1, 0, 1, 2, 3]);
        assert_eq!(m.tid_map(2).unwrap().to_merged, vec![0, 1, 3]);
        let e = MergedHeader::from_headers(&[h(&d(&["20", "21"])), h(&d(&["21", "20"]))]).err().unwrap().to_string();
        assert!(e.contains("Cannot merge sequence dictionaries because sequence 20 and 21 are in different orders"), "{}", e);
    }
}
