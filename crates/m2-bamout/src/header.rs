//! The bamout header: `HaplotypeBAMDestination`'s header derived from the source header, which for several
//! inputs is htsjdk's `SamFileHeaderMerger` result (`mergeProgramGroups`, `mergeReadGroups`), written the way
//! `SAMTextHeaderCodec` writes it.

use std::collections::{HashMap, HashSet};

/// `HaplotypeBAMWriter.DEFAULT_HAPLOTYPE_READ_GROUP_ID`
pub const DEFAULT_HAPLOTYPE_READ_GROUP_ID: &str = "ArtificialHaplotypeRG";

/// One @RG / @PG / @SQ record: id (SN for @SQ) + the other attributes in file order.
#[derive(Clone, Debug)]
pub struct HeaderRecord {
    pub id: String,
    pub attrs: Vec<(String, String)>,
}

impl HeaderRecord {
    fn get(&self, key: &str) -> Option<&str> { self.attrs.iter().find(|(k, _)| k == key).map(|(_, v)| v.as_str()) }
    fn set(&mut self, key: &str, value: String) {
        match self.attrs.iter_mut().find(|(k, _)| k == key) {
            Some(e) => e.1 = value,
            None => self.attrs.push((key.to_string(), value)),
        }
    }
    /// `AbstractSAMHeaderRecord.equals` of two records with the same id: equal attribute maps
    fn same_attributes(&self, o: &HeaderRecord) -> bool {
        self.attrs.len() == o.attrs.len() && self.attrs.iter().all(|(k, v)| o.get(k) == Some(v.as_str()))
    }
    fn line(&self, kind: &str, id_tag: &str) -> String {
        let mut s = format!("@{kind}\t{id_tag}:{}", self.id);
        for (k, v) in &self.attrs {
            s.push('\t');
            s.push_str(k);
            s.push(':');
            s.push_str(v);
        }
        s
    }
}

/// The @SQ, @RG and @PG records of one input file.
#[derive(Clone, Debug, Default)]
pub struct SourceHeader {
    pub sequences: Vec<HeaderRecord>,
    pub read_groups: Vec<HeaderRecord>,
    pub programs: Vec<HeaderRecord>,
}

fn days_from_civil(y: i64, m: i64, d: i64) -> i64 {
    let y = if m <= 2 { y - 1 } else { y };
    let era = if y >= 0 { y } else { y - 399 } / 400;
    let yoe = y - era * 400;
    let doy = (153 * (if m > 2 { m - 3 } else { m + 9 }) + 2) / 5 + d - 1;
    let doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    era * 146097 + doe - 719468
}

fn civil_from_days(z: i64) -> (i64, i64, i64) {
    let z = z + 719468;
    let era = if z >= 0 { z } else { z - 146096 } / 146097;
    let doe = z - era * 146097;
    let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
    let y = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    (if m <= 2 { y + 1 } else { y }, m, d)
}

/// htsjdk reads the `DT` attribute of an @RG line through `Iso8601Date` (`DateParser.parse`, milliseconds
/// dropped) and stores `date.toString()`, i.e. `SimpleDateFormat("yyyy-MM-dd'T'HH:mm:ssZ")` in the JVM's default
/// time zone. This port formats in UTC (`+0000`), which is what a JVM running with a UTC default zone writes.
/// A value `DateParser` rejects is kept as is (lenient validation).
pub fn normalize_iso8601_date(s: &str) -> String {
    fn parse(s: &str) -> Option<i64> {
        // YYYY[-MM[-DD[Thh:mm[:ss[.s]]TZD]]]
        let b = s.as_bytes();
        let mut i = 0usize;
        let num = |i: &mut usize| -> Option<i64> {
            let st = *i;
            while *i < b.len() && b[*i].is_ascii_digit() { *i += 1; }
            if *i == st { None } else { s[st..*i].parse().ok() }
        };
        let year = num(&mut i)?;
        let (mut month, mut day, mut hour, mut minute, mut second) = (1, 1, 0, 0, 0);
        let mut offset_minutes = 0i64;
        'p: {
            if i >= b.len() { break 'p; }
            if b[i] != b'-' { return None; }
            i += 1;
            month = num(&mut i)?;
            if i >= b.len() { break 'p; }
            if b[i] != b'-' { return None; }
            i += 1;
            day = num(&mut i)?;
            if i >= b.len() { break 'p; }
            if b[i] != b'T' { return None; }
            i += 1;
            hour = num(&mut i)?;
            if i >= b.len() || b[i] != b':' { return None; }
            i += 1;
            minute = num(&mut i)?;
            if i >= b.len() { return None; } // DateParser: "No secondes specified" needs a time zone
            if b[i] == b':' {
                i += 1;
                second = num(&mut i)?;
                if i < b.len() && b[i] == b'.' {
                    i += 1;
                    num(&mut i)?; // fraction: dropped by Iso8601Date.truncateMilliseconds
                }
            }
            if i >= b.len() { return None; }
            match b[i] {
                b'Z' => { if i + 1 != b.len() { return None; } }
                c @ (b'+' | b'-') => {
                    i += 1;
                    // "+hh:mm" (DateParser) and "+hhmm" (what SimpleDateFormat writes; htsjdk accepts both)
                    let st = i;
                    let h = num(&mut i)?;
                    let (oh, om) = if i < b.len() && b[i] == b':' {
                        i += 1;
                        (h, num(&mut i)?)
                    } else if i - st == 4 { (h / 100, h % 100) } else { return None };
                    if i != b.len() { return None; }
                    let off = oh * 60 + om;
                    offset_minutes = if c == b'+' { off } else { -off };
                }
                _ => return None,
            }
        }
        Some(days_from_civil(year, month, day) * 86400 + hour * 3600 + minute * 60 + second - offset_minutes * 60)
    }
    match parse(s) {
        None => s.to_string(),
        Some(t) => {
            let (days, rem) = (t.div_euclid(86400), t.rem_euclid(86400));
            let (y, m, d) = civil_from_days(days);
            format!("{:04}-{:02}-{:02}T{:02}:{:02}:{:02}+0000", y, m, d, rem / 3600, rem % 3600 / 60, rem % 60)
        }
    }
}

/// `SamFileHeaderMerger.mergeSequenceDictionaries`: the @SQ records of the first file if every file has the same
/// contigs, otherwise the merge - a contig that only a later file has goes in front of the next contig both
/// have (at the end if there is none) and keeps that file's attributes. Same order as `m2_active::MergedHeader`.
fn merged_sequences(sources: &[SourceHeader]) -> Result<Vec<HeaderRecord>, String> {
    let mut result: Vec<HeaderRecord> = Vec::new();
    for src in sources {
        let mut holder: Vec<HeaderRecord> = Vec::new();
        let mut prev: Option<(usize, &str)> = None;
        for rec in &src.sequences {
            match result.iter().position(|r| r.id == rec.id) {
                None => holder.push(rec.clone()),
                Some(loc) => {
                    if let Some((prevloc, prev_name)) = prev {
                        if prevloc > loc {
                            return Err(format!("Cannot merge sequence dictionaries because sequence {} and {} are in different orders in two input sequence dictionaries.", rec.id, prev_name));
                        }
                    }
                    let n = holder.len();
                    result.splice(loc..loc, holder.drain(..));
                    prev = Some((loc + n, rec.id.as_str()));
                }
            }
        }
        result.extend(holder);
    }
    Ok(result)
}

/// Parses the @SQ, @RG and @PG lines of a SAM header text (`SAMTextHeaderCodec.decode`).
pub fn parse_source_header(text: &str) -> SourceHeader {
    let mut h = SourceHeader::default();
    for line in text.lines() {
        let kind = match line.get(..3) { Some("@SQ") => 0, Some("@RG") => 1, Some("@PG") => 2, _ => continue };
        let id_tag = if kind == 0 { "SN" } else { "ID" };
        let mut id = None;
        let mut attrs: Vec<(String, String)> = Vec::new();
        for f in line.split('\t').skip(1) {
            if f.len() < 3 || f.as_bytes()[2] != b':' { continue; }
            let (k, v) = (&f[..2], &f[3..]);
            if k == id_tag {
                id = Some(v.to_string());
            } else if kind == 1 && k == "DT" {
                attrs.push((k.to_string(), normalize_iso8601_date(v)));
            } else {
                attrs.push((k.to_string(), v.to_string()));
            }
        }
        let Some(id) = id else { continue };
        let rec = HeaderRecord { id, attrs };
        match kind { 0 => h.sequences.push(rec), 1 => h.read_groups.push(rec), _ => h.programs.push(rec) }
    }
    h
}

/// `SamFileHeaderMerger.positiveFourDigitBase36Str`
fn positive_four_digit_base36_str(mut left_over: i32) -> String {
    if left_over == 0 { return "0".to_string(); }
    let mut out = Vec::new();
    while left_over > 0 {
        out.push(b"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZ"[(left_over % 36) as usize]);
        left_over /= 36;
    }
    out.reverse();
    String::from_utf8(out).unwrap()
}

/// `SamFileHeaderMerger.mergeHeaderRecords`
fn merge_header_records(header_records: &[(HeaderRecord, usize)], ids_that_are_already_taken: &mut HashSet<String>, id_translation_table: &mut [HashMap<String, String>],
                        record_counter: &mut i32, result: &mut Vec<HeaderRecord>) -> bool {
    // id -> (record with unique attributes -> files), both in insertion order
    let mut id_to_record: Vec<(String, Vec<(HeaderRecord, Vec<usize>)>)> = Vec::new();
    for (record, file) in header_records {
        let slot = match id_to_record.iter().position(|(id, _)| *id == record.id) {
            Some(i) => i,
            None => { id_to_record.push((record.id.clone(), Vec::new())); id_to_record.len() - 1 }
        };
        let records_with_same_id = &mut id_to_record[slot].1;
        match records_with_same_id.iter_mut().find(|(r, _)| r.same_attributes(record)) {
            Some((_, files)) => files.push(*file),
            None => records_with_same_id.push((record.clone(), vec![*file])),
        }
    }
    let mut has_collisions = false;
    for (record_id, records_with_same_id) in id_to_record {
        for (record, files) in records_with_same_id {
            let new_id = if !ids_that_are_already_taken.contains(&record_id) {
                ids_that_are_already_taken.insert(record_id.clone());
                *record_counter += 1;
                record_id.clone()
            } else {
                has_collisions = true;
                let id = loop {
                    let candidate = format!("{}.{}", record_id, positive_four_digit_base36_str(*record_counter));
                    *record_counter += 1;
                    if !ids_that_are_already_taken.contains(&candidate) { break candidate; }
                };
                ids_that_are_already_taken.insert(id.clone());
                id
            };
            for f in files { id_translation_table[f].insert(record_id.clone(), new_id.clone()); }
            result.push(HeaderRecord { id: new_id, attrs: record.attrs });
        }
    }
    has_collisions
}

/// `SamFileHeaderMerger.translateIds`
fn translate_ids(program_groups: Vec<(HeaderRecord, usize)>, table: &[HashMap<String, String>], translate_pp_ids: bool) -> Vec<(HeaderRecord, usize)> {
    program_groups.into_iter().map(|(mut record, file)| {
        let translations = &table[file];
        let translated_id = translations.get(&record.id).filter(|t| **t != record.id).cloned();
        let translated_pp = if translate_pp_ids {
            record.get("PP").and_then(|pp| translations.get(pp).filter(|t| t.as_str() != pp)).cloned()
        } else { None };
        if let Some(id) = translated_id { record.id = id; }
        if let Some(pp) = translated_pp { record.set("PP", pp); }
        (record, file)
    }).collect()
}

/// The merged view of the source headers plus what is needed to rewrite the `RG` / `PG` tags of the reads.
#[derive(Clone, Debug)]
pub struct BamoutHeader {
    /// the complete SAM header text of the bamout
    pub text: String,
    /// per input file: read-group id in the file -> id in the bamout header
    pub rg_translation: Vec<HashMap<String, String>>,
    /// per input file: program-group id in the file -> id in the bamout header
    pub pg_translation: Vec<HashMap<String, String>>,
    /// `SamFileHeaderMerger.hasReadGroupCollisions()` (false for a single input)
    pub has_read_group_collisions: bool,
    /// `SamFileHeaderMerger.hasProgramGroupCollisions()` (false for a single input)
    pub has_program_group_collisions: bool,
}

/// The SAM header texts of the input files.
pub fn read_header_texts(bam_paths: &[String]) -> Result<Vec<String>, String> {
    use rust_htslib::bam::Read as _;
    bam_paths.iter().map(|p| {
        let r = if m2_core::remote::is_remote(p) { m2_core::remote::bam_reader(p).map_err(|e| e.to_string())? }
                else { rust_htslib::bam::Reader::from_path(p).map_err(|e| format!("{p}: {e}"))? };
        Ok(String::from_utf8_lossy(r.header().as_bytes()).to_string())
    }).collect()
}

/// Builds the bamout header from the header texts of the input files (in `-I` order).
/// `with_haplotype_read_group`: false for `--bam-writer-type NO_HAPLOTYPES`.
pub fn build_header(source_texts: &[String], with_haplotype_read_group: bool) -> Result<BamoutHeader, String> {
    build_header_with_program(source_texts, with_haplotype_read_group, None)
}

/// The `@PG` record `GATKTool.getHeaderForSAMWriter` adds for the running tool (`--add-output-sam-program-record`).
#[derive(Clone, Debug)]
pub struct ToolProgramRecord {
    /// `getToolName()`: id (made unique with `.1`, `.2`, ... as `createProgramGroupID` does) and `PN`
    pub name: String,
    pub version: String,
    pub command_line: String,
}

/// [`build_header`] for a tool that writes with `getHeaderForSAMWriter()` (FilterAlignmentArtifacts): the tool's own
/// `@PG` record follows the program records of the inputs.
pub fn build_header_with_program(source_texts: &[String], with_haplotype_read_group: bool, tool: Option<&ToolProgramRecord>) -> Result<BamoutHeader, String> {
    let sources: Vec<SourceHeader> = source_texts.iter().map(|t| parse_source_header(t)).collect();
    let n = sources.len();
    assert!(n > 0);
    let mut rg_translation: Vec<HashMap<String, String>> = vec![HashMap::new(); n];
    let mut pg_translation: Vec<HashMap<String, String>> = vec![HashMap::new(); n];
    let (read_groups, programs, rg_collisions, pg_collisions);
    if n == 1 {
        // a single input: the reader's own header, no merging
        read_groups = sources[0].read_groups.clone();
        programs = sources[0].programs.clone();
        for r in &read_groups { rg_translation[0].insert(r.id.clone(), r.id.clone()); }
        for r in &programs { pg_translation[0].insert(r.id.clone(), r.id.clone()); }
        (rg_collisions, pg_collisions) = (false, false);
    } else {
        // ---- mergeProgramGroups ----
        let mut left: Vec<(HeaderRecord, usize)> = Vec::new();
        for (f, h) in sources.iter().enumerate() {
            let mut seen = HashSet::new();
            for p in &h.programs {
                if !seen.insert(p.id.clone()) { return Err(format!("Input file {} contains more than one PG with the same id ({})", f, p.id)); }
                left.push((p.clone(), f));
            }
        }
        let mut record_counter = 0i32;
        let mut taken: HashSet<String> = HashSet::new();
        let mut overall: Vec<HeaderRecord> = Vec::new();
        let (mut current, rest): (Vec<_>, Vec<_>) = left.into_iter().partition(|(r, _)| r.get("PP").is_none());
        let mut left = rest;
        let mut collisions = false;
        while !current.is_empty() {
            let mut current_result = Vec::new();
            collisions |= merge_header_records(&current, &mut taken, &mut pg_translation, &mut record_counter, &mut current_result);
            overall.extend(current_result);
            current = translate_ids(current, &pg_translation, false);
            left = translate_ids(left, &pg_translation, true);
            let mut next = Vec::new();
            let mut remaining = Vec::new();
            for pair in left {
                let pp = pair.0.get("PP").unwrap_or("");
                if current.iter().any(|(jp, jf)| *jf == pair.1 && jp.id == pp) { next.push(pair); } else { remaining.push(pair); }
            }
            left = remaining;
            current = next;
        }
        if !left.is_empty() {
            return Err(format!("{} program groups weren't processed. Do their PP ids point to existing PGs?", left.len()));
        }
        overall.sort_by(|a, b| a.id.cmp(&b.id));
        programs = overall;
        pg_collisions = collisions;

        // ---- mergeReadGroups ----
        let mut to_process: Vec<(HeaderRecord, usize)> = Vec::new();
        for (f, h) in sources.iter().enumerate() {
            let mut seen = HashSet::new();
            for r in &h.read_groups {
                if !seen.insert(r.id.clone()) { return Err(format!("Input file {} contains more than one RG with the same id ({})", f, r.id)); }
                to_process.push((r.clone(), f));
            }
        }
        let mut record_counter = 0i32;
        let mut taken: HashSet<String> = HashSet::new();
        let mut result = Vec::new();
        rg_collisions = merge_header_records(&to_process, &mut taken, &mut rg_translation, &mut record_counter, &mut result);
        result.sort_by(|a, b| a.id.cmp(&b.id));
        read_groups = result;
    }

    // SAMTextHeaderCodec.encode of HaplotypeBAMDestination's header
    let mut text = String::from("@HD\tVN:1.6\tSO:coordinate\n");
    for s in &merged_sequences(&sources)? {
        // getSQLine: SN, LN, then the other attributes
        let ln = s.get("LN").unwrap_or("0").to_string();
        text.push_str(&format!("@SQ\tSN:{}\tLN:{}", s.id, ln));
        for (k, v) in s.attrs.iter().filter(|(k, _)| k != "LN") { text.push_str(&format!("\t{k}:{v}")); }
        text.push('\n');
    }
    for r in &read_groups { text.push_str(&r.line("RG", "ID")); text.push('\n'); }
    if with_haplotype_read_group { text.push_str(&format!("@RG\tID:{DEFAULT_HAPLOTYPE_READ_GROUP_ID}\tSM:HC\tCN:BI\n")); }
    for p in &programs { text.push_str(&p.line("PG", "ID")); text.push('\n'); }
    if let Some(t) = tool {
        let mut id = t.name.clone();
        let mut count = 1;
        while programs.iter().any(|p| p.id == id) { id = format!("{}.{count}", t.name); count += 1; }
        let clean = |s: &str| s.replace(['\t', '\n'], " ");
        text.push_str(&format!("@PG\tID:{}\tVN:{}\tCL:{}\tPN:{}\n", clean(&id), clean(&t.version), clean(&t.command_line), clean(&t.name)));
    }
    text.push_str("@PG\tID:HaplotypeBAMWriter\n");
    Ok(BamoutHeader { text, rg_translation, pg_translation, has_read_group_collisions: rg_collisions, has_program_group_collisions: pg_collisions })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sequences_of_differing_dictionaries_are_merged_like_htsjdk() {
        let h = |sq: &[&str]| parse_source_header(&format!("@HD\tVN:1.4\n{}@RG\tID:a\tSM:s\n", sq.iter().map(|n| format!("@SQ\tSN:{n}\tLN:{}\tAS:from_{}\n", n.len() * 10, sq.len())).collect::<String>()));
        let names = |v: Vec<HeaderRecord>| v.iter().map(|r| format!("{}/{}", r.id, r.get("AS").unwrap())).collect::<Vec<_>>();
        // same contigs: the records of the first file
        assert_eq!(names(merged_sequences(&[h(&["20", "21"]), h(&["20", "21"])]).unwrap()), vec!["20/from_2", "21/from_2"]);
        // a contig only the second file has goes in front of the next shared contig, the rest at the end
        assert_eq!(names(merged_sequences(&[h(&["20", "21"]), h(&["1", "20", "GL1", "21", "MT"])]).unwrap()), vec!["1/from_5", "20/from_2", "GL1/from_5", "21/from_2", "MT/from_5"]);
        assert!(merged_sequences(&[h(&["20", "21"]), h(&["21", "20"])]).unwrap_err().contains("are in different orders"));
    }
    #[test]
    fn dates() {
        assert_eq!(normalize_iso8601_date("2011-12-07T00:00:00-0500"), "2011-12-07T05:00:00+0000");
        assert_eq!(normalize_iso8601_date("2012-04-02T00:00:00-0400"), "2012-04-02T04:00:00+0000");
        assert_eq!(normalize_iso8601_date("2012-02-29T23:30:00+01:00"), "2012-02-29T22:30:00+0000");
        assert_eq!(normalize_iso8601_date("2011-12-07T05:00:00+0000"), "2011-12-07T05:00:00+0000");
        assert_eq!(normalize_iso8601_date("2011-12-07"), "2011-12-07T00:00:00+0000");
        assert_eq!(normalize_iso8601_date("not a date"), "not a date");
    }

    #[test]
    fn merge_two_inputs() {
        let a = "@HD\tVN:1.4\tSO:coordinate\n@SQ\tSN:20\tLN:100\tM5:x\n@RG\tID:A.1\tSM:t\tPL:illumina\n@PG\tID:bwa\tPN:bwa\n@PG\tPN:MD\tID:MD\tPP:bwa\tCL:t\n".to_string();
        let b = "@HD\tVN:1.4\tSO:coordinate\n@SQ\tSN:20\tLN:100\tM5:x\n@RG\tID:A.1\tSM:n\tPL:illumina\n@PG\tID:bwa\tPN:bwa\n@PG\tPN:MD\tID:MD\tPP:bwa\tCL:n\n".to_string();
        let h = build_header(&[a.clone(), b], true).unwrap();
        assert_eq!(h.text, "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:20\tLN:100\tM5:x\n@RG\tID:A.1\tSM:t\tPL:illumina\n@RG\tID:A.1.1\tSM:n\tPL:illumina\n\
                            @RG\tID:ArtificialHaplotypeRG\tSM:HC\tCN:BI\n@PG\tID:MD\tPN:MD\tPP:bwa\tCL:t\n@PG\tID:MD.2\tPN:MD\tPP:bwa\tCL:n\n@PG\tID:bwa\tPN:bwa\n@PG\tID:HaplotypeBAMWriter\n");
        assert!(h.has_program_group_collisions && h.has_read_group_collisions);
        assert_eq!(h.pg_translation[1]["MD"], "MD.2");
        assert_eq!(h.rg_translation[1]["A.1"], "A.1.1");
        let single = build_header(&[a], false).unwrap();
        assert!(single.text.ends_with("@RG\tID:A.1\tSM:t\tPL:illumina\n@PG\tID:bwa\tPN:bwa\n@PG\tID:MD\tPN:MD\tPP:bwa\tCL:t\n@PG\tID:HaplotypeBAMWriter\n"));
    }
}
