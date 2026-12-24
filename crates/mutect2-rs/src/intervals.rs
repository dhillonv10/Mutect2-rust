//! Traversal intervals from `-L`, `-XL`, `--interval-padding` and `--interval-exclusion-padding`
//! `--interval-set-rule` and `--interval-merging-rule` (`IntervalArgumentCollection`, `IntervalUtils`).

use m2_active::MergedHeader;
use m2_core::Loc;
use std::io::BufRead;

type Res<T> = Result<T, Box<dyn std::error::Error>>;

/// `--interval-set-rule` / `--interval-merging-rule`
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct IntervalRules {
    /// `--interval-set-rule INTERSECTION` (default UNION)
    pub intersection: bool,
    /// `--interval-merging-rule OVERLAPPING_ONLY`: abutting intervals stay separate (default ALL merges them)
    pub overlapping_only: bool,
}
impl Default for IntervalRules { fn default() -> Self { IntervalRules { intersection: false, overlapping_only: false } } }

/// The resolved traversal intervals.
pub struct Resolved {
    /// sorted (and merged per the merging rule) when any of `-XL`, padding or a non-default rule is used; the plain
    /// parsed `-L` list otherwise (the traversal sorts and merges it). Empty = everything, unless `nothing`.
    pub locs: Vec<Loc>,
    /// only `-L unmapped` was given: Mutect2 then traverses no locus at all
    pub nothing: bool,
}

fn user<T>(msg: String) -> Res<T> { Err(format!("A USER ERROR has occurred: {msg}").into()) }

/// `IntervalUtils.parseIntervalArguments(parser, arg)`: the intervals of one `-L` / `-XL` argument as strings
/// (`unmapped` is kept as is). Feature files (VCF, BED, Picard interval lists) and GATK interval files (`.list`,
/// `.intervals`) are read; any other existing file is an error as in GATK.
pub fn expand_interval(s: &str) -> Res<Vec<String>> {
    if s.contains(';') {
        return user(format!("Argument -L {s} has a bad value: The legacy -L \"interval1;interval2\" syntax is no longer supported. Please use one -L argument for each interval or an interval file instead."));
    }
    let lower = s.to_lowercase();
    let ext = |e: &str| lower.ends_with(e) || lower.ends_with(&format!("{e}.gz")) || lower.ends_with(&format!("{e}.bgz"));
    let exists = std::path::Path::new(s).is_file();
    let (vcf, bed, picard) = (ext(".vcf"), ext(".bed"), ext(".interval_list"));
    let gatk_list = lower.ends_with(".list") || lower.ends_with(".intervals");
    if gatk_list && !exists { return user(format!("Couldn't read file {s}. Error was: The interval file does not exist.")); }
    if !exists { return Ok(vec![s.to_string()]); }
    if !(vcf || bed || picard || gatk_list) {
        return user(format!("Couldn't read file {s}. Error was: The file {s} exists, but does not contain Features (ie., is not in a supported Feature file format such as vcf, bcf, bed, or interval_list), and does not have one of the supported interval file extensions ([.list, .intervals]). Please rename your file with the appropriate extension. If {s} is NOT supposed to be a file, please move or rename the file at location {}",
            std::fs::canonicalize(s).map(|p| p.display().to_string()).unwrap_or_else(|_| s.to_string())));
    }
    let mut out = Vec::new();
    for line in m2_tools::vcfio::open_text(std::path::Path::new(s)).map_err(|e| e.to_string())?.lines() {
        let line = line?;
        let t = line.trim_end_matches(['\r', '\n']);
        if vcf {
            if t.starts_with('#') || t.is_empty() { continue; }
            let f: Vec<&str> = t.split('\t').collect();
            if f.len() < 5 { return Err(format!("bad VCF line in {s}: {t}").into()); }
            let start: i64 = f[1].parse()?;
            // VariantContext.getEnd(): END if present, else start + length(REF) - 1
            let end = f.get(7).and_then(|info| info.split(';').find_map(|kv| kv.strip_prefix("END="))).and_then(|e| e.parse::<i64>().ok()).unwrap_or(start + f[3].len() as i64 - 1);
            out.push(format!("{}:{}-{}", f[0], start, end));
            continue;
        }
        let t = t.trim();
        if t.is_empty() || t.starts_with('@') || t.starts_with('#') || t.starts_with("track") || t.starts_with("browser") { continue; }
        let f: Vec<&str> = t.split('\t').collect();
        if bed { if f.len() < 3 { return Err(format!("bad BED line: {t}").into()); } out.push(format!("{}:{}-{}", f[0], f[1].parse::<i64>()? + 1, f[2])); }
        else if f.len() >= 3 && f[1].parse::<i64>().is_ok() { out.push(format!("{}:{}-{}", f[0], f[1], f[2])); }
        else { out.push(t.to_string()); }
    }
    // IntervalUtils.intervalFileToList
    if gatk_list && out.is_empty() { return user(format!("File {s} is malformed: It contains no intervals.")); }
    Ok(out)
}

/// Expand `-L` / `-XL` arguments: literal intervals or interval files.
pub fn expand_intervals(specs: &[String]) -> Res<Vec<String>> {
    let mut out = Vec::new();
    for s in specs { out.extend(expand_interval(s)?); }
    Ok(out)
}

fn is_unmapped(s: &str) -> bool { s.trim().eq_ignore_ascii_case("unmapped") }

/// `IntervalUtils.mergeListsBySetOperator(setOne, setTwo, INTERSECTION)` (the lists are walked as they are, in
/// argument / file order, like GATK does).
fn intersect_lists(one: Vec<Loc>, two: Vec<Loc>) -> Res<Vec<Loc>> {
    if one.is_empty() || two.is_empty() { return Ok(if one.is_empty() { two } else { one }); }
    let before = |a: &Loc, b: &Loc| a.tid < b.tid || (a.tid == b.tid && a.end < b.start);
    let (mut i1, mut i2) = (0, 0);
    let mut out = Vec::new();
    while i2 < two.len() && i1 < one.len() {
        if before(&two[i2], &one[i1]) { i2 += 1; }
        else if before(&one[i1], &two[i2]) { i1 += 1; }
        else {
            out.push(Loc::new(one[i1].tid, one[i1].start.max(two[i2].start), one[i1].end.min(two[i2].end)));
            if one[i1].end < two[i2].end { i1 += 1 } else { i2 += 1 }
        }
    }
    if out.is_empty() { return Err("empty intersection".into()); }
    Ok(out)
}

/// `IntervalUtils.loadIntervals(strings, setRule, mergingRule, padding, parser)`; the flag is `true` if `unmapped`
/// was among the intervals.
fn load_intervals(specs: &[String], padding: i64, header: &MergedHeader, rules: IntervalRules) -> Res<(Vec<Loc>, bool)> {
    let mut all: Vec<Loc> = Vec::new();
    let mut unmapped = false;
    for spec in specs {
        let mut locs: Vec<Loc> = Vec::new();
        for s in expand_interval(spec)? {
            if is_unmapped(&s) { unmapped = true; continue; }
            locs.push(header.parse_interval(&s)?);
        }
        if padding > 0 {
            // getIntervalsWithFlanks: pad within the contig, then sort and merge with the rule ALL
            locs = sort_and_merge(locs.iter().map(|l| l.expand_within_contig(padding, header.seq_dict.len(l.tid))).collect(), false);
        }
        all = if rules.intersection { intersect_lists(locs, all)? } else { all.extend(locs); all };
    }
    Ok((sort_and_merge(all, rules.overlapping_only), unmapped))
}

/// `IntervalUtils.sortAndMergeIntervals`
fn sort_and_merge(mut locs: Vec<Loc>, overlapping_only: bool) -> Vec<Loc> {
    locs.sort();
    let gap = if overlapping_only { 0 } else { 1 };
    let mut out: Vec<Loc> = Vec::with_capacity(locs.len());
    for l in locs {
        match out.last_mut() {
            Some(p) if p.tid == l.tid && l.start <= p.end + gap => p.end = p.end.max(l.end),
            _ => out.push(l),
        }
    }
    out
}

/// `includeSortedSet.subtractRegions(excludeSortedSet)` on sorted, merged lists.
fn subtract(include: &[Loc], exclude: &[Loc]) -> Vec<Loc> {
    let mut out = Vec::new();
    for inc in include {
        let mut start = inc.start;
        for ex in exclude.iter().filter(|e| e.tid == inc.tid && e.start <= inc.end && inc.start <= e.end) {
            if ex.start > start { out.push(Loc::new(inc.tid, start, ex.start - 1)); }
            start = start.max(ex.end + 1);
        }
        if start <= inc.end { out.push(Loc::new(inc.tid, start, inc.end)); }
    }
    out
}

/// The traversal intervals with the default rules (`--interval-set-rule UNION`, `--interval-merging-rule ALL`).
pub fn resolve(intervals: &[String], exclude: &[String], padding: i64, exclusion_padding: i64, header: &MergedHeader) -> Res<Vec<Loc>> {
    Ok(resolve_with(intervals, exclude, padding, exclusion_padding, header, IntervalRules::default())?.locs)
}

/// `IntervalArgumentCollection.parseIntervals`. Without `-XL`, padding and non-default rules this is just the
/// parsed `-L` list (empty = everything; the traversal sorts and merges it itself).
pub fn resolve_with(intervals: &[String], exclude: &[String], padding: i64, exclusion_padding: i64, header: &MergedHeader, rules: IntervalRules) -> Res<Resolved> {
    if exclude.is_empty() && padding == 0 && rules == IntervalRules::default() {
        let strings = expand_intervals(intervals)?;
        let locs: Vec<Loc> = strings.iter().filter(|s| !is_unmapped(s)).map(|s| header.parse_interval(s).map_err(Into::into)).collect::<Res<_>>()?;
        // -L files without any interval (an empty BED or a VCF without records) leave nothing to traverse
        return Ok(Resolved { nothing: locs.is_empty() && !intervals.is_empty(), locs });
    }
    let (include, unmapped) = if intervals.is_empty() {
        ((0..header.seq_dict.names.len() as i32).map(|tid| Loc::new(tid, 1, header.seq_dict.len(tid))).collect(), false)
    } else {
        load_intervals(intervals, padding, header, rules).map_err(|e| -> Box<dyn std::error::Error> {
            if e.to_string() == "empty intersection" {
                format!("A USER ERROR has occurred: Argument -L, --interval-set-rule has a bad value: [{}],INTERSECTION. The specified intervals had an empty intersection", intervals.join(", ")).into()
            } else { e }
        })?
    };
    let nothing = include.is_empty() && !intervals.is_empty();
    if exclude.is_empty() { return Ok(Resolved { locs: include, nothing }); }
    let (exclude_locs, xl_unmapped) = load_intervals(exclude, exclusion_padding, header, IntervalRules { intersection: false, ..rules })?;
    if xl_unmapped { return user("-XL unmapped is not currently supported".to_string()); }
    let out = subtract(&include, &exclude_locs);
    // only `-L unmapped` escapes this check; a -L file without intervals does not
    if out.is_empty() && !(include.is_empty() && unmapped) {
        return user(format!("Argument -L,-XL has a bad value: [{}], [{}]. The intervals specified for exclusion with -XL removed all territory specified by -L.", intervals.join(", "), exclude.join(", ")));
    }
    Ok(Resolved { locs: out, nothing })
}

#[cfg(test)]
mod tests {
    use super::*;
    fn l(s: i64, e: i64) -> Loc { Loc::new(0, s, e) }
    #[test]
    fn merge_and_subtract() {
        assert_eq!(sort_and_merge(vec![l(10, 20), l(1, 5), l(21, 30), l(6, 7), l(40, 50)], false), vec![l(1, 7), l(10, 30), l(40, 50)]);
        assert_eq!(subtract(&[l(1, 100), l(200, 300)], &[l(1, 10), l(50, 60), l(90, 250), l(300, 400)]), vec![l(11, 49), l(61, 89), l(251, 299)]);
        assert_eq!(subtract(&[l(1, 100)], &[l(1, 100)]), vec![]);
        assert_eq!(subtract(&[l(1, 100)], &[Loc::new(1, 1, 100)]), vec![l(1, 100)]);
        assert_eq!(sort_and_merge(vec![l(10, 20), l(1, 5), l(21, 30), l(6, 7), l(25, 50)], true), vec![l(1, 5), l(6, 7), l(10, 20), l(21, 50)]);
        assert_eq!(intersect_lists(vec![l(1, 100), l(200, 300)], vec![l(50, 250)]).unwrap(), vec![l(50, 100), l(200, 250)]);
        assert!(intersect_lists(vec![l(1, 100)], vec![l(101, 250)]).is_err());
        assert_eq!(intersect_lists(vec![], vec![l(101, 250)]).unwrap(), vec![l(101, 250)]);
    }
}
