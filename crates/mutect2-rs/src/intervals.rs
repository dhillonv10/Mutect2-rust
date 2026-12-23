//! Traversal intervals from `-L`, `-XL`, `--interval-padding` and `--interval-exclusion-padding`
//! (`IntervalArgumentCollection` with the default `--interval-set-rule UNION` / `--interval-merging-rule ALL`).

use m2_active::MergedHeader;
use m2_core::Loc;
use std::io::BufRead;

type Res<T> = Result<T, Box<dyn std::error::Error>>;

/// Expand `-L` / `-XL` arguments: literal intervals or interval files.
pub fn expand_intervals(specs: &[String]) -> Res<Vec<String>> {
    let mut out = Vec::new();
    for s in specs {
        let is_file = [".list", ".intervals", ".interval_list", ".bed"].iter().any(|e| s.ends_with(e)) && std::path::Path::new(s).is_file();
        if !is_file { out.push(s.clone()); continue; }
        let bed = s.ends_with(".bed");
        for line in std::io::BufReader::new(std::fs::File::open(s)?).lines() {
            let line = line?;
            let t = line.trim();
            if t.is_empty() || t.starts_with('@') || t.starts_with('#') || t.starts_with("track") || t.starts_with("browser") { continue; }
            let f: Vec<&str> = t.split('\t').collect();
            if bed { if f.len() < 3 { return Err(format!("bad BED line: {t}").into()); } out.push(format!("{}:{}-{}", f[0], f[1].parse::<i64>()? + 1, f[2])); }
            else if f.len() >= 3 && f[1].parse::<i64>().is_ok() { out.push(format!("{}:{}-{}", f[0], f[1], f[2])); }
            else { out.push(t.to_string()); }
        }
    }
    Ok(out)
}

/// `IntervalUtils.loadIntervals(strings, UNION, ALL, padding, ..)`: parse, pad within the contig, sort, and merge
/// overlapping and abutting intervals.
fn load_intervals(specs: &[String], padding: i64, header: &MergedHeader) -> Res<Vec<Loc>> {
    let mut locs: Vec<Loc> = Vec::new();
    for s in expand_intervals(specs)? {
        let l = header.parse_interval(&s)?;
        locs.push(if padding > 0 { l.expand_within_contig(padding, header.seq_dict.len(l.tid)) } else { l });
    }
    Ok(sort_and_merge(locs))
}

fn sort_and_merge(mut locs: Vec<Loc>) -> Vec<Loc> {
    locs.sort();
    let mut out: Vec<Loc> = Vec::with_capacity(locs.len());
    for l in locs {
        match out.last_mut() {
            Some(p) if p.tid == l.tid && l.start <= p.end + 1 => p.end = p.end.max(l.end),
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

/// The traversal intervals. Without `-XL` and padding this is just the parsed `-L` list (empty = everything;
/// the traversal sorts and merges it itself).
pub fn resolve(intervals: &[String], exclude: &[String], padding: i64, exclusion_padding: i64, header: &MergedHeader) -> Res<Vec<Loc>> {
    if exclude.is_empty() && padding == 0 {
        return expand_intervals(intervals)?.iter().map(|s| header.parse_interval(s).map_err(Into::into)).collect();
    }
    let include = if intervals.is_empty() {
        (0..header.seq_dict.names.len() as i32).map(|tid| Loc::new(tid, 1, header.seq_dict.len(tid))).collect()
    } else { load_intervals(intervals, padding, header)? };
    if exclude.is_empty() { return Ok(include); }
    let exclude = load_intervals(exclude, exclusion_padding, header)?;
    let out = subtract(&include, &exclude);
    if out.is_empty() { return Err("the intervals specified for exclusion with -XL removed all territory specified by -L".into()); }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    fn l(s: i64, e: i64) -> Loc { Loc::new(0, s, e) }
    #[test]
    fn merge_and_subtract() {
        assert_eq!(sort_and_merge(vec![l(10, 20), l(1, 5), l(21, 30), l(6, 7), l(40, 50)]), vec![l(1, 7), l(10, 30), l(40, 50)]);
        assert_eq!(subtract(&[l(1, 100), l(200, 300)], &[l(1, 10), l(50, 60), l(90, 250), l(300, 400)]), vec![l(11, 49), l(61, 89), l(251, 299)]);
        assert_eq!(subtract(&[l(1, 100)], &[l(1, 100)]), vec![]);
        assert_eq!(subtract(&[l(1, 100)], &[Loc::new(1, 1, 100)]), vec![l(1, 100)]);
    }
}
