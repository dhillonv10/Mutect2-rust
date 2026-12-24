//! `-L` / `-XL` handling for the locus-walker tools: interval strings, interval files and VCF files
//! (`IntervalArgumentCollection`).

use crate::vcfio;
use crate::Res;
use m2_active::MergedHeader;
use m2_core::Loc;
use std::io::BufRead;
use std::path::Path;

fn is_vcf(s: &str) -> bool {
    [".vcf", ".vcf.gz", ".vcf.bgz"].iter().any(|e| s.ends_with(e))
}

fn load_one(spec: &str, header: &MergedHeader, out: &mut Vec<Loc>) -> Res<()> {
    let p = Path::new(spec);
    if is_vcf(spec) && p.is_file() {
        // IntervalUtils.featureFileToIntervals: one interval per record (start..end)
        for line in vcfio::open_text(p)?.lines() {
            let line = line?;
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let f: Vec<&str> = line.splitn(9, '\t').collect();
            if f.len() < 5 {
                return Err(format!("{spec}: malformed VCF line: {line}").into());
            }
            let tid = header.seq_dict.tid(f[0]).ok_or_else(|| format!("{spec}: contig {} is not in the sequence dictionary of the reads", f[0]))?;
            let start: i64 = f[1].parse().map_err(|_| format!("{spec}: bad POS: {line}"))?;
            let end = vcfio::record_end(start, f[3], f.get(7).copied().unwrap_or(""));
            out.push(Loc::new(tid, start, end));
        }
        return Ok(());
    }
    let is_file = [".list", ".intervals", ".interval_list", ".bed"].iter().any(|e| spec.ends_with(e)) && p.is_file();
    if !is_file {
        out.push(header.parse_interval(spec).map_err(|e| e.to_string())?);
        return Ok(());
    }
    let bed = spec.ends_with(".bed");
    for line in std::io::BufReader::new(std::fs::File::open(p)?).lines() {
        let line = line?;
        let t = line.trim();
        if t.is_empty() || t.starts_with('@') || t.starts_with('#') || t.starts_with("track") || t.starts_with("browser") {
            continue;
        }
        let f: Vec<&str> = t.split('\t').collect();
        let s = if bed {
            if f.len() < 3 {
                return Err(format!("bad BED line: {t}").into());
            }
            format!("{}:{}-{}", f[0], f[1].parse::<i64>()? + 1, f[2])
        } else if f.len() >= 3 && f[1].parse::<i64>().is_ok() {
            format!("{}:{}-{}", f[0], f[1], f[2])
        } else {
            t.to_string()
        };
        out.push(header.parse_interval(&s).map_err(|e| e.to_string())?);
    }
    Ok(())
}

/// `--interval-set-rule INTERSECTION` and `--interval-merging-rule OVERLAPPING_ONLY` (the defaults are UNION and ALL).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct IntervalRules {
    pub intersection: bool,
    pub overlapping_only: bool,
}

impl IntervalRules {
    /// Sets the rule named by a command-line argument; false if `k` is not one of the two arguments.
    pub fn parse_arg(&mut self, k: &str, val: &mut dyn FnMut() -> Result<String, String>) -> Res<bool> {
        match k {
            "-isr" | "--interval-set-rule" => self.intersection = match val()?.as_str() { "UNION" => false, "INTERSECTION" => true, o => return Err(format!("bad value '{o}' for --interval-set-rule (UNION, INTERSECTION)").into()) },
            "-imr" | "--interval-merging-rule" => self.overlapping_only = match val()?.as_str() { "ALL" => false, "OVERLAPPING_ONLY" => true, o => return Err(format!("bad value '{o}' for --interval-merging-rule (ALL, OVERLAPPING_ONLY)").into()) },
            _ => return Ok(false),
        }
        Ok(true)
    }
}

/// `IntervalUtils.sortAndMergeIntervals`
fn sort_and_merge(mut locs: Vec<Loc>, overlapping_only: bool) -> Vec<Loc> {
    locs.sort();
    let mut out: Vec<Loc> = Vec::with_capacity(locs.len());
    for l in locs {
        match out.last_mut() {
            Some(p) if p.tid == l.tid && l.start <= p.end + if overlapping_only { 0 } else { 1 } => p.end = p.end.max(l.end),
            _ => out.push(l),
        }
    }
    out
}

/// `IntervalUtils.mergeListsBySetOperator(setOne, setTwo, INTERSECTION)`: the lists are walked as they are.
fn intersect_lists(one: Vec<Loc>, two: Vec<Loc>, specs: &[String]) -> Res<Vec<Loc>> {
    if one.is_empty() || two.is_empty() {
        return Ok(if one.is_empty() { two } else { one });
    }
    let before = |a: &Loc, b: &Loc| a.tid < b.tid || (a.tid == b.tid && a.end < b.start);
    let (mut i1, mut i2) = (0, 0);
    let mut out = Vec::new();
    while i2 < two.len() && i1 < one.len() {
        if before(&two[i2], &one[i1]) {
            i2 += 1;
        } else if before(&one[i1], &two[i2]) {
            i1 += 1;
        } else {
            out.push(Loc::new(one[i1].tid, one[i1].start.max(two[i2].start), one[i1].end.min(two[i2].end)));
            if one[i1].end < two[i2].end { i1 += 1 } else { i2 += 1 }
        }
    }
    if out.is_empty() {
        return Err(format!("A USER ERROR has occurred: Argument -L, --interval-set-rule has a bad value: [{}],INTERSECTION. The specified intervals had an empty intersection", specs.join(", ")).into());
    }
    Ok(out)
}

/// `IntervalUtils.loadIntervals`: every `-L` argument is loaded (and padded) on its own, then united or intersected.
fn load(specs: &[String], padding: i64, header: &MergedHeader, rules: IntervalRules) -> Res<Vec<Loc>> {
    let mut all = Vec::new();
    for s in specs {
        let mut locs = Vec::new();
        load_one(s, header, &mut locs)?;
        if padding > 0 {
            locs = sort_and_merge(locs.iter().map(|l| l.expand_within_contig(padding, header.seq_dict.len(l.tid))).collect(), false);
        }
        all = if rules.intersection { intersect_lists(locs, all, specs)? } else { all.extend(locs); all };
    }
    Ok(sort_and_merge(all, rules.overlapping_only))
}

/// Sorted, merged traversal intervals with the default rules. An empty `-L` list means every contig.
pub fn resolve(include: &[String], exclude: &[String], padding: i64, exclusion_padding: i64, header: &MergedHeader) -> Res<Vec<Loc>> {
    resolve_with(include, exclude, padding, exclusion_padding, header, IntervalRules::default())
}

/// Sorted, merged traversal intervals (`IntervalArgumentCollection.parseIntervals`).
pub fn resolve_with(include: &[String], exclude: &[String], padding: i64, exclusion_padding: i64, header: &MergedHeader, rules: IntervalRules) -> Res<Vec<Loc>> {
    let inc = if include.is_empty() { (0..header.seq_dict.names.len() as i32).map(|tid| Loc::new(tid, 1, header.seq_dict.len(tid))).collect() } else { load(include, padding, header, rules)? };
    if inc.is_empty() {
        // -L files without a single interval: GATK's locus walkers fail too ("The collection is empty", or "It contains no intervals" for a .list)
        return Err(format!("A USER ERROR has occurred: the -L arguments [{}] contain no intervals", include.join(", ")).into());
    }
    if exclude.is_empty() {
        return Ok(inc);
    }
    let exc = load(exclude, exclusion_padding, header, IntervalRules { intersection: false, ..rules })?;
    let mut out = Vec::new();
    for i in &inc {
        let mut start = i.start;
        for e in exc.iter().filter(|e| e.tid == i.tid && e.start <= i.end && i.start <= e.end) {
            if e.start > start {
                out.push(Loc::new(i.tid, start, e.start - 1));
            }
            start = start.max(e.end + 1);
        }
        if start <= i.end {
            out.push(Loc::new(i.tid, start, i.end));
        }
    }
    if out.is_empty() {
        return Err("the intervals specified for exclusion with -XL removed all territory specified by -L".into());
    }
    Ok(out)
}

#[cfg(test)]
mod rule_tests {
    use super::*;
    fn l(s: i64, e: i64) -> Loc { Loc::new(0, s, e) }

    #[test]
    fn intersection_and_merging_rules() {
        // GATK: each further -L narrows the set; an empty side leaves the other untouched
        let specs = vec!["a".to_string(), "b".to_string()];
        assert_eq!(intersect_lists(vec![l(1, 100), l(200, 300)], vec![l(50, 250)], &specs).unwrap(), vec![l(50, 100), l(200, 250)]);
        assert_eq!(intersect_lists(vec![l(1, 100)], vec![], &specs).unwrap(), vec![l(1, 100)]);
        assert!(intersect_lists(vec![l(1, 100)], vec![l(200, 300)], &specs).unwrap_err().to_string().contains("empty intersection"));
        // ALL merges abutting intervals, OVERLAPPING_ONLY does not
        assert_eq!(sort_and_merge(vec![l(11, 20), l(1, 10)], false), vec![l(1, 20)]);
        assert_eq!(sort_and_merge(vec![l(11, 20), l(1, 10), l(5, 12)], true), vec![l(1, 20)]);
        assert_eq!(sort_and_merge(vec![l(11, 20), l(1, 10)], true), vec![l(1, 10), l(11, 20)]);
    }
}
