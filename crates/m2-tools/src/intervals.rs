//! `-L` / `-XL` handling for the locus-walker tools: interval strings, interval files and VCF files
//! (`IntervalArgumentCollection` with the default `--interval-set-rule UNION`, `--interval-merging-rule ALL`).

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

fn load(specs: &[String], padding: i64, header: &MergedHeader) -> Res<Vec<Loc>> {
    let mut locs = Vec::new();
    for s in specs {
        load_one(s, header, &mut locs)?;
    }
    if padding > 0 {
        for l in locs.iter_mut() {
            *l = l.expand_within_contig(padding, header.seq_dict.len(l.tid));
        }
    }
    Ok(sort_and_merge(locs))
}

/// Sorted, merged traversal intervals. An empty `-L` list means every contig.
pub fn resolve(include: &[String], exclude: &[String], padding: i64, exclusion_padding: i64, header: &MergedHeader) -> Res<Vec<Loc>> {
    let inc = if include.is_empty() { (0..header.seq_dict.names.len() as i32).map(|tid| Loc::new(tid, 1, header.seq_dict.len(tid))).collect() } else { load(include, padding, header)? };
    if exclude.is_empty() {
        return Ok(inc);
    }
    let exc = load(exclude, exclusion_padding, header)?;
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
