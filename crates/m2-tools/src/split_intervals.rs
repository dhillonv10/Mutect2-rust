//! `SplitIntervals` (GATK 4.6.1.0) and the Picard interval-list scatterers behind its `--subdivision-mode`s.

use crate::Res;
use std::io::Write;
use std::path::{Path, PathBuf};

/// `IntervalListScatterMode`
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ScatterMode {
    IntervalSubdivision,
    BalancingWithoutIntervalSubdivision,
    BalancingWithoutIntervalSubdivisionWithOverflow,
    IntervalCount,
    IntervalCountWithDistributedRemainder,
}

impl ScatterMode {
    pub const NAMES: &'static [&'static str] = &["INTERVAL_SUBDIVISION", "BALANCING_WITHOUT_INTERVAL_SUBDIVISION", "BALANCING_WITHOUT_INTERVAL_SUBDIVISION_WITH_OVERFLOW", "INTERVAL_COUNT", "INTERVAL_COUNT_WITH_DISTRIBUTED_REMAINDER"];

    pub fn parse(s: &str) -> Option<ScatterMode> {
        Some(match s {
            "INTERVAL_SUBDIVISION" => ScatterMode::IntervalSubdivision,
            "BALANCING_WITHOUT_INTERVAL_SUBDIVISION" => ScatterMode::BalancingWithoutIntervalSubdivision,
            "BALANCING_WITHOUT_INTERVAL_SUBDIVISION_WITH_OVERFLOW" => ScatterMode::BalancingWithoutIntervalSubdivisionWithOverflow,
            "INTERVAL_COUNT" => ScatterMode::IntervalCount,
            "INTERVAL_COUNT_WITH_DISTRIBUTED_REMAINDER" => ScatterMode::IntervalCountWithDistributedRemainder,
            _ => return None,
        })
    }

    fn by_base_count(self) -> bool {
        !matches!(self, ScatterMode::IntervalCount | ScatterMode::IntervalCountWithDistributedRemainder)
    }
}

/// An interval of the list: contig index, 1-based inclusive start and end.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Iv {
    pub tid: usize,
    pub start: i64,
    pub end: i64,
}

impl Iv {
    fn len(&self) -> i64 {
        self.end - self.start + 1
    }
}

/// `IntervalList.uniqued()`: sorted, overlapping and abutting intervals merged.
fn uniqued(list: &[Iv]) -> Vec<Iv> {
    let mut v = list.to_vec();
    v.sort();
    let mut out: Vec<Iv> = Vec::with_capacity(v.len());
    for i in v {
        match out.last_mut() {
            Some(p) if p.tid == i.tid && i.start <= p.end + 1 => p.end = p.end.max(i.end),
            _ => out.push(i),
        }
    }
    out
}

fn base_count(list: &[Iv]) -> i64 {
    list.iter().map(Iv::len).sum()
}

/// `IntervalListScatterer.scatter`: the lists, in order.
pub fn scatter(input: &[Iv], scatter_count: usize, mode: ScatterMode) -> Vec<Vec<Iv>> {
    // preprocessIntervalList
    let processed = if mode == ScatterMode::IntervalSubdivision { uniqued(input) } else { let mut v = input.to_vec(); v.sort(); v };
    let list_weight = |l: &[Iv]| if mode.by_base_count() { base_count(l) } else { l.len() as i64 };
    // deduceIdealSplitWeight
    let n = scatter_count as i64;
    let ideal: i64 = if mode.by_base_count() {
        let split = (base_count(&uniqued(&processed)).div_euclid(n) as i32).max(1) as i64;
        if mode == ScatterMode::IntervalSubdivision { split } else { split.max(processed.iter().map(Iv::len).max().unwrap_or(1)) }
    } else {
        (processed.len() as i64).div_euclid(n).max(1)
    };
    let mut queue: std::collections::VecDeque<Iv> = processed.iter().copied().collect();
    let mut weight_remaining = list_weight(&processed);
    let mut returned = 0i64;
    let mut out = Vec::new();
    'lists: while !queue.is_empty() {
        returned += 1;
        let mut running: Vec<Iv> = Vec::new();
        while !queue.is_empty() && returned < n {
            let interval = queue.pop_front().unwrap();
            let current = list_weight(&running);
            let projected_remaining = (weight_remaining - current) as f64 / (n as f64 - returned as f64);
            // takeSome: (taken, put back)
            let (take, back): (Option<Iv>, Option<Iv>) = match mode {
                ScatterMode::IntervalSubdivision => {
                    let amount = ideal - current;
                    if amount >= interval.len() {
                        (Some(interval), None)
                    } else if amount == 0 {
                        (None, Some(interval))
                    } else {
                        // Java: `getStart() + (int) amount - 1`
                        let amount = amount as i32 as i64;
                        (Some(Iv { tid: interval.tid, start: interval.start, end: interval.start + amount - 1 }), Some(Iv { tid: interval.tid, start: interval.start + amount, end: interval.end }))
                    }
                }
                ScatterMode::BalancingWithoutIntervalSubdivision | ScatterMode::BalancingWithoutIntervalSubdivisionWithOverflow => {
                    let projected = current + interval.len();
                    let include = projected <= ideal || (mode == ScatterMode::BalancingWithoutIntervalSubdivisionWithOverflow && (ideal as f64) < projected_remaining);
                    if include { (Some(interval), None) } else { (None, Some(interval)) }
                }
                ScatterMode::IntervalCount => {
                    if ideal - current > 0 { (Some(interval), None) } else { (None, Some(interval)) }
                }
                ScatterMode::IntervalCountWithDistributedRemainder => {
                    if projected_remaining > current as f64 { (Some(interval), None) } else { (None, Some(interval)) }
                }
            };
            if let Some(b) = back {
                queue.push_front(b);
            }
            match take {
                None => {
                    weight_remaining -= list_weight(&running);
                    out.push(running);
                    continue 'lists;
                }
                Some(t) => running.push(t),
            }
        }
        running.extend(queue.drain(..));
        // (an empty last list is a NoSuchElementException in Picard; it cannot happen: the queue was not empty)
        out.push(running);
    }
    out
}

/// `--dont-mix-contigs`: every list is split by contig (in dictionary order).
pub fn split_by_contig(lists: Vec<Vec<Iv>>) -> Vec<Vec<Iv>> {
    let mut out = Vec::new();
    for l in lists {
        let mut tids: Vec<usize> = l.iter().map(|i| i.tid).collect();
        tids.sort();
        tids.dedup();
        for t in tids {
            out.push(l.iter().filter(|i| i.tid == t).copied().collect());
        }
    }
    out
}

#[derive(Clone, Debug)]
pub struct SplitArgs {
    pub scatter_count: i64,
    pub mode: ScatterMode,
    pub output_dir: PathBuf,
    pub prefix: String,
    pub extension: String,
    pub num_digits: usize,
    pub dont_mix_contigs: bool,
}

impl Default for SplitArgs {
    fn default() -> Self {
        SplitArgs { scatter_count: 1, mode: ScatterMode::IntervalSubdivision, output_dir: PathBuf::new(), prefix: String::new(), extension: "-scattered.interval_list".to_string(), num_digits: 4, dont_mix_contigs: false }
    }
}

/// The `@SQ` line htsjdk writes for a dictionary line: `SN`, `LN`, then the other attributes in their order.
pub fn sq_line(line: &str) -> String {
    let fields: Vec<&str> = line.split('\t').skip(1).collect();
    let mut out = String::from("@SQ");
    for key in ["SN:", "LN:"] {
        if let Some(f) = fields.iter().find(|f| f.starts_with(key)) {
            out.push('\t');
            out.push_str(f);
        }
    }
    for f in fields.iter().filter(|f| !f.starts_with("SN:") && !f.starts_with("LN:")) {
        out.push('\t');
        out.push_str(f);
    }
    out
}

/// Writes the scattered lists as Picard interval lists; returns the files written.
/// `sq_lines`: the `@SQ` lines of the dictionary; `contigs`: its contig names.
pub fn write_interval_lists(a: &SplitArgs, intervals: &[Iv], sq_lines: &[String], contigs: &[String]) -> Res<Vec<PathBuf>> {
    if a.scatter_count <= 0 {
        return Err("A USER ERROR has occurred: scatter-count must be > 0.".into());
    }
    if !a.output_dir.exists() {
        std::fs::create_dir(&a.output_dir).map_err(|_| format!("Unable to create directory: {}", absolute(&a.output_dir).display()))?;
    }
    let mut lists = scatter(intervals, a.scatter_count as usize, a.mode);
    if a.dont_mix_contigs {
        lists = split_by_contig(lists);
    }
    // Math.max((int) Math.floor(Math.log10(scatterCount - 1)) + 1, numDigits)
    let places = if a.scatter_count > 1 { ((((a.scatter_count - 1) as f64).log10().floor()) as usize + 1).max(a.num_digits) } else { a.num_digits };
    // the lists of the sorting scatterers carry `SO:coordinate`; `uniqued()` and the per-contig lists of
    // --dont-mix-contigs are built on a fresh header
    let hd = if a.mode == ScatterMode::IntervalSubdivision || a.dont_mix_contigs { "@HD\tVN:1.6" } else { "@HD\tVN:1.6\tSO:coordinate" };
    let mut files = Vec::with_capacity(lists.len());
    for (n, l) in lists.iter().enumerate() {
        let path = a.output_dir.join(format!("{}{:0places$}{}", a.prefix, n, a.extension));
        let mut w = std::io::BufWriter::new(std::fs::File::create(&path).map_err(|e| format!("{}: {e}", path.display()))?);
        writeln!(w, "{hd}")?;
        for s in sq_lines {
            writeln!(w, "{}", sq_line(s))?;
        }
        for i in l {
            writeln!(w, "{}\t{}\t{}\t+\t.", contigs[i.tid], i.start, i.end)?;
        }
        w.flush()?;
        files.push(path);
    }
    Ok(files)
}

fn absolute(p: &Path) -> PathBuf {
    if p.is_absolute() { p.to_path_buf() } else { std::env::current_dir().map(|d| d.join(p)).unwrap_or_else(|_| p.to_path_buf()) }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn iv(tid: usize, s: i64, e: i64) -> Iv { Iv { tid, start: s, end: e } }

    #[test]
    fn subdivision_splits_by_bases() {
        // GATK: -L 20:1000000-2000000 -L 21:10000000-10300000 -scatter 3
        let l = scatter(&[iv(0, 1_000_000, 2_000_000), iv(1, 10_000_000, 10_300_000)], 3, ScatterMode::IntervalSubdivision);
        assert_eq!(l, vec![vec![iv(0, 1_000_000, 1_433_333)], vec![iv(0, 1_433_334, 1_866_667)], vec![iv(0, 1_866_668, 2_000_000), iv(1, 10_000_000, 10_300_000)]]);
    }

    #[test]
    fn whole_intervals() {
        let input = [iv(0, 1_000_000, 2_000_000), iv(0, 3_000_000, 3_100_000), iv(1, 10_000_000, 10_300_000), iv(1, 20_000_000, 20_000_100)];
        let b = scatter(&input, 3, ScatterMode::BalancingWithoutIntervalSubdivision);
        assert_eq!(b, vec![vec![input[0]], vec![input[1], input[2], input[3]]]);
        let c = scatter(&input, 3, ScatterMode::IntervalCount);
        assert_eq!(c, vec![vec![input[0]], vec![input[1]], vec![input[2], input[3]]]);
        assert_eq!(split_by_contig(b), vec![vec![input[0]], vec![input[1]], vec![input[2], input[3]]]);
    }
}
