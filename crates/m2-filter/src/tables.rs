//! GATK `TableReader`-style TSV files: `#` comment lines (with `#<METADATA>key=value` metadata), one
//! header line of column names, then data lines.

use crate::vcf::{parse_java_double, Res};
use std::collections::HashMap;
use std::io::BufRead;
use std::path::Path;

#[derive(Clone, Debug, Default)]
pub struct Table {
    pub metadata: HashMap<String, String>,
    pub columns: Vec<String>,
    pub rows: Vec<Vec<String>>,
    pub source: String,
}

impl Table {
    pub fn parse(text: &str, source: &str) -> Res<Table> {
        let mut t = Table { source: source.to_string(), ..Default::default() };
        let mut have_header = false;
        for line in text.lines() {
            if let Some(c) = line.strip_prefix('#') {
                if let Some(kv) = c.strip_prefix("<METADATA>") {
                    // TableReader: split("=") and use the first two parts
                    let mut it = kv.split('=');
                    if let (Some(k), Some(v)) = (it.next(), it.next()) {
                        t.metadata.insert(k.to_string(), v.to_string());
                    }
                }
                continue;
            }
            if line.is_empty() {
                continue;
            }
            let fields: Vec<String> = line.split('\t').map(|s| s.to_string()).collect();
            if !have_header {
                t.columns = fields;
                have_header = true;
            } else {
                if fields.len() != t.columns.len() {
                    return Err(format!("{source}: data line has {} fields but the header has {}: {line}", fields.len(), t.columns.len()).into());
                }
                t.rows.push(fields);
            }
        }
        if !have_header {
            return Err(format!("{source}: no column header line").into());
        }
        Ok(t)
    }

    pub fn read(path: &Path) -> Res<Table> {
        let mut text = String::new();
        let mut r = crate::vcf::open_text(path)?;
        let mut line = String::new();
        while r.read_line(&mut line)? > 0 {
            text.push_str(&line);
            line.clear();
        }
        Table::parse(&text, &path.display().to_string())
    }

    pub fn col(&self, name: &str) -> Res<usize> {
        self.columns.iter().position(|c| c == name).ok_or_else(|| format!("{}: missing column '{name}'", self.source).into())
    }

    pub fn double(&self, row: usize, col: usize) -> Res<f64> {
        parse_java_double(&self.rows[row][col]).ok_or_else(|| format!("{}: '{}' is not a number", self.source, self.rows[row][col]).into())
    }

    pub fn int(&self, row: usize, col: usize) -> Res<i64> {
        self.rows[row][col].trim().parse::<i64>().map_err(|_| format!("{}: '{}' is not an integer", self.source, self.rows[row][col]).into())
    }
}

/// `MutectStats.readFromFile`: the value of the `callable` statistic, if present.
pub fn read_callable_sites(path: &Path) -> Res<Option<f64>> {
    let t = Table::read(path)?;
    // TableReader only looks the columns up when a record is read
    if t.rows.is_empty() { return Ok(None); }
    let (s, v) = (t.col("statistic")?, t.col("value")?);
    for r in 0..t.rows.len() {
        if t.rows[r][s] == "callable" {
            return Ok(Some(t.double(r, v)?));
        }
    }
    Ok(None)
}

/// `ContaminationRecord.readFromFile(file).get(0)`: (sample, contamination)
pub fn read_contamination(path: &Path) -> Res<(String, f64)> {
    let t = Table::read(path)?;
    let (s, c) = (t.col("sample")?, t.col("contamination")?);
    t.col("error")?;
    if t.rows.is_empty() {
        return Err(format!("{}: contamination table has no records", path.display()).into());
    }
    Ok((t.rows[0][s].clone(), t.double(0, c)?))
}

/// One segment of a `--tumor-segmentation` table.
#[derive(Clone, Debug)]
pub struct MafSegment {
    pub contig: String,
    pub start: i64,
    pub end: i64,
    pub minor_allele_fraction: f64,
}

/// `MinorAlleleFractionRecord.readFromFile`: (sample, segments)
pub fn read_segments(path: &Path) -> Res<(String, Vec<MafSegment>)> {
    let t = Table::read(path)?;
    let (c, s, e, m) = (t.col("contig")?, t.col("start")?, t.col("end")?, t.col("minor_allele_fraction")?);
    let sample = t.metadata.get("SAMPLE").cloned().ok_or_else(|| format!("{}: no SAMPLE metadata", path.display()))?;
    let mut v = Vec::new();
    for r in 0..t.rows.len() {
        v.push(MafSegment { contig: t.rows[r][c].clone(), start: t.int(r, s)?, end: t.int(r, e)?, minor_allele_fraction: t.double(r, m)? });
    }
    Ok((sample, v))
}

#[cfg(test)]
mod stats_tests {
    /// GATK reads a stats file without records as "no callable statistic", whatever its header says.
    #[test]
    fn stats_without_records_has_no_callable_count() {
        let p = std::env::temp_dir().join(format!("m2rs_stats_{}.stats", std::process::id()));
        std::fs::write(&p, "garbage\n").unwrap();
        assert_eq!(super::read_callable_sites(&p).unwrap(), None);
        std::fs::write(&p, "foo\tbar\n1\t2\n").unwrap();
        assert!(super::read_callable_sites(&p).is_err());
        std::fs::write(&p, "statistic\tvalue\ncallable\t12.0\n").unwrap();
        assert_eq!(super::read_callable_sites(&p).unwrap(), Some(12.0));
        std::fs::remove_file(&p).ok();
    }
}
