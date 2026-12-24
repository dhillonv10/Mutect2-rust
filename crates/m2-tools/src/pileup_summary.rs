//! GATK `PileupSummary` and its table format (`#<METADATA>SAMPLE=...`, six columns).

use crate::Res;
use m2_filter::jmath::double_to_string;
use m2_filter::tables::Table;
use std::path::Path;

pub const COLUMNS: [&str; 6] = ["contig", "position", "ref_count", "alt_count", "other_alt_count", "allele_frequency"];
/// `TableUtils.SAMPLE_METADATA_TAG`
pub const SAMPLE_METADATA_TAG: &str = "SAMPLE";

#[derive(Clone, Debug, PartialEq)]
pub struct PileupSummary {
    pub contig: String,
    pub position: i32,
    pub ref_count: i32,
    pub alt_count: i32,
    pub other_alts_count: i32,
    pub total_count: i32,
    pub allele_frequency: f64,
}

impl PileupSummary {
    pub fn new(contig: &str, position: i32, ref_count: i32, alt_count: i32, other_alts_count: i32, allele_frequency: f64) -> Self {
        PileupSummary { contig: contig.to_string(), position, ref_count, alt_count, other_alts_count, total_count: ref_count.wrapping_add(alt_count).wrapping_add(other_alts_count), allele_frequency }
    }
    /// `getRefFrequency()`
    pub fn ref_frequency(&self) -> f64 {
        1.0 - self.allele_frequency
    }
    /// `getAltFraction()`
    pub fn alt_fraction(&self) -> f64 {
        if self.total_count == 0 { 0.0 } else { self.alt_count as f64 / self.total_count as f64 }
    }
    /// one data line (without the newline)
    pub fn to_line(&self) -> String {
        format!("{}\t{}\t{}\t{}\t{}\t{}", self.contig, self.position, self.ref_count, self.alt_count, self.other_alts_count, double_to_string(self.allele_frequency))
    }
}

fn err(e: impl std::fmt::Display) -> Box<dyn std::error::Error + Send + Sync> {
    e.to_string().into()
}

/// `PileupSummary.readFromFile`: (sample, records)
pub fn read_from_file(path: &Path) -> Res<(Option<String>, Vec<PileupSummary>)> {
    let t = Table::read(path).map_err(err)?;
    let c: Vec<usize> = COLUMNS.iter().map(|n| t.col(n)).collect::<Result<_, _>>().map_err(err)?;
    let mut out = Vec::with_capacity(t.rows.len());
    for r in 0..t.rows.len() {
        let int = |i: usize| -> Res<i32> { t.rows[r][c[i]].parse::<i32>().map_err(|_| err(format!("{}: '{}' is not an integer", t.source, t.rows[r][c[i]]))) };
        out.push(PileupSummary::new(&t.rows[r][c[0]], int(1)?, int(2)?, int(3)?, int(4)?, t.double(r, c[5]).map_err(err)?));
    }
    Ok((t.metadata.get(SAMPLE_METADATA_TAG).cloned(), out))
}

/// Text of a pileup summary table.
pub fn table_text(sample: &str, records: &[PileupSummary]) -> String {
    let mut s = format!("#<METADATA>{SAMPLE_METADATA_TAG}={sample}\n{}\n", COLUMNS.join("\t"));
    for r in records {
        s.push_str(&r.to_line());
        s.push('\n');
    }
    s
}

/// `GatherPileupSummaries`: `PileupSummary.writeToFile(inputFiles, output)` after sorting the inputs by the
/// position of their first record in the sequence dictionary (`--sequence-dictionary`); inputs without records
/// are dropped.
pub fn gather_pileup_summaries(inputs: &[std::path::PathBuf], contigs_in_order: &[String], output: &Path) -> Res<()> {
    let mut tables = Vec::new();
    for p in inputs {
        let (sample, recs) = read_from_file(p)?;
        tables.push((sample.unwrap_or_else(|| "null".to_string()), recs));
    }
    // nonEmptyFiles ... sorted by the first record (stable)
    let mut non_empty: Vec<&(String, Vec<PileupSummary>)> = tables.iter().filter(|t| !t.1.is_empty()).collect();
    // List.indexOf: -1 for a contig that is not in the dictionary
    let idx = |c: &str| contigs_in_order.iter().position(|x| x == c).map(|i| i as i64).unwrap_or(-1);
    non_empty.sort_by(|a, b| (idx(&a.1[0].contig), a.1[0].position).cmp(&(idx(&b.1[0].contig), b.1[0].position)));
    let mut text = String::new();
    let mut sample: Option<&str> = None;
    for (s, recs) in non_empty {
        match sample {
            None => {
                sample = Some(s);
                text.push_str(&format!("#<METADATA>{SAMPLE_METADATA_TAG}={s}\n{}\n", COLUMNS.join("\t")));
            }
            Some(first) if first != s => {
                return Err(format!("Combining PileupSummaryTables from different samples is not supported. Got samples {first} and {s}").into());
            }
            _ => {}
        }
        for r in recs {
            text.push_str(&r.to_line());
            text.push('\n');
        }
    }
    if sample.is_none() {
        // TableWriter.close() writes the header even when nothing else was written
        text.push_str(&COLUMNS.join("\t"));
        text.push('\n');
    }
    std::fs::write(output, text).map_err(|e| err(format!("{}: {e}", output.display())))
}
