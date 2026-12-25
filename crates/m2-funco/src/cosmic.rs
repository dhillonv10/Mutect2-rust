//! `CosmicFuncotationFactory`: the protein changes of the COSMIC records of a gene that overlap the variant or
//! the protein positions of its protein change, with their counts. The records are in an SQLite database.

use crate::funcotation::{Funcotation, GencodeFuncotation, TableFuncotation};
use crate::sqlite::{Db, Table};
use crate::variant::Var;
use crate::{FErr, FRes};
use std::collections::HashMap;
use std::path::Path;
use std::rc::Rc;

/// (`Mutation genome position`, `Mutation AA`) of a record
type Row = (Option<String>, Option<String>);

pub struct CosmicFactory {
    pub name: String,
    pub version: String,
    db: Db,
    table: Option<Table>,
    /// columns of gene name, genome position and protein change
    cols: Option<(usize, usize, usize)>,
    genes: HashMap<String, Rc<Vec<Row>>>,
    pub overrides: Vec<(String, String)>,
}

fn digits(s: &str) -> usize {
    s.bytes().take_while(|b| b.is_ascii_digit()).count()
}

/// `Integer.valueOf` of a run of digits
fn int(s: &str) -> Option<i64> {
    s.parse::<i32>().ok().map(|v| v as i64)
}

/// `GENOME_POSITION_REGEX` `(\d+):(\d+)-(\d+)` and the interval made of its groups, with `chr` before the contig.
/// A position beyond the range of an `int` is an uncaught `NumberFormatException` in GATK.
fn genome_position(raw: &str) -> FRes<Option<(String, i64, i64)>> {
    let a = digits(raw);
    let Some(rest) = raw[a..].strip_prefix(':') else { return Ok(None) };
    let b = digits(rest);
    let Some(rest2) = rest[b..].strip_prefix('-') else { return Ok(None) };
    let c = digits(rest2);
    if a == 0 || b == 0 || c == 0 || c != rest2.len() {
        return Ok(None);
    }
    let number = |s: &str| int(s).ok_or_else(|| FErr::Fatal(format!("java.lang.NumberFormatException: For input string: \"{s}\"")));
    let (s, e) = (number(&rest[..b])?, number(rest2)?);
    if s > 0 && e >= s {
        return Ok(Some((format!("chr{}", &raw[..a]), s, e)));
    }
    eprintln!("WARN  CosmicFuncotationFactory - Warning - unable to parse genome position string due to invalid position information.  Ignoring potential COSMIC match with genome position: {raw}");
    Ok(None)
}

/// `PROTEIN_POSITION_REGEX` `[pP]\.\(?[A-Z](\d+)\)?[A-Z]?_?(?:[A-Z]?(\d+)?.*)?`, matched against the whole
/// string: every quantifier is greedy and the first greedy attempt matches whenever any attempt does.
pub fn protein_position(s: &str) -> Option<(i64, i64)> {
    let b = s.as_bytes();
    if b.len() < 2 || !(b[0] == b'p' || b[0] == b'P') || b[1] != b'.' {
        return None;
    }
    // `.` does not match a line terminator
    if s.chars().any(|c| matches!(c, '\n' | '\r' | '\u{85}' | '\u{2028}' | '\u{2029}')) {
        return None;
    }
    let mut at = 2;
    if b.get(at) == Some(&b'(') {
        at += 1;
    }
    if !b.get(at).is_some_and(|c| c.is_ascii_uppercase()) {
        return None;
    }
    at += 1;
    let n1 = digits(&s[at..]);
    if n1 == 0 {
        return None;
    }
    let g1 = &s[at..at + n1];
    at += n1;
    if b.get(at) == Some(&b')') {
        at += 1;
    }
    if b.get(at).is_some_and(|c| c.is_ascii_uppercase()) {
        at += 1;
    }
    if b.get(at) == Some(&b'_') {
        at += 1;
    }
    if b.get(at).is_some_and(|c| c.is_ascii_uppercase()) {
        at += 1;
    }
    let n2 = digits(&s[at..]);
    let g2 = if n2 > 0 { &s[at..at + n2] } else { g1 };
    match (int(g1), int(g2)) {
        (Some(a), Some(e)) if a > 0 && e >= a => Some((a, e)),
        _ => {
            eprintln!("WARN  CosmicFuncotationFactory - Warning - unable to parse protein string due to invalid position information.  Ignoring potential COSMIC match with protein sequence: {s}");
            None
        }
    }
}

impl CosmicFactory {
    pub fn new(path: &Path, version: &str) -> FRes<CosmicFactory> {
        let mut db = Db::open(path)?;
        let table = db.table("Cosmic")?;
        let cols = table.as_ref().and_then(|t| {
            let col = |n: &str| t.columns.iter().position(|c| c.eq_ignore_ascii_case(n));
            Some((col("Gene name")?, col("Mutation genome position")?, col("Mutation AA")?))
        });
        Ok(CosmicFactory { name: "Cosmic".to_string(), version: version.to_string(), db, table, cols, genes: HashMap::new(), overrides: Vec::new() })
    }

    pub fn supported_fields(&self) -> Vec<String> {
        vec!["Cosmic_overlapping_mutations".to_string()]
    }

    fn rows(&mut self, gene: &str) -> FRes<Rc<Vec<Row>>> {
        if let Some(r) = self.genes.get(gene) {
            return Ok(r.clone());
        }
        let failed = || FErr::Fatal(format!("org.broadinstitute.hellbender.exceptions.GATKException: Unable to query the database for geneName: {gene}"));
        let (Some(table), Some((g, pos, aa))) = (&self.table, self.cols) else { return Err(failed()) };
        if gene.contains('"') {
            return Err(failed());
        }
        let rows: Vec<Row> = self.db.select_eq(table, g, gene)?.into_iter().map(|r| (r[pos].string(), r[aa].string())).collect();
        let rows = Rc::new(rows);
        self.genes.insert(gene.to_string(), rows.clone());
        Ok(rows)
    }

    pub fn create_funcotations(&mut self, v: &Var, gencode: &[&GencodeFuncotation]) -> FRes<Vec<Funcotation>> {
        let mut counts: Vec<(String, u32)> = Vec::new();
        for g in gencode {
            let gene = g.hugo_symbol.clone().unwrap_or_else(|| "null".to_string());
            let protein = g.protein_change.as_deref().and_then(protein_position);
            for (raw_position, aa) in self.rows(&gene)?.iter() {
                let Some(raw) = raw_position else {
                    return Err(FErr::Fatal("java.lang.NullPointerException: Cannot invoke \"java.lang.CharSequence.length()\" because \"this.text\" is null".to_string()));
                };
                let aa = aa.clone().unwrap_or_default();
                let mut hit = genome_position(raw)?.is_some_and(|(c, s, e)| c == v.contig && v.start <= e && s <= v.end);
                if !hit {
                    let cosmic_protein = protein_position(&aa);
                    hit = matches!((protein, cosmic_protein), (Some((a, b)), Some((c, d))) if a <= d && c <= b);
                }
                if hit && !aa.is_empty() {
                    match counts.iter_mut().find(|(k, _)| *k == aa) {
                        Some(e) => e.1 += 1,
                        None => counts.push((aa, 1)),
                    }
                }
            }
        }
        let fields = self.supported_fields();
        let value = vec![counts.iter().map(|(k, n)| format!("{k}({n})")).collect::<Vec<_>>().join("|")];
        let mut out = Vec::new();
        for alt in &v.alts {
            let mut f = Funcotation::Table(TableFuncotation::create(&fields, &value, alt, &self.name)?);
            f.set_overrides(&self.overrides)?;
            out.push(f);
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn positions() {
        assert_eq!(protein_position("p.E545K"), Some((545, 545)));
        assert_eq!(protein_position("p.E545_K547del"), Some((545, 547)));
        assert_eq!(protein_position("p.(E545)K"), Some((545, 545)));
        assert_eq!(protein_position("p.V600fs*12"), Some((600, 600)));
        assert_eq!(protein_position("p.?"), None);
        assert_eq!(protein_position("p.545_546insK"), None);
        assert_eq!(protein_position("p.E547_K545del"), None);
        assert_eq!(genome_position("3:178936091-178936091").unwrap(), Some(("chr3".to_string(), 178936091, 178936091)));
        assert_eq!(genome_position("X:1-2").unwrap(), None);
        assert_eq!(genome_position("3:10-2").unwrap(), None);
        assert_eq!(genome_position("").unwrap(), None);
        assert!(genome_position("3:99999999999-5").is_err());
    }
}
