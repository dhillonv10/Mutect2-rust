//! `SimpleKeyXsvFuncotationFactory` (a table keyed by gene name or transcript id) and
//! `LocatableXsvFuncotationFactory` with `XsvLocatableTableCodec` (a table with contig / start / end columns).

use crate::funcotation::{Funcotation, GencodeFuncotation, TableFuncotation};
use crate::gencode::tx_id_without_version;
use crate::props::Properties;
use crate::variant::Var;
use crate::{FErr, FRes};
use std::collections::HashMap;
use std::path::Path;

fn user(m: String) -> FErr {
    FErr::Fatal(format!("A USER ERROR has occurred: {m}"))
}

fn read_lines(path: &Path) -> FRes<Vec<String>> {
    let bytes = std::fs::read(path).map_err(|e| FErr::Fatal(format!("{}: {e}", path.display())))?;
    let text = String::from_utf8_lossy(&bytes);
    Ok(text.lines().map(|l| l.to_string()).collect())
}

/// `Utils.split(str, delimiter)`: every token, empty ones included.
fn split_all(s: &str, delimiter: &str) -> Vec<String> {
    if s.is_empty() {
        vec![String::new()]
    } else if delimiter.is_empty() {
        s.chars().map(|c| c.to_string()).collect()
    } else {
        s.split(delimiter).map(|t| t.to_string()).collect()
    }
}

/// `String.split(regex)` for a delimiter without regular-expression syntax: trailing empty tokens are dropped.
fn split_java(s: &str, delimiter: &str) -> Vec<String> {
    let mut v: Vec<String> = s.split(delimiter).map(|t| t.to_string()).collect();
    while v.len() > 1 && v.last().is_some_and(|t| t.is_empty()) {
        v.pop();
    }
    if v.len() == 1 && v[0].is_empty() && !s.is_empty() {
        v.clear();
    }
    v
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum KeyType {
    GeneName,
    TranscriptId,
}

pub struct SimpleXsv {
    pub name: String,
    pub version: String,
    key_type: KeyType,
    columns: Vec<String>,
    empty: Vec<String>,
    map: HashMap<String, Vec<String>>,
    pub overrides: Vec<(String, String)>,
}

impl SimpleXsv {
    pub fn new(name: &str, path: &Path, version: &str, delimiter: &str, key_column: usize, key_type: KeyType, permissive: bool) -> FRes<SimpleXsv> {
        let lines = read_lines(path)?;
        let mut it = lines.iter();
        let header = it.next().ok_or_else(|| FErr::Fatal("java.util.NoSuchElementException".to_string()))?;
        let mut columns: Vec<String> = split_all(header, delimiter).iter().map(|n| format!("{name}_{}", n.trim().replace(' ', "_"))).collect();
        if columns.len() < 2 {
            return Err(user(format!("Data Source is badly formatted ({}) - contains too few columns ({})!  Is the delimiter specified incorrectly?", m2_tools::tribble_index::java_file_uri(path), columns.len())));
        }
        if key_column >= columns.len() {
            return Err(FErr::Fatal(format!("java.lang.IndexOutOfBoundsException: Index {key_column} out of bounds for length {}", columns.len())));
        }
        columns.remove(key_column);
        let mut map = HashMap::new();
        let mut empty_line = false;
        let mut row_num = 2;
        for raw in it {
            if raw.is_empty() && !empty_line {
                empty_line = true;
                continue;
            }
            if empty_line {
                return Err(user(format!("File contains an empty line ({row_num}).  All lines must have data.")));
            }
            let mut row = split_all(raw, delimiter);
            if key_column >= row.len() {
                return Err(FErr::Fatal(format!("java.lang.IndexOutOfBoundsException: Index {key_column} out of bounds for length {}", row.len())));
            }
            let mut key = row.remove(key_column);
            if key_type == KeyType::TranscriptId {
                key = tx_id_without_version(&key).to_string();
            }
            if row.len() != columns.len() {
                if !permissive {
                    return Err(user(format!(
                        "Data Source is badly formatted ({}) - row {row_num} does not contain the same number of columns as header ({} != {})!",
                        m2_tools::tribble_index::java_file_uri(path),
                        row.len(),
                        columns.len()
                    )));
                } else if row.len() > columns.len() {
                    row.pop();
                } else {
                    row.resize(columns.len(), String::new());
                }
            }
            map.insert(key, row);
            row_num += 1;
        }
        let empty = vec![String::new(); columns.len()];
        Ok(SimpleXsv { name: name.to_string(), version: version.to_string(), key_type, columns, empty, map, overrides: Vec::new() })
    }

    pub fn supported_fields(&self) -> Vec<String> {
        self.columns.clone()
    }

    pub fn create_funcotations(&self, v: &Var, gencode: &[&GencodeFuncotation]) -> FRes<Vec<Funcotation>> {
        let mut out = Vec::new();
        for g in gencode {
            let key = match self.key_type {
                KeyType::GeneName => g.hugo_symbol.clone(),
                KeyType::TranscriptId => g.annotation_transcript.as_deref().map(|t| tx_id_without_version(t).to_string()),
            };
            let values = key.and_then(|k| self.map.get(&k));
            // a row of a permissive table can still be too long or too short
            let values = values.unwrap_or(&self.empty);
            for alt in &v.alts {
                out.push(Funcotation::Table(TableFuncotation::create(&self.columns, values, alt, &self.name)?));
            }
        }
        if out.is_empty() {
            for alt in &v.alts {
                out.push(Funcotation::Table(TableFuncotation::create(&self.columns, &self.empty, alt, &self.name)?));
            }
            return Ok(out);
        }
        for f in &mut out {
            f.set_overrides(&self.overrides)?;
        }
        Ok(out)
    }
}

pub struct LocatableXsv {
    pub name: String,
    pub version: String,
    pub is_b37: bool,
    fields: Vec<String>,
    empty: Vec<String>,
    /// per contig, in file order: (start, end, values without the location columns)
    rows: HashMap<String, Vec<(i64, i64, Vec<String>)>>,
    pub overrides: Vec<(String, String)>,
}

impl LocatableXsv {
    pub fn new(props: &Properties, data: &Path, version: &str, is_b37: bool) -> FRes<LocatableXsv> {
        let trim = |k: &str| props.get(k).unwrap_or("").trim().to_string();
        let (contig_col, start_col, end_col, name) = (trim("contig_column"), trim("start_column"), trim("end_column"), trim("name"));
        let mut delimiter = props.get("xsv_delimiter").unwrap_or("").to_string();
        if delimiter == "\\t" {
            delimiter = "\t".to_string();
        }
        if delimiter.is_empty() || delimiter.chars().any(|c| "\\[](){}.*+?^$|".contains(c)) {
            return Err(FErr::Fatal(format!("locatable XSV data source {name}: the delimiter '{delimiter}' is a regular expression, which is not ported")));
        }
        let lines = read_lines(data)?;
        let preamble = if lines.first().is_some_and(|l| l.starts_with("@HD\tVN:")) { "@" } else { "#" };
        let prefix = if name.is_empty() { String::new() } else { format!("{name}_") };
        let mut it = lines.iter();
        let mut header: Option<Vec<String>> = None;
        for line in it.by_ref() {
            if !line.starts_with(preamble) {
                header = Some(split_java(line, &delimiter).iter().map(|x| format!("{prefix}{x}")).collect());
                break;
            }
        }
        let header = header.ok_or_else(|| user("Bad input: Given file is malformed - does not contain a header!".to_string()))?;
        let final_column = |raw: &str| -> FRes<String> {
            if !raw.is_empty() && raw.chars().all(|c| c.is_ascii_digit()) {
                let i: usize = raw.parse().map_err(|_| FErr::Fatal(format!("java.lang.NumberFormatException: {raw}")))?;
                header.get(i).cloned().ok_or_else(|| FErr::Fatal(format!("java.lang.IndexOutOfBoundsException: Index {i} out of bounds for length {}", header.len())))
            } else {
                let found = raw.split(',').filter(|c| !c.is_empty()).find(|c| header.iter().any(|h| h.strip_prefix(prefix.as_str()).unwrap_or(h) == *c));
                match found {
                    Some(c) => Ok(format!("{prefix}{c}")),
                    None => Err(user(format!("Bad input: Input did not contain any headers from the list: {raw}"))),
                }
            }
        };
        let (fc, fs, fe) = (final_column(&contig_col)?, final_column(&start_col)?, final_column(&end_col)?);
        if fc == fs || fc == fe {
            return Err(user(format!("Bad input: Contig column: {fc} is the same as start or end column.  Start: {fs}  End: {fe}")));
        }
        let index = |c: &str| header.iter().rposition(|h| h == c);
        let (Some(ci), Some(si), Some(ei)) = (index(&fc), index(&fs), index(&fe)) else {
            return Err(user("Bad input: Error in input file: cannot find the locatable column(s), though these were specified in the parsing configuration.".to_string()));
        };
        let keep: Vec<usize> = (0..header.len()).filter(|i| header[*i] != fc && header[*i] != fs && header[*i] != fe).collect();
        let fields: Vec<String> = keep.iter().map(|&i| header[i].clone()).collect();
        let mut rows: HashMap<String, Vec<(i64, i64, Vec<String>)>> = HashMap::new();
        let mut first = true;
        for line in it {
            if line.starts_with(preamble) {
                continue;
            }
            let mut split = split_java(line, &delimiter);
            if split.is_empty() {
                return Err(user("Bad input: XSV file has a line with no delimiter".to_string()));
            }
            if split.len() != header.len() {
                split.resize(header.len(), String::new());
            } else if first && split == header {
                continue;
            }
            first = false;
            let num = |s: &str| s.parse::<i64>().map_err(|_| FErr::Fatal(format!("java.lang.NumberFormatException: For input string: \"{s}\"")));
            let (start, end) = (num(&split[si])?, num(&split[ei])?);
            rows.entry(split[ci].clone()).or_default().push((start, end, keep.iter().map(|&i| split[i].clone()).collect()));
        }
        let empty = vec![String::new(); fields.len()];
        Ok(LocatableXsv { name, version: version.to_string(), is_b37, fields, empty, rows, overrides: Vec::new() })
    }

    pub fn supported_fields(&self) -> Vec<String> {
        self.fields.clone()
    }

    pub fn create_funcotations(&self, v: &Var) -> FRes<Vec<Funcotation>> {
        let contig = if self.is_b37 { crate::datasources::hg19_to_b37(&v.contig) } else { v.contig.clone() };
        let hit = self.rows.get(&contig).and_then(|rows| rows.iter().find(|r| r.0 <= v.end && v.start <= r.1));
        let mut out = Vec::new();
        match hit {
            Some((_, _, values)) => {
                for alt in &v.alts {
                    let mut f = Funcotation::Table(TableFuncotation::create(&self.fields, values, alt, &self.name)?);
                    f.set_overrides(&self.overrides)?;
                    out.push(f);
                }
            }
            None => {
                for alt in &v.alts {
                    out.push(Funcotation::Table(TableFuncotation::create(&self.fields, &self.empty, alt, &self.name)?));
                }
            }
        }
        Ok(out)
    }
}

/// A Tribble index for the table of a locatable XSV config file, written next to the table as `<table>.idx`.
/// GATK needs it to read the data source; this port does not. (GATK 4.6.1.0's own `IndexFeatureFile` fails on a
/// config file: it reads the config as if it were the table.)
pub fn write_locatable_index(config: &Path) -> FRes<std::path::PathBuf> {
    use m2_tools::tribble_index::{index_bytes, java_file_uri, Feature, IndexKind};
    let props = Properties::load(config)?;
    let src = props.get("src_file").ok_or_else(|| user(format!("{}: no src_file", config.display())))?;
    let data_path = config.parent().unwrap_or(Path::new(".")).join(src);
    let table = LocatableXsv::new(&props, &data_path, props.get("version").unwrap_or(""), false)?;
    let _ = table;
    let trim = |k: &str| props.get(k).unwrap_or("").trim().to_string();
    let col = |k: &str| trim(k).parse::<usize>().map_err(|_| user(format!("{}: {k} must be a column index", config.display())));
    let (ci, si, ei) = (col("contig_column")?, col("start_column")?, col("end_column")?);
    let mut delimiter = props.get("xsv_delimiter").unwrap_or("").to_string();
    if delimiter == "\\t" {
        delimiter = "\t".to_string();
    }
    let data = std::fs::read(&data_path)?;
    let text = String::from_utf8_lossy(&data);
    let mut owned: Vec<(String, i32, i32, i64)> = Vec::new();
    let mut pos = 0usize;
    let mut seen_header = false;
    for line in text.split_inclusive('\n') {
        let at = pos;
        pos += line.len();
        let l = line.trim_end_matches(['\n', '\r']);
        if l.is_empty() || l.starts_with('#') || l.starts_with('@') {
            continue;
        }
        if !seen_header {
            seen_header = true;
            continue;
        }
        let f = split_java(l, &delimiter);
        let get = |i: usize| f.get(i).map(|s| s.as_str()).unwrap_or("");
        let (Ok(s), Ok(e)) = (get(si).parse::<i32>(), get(ei).parse::<i32>()) else { return Err(user(format!("{}: bad start or end in: {l}", data_path.display()))) };
        owned.push((get(ci).to_string(), s, e, at as i64));
    }
    let features: Vec<Feature> = owned.iter().map(|f| Feature { contig: &f.0, start: f.1, end: f.2, file_position: f.3 }).collect();
    let ts = std::fs::metadata(&data_path).ok().and_then(|m| m.modified().ok()).and_then(|t| t.duration_since(std::time::UNIX_EPOCH).ok()).map_or(-1, |d| d.as_millis() as i64);
    let bytes = index_bytes(IndexKind::Dynamic, &features, data.len() as i64, &[], &java_file_uri(&data_path), data.len() as i64, ts);
    let out = std::path::PathBuf::from(format!("{}.idx", data_path.display()));
    std::fs::write(&out, bytes)?;
    Ok(out)
}
