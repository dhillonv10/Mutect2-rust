//! The files GATK writes next to the arrays: callset.json, vidmap.json, vcfheader.vcf.

use crate::json::{self, Json};
use crate::tiledb::Res;
use std::path::{Path, PathBuf};

#[derive(Debug, Clone)]
pub struct Contig {
    pub name: String,
    pub length: i64,
    pub offset: i64,
}

#[derive(Debug, Clone, Default)]
pub struct Field {
    pub name: String,
    pub types: Vec<String>,
    pub classes: Vec<String>,
    pub lengths: Vec<String>,
    pub delimiters: Vec<String>,
    pub combine: Option<String>,
    pub disable_remap_missing_with_non_ref: bool,
}

impl Field {
    pub fn is_info(&self) -> bool {
        self.classes.iter().any(|c| c == "INFO")
    }
    pub fn is_format(&self) -> bool {
        self.classes.iter().any(|c| c == "FORMAT")
    }
}

pub struct Workspace {
    pub path: PathBuf,
    /// sample name by row index
    pub samples: Vec<String>,
    pub contigs: Vec<Contig>,
    pub fields: Vec<Field>,
    /// the lines of vcfheader.vcf (no trailing newline)
    pub header: Vec<String>,
    /// array directory names in the order GATK reads them
    pub arrays: Vec<String>,
}

/// Strips `gendb://` (and `gendb.` + scheme) from a GATK variant argument.
pub fn workspace_path(arg: &str) -> Option<PathBuf> {
    arg.strip_prefix("gendb://").map(PathBuf::from)
}

fn read(p: &Path) -> Res<String> {
    std::fs::read_to_string(p).map_err(|e| format!("{}: {e}", p.display()))
}

pub fn parse_callsets(text: &str) -> Res<Vec<String>> {
    let j = json::parse(text)?;
    let mut rows: Vec<(i64, String)> = Vec::new();
    for c in j.get("callsets").map(Json::arr).unwrap_or(&[]) {
        let name = c.get("sample_name").and_then(Json::str).ok_or("callset without sample_name")?;
        let row = c.get("row_idx").and_then(Json::i64).ok_or("callset without row_idx")?;
        rows.push((row, name.to_string()));
    }
    rows.sort();
    for (i, (r, _)) in rows.iter().enumerate() {
        if *r != i as i64 {
            return Err(format!("callset row indexes are not 0..{}", rows.len()));
        }
    }
    Ok(rows.into_iter().map(|x| x.1).collect())
}

pub fn parse_vidmap(text: &str) -> Res<(Vec<Field>, Vec<Contig>)> {
    let j = json::parse(text)?;
    let strs = |v: Option<&Json>| -> Vec<String> { v.map(Json::arr).unwrap_or(&[]).iter().filter_map(|x| x.str().map(str::to_string)).collect() };
    let mut fields = Vec::new();
    for f in j.get("fields").map(Json::arr).unwrap_or(&[]) {
        let lengths = f
            .get("length")
            .map(Json::arr)
            .unwrap_or(&[])
            .iter()
            .map(|l| {
                l.get("variable_length_descriptor")
                    .and_then(Json::str)
                    .or_else(|| l.get("fixed_length").and_then(Json::str))
                    .unwrap_or("var")
                    .to_string()
            })
            .collect();
        fields.push(Field {
            name: f.get("name").and_then(Json::str).ok_or("vidmap field without a name")?.to_string(),
            types: strs(f.get("type")),
            classes: strs(f.get("vcf_field_class")),
            lengths,
            delimiters: strs(f.get("vcf_delimiter")),
            combine: f.get("VCF_field_combine_operation").and_then(Json::str).map(str::to_string),
            disable_remap_missing_with_non_ref: f.get("disable_remap_missing_with_non_ref").and_then(Json::bool).unwrap_or(false),
        });
    }
    let mut contigs = Vec::new();
    for c in j.get("contigs").map(Json::arr).unwrap_or(&[]) {
        contigs.push(Contig {
            name: c.get("name").and_then(Json::str).ok_or("vidmap contig without a name")?.to_string(),
            length: c.get("length").and_then(Json::i64).ok_or("vidmap contig without a length")?,
            offset: c.get("tiledb_column_offset").and_then(Json::i64).ok_or("vidmap contig without tiledb_column_offset")?,
        });
    }
    Ok((fields, contigs))
}

impl Workspace {
    pub fn open(path: &Path) -> Res<Workspace> {
        if !path.join("__tiledb_workspace.tdb").exists() {
            return Err(format!("{}: not a GenomicsDB workspace (no __tiledb_workspace.tdb)", path.display()));
        }
        let samples = parse_callsets(&read(&path.join("callset.json"))?).map_err(|e| format!("{}/callset.json: {e}", path.display()))?;
        let (fields, contigs) = parse_vidmap(&read(&path.join("vidmap.json"))?).map_err(|e| format!("{}/vidmap.json: {e}", path.display()))?;
        let header = read(&path.join("vcfheader.vcf"))?.lines().map(str::to_string).collect();
        let mut arrays: Vec<String> = Vec::new();
        for e in std::fs::read_dir(path).map_err(|e| format!("{}: {e}", path.display()))? {
            let e = e.map_err(|e| e.to_string())?;
            if e.path().join("__array_schema.tdb").exists() {
                arrays.push(e.file_name().to_string_lossy().into_owned());
            }
        }
        // org.genomicsdb.reader.ChrArrayFolderComparator: contig name (as a string), then interval start
        let key = |s: &str| -> (String, i64) {
            let v: Vec<&str> = s.split('$').collect();
            if v.len() == 3 {
                (v[0].to_string(), v[1].parse().unwrap_or(0))
            } else {
                (String::new(), v[0].parse().unwrap_or(0))
            }
        };
        arrays.sort_by(|a, b| {
            let (ka, kb) = (key(a), key(b));
            ka.0.encode_utf16().cmp(kb.0.encode_utf16()).then(ka.1.cmp(&kb.1))
        });
        if arrays.is_empty() {
            return Err(format!("{}: There is no genome data stored in the database", path.display()));
        }
        Ok(Workspace { path: path.to_path_buf(), samples, contigs, fields, header, arrays })
    }

    /// (contig index, 0-based position) of a TileDB column
    pub fn locate(&self, column: i64) -> Option<(usize, i64)> {
        self.contigs.iter().enumerate().find(|(_, c)| column >= c.offset && column < c.offset + c.length).map(|(i, c)| (i, column - c.offset))
    }
}
