//! Writing a workspace the way GATK's `GenomicsDBImport` (GenomicsDB 1.5.4) does: the vid mapping and callset
//! JSON files, the array schema, and one fragment of gzip-compressed tiles per import batch.

use crate::json::quote;
use crate::tiledb::{self, Attr, BookKeeping, Res, Schema};
use crate::workspace::{Contig, Field};
use std::io::Write;
use std::path::Path;

/// One `##INFO`, `##FORMAT` or `##FILTER` header line.
#[derive(Debug, Clone)]
pub struct HeaderField {
    /// "INFO", "FORMAT" or "FILTER"
    pub class: &'static str,
    pub id: String,
    /// the Number attribute as written ("1", "A", "R", "G", ".", ...)
    pub number: String,
    /// "Integer", "Float", "String", "Flag", "Character"
    pub typ: String,
}

const HISTOGRAM_FIELDS: [&str; 3] = ["AS_RAW_BaseQRankSum", "AS_RAW_MQRankSum", "AS_RAW_ReadPosRankSum"];
const TWO_DIM_FLOAT_FIELDS: [&str; 1] = ["AS_RAW_MQ"];
const TWO_DIM_INT_FIELDS: [&str; 3] = ["AS_SB_TABLE", "AS_QUALapprox", "AS_VarDP"];

fn header_length(f: &HeaderField) -> String {
    match f.number.as_str() {
        "." => "VAR".into(),
        "A" | "R" | "G" => f.number.clone(),
        "0" if f.typ == "Flag" => "1".into(),
        n => n.to_string(),
    }
}

/// VidMapExtensions.generateVidMapFromMergedHeader followed by GATKGenomicsDBUtils.updateImportProtobufVidMapping.
/// `lines` are the header lines in the order GATK iterates the merged header.
pub fn vid_fields(lines: &[HeaderField]) -> Res<Vec<Field>> {
    let mut fields = vec![Field { name: "ID".into(), types: vec!["char".into()], lengths: vec!["var".into()], ..Field::default() }];
    // per name: for each class (FILTER, INFO, FORMAT) the (type, length, index in `fields`) of the line seen
    let mut seen: std::collections::HashMap<String, [Option<(String, String, usize)>; 3]> = std::collections::HashMap::new();
    for l in lines {
        let class_idx = match l.class {
            "FILTER" => 0,
            "INFO" => 1,
            _ => 2,
        };
        let is_gt = l.class == "FORMAT" && l.id == "GT";
        let (typ, length) = match l.class {
            "FILTER" => ("Integer".to_string(), "1".to_string()),
            _ if is_gt => ("int".to_string(), "PP".to_string()),
            _ => (l.typ.clone(), if l.typ == "String" { "var".to_string() } else { header_length(l) }),
        };
        let slots = seen.entry(l.id.clone()).or_default();
        if slots[class_idx].is_some() {
            continue; // a second line of the same kind: only the first is considered
        }
        let mut name = l.id.clone();
        let mut merged = false;
        for other in slots.clone().iter().flatten() {
            if other.0 == typ && other.1 == length {
                fields[other.2].classes.push(l.class.to_string());
                slots[class_idx] = Some((typ.clone(), length.clone(), other.2));
                merged = true;
            } else {
                name = format!("{}_{}", l.id, l.class);
            }
            break;
        }
        if merged {
            continue;
        }
        slots[class_idx] = Some((typ.clone(), length.clone(), fields.len()));
        if name != l.id {
            return Err(format!("the header has {} lines of different type or number for {}: not supported by this port's GenomicsDBImport", l.class, l.id));
        }
        let mut f = Field { name: name.clone(), classes: vec![l.class.to_string()], ..Field::default() };
        if l.class == "INFO" && (HISTOGRAM_FIELDS.contains(&name.as_str()) || TWO_DIM_FLOAT_FIELDS.contains(&name.as_str())) {
            return Err(format!("the allele-specific annotation {name} (HaplotypeCaller GVCFs) is not supported by this port's GenomicsDBImport"));
        } else if l.class == "INFO" && TWO_DIM_INT_FIELDS.contains(&name.as_str()) {
            f.lengths = vec!["R".into(), "var".into()];
            f.delimiters = vec!["|".into(), ",".into()];
            f.combine = Some("element_wise_sum".into());
            f.types = vec!["int".into()];
        } else {
            f.types = vec![typ];
            f.lengths = vec![length];
        }
        fields.push(f);
    }
    // GATKGenomicsDBUtils.updateImportProtobufVidMapping
    for (name, op) in [("RAW_MQandDP", "element_wise_sum"), ("MQ_DP", "sum"), ("QUALapprox", "sum"), ("VarDP", "sum"), ("RAW_GT_COUNT", "element_wise_sum"), ("TREE_SCORE", "sum"), ("HAPCOMP", "element_wise_sum"), ("HAPDOM", "element_wise_sum"), ("ASSEMBLED_HAPS", "sum"), ("FILTERED_HAPS", "sum")] {
        if let Some(f) = fields.iter_mut().find(|f| f.name == name) {
            f.combine = Some(op.into());
        }
    }
    if let Some(f) = fields.iter_mut().find(|f| f.name == "AS_SB_TABLE") {
        f.disable_remap_missing_with_non_ref = true;
    }
    Ok(fields)
}

/// vidmap.json as protobuf's JsonFormat prints it.
pub fn vidmap_json(fields: &[Field], contigs: &[Contig]) -> String {
    let list = |v: &[String]| format!("[{}]", v.iter().map(|s| quote(s)).collect::<Vec<_>>().join(", "));
    let mut o = String::from("{\n  \"fields\": [");
    for (i, f) in fields.iter().enumerate() {
        o.push_str(if i == 0 { "{\n" } else { ", {\n" });
        let mut parts = vec![format!("    \"name\": {}", quote(&f.name)), format!("    \"type\": {}", list(&f.types))];
        if !f.classes.is_empty() {
            parts.push(format!("    \"vcf_field_class\": {}", list(&f.classes)));
        }
        let lens: Vec<String> = f.lengths.iter().map(|l| format!("{{\n      \"variable_length_descriptor\": {}\n    }}", quote(l))).collect();
        parts.push(format!("    \"length\": [{}]", lens.join(", ")));
        if !f.delimiters.is_empty() {
            parts.push(format!("    \"vcf_delimiter\": {}", list(&f.delimiters)));
        }
        if let Some(c) = &f.combine {
            parts.push(format!("    \"VCF_field_combine_operation\": {}", quote(c)));
        }
        if f.disable_remap_missing_with_non_ref {
            parts.push("    \"disable_remap_missing_with_non_ref\": true".into());
        }
        o.push_str(&parts.join(",\n"));
        o.push_str("\n  }");
    }
    o.push_str("],\n  \"contigs\": [");
    for (i, c) in contigs.iter().enumerate() {
        o.push_str(if i == 0 { "{\n" } else { ", {\n" });
        o.push_str(&format!("    \"name\": {},\n    \"length\": \"{}\",\n    \"tiledb_column_offset\": \"{}\"\n  }}", quote(&c.name), c.length, c.offset));
    }
    o.push_str("]\n}");
    o
}

/// callset.json: the samples in row order.
pub fn callset_json(samples: &[String]) -> String {
    let mut o = String::from("{\n  \"callsets\": [");
    for (i, s) in samples.iter().enumerate() {
        o.push_str(if i == 0 { "{\n" } else { ", {\n" });
        o.push_str(&format!("    \"sample_name\": {},\n    \"row_idx\": \"{i}\",\n    \"idx_in_file\": \"0\",\n    \"stream_name\": {}\n  }}", quote(s), quote(&format!("{s}_stream"))));
    }
    o.push_str("]\n}");
    o
}

/// How one attribute of the array is filled from a VCF record.
#[derive(Debug, Clone)]
pub struct AttrSource {
    pub attr: Attr,
    /// index into the vid fields; None for END, REF, ALT, ID, QUAL, FILTER
    pub field: Option<usize>,
    /// "INFO" or "FORMAT" for field attributes
    pub class: &'static str,
}

/// The attributes of an array in schema order: END, REF, ALT, ID, QUAL, FILTER, the INFO fields, the FORMAT fields.
pub fn attributes(fields: &[Field]) -> Res<Vec<AttrSource>> {
    let fixed = |name: &str, typ: i8, n: i32| Attr { name: name.into(), typ, cell_val_num: n, compression: tiledb::COMP_GZIP, level: -1, offsets_compression: 0, offsets_level: 0 };
    let var = |name: &str, typ: i8| Attr { name: name.into(), typ, cell_val_num: tiledb::VAR_NUM, compression: tiledb::COMP_GZIP, level: -1, offsets_compression: tiledb::COMP_GZIP | tiledb::PRE_DELTA, offsets_level: -1 };
    let mut v = vec![
        AttrSource { attr: fixed("END", tiledb::TYPE_INT64, 1), field: None, class: "" },
        AttrSource { attr: var("REF", tiledb::TYPE_CHAR), field: None, class: "" },
        AttrSource { attr: var("ALT", tiledb::TYPE_CHAR), field: None, class: "" },
        AttrSource { attr: var("ID", tiledb::TYPE_CHAR), field: None, class: "" },
        AttrSource { attr: fixed("QUAL", tiledb::TYPE_FLOAT32, 1), field: None, class: "" },
        AttrSource { attr: var("FILTER", tiledb::TYPE_INT32), field: None, class: "" },
    ];
    for class in ["INFO", "FORMAT"] {
        for (i, f) in fields.iter().enumerate() {
            if !f.classes.iter().any(|c| c == class) || (class == "INFO" && f.name == "END") {
                continue;
            }
            let name = if class == "FORMAT" && f.is_info() { format!("{}_FORMAT", f.name) } else { f.name.clone() };
            let two_d = f.lengths.len() > 1;
            let typ = match f.types.first().map(String::as_str) {
                _ if two_d => tiledb::TYPE_CHAR,
                Some("Integer") | Some("int") => tiledb::TYPE_INT32,
                Some("Float") | Some("float") => tiledb::TYPE_FLOAT32,
                Some("String") | Some("Flag") | Some("Character") | Some("char") => tiledb::TYPE_CHAR,
                other => return Err(format!("field {}: unsupported type {other:?}", f.name)),
            };
            let attr = match f.lengths.first().and_then(|l| l.parse::<i32>().ok()) {
                Some(n) if !two_d && n >= 1 => fixed(&name, typ, n),
                _ => var(&name, typ),
            };
            v.push(AttrSource { attr, field: Some(i), class });
        }
    }
    Ok(v)
}

/// One cell: its coordinates and the raw value of every attribute, in schema order.
pub struct Cell {
    pub row: i64,
    pub column: i64,
    pub values: Vec<Vec<u8>>,
}

fn unique_id() -> String {
    use std::hash::{BuildHasher, Hasher};
    let mut h = std::collections::hash_map::RandomState::new().build_hasher();
    h.write_u128(std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_nanos()).unwrap_or(0));
    h.write_u32(std::process::id());
    let a = h.finish();
    let mut h2 = std::collections::hash_map::RandomState::new().build_hasher();
    h2.write_u64(a);
    let b = h2.finish();
    format!("{:08x}-{:04x}-4{:03x}-{:04x}-{:012x}", (a >> 32) as u32, (a >> 16) as u16, a as u16 & 0x0fff, ((b >> 48) as u16 & 0x3fff) | 0x8000, b & 0xffff_ffff_ffff)
}

fn create(path: &Path, bytes: &[u8]) -> Res<()> {
    std::fs::write(path, bytes).map_err(|e| format!("{}: {e}", path.display()))
}

/// Creates the workspace directory with its marker file and the three metadata files.
pub fn write_workspace_files(dir: &Path, samples: &[String], fields: &[Field], contigs: &[Contig], header_text: &str) -> Res<()> {
    std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    create(&dir.join("__tiledb_workspace.tdb"), b"")?;
    create(&dir.join("callset.json"), callset_json(samples).as_bytes())?;
    create(&dir.join("vidmap.json"), vidmap_json(fields, contigs).as_bytes())?;
    create(&dir.join("vcfheader.vcf"), header_text.as_bytes())
}

/// Creates an array directory: schema, consolidation lock and the GenomicsDB metadata (column bounds, row range).
pub fn create_array(dir: &Path, attrs: &[AttrSource], min_column: i64, max_column: i64, num_rows: usize) -> Res<Schema> {
    std::fs::create_dir_all(dir.join("genomicsdb_meta_dir")).map_err(|e| format!("{}: {e}", dir.display()))?;
    let abs = std::fs::canonicalize(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    let schema = Schema {
        version: 2,
        array_workspace: String::new(),
        array_name: abs.to_string_lossy().into_owned(),
        dense: false,
        tile_order: 0,
        cell_order: 1,
        capacity: 1000,
        attrs: attrs.iter().map(|a| a.attr.clone()).collect(),
        dims: vec!["samples".into(), "position".into()],
        domain: vec![0, i64::MAX - 1, 0, i64::MAX - 1],
        coords_type: tiledb::TYPE_INT64,
        coords_compression: tiledb::COMP_GZIP | tiledb::PRE_DELTA,
        coords_level: -1,
    };
    create(&dir.join("__array_schema.tdb"), &schema.serialize())?;
    create(&dir.join(".__consolidation_lock"), b"")?;
    create(&dir.join("genomicsdb_meta_dir").join("genomicsdb_column_bounds.json"), format!("{{\n    \"min_column\": {min_column},\n    \"max_column\": {max_column}\n}}").as_bytes())?;
    create(
        &dir.join("genomicsdb_meta_dir").join(format!("genomicsdb_meta_{}.json", unique_id())),
        format!("{{\n    \"lb_row_idx\": 0,\n    \"max_valid_row_idx_in_array\": {}\n}}", num_rows as i64 - 1).as_bytes(),
    )?;
    Ok(schema)
}

/// Writes one fragment holding `cells`, which must be sorted by (column, row).  Nothing is written for no cells.
pub fn write_fragment(array_dir: &Path, schema: &Schema, cells: &[Cell]) -> Res<()> {
    if cells.is_empty() {
        return Ok(());
    }
    let ms = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_millis()).unwrap_or(0);
    let dir = array_dir.join(format!("__{}{}_{ms}", unique_id(), std::process::id()));
    std::fs::create_dir_all(&dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    let na = schema.attrs.len();
    let cap = schema.capacity as usize;
    let mut book = BookKeeping { non_empty_domain: schema.domain.clone(), ..BookKeeping::default() };
    book.tile_offsets = vec![Vec::new(); na + 1];
    book.tile_var_offsets = vec![Vec::new(); na];
    book.tile_var_sizes = vec![Vec::new(); na];
    let open = |name: String| -> Res<std::io::BufWriter<std::fs::File>> {
        let p = dir.join(name);
        Ok(std::io::BufWriter::new(std::fs::File::create(&p).map_err(|e| format!("{}: {e}", p.display()))?))
    };
    let mut files = Vec::with_capacity(na);
    for a in &schema.attrs {
        files.push((open(format!("{}.tdb", a.name))?, if a.is_var() { Some(open(format!("{}_var.tdb", a.name))?) } else { None }, 0i64, 0i64, 0u64));
    }
    let mut coords_file = open("__coords.tdb".into())?;
    let mut coords_pos = 0i64;
    let werr = |e: std::io::Error| format!("{}: {e}", dir.display());
    for tile in cells.chunks(cap) {
        let (mut rmin, mut rmax, mut cmin, mut cmax) = (i64::MAX, i64::MIN, i64::MAX, i64::MIN);
        let mut raw = Vec::with_capacity(tile.len() * 16);
        for c in tile {
            rmin = rmin.min(c.row);
            rmax = rmax.max(c.row);
            cmin = cmin.min(c.column);
            cmax = cmax.max(c.column);
            raw.extend_from_slice(&c.row.to_le_bytes());
            raw.extend_from_slice(&c.column.to_le_bytes());
        }
        book.mbrs.push([rmin, rmax, cmin, cmax]);
        let (f, l) = (&tile[0], &tile[tile.len() - 1]);
        book.bounding_coords.push([f.row, f.column, l.row, l.column]);
        tiledb::delta_u64(&mut raw, 2);
        let z = tiledb::compress(schema.coords_compression, &raw);
        book.tile_offsets[na].push(coords_pos);
        coords_pos += z.len() as i64;
        coords_file.write_all(&z).map_err(werr)?;
        for (ai, a) in schema.attrs.iter().enumerate() {
            let (fixed_file, var_file, fixed_pos, var_pos, var_total) = &mut files[ai];
            if let Some(vf) = var_file {
                let mut offs = Vec::with_capacity(tile.len() * 8);
                let mut data = Vec::new();
                for c in tile {
                    offs.extend_from_slice(&(*var_total + data.len() as u64).to_le_bytes());
                    data.extend_from_slice(&c.values[ai]);
                }
                *var_total += data.len() as u64;
                tiledb::delta_u64(&mut offs, 1);
                let z = tiledb::compress(a.offsets_compression, &offs);
                book.tile_offsets[ai].push(*fixed_pos);
                *fixed_pos += z.len() as i64;
                fixed_file.write_all(&z).map_err(werr)?;
                book.tile_var_offsets[ai].push(*var_pos);
                book.tile_var_sizes[ai].push(data.len() as i64);
                if !data.is_empty() {
                    let z = tiledb::compress(a.compression, &data);
                    *var_pos += z.len() as i64;
                    vf.write_all(&z).map_err(werr)?;
                }
            } else {
                let size = a.type_size() * a.cell_val_num as usize;
                let mut data = Vec::with_capacity(tile.len() * size);
                for c in tile {
                    if c.values[ai].len() != size {
                        return Err(format!("attribute {}: a value of {} bytes for a cell size of {size}", a.name, c.values[ai].len()));
                    }
                    data.extend_from_slice(&c.values[ai]);
                }
                let z = tiledb::compress(a.compression, &data);
                book.tile_offsets[ai].push(*fixed_pos);
                *fixed_pos += z.len() as i64;
                fixed_file.write_all(&z).map_err(werr)?;
            }
        }
    }
    book.last_tile_cell_num = match cells.len() % cap {
        0 => cap as i64,
        n => n as i64,
    };
    coords_file.flush().map_err(werr)?;
    for (f, v, ..) in &mut files {
        f.flush().map_err(werr)?;
        if let Some(v) = v {
            v.flush().map_err(werr)?;
        }
    }
    let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    gz.write_all(&book.serialize()).map_err(werr)?;
    create(&dir.join("__book_keeping.tdb.gz"), &gz.finish().map_err(werr)?)?;
    create(&dir.join("__tiledb_fragment.tdb"), b"")
}

/// The binary form of a two-dimensional field: the entries, then their number and offsets.
pub fn encode_two_d(entries: &[Vec<u8>]) -> Vec<u8> {
    let total: usize = entries.iter().map(Vec::len).sum();
    let mut o = Vec::with_capacity(total + 16 + 8 * (entries.len() + 1));
    o.extend_from_slice(&(total as u64).to_le_bytes());
    for e in entries {
        o.extend_from_slice(e);
    }
    o.extend_from_slice(&(entries.len() as u64).to_le_bytes());
    let mut off = 0u64;
    o.extend_from_slice(&off.to_le_bytes());
    for e in entries {
        off += e.len() as u64;
        o.extend_from_slice(&off.to_le_bytes());
    }
    o
}
