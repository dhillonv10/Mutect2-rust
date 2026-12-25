//! GenomicsDBImport: single-sample VCFs into a GenomicsDB workspace that GATK (and `gendb://` in this port) reads.
//!
//! The workspace has the layout and cell contents GATK 4.6.1.0 writes: `callset.json` and `vidmap.json` are the
//! same text, every array holds the same cells with the same attribute values.  The compressed bytes of the tiles,
//! the fragment directory names and `vcfheader.vcf` (which carries the command line) differ.
//!
//! Scope: what the Mutect2 panel-of-normals workflow imports.  Not ported: updating an existing workspace
//! (`--genomicsdb-update-workspace-path`), `--merge-contigs-into-num-partitions`, `--header`, cloud paths, VCFs
//! with FILTER values, HaplotypeCaller's allele-specific raw annotations with float or histogram values, and fields
//! with one value per genotype are stored but cannot be read back by this port (GATK reads them).

use crate::Res;
use m2_gdb::import::{self, AttrSource, Cell, HeaderField};
use m2_gdb::tiledb;
use m2_gdb::workspace::{Contig, Field};
use std::collections::HashMap;
use std::io::BufRead;
use std::path::{Path, PathBuf};

#[derive(Default)]
pub struct ImportArgs {
    /// `--genomicsdb-workspace-path`
    pub workspace: PathBuf,
    /// `-V` (one single-sample VCF each)
    pub variants: Vec<PathBuf>,
    /// `--sample-name-map`
    pub sample_name_map: Option<PathBuf>,
    pub intervals: Vec<String>,
    pub exclude_intervals: Vec<String>,
    pub interval_padding: i64,
    pub interval_exclusion_padding: i64,
    pub interval_rules: crate::intervals::IntervalRules,
    /// `--merge-input-intervals`
    pub merge_input_intervals: bool,
    /// `--batch-size` (0: all samples in one batch)
    pub batch_size: usize,
    /// `--overwrite-existing-genomicsdb-workspace`
    pub overwrite: bool,
    /// header lines of this tool (`##GATKCommandLine`, `##source`) for vcfheader.vcf
    pub tool_header_lines: Vec<String>,
}

pub struct ImportSummary {
    pub samples: usize,
    pub arrays: usize,
    pub records: usize,
    pub cells: usize,
}

struct VcfHeader {
    /// the `##` lines without `##fileformat`
    lines: Vec<String>,
    samples: Vec<String>,
}

fn read_header(path: &Path) -> Res<VcfHeader> {
    let mut h = VcfHeader { lines: Vec::new(), samples: Vec::new() };
    for line in crate::vcfio::open_text(path)?.lines() {
        let line = line.map_err(|e| format!("{}: {e}", path.display()))?;
        if line.starts_with("##") {
            if !line.starts_with("##fileformat=") {
                h.lines.push(line);
            }
        } else if line.starts_with('#') {
            h.samples = line.split('\t').skip(9).map(str::to_string).collect();
            return Ok(h);
        } else {
            break;
        }
    }
    Err(format!("{}: no #CHROM header line", path.display()).into())
}

/// The value of `key=` inside the `<...>` of a structured header line.
fn attribute<'a>(line: &'a str, key: &str) -> Option<&'a str> {
    let body = &line[line.find('<')? + 1..];
    let mut in_quotes = false;
    let mut start = 0;
    let bytes = body.as_bytes();
    let mut parts = Vec::new();
    for (i, &b) in bytes.iter().enumerate() {
        match b {
            b'"' if i == 0 || bytes[i - 1] != b'\\' => in_quotes = !in_quotes,
            b',' | b'>' if !in_quotes => {
                parts.push(&body[start..i]);
                start = i + 1;
                if b == b'>' {
                    break;
                }
            }
            _ => {}
        }
    }
    parts.into_iter().find_map(|p| p.strip_prefix(key).and_then(|v| v.strip_prefix('=')))
}

/// The key htsjdk's VCFUtils.smartMergeHeaders merges on: the line key, plus the ID of structured lines.
fn merge_key(line: &str) -> String {
    let key = line[2..].split('=').next().unwrap_or("");
    match (line[2 + key.len()..].starts_with("=<"), attribute(line, "ID")) {
        (true, Some(id)) => format!("{key}-{id}"),
        _ => key.to_string(),
    }
}

/// htsjdk's sorted order of header lines: by text, the contig lines by their index.
fn sort_lines(lines: &mut Vec<String>) {
    let mut contig_index = 0usize;
    let mut keyed: Vec<(Vec<u16>, String)> = lines
        .drain(..)
        .map(|l| {
            let key = if l.starts_with("##contig=<") {
                contig_index += 1;
                format!("##contig=<{contig_index:012}")
            } else {
                l.clone()
            };
            (key.encode_utf16().collect(), l)
        })
        .collect();
    keyed.sort_by(|a, b| a.0.cmp(&b.0));
    lines.extend(keyed.into_iter().map(|x| x.1));
}

fn header_fields(lines: &[String]) -> Res<Vec<HeaderField>> {
    let mut v = Vec::new();
    for l in lines {
        let class = if l.starts_with("##INFO=<") {
            "INFO"
        } else if l.starts_with("##FORMAT=<") {
            "FORMAT"
        } else if l.starts_with("##FILTER=<") {
            "FILTER"
        } else {
            continue;
        };
        let id = attribute(l, "ID").ok_or_else(|| format!("header line without an ID: {l}"))?.to_string();
        v.push(HeaderField { class, id, number: attribute(l, "Number").unwrap_or("1").to_string(), typ: attribute(l, "Type").unwrap_or("String").to_string() });
    }
    Ok(v)
}

const INT_MISSING: i32 = i32::MIN;
const FLOAT_MISSING: u32 = 0x7F80_0001;

fn encode_ints(text: &str, what: &str) -> Res<Vec<u8>> {
    let mut o = Vec::new();
    for t in text.split(',') {
        let v = if t == "." { INT_MISSING } else { t.parse::<i32>().map_err(|_| format!("{what}: '{t}' is not an integer"))? };
        o.extend_from_slice(&v.to_le_bytes());
    }
    Ok(o)
}

fn encode_floats(text: &str, what: &str) -> Res<Vec<u8>> {
    let mut o = Vec::new();
    for t in text.split(',') {
        // htslib parses a double and stores a float
        let bits = if t == "." { FLOAT_MISSING } else { (t.parse::<f64>().map_err(|_| format!("{what}: '{t}' is not a number"))? as f32).to_bits() };
        o.extend_from_slice(&bits.to_le_bytes());
    }
    Ok(o)
}

/// The stored value of one field attribute; `text` is None when the record does not have the field.
fn encode(src: &AttrSource, field: &Field, text: Option<&str>, what: &str) -> Res<Vec<u8>> {
    let a = &src.attr;
    let text = text.filter(|t| *t != "." || field.types.first().is_some_and(|t| t == "Flag"));
    if field.lengths.len() > 1 {
        let Some(t) = text else { return Ok(Vec::new()) };
        let entries: Vec<Vec<u8>> = t.split(field.delimiters[0].as_str()).map(|e| if e.is_empty() { Ok(Vec::new()) } else { encode_ints(&e.replace(field.delimiters[1].as_str(), ","), what) }).collect::<Res<_>>()?;
        return Ok(import::encode_two_d(&entries));
    }
    if src.class == "FORMAT" && field.name == "GT" {
        let Some(t) = text else { return Ok(Vec::new()) };
        let mut o = Vec::new();
        let mut first = true;
        let mut rest = t;
        loop {
            let cut = rest.find(['/', '|']);
            let tok = &rest[..cut.unwrap_or(rest.len())];
            let v = if tok == "." { -1 } else { tok.parse::<i32>().map_err(|_| format!("{what}: bad GT '{t}'"))? };
            if !first {
                // the phase of this allele was pushed with the separator below
            }
            o.extend_from_slice(&v.to_le_bytes());
            first = false;
            match cut {
                Some(c) => {
                    o.extend_from_slice(&((rest.as_bytes()[c] == b'|') as i32).to_le_bytes());
                    rest = &rest[c + 1..];
                }
                None => break,
            }
        }
        return Ok(o);
    }
    if !a.is_var() {
        let n = a.cell_val_num as usize;
        return Ok(match (a.typ, text) {
            (tiledb::TYPE_CHAR, t) if field.types.first().is_some_and(|x| x == "Flag") => vec![if t.is_some() { 1 } else { 0x7F }; n],
            (tiledb::TYPE_INT32, None) => i32::MAX.to_le_bytes().repeat(n),
            (tiledb::TYPE_FLOAT32, None) => f32::MAX.to_bits().to_le_bytes().repeat(n),
            (_, None) => vec![0x7F; n],
            (tiledb::TYPE_INT32, Some(t)) => {
                let v = encode_ints(t, what)?;
                if v.len() != 4 * n {
                    return Err(format!("{what}: {} values for a field of {n}", v.len() / 4).into());
                }
                v
            }
            (tiledb::TYPE_FLOAT32, Some(t)) => {
                let v = encode_floats(t, what)?;
                if v.len() != 4 * n {
                    return Err(format!("{what}: {} values for a field of {n}", v.len() / 4).into());
                }
                v
            }
            (_, Some(t)) => {
                if t.len() != n {
                    return Err(format!("{what}: '{t}' for a field of {n} characters").into());
                }
                t.as_bytes().to_vec()
            }
        });
    }
    Ok(match (a.typ, text) {
        (_, None) => Vec::new(),
        (tiledb::TYPE_INT32, Some(t)) => encode_ints(t, what)?,
        (tiledb::TYPE_FLOAT32, Some(t)) => encode_floats(t, what)?,
        (_, Some(t)) => t.as_bytes().to_vec(),
    })
}

struct Array {
    name: String,
    contig: usize,
    /// 1-based, inclusive
    start: i64,
    end: i64,
}

pub fn run_genomicsdb_import(a: &ImportArgs) -> Res<ImportSummary> {
    if a.intervals.is_empty() {
        return Err("A USER ERROR has occurred: No intervals specified (GenomicsDBImport needs -L)".into());
    }
    // samples, sorted by name (String's natural ordering, as GATK's SampleNameMap keeps them)
    let mut inputs: Vec<(String, PathBuf)> = Vec::new();
    let from_map = a.sample_name_map.is_some();
    if let Some(map) = &a.sample_name_map {
        if !a.variants.is_empty() {
            return Err("A USER ERROR has occurred: Argument sample-name-map and variant cannot be used together".into());
        }
        for line in std::fs::read_to_string(map).map_err(|e| format!("{}: {e}", map.display()))?.lines() {
            if line.is_empty() {
                continue;
            }
            let f: Vec<&str> = line.split('\t').collect();
            if f.len() < 2 || f.len() > 3 || f[0].is_empty() || f[0].trim() != f[0] || f[1].trim().is_empty() {
                return Err(format!("A USER ERROR has occurred: Bad input: Sample name map file must have lines in the format:\nSample\tFile\nor:\nSample\tFile\tIndex\n but found line: '{line}'").into());
            }
            inputs.push((f[0].to_string(), PathBuf::from(f[1].trim())));
        }
    } else {
        for v in &a.variants {
            let h = read_header(v)?;
            if h.samples.len() != 1 {
                return Err(format!("A USER ERROR has occurred: Bad input: Input GVCF: {}, was expected to have a single sample but actually contained {} samples.", v.display(), h.samples.len()).into());
            }
            inputs.push((h.samples[0].clone(), v.clone()));
        }
    }
    if inputs.is_empty() {
        return Err("A USER ERROR has occurred: GenomicsDBImport needs -V or --sample-name-map".into());
    }
    inputs.sort_by(|x, y| x.0.encode_utf16().cmp(y.0.encode_utf16()));
    if let Some(w) = inputs.windows(2).find(|w| w[0].0 == w[1].0) {
        return Err(format!("A USER ERROR has occurred: Bad input: Duplicate sample: {}. Sample was found in both {} and {}.", w[0].0, w[1].1.display(), w[0].1.display()).into());
    }
    // the merged header
    let mut lines: Vec<String> = Vec::new();
    if from_map {
        lines = read_header(&inputs[0].1)?.lines; // the header of the first sample, in input order
    } else {
        let mut seen = std::collections::HashSet::new();
        for v in &a.variants {
            let mut l = read_header(v)?.lines;
            sort_lines(&mut l);
            for line in l {
                if seen.insert(merge_key(&line)) {
                    lines.push(line);
                }
            }
        }
    }
    let fields = import::vid_fields(&header_fields(&lines)?).map_err(|e| e.to_string())?;
    let mut contigs: Vec<Contig> = Vec::new();
    let mut offset = 0i64;
    for l in lines.iter().filter(|l| l.starts_with("##contig=<")) {
        let name = attribute(l, "ID").ok_or_else(|| format!("contig line without an ID: {l}"))?.to_string();
        let length: i64 = attribute(l, "length").and_then(|x| x.parse().ok()).ok_or_else(|| format!("contig line without a length: {l}"))?;
        contigs.push(Contig { name, length, offset });
        offset += length;
    }
    if contigs.is_empty() {
        return Err("A USER ERROR has occurred: the input VCF headers have no contig lines (a sequence dictionary is required)".into());
    }
    let attrs = import::attributes(&fields).map_err(|e| e.to_string())?;
    // the arrays: one per interval, or per contig span with --merge-input-intervals
    let dict = m2_active::SeqDict { names: contigs.iter().map(|c| c.name.clone()).collect(), lengths: contigs.iter().map(|c| c.length).collect() };
    let header = m2_active::MergedHeader::from_headers(&[("@HD\tVN:1.6\n".to_string(), dict)]).map_err(|e| e.to_string())?;
    let locs = crate::intervals::resolve_with(&a.intervals, &a.exclude_intervals, a.interval_padding, a.interval_exclusion_padding, &header, a.interval_rules)?;
    let mut spans: Vec<(usize, i64, i64)> = Vec::new();
    for l in &locs {
        let c = l.tid as usize;
        match spans.last_mut() {
            Some(s) if a.merge_input_intervals && s.0 == c => {
                s.1 = s.1.min(l.start);
                s.2 = s.2.max(l.end);
            }
            _ => spans.push((c, l.start, l.end)),
        }
    }
    let arrays: Vec<Array> = spans.iter().map(|&(c, s, e)| Array { name: format!("{}${s}${e}", contigs[c].name), contig: c, start: s, end: e }).collect();

    if a.workspace.exists() {
        if !a.overwrite {
            return Err(format!("A USER ERROR has occurred: The workspace you're trying to create already exists. ( {} ) Writing into an existing workspace can cause data corruption. Please choose an output path that doesn't already exist.", a.workspace.display()).into());
        }
        std::fs::remove_dir_all(&a.workspace).map_err(|e| format!("{}: {e}", a.workspace.display()))?;
    }
    let samples: Vec<String> = inputs.iter().map(|x| x.0.clone()).collect();
    let mut header_lines = lines.clone();
    header_lines.extend(a.tool_header_lines.iter().cloned());
    if !header_lines.iter().any(|l| l == "##source=GenomicsDBImport") {
        header_lines.push("##source=GenomicsDBImport".into());
    }
    sort_lines(&mut header_lines);
    header_lines.dedup();
    let mut header_text = String::from("##fileformat=VCFv4.2\n");
    for l in &header_lines {
        header_text.push_str(l);
        header_text.push('\n');
    }
    header_text.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
    import::write_workspace_files(&a.workspace, &samples, &fields, &contigs, &header_text).map_err(|e| e.to_string())?;
    let mut schemas = Vec::new();
    for arr in &arrays {
        let off = contigs[arr.contig].offset;
        schemas.push(import::create_array(&a.workspace.join(&arr.name), &attrs, off + arr.start - 1, off + arr.end - 1, samples.len()).map_err(|e| e.to_string())?);
    }

    // the cells, one fragment per array and batch
    let contig_index: HashMap<&str, usize> = contigs.iter().enumerate().map(|(i, c)| (c.name.as_str(), i)).collect();
    let info_attr: HashMap<&str, usize> = attrs.iter().enumerate().filter(|(_, s)| s.class == "INFO").map(|(i, s)| (fields[s.field.unwrap()].name.as_str(), i)).collect();
    let format_attr: HashMap<&str, usize> = attrs.iter().enumerate().filter(|(_, s)| s.class == "FORMAT").map(|(i, s)| (fields[s.field.unwrap()].name.as_str(), i)).collect();
    let batch = if a.batch_size == 0 { inputs.len() } else { a.batch_size };
    let (mut n_records, mut n_cells) = (0usize, 0usize);
    for (bi, rows) in inputs.chunks(batch).enumerate() {
        let mut cells: Vec<Vec<Cell>> = arrays.iter().map(|_| Vec::new()).collect();
        for (ri, (sample, path)) in rows.iter().enumerate() {
            let row = (bi * batch + ri) as i64;
            let mut column_of_sample: Option<usize> = None;
            let mut per_array: Vec<Vec<(i64, i64, Vec<Vec<u8>>)>> = arrays.iter().map(|_| Vec::new()).collect();
            for line in crate::vcfio::open_text(path)?.lines() {
                let line = line.map_err(|e| format!("{}: {e}", path.display()))?;
                if line.starts_with("##") || line.is_empty() {
                    continue;
                }
                if line.starts_with('#') {
                    let names: Vec<&str> = line.split('\t').skip(9).collect();
                    if names.len() != 1 {
                        return Err(format!("A USER ERROR has occurred: Bad input: Input GVCF: {}, was expected to have a single sample but actually contained {} samples.", path.display(), names.len()).into());
                    }
                    column_of_sample = Some(9);
                    continue;
                }
                let f: Vec<&str> = line.split('\t').collect();
                if f.len() < 8 {
                    return Err(format!("{}: malformed VCF line: {line}", path.display()).into());
                }
                let what = format!("{}:{}:{} ({sample})", path.display(), f[0], f[1]);
                let Some(&ci) = contig_index.get(f[0]) else { return Err(format!("{what}: the contig is not in the header").into()) };
                let pos: i64 = f[1].parse().map_err(|_| format!("{what}: bad POS"))?;
                let alts: Vec<&str> = if f[4] == "." { Vec::new() } else { f[4].split(',').collect() };
                let mut info: HashMap<&str, &str> = HashMap::new();
                if f[7] != "." {
                    for kv in f[7].split(';') {
                        let (k, v) = kv.split_once('=').unwrap_or((kv, ""));
                        info.insert(k, v);
                    }
                }
                // the interval the record covers: END, or the reference allele of a deletion
                let end_pos = match info.get("END").and_then(|v| v.parse::<i64>().ok()) {
                    Some(e) => e,
                    None if alts.iter().any(|x| f[3].len() > x.len() && (*x == "*" || !(x.starts_with('<') || x.contains('[') || x.contains(']')))) => pos + f[3].len() as i64 - 1,
                    None => pos,
                };
                let feature_end = info.get("END").and_then(|v| v.parse::<i64>().ok()).unwrap_or(pos + f[3].len() as i64 - 1);
                let targets: Vec<usize> = arrays.iter().enumerate().filter(|(_, x)| x.contig == ci && pos <= x.end && feature_end >= x.start).map(|(i, _)| i).collect();
                if targets.is_empty() {
                    continue;
                }
                n_records += 1;
                let symbolic = |x: &str| x.starts_with('<') || x.contains('[') || x.contains(']') || (x.len() > 1 && (x.starts_with('.') || x.ends_with('.')));
                if f[3].len() >= 2 && alts.iter().all(|x| if symbolic(x) { *x == "<NON_REF>" } else { x.len() == f[3].len() }) {
                    return Err(format!("A USER ERROR has occurred: Bad input: GenomicsDBImport does not support GVCFs with MNPs. MNP found at {}:{pos} in VCF {}", f[0], path.display()).into());
                }
                let off = contigs[ci].offset;
                let (begin_col, end_col) = (off + pos - 1, off + end_pos - 1);
                let mut values: Vec<Vec<u8>> = Vec::with_capacity(attrs.len());
                values.push(end_col.to_le_bytes().to_vec());
                values.push(f[3].as_bytes().to_vec());
                values.push(alts.iter().map(|x| if *x == "<NON_REF>" { "&" } else { x }).collect::<Vec<_>>().join("|").into_bytes());
                values.push(if f[2] == "." { Vec::new() } else { f[2].as_bytes().to_vec() });
                values.push(if f[5] == "." { f32::MAX.to_bits().to_le_bytes().to_vec() } else { (f[5].parse::<f64>().map_err(|_| format!("{what}: bad QUAL"))? as f32).to_bits().to_le_bytes().to_vec() });
                if f[6] != "." {
                    return Err(format!("{what}: FILTER is '{}'; this port's GenomicsDBImport only imports unfiltered records (FILTER '.'), such as Mutect2's", f[6]).into());
                }
                values.push(Vec::new());
                let mut texts: Vec<Option<&str>> = vec![None; attrs.len()];
                for (k, v) in &info {
                    if let Some(&i) = info_attr.get(k) {
                        texts[i] = Some(v);
                    }
                }
                if let (Some(sc), Some(keys)) = (column_of_sample, f.get(8)) {
                    if let Some(sample_text) = f.get(sc) {
                        for (k, v) in keys.split(':').zip(sample_text.split(':')) {
                            if let Some(&i) = format_attr.get(k) {
                                texts[i] = Some(v);
                            }
                        }
                    }
                }
                for (i, src) in attrs.iter().enumerate().skip(6) {
                    let field = &fields[src.field.unwrap()];
                    values.push(encode(src, field, texts[i], &format!("{what} {}", field.name))?);
                }
                for &t in &targets {
                    per_array[t].push((begin_col, end_col, values.clone()));
                }
            }
            // the loader's rules for one row (LoaderArrayWriter): of the cells that begin at or before the first
            // column of the array only the last is kept, and only if it reaches the array; the END copy of an
            // interval that a later cell overlaps moves to the column before that cell (and is dropped if that is
            // where the interval begins)
            for (t, recs) in per_array.iter_mut().enumerate() {
                let first_col = contigs[arrays[t].contig].offset + arrays[t].start - 1;
                let lead = recs.iter().take_while(|r| r.0 <= first_col).count();
                let keep_from = if lead == 0 { 0 } else if recs[lead - 1].1 >= first_col { lead - 1 } else { lead };
                let recs: Vec<(i64, i64, Vec<Vec<u8>>)> = recs.drain(..).skip(keep_from).collect();
                for i in 0..recs.len() {
                    let (begin, end, values) = &recs[i];
                    if let Some(next) = recs.get(i + 1) {
                        if next.0 <= *begin {
                            return Err(format!("{} ({sample}): two records in incorrect order, or at one position (columns {begin} and {}): GenomicsDB stores one record per sample and position", path.display(), next.0).into());
                        }
                    }
                    cells[t].push(Cell { row, column: *begin, values: values.clone() });
                    if end > begin {
                        let copy_col = match recs.get(i + 1) {
                            Some(next) if next.0 <= *end => next.0 - 1,
                            _ => *end,
                        };
                        if copy_col != *begin {
                            let mut v = values.clone();
                            v[0] = begin.to_le_bytes().to_vec();
                            cells[t].push(Cell { row, column: copy_col, values: v });
                        }
                    }
                }
            }
        }
        for (i, arr) in arrays.iter().enumerate() {
            cells[i].sort_by_key(|c| (c.column, c.row));
            n_cells += cells[i].len();
            import::write_fragment(&a.workspace.join(&arr.name), &schemas[i], &cells[i]).map_err(|e| e.to_string())?;
        }
    }
    Ok(ImportSummary { samples: samples.len(), arrays: arrays.len(), records: n_records, cells: n_cells })
}
