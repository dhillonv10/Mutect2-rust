//! `VcfFuncotationFactory`: annotations from the INFO fields, ID and FILTER of the records of a VCF that match the
//! variant's start and alleles. A block-compressed VCF with a tabix index is queried through the index; any other
//! VCF is read into memory.

use crate::funcotation::{Funcotation, TableFuncotation};
use crate::variant::Var;
use crate::{FErr, FRes};
use m2_tools::variant_filtration::trim_amounts;
use std::collections::HashMap;
use std::io::BufRead;
use std::path::{Path, PathBuf};

#[derive(Clone, Copy, PartialEq, Eq)]
enum Count {
    A,
    R,
    Other,
}

struct Rec {
    start: i64,
    end: i64,
    id: String,
    reference: String,
    alts: Vec<String>,
    filter: String,
    info: String,
}

impl Rec {
    fn parse(line: &str) -> Option<(String, Rec)> {
        let mut f = line.splitn(9, '\t');
        let contig = f.next()?.to_string();
        let start: i64 = f.next()?.parse().ok()?;
        let id = f.next()?.to_string();
        let reference = f.next()?.to_ascii_uppercase();
        let alt = f.next()?;
        let _qual = f.next()?;
        let filter = f.next().unwrap_or(".").to_string();
        let info = f.next().unwrap_or(".").trim_end_matches(['\r', '\n']).to_string();
        let alts: Vec<String> = if alt == "." { Vec::new() } else { alt.split(',').map(|a| if a.starts_with('<') || a.contains(['[', ']']) { a.to_string() } else { a.to_ascii_uppercase() }).collect() };
        let end = m2_tools::vcfio::record_end(start, &reference, &info);
        Some((contig, Rec { start, end, id, reference, alts, filter, info }))
    }
}

enum Store {
    Memory(HashMap<String, Vec<Rec>>),
    Tabix(Box<rust_htslib::tbx::Reader>),
}

pub struct VcfFactory {
    pub name: String,
    pub version: String,
    pub is_b37: bool,
    /// (field name, default value)
    defaults: Vec<(String, String)>,
    flags: HashMap<String, bool>,
    counts: HashMap<String, Count>,
    store: Store,
    pub overrides: Vec<(String, String)>,
}

/// `Event` of a biallelic variant after `GATKVariantContextUtils.trimAlleles(vc, true, true)`.
fn event(start: i64, reference: &str, alt: &str) -> (i64, String, String) {
    let (mut s, mut r, mut a) = (start, reference.to_string(), alt.to_string());
    if let Some((fwd, rev)) = trim_amounts(&[r.clone(), a.clone()], true, true) {
        let special = m2_filter::vcf::is_symbolic(&a) || a == "*";
        r = r[fwd..r.len() - rev].to_string();
        if !special {
            a = a[fwd..a.len() - rev].to_string();
        }
        s += fwd as i64;
    }
    // Event.makeMinimalRepresentation
    let special = m2_filter::vcf::is_symbolic(&a);
    let (rl, al) = (r.len(), if special { 0 } else { a.len() });
    if !(rl == 1 || al == 1 || rl == 0 || al == 0 || r.as_bytes()[rl - 1] != a.as_bytes()[al - 1]) {
        let mut overlap = 0;
        while overlap < rl.min(al) && r.as_bytes()[rl - 1 - overlap] == a.as_bytes()[al - 1 - overlap] {
            overlap += 1;
        }
        r.truncate(rl - overlap);
        a.truncate(al - overlap);
    }
    (s, r, a)
}

fn attr<'a>(line: &'a str, key: &str) -> Option<&'a str> {
    let at = line.find(&format!("{key}="))? + key.len() + 1;
    let rest = &line[at..];
    Some(&rest[..rest.find([',', '>']).unwrap_or(rest.len())])
}

impl VcfFactory {
    pub fn new(name: &str, version: &str, path: &Path, is_b37: bool) -> FRes<VcfFactory> {
        let io = |e: std::io::Error| FErr::Fatal(format!("{}: {e}", path.display()));
        let mut header: Vec<String> = Vec::new();
        let mut tbi = path.as_os_str().to_os_string();
        tbi.push(".tbi");
        let store = if PathBuf::from(&tbi).is_file() {
            use rust_htslib::tbx::Read;
            let reader = rust_htslib::tbx::Reader::from_path(path).map_err(|e| FErr::Fatal(format!("{}: {e}", path.display())))?;
            header = reader.header().clone();
            Store::Tabix(Box::new(reader))
        } else {
            let r = m2_filter::vcf::open_text(path).map_err(io)?;
            let mut map: HashMap<String, Vec<Rec>> = HashMap::new();
            for line in r.lines() {
                let line = line.map_err(io)?;
                if line.starts_with('#') {
                    header.push(line);
                } else if let Some((contig, rec)) = Rec::parse(&line) {
                    map.entry(contig).or_default().push(rec);
                } else if !line.is_empty() {
                    return Err(FErr::Fatal(format!("A USER ERROR has occurred: {}: malformed VCF record: {line}", path.display())));
                }
            }
            Store::Memory(map)
        };
        // populateSupportedFieldNamesFromVcfFile
        let (mut keys, mut flags, mut counts) = (Vec::new(), HashMap::new(), HashMap::new());
        for line in &header {
            if let Some(rest) = line.strip_prefix("##INFO=<") {
                let Some(id) = attr(rest, "ID") else { continue };
                if !flags.contains_key(id) {
                    keys.push(id.to_string());
                }
                flags.insert(id.to_string(), attr(rest, "Type") == Some("Flag"));
                counts.insert(
                    id.to_string(),
                    match attr(rest, "Number") {
                        Some("A") => Count::A,
                        Some("R") => Count::R,
                        _ => Count::Other,
                    },
                );
            }
        }
        keys.sort_by(|a, b| m2_tools::vcfrt::java_cmp(a, b));
        let mut defaults: Vec<(String, String)> = keys.iter().map(|k| (format!("{name}_{k}"), if flags[k] { "false".to_string() } else { String::new() })).collect();
        for extra in ["ID", "FILTER"] {
            let field = format!("{name}_{extra}");
            if !defaults.iter().any(|(k, _)| *k == field) {
                defaults.push((field, String::new()));
            }
        }
        Ok(VcfFactory { name: name.to_string(), version: version.to_string(), is_b37, defaults, flags, counts, store, overrides: Vec::new() })
    }

    pub fn supported_fields(&self) -> Vec<String> {
        self.defaults.iter().map(|(k, _)| k.clone()).collect()
    }

    fn query(&mut self, contig: &str, start: i64, end: i64) -> FRes<Vec<Rec>> {
        match &mut self.store {
            Store::Memory(map) => Ok(map
                .get(contig)
                .map(|recs| {
                    recs.iter()
                        .filter(|r| r.start <= end && start <= r.end)
                        .map(|r| Rec { start: r.start, end: r.end, id: r.id.clone(), reference: r.reference.clone(), alts: r.alts.clone(), filter: r.filter.clone(), info: r.info.clone() })
                        .collect()
                })
                .unwrap_or_default()),
            Store::Tabix(reader) => {
                use rust_htslib::tbx::Read;
                let Ok(tid) = reader.tid(contig) else { return Ok(Vec::new()) };
                reader.fetch(tid, (start - 1).max(0) as u64, end as u64).map_err(|e| FErr::Fatal(e.to_string()))?;
                let mut out = Vec::new();
                let mut buf = Vec::new();
                while reader.read(&mut buf).map_err(|e| FErr::Fatal(e.to_string()))? {
                    let line = String::from_utf8_lossy(&buf);
                    if let Some((_, r)) = Rec::parse(&line) {
                        if r.start <= end && start <= r.end {
                            out.push(r);
                        }
                    }
                }
                Ok(out)
            }
        }
    }

    fn default_funcotation(&self, alt: &str) -> Funcotation {
        Funcotation::Table(TableFuncotation { data_source_name: self.name.clone(), fields: self.defaults.clone(), alt_allele: alt.to_string() })
    }

    pub fn create_funcotations(&mut self, v: &Var) -> FRes<Vec<Funcotation>> {
        let contig = if self.is_b37 { crate::datasources::hg19_to_b37(&v.contig) } else { v.contig.clone() };
        let features = self.query(&contig, v.start, v.end)?;
        if features.is_empty() {
            return Ok(v.alts.iter().map(|a| self.default_funcotation(a)).collect());
        }
        let events1: Vec<(i64, String, String)> = v.alts.iter().map(|a| event(v.start, &v.ref_allele, a)).collect();
        let mut by_alt: Vec<(String, TableFuncotation)> = Vec::new();
        for feature in &features {
            let events2: Vec<(i64, String, String)> = feature.alts.iter().map(|a| event(feature.start, &feature.reference, a)).collect();
            for (i, alt) in v.alts.iter().enumerate() {
                let Some(m) = events2.iter().position(|e| *e == events1[i]) else { continue };
                let mut annotations = self.defaults.clone();
                let mut put = |k: String, val: String| match annotations.iter_mut().find(|(n, _)| *n == k) {
                    Some(e) => e.1 = val,
                    None => annotations.push((k, val)),
                };
                let biallelic = feature.alts.len() == 1 && v.alts.len() == 1;
                if feature.info != "." {
                    for field in feature.info.split(';') {
                        if field.is_empty() {
                            continue;
                        }
                        let (key, value) = match field.split_once('=') {
                            Some((k, val)) => {
                                if !val.contains(',') && self.flags.get(k) == Some(&true) && val == "0" {
                                    continue;
                                }
                                let val = if val.is_empty() { "." } else { val };
                                let rendered = if val.contains(',') && !biallelic {
                                    let parts: Vec<&str> = val.split(',').collect();
                                    let oob = |i: usize| FErr::Fatal(format!("java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {}", parts.len()));
                                    match self.counts.get(k) {
                                        Some(Count::A) => parts.get(m).ok_or_else(|| oob(m))?.to_string(),
                                        Some(Count::R) => format!("{},{}", parts[0], parts.get(m + 1).ok_or_else(|| oob(m + 1))?),
                                        Some(Count::Other) => val.to_string(),
                                        None => return Err(FErr::Fatal(format!("java.lang.NullPointerException: INFO key {k} of data source {} is not in its header", self.name))),
                                    }
                                } else {
                                    val.to_string()
                                };
                                (k, rendered)
                            }
                            None => (field, "true".to_string()),
                        };
                        put(format!("{}_{key}", self.name), value);
                    }
                }
                put(format!("{}_ID", self.name), feature.id.clone());
                let filters = if feature.filter == "." || feature.filter == "PASS" { String::new() } else { feature.filter.clone() };
                put(format!("{}_FILTER", self.name), filters);
                let new = TableFuncotation { data_source_name: self.name.clone(), fields: annotations, alt_allele: alt.clone() };
                match by_alt.iter_mut().find(|(a, _)| a == alt) {
                    Some((_, old)) => {
                        // mergeDuplicateFuncotationFactoryVariant
                        let mut names: Vec<String> = old.fields.iter().map(|(k, _)| k.clone()).collect();
                        for (k, _) in &new.fields {
                            if !names.contains(k) {
                                names.push(k.clone());
                            }
                        }
                        let merged = names
                            .into_iter()
                            .map(|k| {
                                let val = match (old.get(&k), new.get(&k)) {
                                    (Some(a), Some(b)) => format!("{a}|{b}"),
                                    (Some(a), None) => a.to_string(),
                                    (None, Some(b)) => b.to_string(),
                                    (None, None) => String::new(),
                                };
                                (k, val)
                            })
                            .collect();
                        old.fields = merged;
                    }
                    None => by_alt.push((alt.clone(), new)),
                }
            }
        }
        let mut out = Vec::with_capacity(v.alts.len());
        for alt in &v.alts {
            let mut f = match by_alt.iter().find(|(a, _)| a == alt) {
                Some((_, t)) => Funcotation::Table(t.clone()),
                None => self.default_funcotation(alt),
            };
            f.set_overrides(&self.overrides)?;
            out.push(f);
        }
        Ok(out)
    }
}
