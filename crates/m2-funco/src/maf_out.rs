//! `MafOutputRenderer` with `CustomMafFuncotationCreator` and `SamplePairExtractor`: one line per alternate
//! allele and transcript, the MAF columns first, then every other funcotation field.

use crate::datasources::Factory;
use crate::engine::{FuncotationMap, TOOL_VERSION};
use crate::funcotation::{Funcotation, TableFuncotation};
use crate::maf_tables::{MAF_FIELDS, UNKNOWN};
use crate::variant::{is_symbolic, Var, VcType, SPAN_DEL};
use crate::vcf_out::htsjdk_header_line;
use crate::{sub_from, FErr, FRes};
use m2_filter::vcf::{Record, VcfFile};
use std::io::Write;
use std::path::Path;

/// (GENCODE classification, MAF classification): `ORDERED_GENCODE_VARIANT_CLASSIFICATIONS` with their values in
/// `VariantClassificationMap`; the classifications without a value there are written as they are.
const CLASSIFICATIONS: [(&str, &str); 15] = [
    ("IN_FRAME_DEL", "In_Frame_Del"),
    ("IN_FRAME_INS", "In_Frame_Ins"),
    ("FRAME_SHIFT_INS", "Frame_Shift_Ins"),
    ("FRAME_SHIFT_DEL", "Frame_Shift_Del"),
    ("MISSENSE", "Missense_Mutation"),
    ("NONSENSE", "Nonsense_Mutation"),
    ("SILENT", "Silent"),
    ("SPLICE_SITE", "Splice_Site"),
    ("START_CODON_DEL", "Translation_Start_Site"),
    ("NONSTOP", "Nonstop_Mutation"),
    ("FIVE_PRIME_UTR", "5'UTR"),
    ("THREE_PRIME_UTR", "3'UTR"),
    ("FIVE_PRIME_FLANK", "5'Flank"),
    ("INTRON", "Intron"),
    ("LINCRNA", "RNA"),
];

const COUNT_FIELD_NAMES: [&str; 7] = ["Match_Norm_Seq_Allele1", "Match_Norm_Seq_Allele2", "t_alt_count", "t_ref_count", "n_alt_count", "n_ref_count", "tumor_f"];

const DBSNP_VALIDATION: [(&str, &str); 8] = [
    ("dbSNP_VLD", "byFrequency"),
    ("dbSNP_KGVAL", "by1000genomes"),
    ("dbSNP_KGPROD", "by1000genomes"),
    ("dbSNP_KGPilot1", "by1000genomes"),
    ("dbSNP_KGPilot123", "by1000genomes"),
    ("dbSNP_KGPilot3", "by1000genomes"),
    ("dbSNP_KGPhase1", "by1000genomes"),
    ("dbSNP_KGPhase3", "by1000genomes"),
];

/// `StringUtils.replaceEachRepeatedly`: passes of leftmost replacements until a pass changes nothing.
fn replace_each_repeatedly(text: &str, pairs: &[(&str, &str)]) -> FRes<String> {
    let mut cur = text.to_string();
    for _ in 0..=pairs.len() {
        let mut out = String::with_capacity(cur.len());
        let mut at = 0;
        let mut changed = false;
        loop {
            let mut best: Option<(usize, usize)> = None;
            for (i, (s, _)) in pairs.iter().enumerate() {
                if let Some(p) = cur[at..].find(s) {
                    if best.is_none_or(|b| at + p < b.0) {
                        best = Some((at + p, i));
                    }
                }
            }
            let Some((p, i)) = best else { break };
            out.push_str(&cur[at..p]);
            out.push_str(pairs[i].1);
            at = p + pairs[i].0.len();
            changed = true;
        }
        out.push_str(&cur[at..]);
        if !changed {
            return Ok(out);
        }
        cur = out;
    }
    Err(FErr::Fatal("java.lang.IllegalStateException: Aborting to protect against StackOverflowError - output of one loop is the input of another".to_string()))
}

/// `MafOutputRenderer.mafTransform`
fn maf_transform(key: &str, value: &str, ref_version: &str) -> FRes<String> {
    match key {
        "Variant_Classification" => {
            if let Some((_, m)) = CLASSIFICATIONS.iter().find(|(g, _)| *g == value) {
                return Ok(m.to_string());
            }
        }
        "Chromosome" => {
            if value == "chrM" {
                return Ok("MT".to_string());
            }
            let rv = ref_version.to_lowercase();
            if value.to_lowercase().starts_with("chr") && (rv == "hg19" || rv == "b37") {
                let trim = &value[3..];
                if trim == "X" || trim == "Y" || (trim.parse::<u32>().is_ok_and(|n| (1..=22).contains(&n)) && !trim.starts_with('0') && !trim.starts_with('+')) {
                    return Ok(trim.to_string());
                }
            }
        }
        "Other_Transcripts" => return replace_each_repeatedly(value, &CLASSIFICATIONS),
        _ => {}
    }
    Ok(value.to_string())
}

/// An insertion-ordered map, as `LinkedHashMap`.
#[derive(Clone, Default)]
struct Ordered(Vec<(String, String)>);

impl Ordered {
    fn put(&mut self, k: &str, v: String) {
        match self.0.iter_mut().find(|(n, _)| n == k) {
            Some(e) => e.1 = v,
            None => self.0.push((k.to_string(), v)),
        }
    }
    fn get(&self, k: &str) -> Option<&str> {
        self.0.iter().find(|(n, _)| n == k).map(|(_, v)| v.as_str())
    }
    fn has(&self, k: &str) -> bool {
        self.0.iter().any(|(n, _)| n == k)
    }
    fn remove(&mut self, k: &str) -> Option<String> {
        let i = self.0.iter().position(|(n, _)| n == k)?;
        Some(self.0.remove(i).1)
    }
}

pub struct MafRenderer {
    w: std::io::BufWriter<std::fs::File>,
    header_lines: Vec<String>,
    info_string: String,
    defaults: Ordered,
    manual: Vec<(String, String)>,
    overrides: Vec<(String, String)>,
    excluded: Vec<String>,
    ref_version: String,
    /// (tumor, normal) of `SamplePairExtractor`
    pair: Option<(String, String)>,
    has_written_header: bool,
}

extern "C" {
    fn tzset();
}

/// `new SimpleDateFormat("yyyymmdd'T'hhmmss").format(new Date())`: year, minute, day, 12-hour hour, minute, second.
fn java_date() -> String {
    let now = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0) as libc::time_t;
    let mut tm: libc::tm = unsafe { std::mem::zeroed() };
    unsafe {
        tzset();
        libc::localtime_r(&now, &mut tm)
    };
    let h12 = if tm.tm_hour % 12 == 0 { 12 } else { tm.tm_hour % 12 };
    format!("{:04}{:02}{:02}T{:02}{:02}{:02}", tm.tm_year + 1900, tm.tm_min, tm.tm_mday, h12, tm.tm_min, tm.tm_sec)
}

impl MafRenderer {
    #[allow(clippy::too_many_arguments)]
    pub fn new(input: &VcfFile, factories: &[Factory], unaccounted_defaults: Vec<(String, String)>, unaccounted_overrides: Vec<(String, String)>, excluded: &[String], tool_lines: &[String], ref_version: &str, output: &Path) -> FRes<MafRenderer> {
        // SamplePairExtractor.extractPossibleTumorNormalPairs
        let meta = |k: &str| input.header.meta_lines.iter().rev().find_map(|l| l.strip_prefix(&format!("##{k}=")).map(|v| v.to_string()));
        let mut sorted: Vec<&String> = input.header.samples.iter().collect();
        sorted.sort_by(|a, b| m2_tools::vcfrt::java_cmp(a, b));
        let pairs: Vec<(String, String)> = if let Some(t) = meta("tumor_sample") {
            vec![(t, meta("normal_sample").unwrap_or_default())]
        } else if sorted.len() == 1 {
            vec![(sorted[0].clone(), String::new())]
        } else {
            let tumors: Vec<&&String> = sorted.iter().filter(|s| ["TUMOR", "CASE", "MET"].contains(&s.as_str())).collect();
            let normals: Vec<&&String> = sorted.iter().filter(|s| ["NORMAL", "CONTROL"].contains(&s.as_str())).collect();
            tumors.iter().flat_map(|t| normals.iter().map(move |n| (t.to_string(), n.to_string()))).collect()
        };
        if pairs.is_empty() {
            eprintln!("WARN  MafOutputRenderer - No tumor/normal pairs were seen, cannot populate the some of the MAF fields (e.g. t_alt_count).  Please add '##tumor_sample=<tumor_sample_name>' and (if applicable) '##normal_sample=<normal_sample_name>' to the input VCF header");
        }
        if pairs.len() > 1 {
            return Err(FErr::Fatal(format!(
                "A USER ERROR has occurred: Bad input: Input files with more than one tumor normal pair are currently not supported.  Found: {}",
                pairs.iter().map(|(t, n)| format!("{t} -> {n}")).collect::<Vec<_>>().join("; ")
            )));
        }
        let mut defaults = Ordered(MAF_FIELDS.iter().map(|(n, d, _)| (n.to_string(), d.to_string())).collect());
        for f in factories {
            for field in f.supported_fields() {
                if !defaults.has(&field) && !MAF_FIELDS.iter().any(|(_, _, al)| al.contains(&field.as_str())) {
                    defaults.put(&field, UNKNOWN.to_string());
                }
            }
        }
        let mut manual: Vec<(String, String)> = Vec::new();
        for (k, v) in unaccounted_defaults {
            if defaults.has(&k) {
                defaults.put(&k, v);
            } else {
                let mut aliased = false;
                for (name, _, al) in MAF_FIELDS {
                    if al.contains(&k.as_str()) {
                        aliased = true;
                        defaults.put(name, v.clone());
                    }
                }
                if !aliased {
                    manual.push((k, v));
                }
            }
        }
        defaults.put("Score", "NA".to_string());
        defaults.put("BAM_File", "NA".to_string());
        // the header lines of the input as `VCFHeaderLine.toString()` writes them, then the lines of the tool
        let mut header_lines = vec!["fileformat=VCFv4.2".to_string()];
        let mut seen: Vec<String> = Vec::new();
        for l in &input.header.meta_lines {
            if l.starts_with("##fileformat=") {
                continue;
            }
            let l = htsjdk_header_line(l);
            if !seen.contains(&l) {
                header_lines.push(l[2..].to_string());
                seen.push(l);
            }
        }
        header_lines.extend(tool_lines.iter().map(|l| l.trim_start_matches("##").to_string()));
        let file = std::fs::File::create(output).map_err(|e| FErr::Fatal(format!("A USER ERROR has occurred: Error opening output file path: {}: {e}", output.display())))?;
        Ok(MafRenderer {
            w: std::io::BufWriter::new(file),
            header_lines,
            info_string: factories.iter().map(|f| f.info_string()).collect::<Vec<_>>().join(" | "),
            defaults,
            manual,
            overrides: unaccounted_overrides,
            excluded: excluded.to_vec(),
            ref_version: ref_version.to_string(),
            pair: pairs.into_iter().next(),
            has_written_header: false,
        })
    }

    fn write_header(&mut self, fields: &[String]) -> FRes<()> {
        writeln!(self.w, "#version 2.4")?;
        writeln!(self.w, "##")?;
        for l in &self.header_lines {
            writeln!(self.w, "## {l}")?;
        }
        writeln!(self.w, "##  Funcotator {TOOL_VERSION} | Date {} | {}", java_date(), self.info_string)?;
        write!(self.w, "{}", fields.join("\t"))?;
        if !self.manual.is_empty() {
            write!(self.w, "\t{}", self.manual.iter().map(|(k, _)| k.as_str()).collect::<Vec<_>>().join("\t"))?;
        }
        writeln!(self.w)?;
        self.has_written_header = true;
        Ok(())
    }

    /// `createMafCompliantOutputMap`
    fn output_map(&self, alt: &str, funcotations: &[Funcotation]) -> FRes<Vec<(String, String)>> {
        let mut out = self.defaults.clone();
        let mut extra = Ordered::default();
        for f in funcotations {
            if f.alt_allele() == alt {
                for field in f.field_names() {
                    extra.put(&field, f.field(&field)?);
                }
            }
        }
        for (k, v) in &self.overrides {
            extra.put(k, v.clone());
        }
        for (name, _, aliases) in MAF_FIELDS {
            for a in *aliases {
                if let Some(v) = extra.remove(a) {
                    out.put(name, v);
                    break;
                }
            }
        }
        for (k, v) in extra.0 {
            out.put(&k, v);
        }
        // replaceFuncotationValuesWithMafCompliantValues
        let mut fin = Ordered::default();
        for (k, v) in &out.0 {
            fin.put(k, maf_transform(k, v, &self.ref_version)?);
        }
        if let Some(o) = fin.get("Other_Transcripts") {
            let o = o.replace('/', "|");
            fin.put("Other_Transcripts", o);
        }
        // adjustIndelAlleleInformationForMafOutput
        if matches!(fin.get("Variant_Type"), Some("INS") | Some("DEL")) {
            let missing = || FErr::Fatal("java.lang.NullPointerException: MAF allele fields".to_string());
            let r = fin.get("Reference_Allele").ok_or_else(missing)?.to_string();
            let a = fin.get("Tumor_Seq_Allele2").ok_or_else(missing)?.to_string();
            let start: i64 = fin.get("Start_Position").unwrap_or("").parse().map_err(|_| FErr::Fatal(format!("java.lang.NumberFormatException: For input string: \"{}\"", fin.get("Start_Position").unwrap_or(""))))?;
            if r.len() < a.len() {
                fin.put("Tumor_Seq_Allele2", sub_from(&a, r.len() as i64)?.to_string());
                fin.put("Reference_Allele", "-".to_string());
                fin.put("Tumor_Seq_Allele1", "-".to_string());
                fin.put("End_Position", (start + 1).to_string());
            } else if r.len() > a.len() {
                let a1 = fin.get("Tumor_Seq_Allele1").ok_or_else(missing)?.to_string();
                fin.put("Reference_Allele", sub_from(&r, a.len() as i64)?.to_string());
                fin.put("Tumor_Seq_Allele1", sub_from(&a1, a.len() as i64)?.to_string());
                fin.put("Tumor_Seq_Allele2", "-".to_string());
                fin.put("Start_Position", (start + 1).to_string());
                fin.put("End_Position", (start + 1 + r.len() as i64 - 2).to_string());
            }
        }
        Ok(fin.0.into_iter().filter(|(k, _)| !self.excluded.contains(k)).map(|(k, v)| (k, v.replace('\t', "_%09_").replace('\n', "_%0A_"))).collect())
    }

    /// `CustomMafFuncotationCreator.createCustomMafCountFields`
    fn count_funcotations(&self, r: &Record, v: &Var) -> FRes<Vec<Funcotation>> {
        let names: Vec<String> = COUNT_FIELD_NAMES.iter().map(|s| s.to_string()).collect();
        let mut out = Vec::new();
        let Some((tumor, normal)) = &self.pair else {
            for alt in &v.alts {
                let values = vec![UNKNOWN.to_string(), UNKNOWN.to_string(), String::new(), String::new(), String::new(), String::new(), String::new()];
                out.push(Funcotation::Table(TableFuncotation::create(&names, &values, alt, "MAF_COUNT_OUTPUT")?));
            }
            return Ok(out);
        };
        let tg = r.genotypes.iter().find(|g| g.sample == *tumor);
        let ng = r.genotypes.iter().find(|g| g.sample == *normal);
        let oob = |i: usize, n: usize| FErr::Fatal(format!("java.lang.ArrayIndexOutOfBoundsException: Index {i} out of bounds for length {n}"));
        let is_indel = v.vc_type() == VcType::Indel;
        for (i, alt) in v.alts.iter().enumerate() {
            let t_ad = tg.and_then(|g| g.ad.as_ref());
            if t_ad.is_some_and(|ad| ad.len() < 2) {
                return Err(FErr::Fatal(format!(
                    "A USER ERROR has occurred: Allelic Depth (AD field) for Variant[{}:{}_{}*->{}] Does not contain both a REF and an ALT value (only one value is present)!",
                    r.contig, v.start, v.ref_allele, v.alts[0]
                )));
            }
            let count = |ad: Option<&Vec<i32>>, k: usize| -> FRes<String> {
                match ad {
                    Some(ad) => Ok(ad.get(k).ok_or_else(|| oob(k, ad.len()))?.to_string()),
                    None => Ok(String::new()),
                }
            };
            let t_alt = count(t_ad, i + 1)?;
            let t_ref = count(t_ad, 0)?;
            let tumor_f = match tg.and_then(|g| g.attr("AF")) {
                Some(af) => {
                    let parts: Vec<&str> = af.split(',').filter(|s| !s.is_empty()).collect();
                    parts.get(i).ok_or_else(|| oob(i, parts.len()))?.to_string()
                }
                None => String::new(),
            };
            let n_ad = ng.and_then(|g| g.ad.as_ref());
            let n_alt = count(n_ad, i + 1)?;
            let n_ref = count(n_ad, 0)?;
            let is_insertion = is_indel && v.ref_allele.len() < crate::variant::allele_len(alt) as usize;
            let is_deletion = is_indel && v.ref_allele.len() > crate::variant::allele_len(alt) as usize;
            let base_string = |idx: Option<usize>| -> String {
                match idx {
                    None => ".".to_string(),
                    Some(k) => {
                        let a = &r.alleles[k];
                        if is_symbolic(a) {
                            String::new()
                        } else {
                            a.clone()
                        }
                    }
                }
            };
            let (m1, m2) = match ng {
                None => (UNKNOWN.to_string(), UNKNOWN.to_string()),
                Some(g) if g.gt.len() < 2 => (UNKNOWN.to_string(), UNKNOWN.to_string()),
                Some(g) => {
                    if is_insertion {
                        let alt_bases = crate::variant::base_string(alt);
                        let no_ref = alt_bases.strip_prefix(v.ref_allele.as_str()).unwrap_or(alt_bases).to_string();
                        let pick = |k: usize| {
                            let b = base_string(g.gt[k]);
                            if b == v.ref_allele {
                                no_ref.clone()
                            } else {
                                b
                            }
                        };
                        (pick(0), pick(1))
                    } else if is_deletion {
                        ("-".to_string(), "-".to_string())
                    } else {
                        (base_string(g.gt[0]), base_string(g.gt[1]))
                    }
                }
            };
            let values = vec![m1, m2, t_alt, t_ref, n_alt, n_ref, tumor_f];
            out.push(Funcotation::Table(TableFuncotation::create(&names, &values, alt, "MAF_COUNT_OUTPUT")?));
        }
        Ok(out)
    }

    pub fn write(&mut self, r: &Record, v: &Var, map: &mut FuncotationMap) -> FRes<()> {
        let counts = self.count_funcotations(r, v)?;
        for t in 0..map.entries.len() {
            let tx = map.entries[t].0.clone();
            map.add(&tx, counts.clone());
        }
        for t in 0..map.entries.len() {
            // createCustomMafDbSnpFields
            let custom: Vec<Funcotation> = map.entries[t]
                .1
                .iter()
                .filter(|f| f.data_source_name().starts_with("dbSNP"))
                .map(|f| {
                    let mut seen: Vec<&str> = Vec::new();
                    for (k, val) in DBSNP_VALIDATION {
                        if f.has_field(k) && f.field(k).unwrap_or_default().to_lowercase().contains("true") && !seen.contains(&val) {
                            seen.push(val);
                        }
                    }
                    Funcotation::Table(TableFuncotation { data_source_name: "MAF_DBSNP_OUTPUT".to_string(), fields: vec![("custom_dbsnp_val_status".to_string(), seen.join(";"))], alt_allele: f.alt_allele().to_string() })
                })
                .collect();
            if custom.is_empty() {
                // GATK warns for every variant: "No dbSNP annotations exist for this variant."
            } else {
                let tx = map.entries[t].0.clone();
                map.add(&tx, custom);
            }
        }
        for alt in &v.alts {
            if alt == SPAN_DEL {
                continue;
            }
            for t in 0..map.entries.len() {
                let row = self.output_map(alt, &map.entries[t].1)?;
                if !self.has_written_header {
                    let keys: Vec<String> = row.iter().map(|(k, _)| k.clone()).collect();
                    self.write_header(&keys)?;
                }
                if row.is_empty() {
                    return Err(FErr::Fatal("java.util.NoSuchElementException".to_string()));
                }
                let line: Vec<&str> = row.iter().map(|(_, val)| val.as_str()).collect();
                writeln!(self.w, "{}", line.join("\t"))?;
            }
        }
        Ok(())
    }

    pub fn finish(&mut self) -> FRes<()> {
        if !self.has_written_header {
            let keys: Vec<String> = self.output_map("AT", &[])?.into_iter().map(|(k, _)| k).collect();
            self.write_header(&keys)?;
        }
        self.w.flush()?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn other_transcripts_classifications() {
        let s = "PIK3CA_ENST1_MISSENSE_p.E545K/X_ENST2_LINCRNA/Y_ENST3_FIVE_PRIME_FLANK/Z_ENST4_DE_NOVO_START_IN_FRAME";
        assert_eq!(maf_transform("Other_Transcripts", s, "hg19").unwrap(), "PIK3CA_ENST1_Missense_Mutation_p.E545K/X_ENST2_RNA/Y_ENST3_5'Flank/Z_ENST4_DE_NOVO_START_IN_FRAME");
        assert_eq!(maf_transform("Chromosome", "chr3", "hg19").unwrap(), "3");
        assert_eq!(maf_transform("Chromosome", "chr3", "hg38").unwrap(), "chr3");
        assert_eq!(maf_transform("Chromosome", "chrM", "hg38").unwrap(), "MT");
        assert_eq!(maf_transform("Variant_Classification", "START_CODON_SNP", "hg19").unwrap(), "START_CODON_SNP");
    }
}
