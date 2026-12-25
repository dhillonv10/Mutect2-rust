//! `VcfOutputRenderer`: the `FUNCOTATION` INFO field and its header lines.

use crate::datasources::Factory;
use crate::engine::{FuncotationMap, TOOL_VERSION};
use crate::funcotation::{Funcotation, TableFuncotation};
use crate::variant::Var;
use crate::{sub_from, FErr, FRes};
use m2_filter::vcf::{merged_sorted_header, Record, VcfFile, VcfHeader};
use m2_tools::vcfrt::Site;
use std::io::Write;
use std::path::Path;

pub const FUNCOTATION: &str = "FUNCOTATION";

/// `FuncotatorUtils.sanitizeFuncotationFieldForVcf`
pub fn sanitize(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            ',' => out.push_str("_%2C_"),
            ';' => out.push_str("_%3B_"),
            '=' => out.push_str("_%3D_"),
            '\t' => out.push_str("_%09_"),
            '|' => out.push_str("_%7C_"),
            ' ' => out.push_str("_%20_"),
            '\n' => out.push_str("_%0A_"),
            '#' => out.push_str("_%23_"),
            c => out.push(c),
        }
    }
    out
}

/// `VcfOutputRenderer.adjustIndelAlleleInformation`
pub fn adjust_indel(f: &Funcotation) -> FRes<Funcotation> {
    let Funcotation::Gencode(g) = f else { return Ok(f.clone()) };
    let mut out = g.clone();
    if matches!(g.variant_type, Some("DEL") | Some("INS")) {
        let r = g.ref_allele.clone().unwrap_or_default();
        let a = g.tumor_seq_allele2.clone().unwrap_or_default();
        if r.len() < a.len() {
            out.tumor_seq_allele2 = Some(sub_from(&a, r.len() as i64)?.to_string());
            out.ref_allele = Some("-".to_string());
            out.end = g.start + 1;
        } else if r.len() > a.len() {
            out.ref_allele = Some(sub_from(&r, a.len() as i64)?.to_string());
            out.tumor_seq_allele2 = Some("-".to_string());
            out.start = g.start + 1;
            out.end = g.start + r.len() as i64 - 1;
        }
    }
    Ok(Funcotation::Gencode(out))
}

/// The count and type of the standard lines of `VCFStandardHeaderLines`: (FORMAT?, ID, Number, Type, Description).
const STANDARD_LINES: [(bool, &str, &str, &str, &str); 18] = [
    (true, "GT", "1", "String", "Genotype"),
    (true, "GQ", "1", "Integer", "Genotype Quality"),
    (true, "DP", "1", "Integer", "Approximate read depth (reads with MQ=255 or with bad mates are filtered)"),
    (true, "PL", "G", "Integer", "Normalized, Phred-scaled likelihoods for genotypes as defined in the VCF specification"),
    (true, "AD", "R", "Integer", "Allelic depths for the ref and alt alleles in the order listed"),
    (true, "FT", ".", "String", "Genotype-level filter"),
    (true, "PS", "1", "Integer", "Phasing set (typically the position of the first variant in the set)"),
    (true, "PQ", "1", "Float", "Read-backed phasing quality"),
    (false, "END", "1", "Integer", "Stop position of the interval"),
    (false, "DB", "0", "Flag", "dbSNP Membership"),
    (false, "DP", "1", "Integer", "Approximate read depth; some reads may have been filtered"),
    (false, "SB", "1", "Float", "Strand Bias"),
    (false, "AF", "A", "Float", "Allele Frequency, for each ALT allele, in the same order as listed"),
    (false, "AC", "A", "Integer", "Allele count in genotypes, for each ALT allele, in the same order as listed"),
    (false, "AN", "1", "Integer", "Total number of alleles in called genotypes"),
    (false, "MQ0", "1", "Integer", "Total Mapping Quality Zero Reads"),
    (false, "MQ", "1", "Float", "RMS Mapping Quality"),
    (false, "SOMATIC", "0", "Flag", "Somatic event"),
];

/// A header line as htsjdk writes it after reading it: a standard INFO / FORMAT line with another count or type
/// is replaced by the standard line (`VCFStandardHeaderLines.repairStandardHeaderLines`), and the white space at
/// the ends of a quoted description is dropped (`VCFHeaderLineTranslator`).
pub fn htsjdk_header_line(line: &str) -> String {
    let attr = |k: &str| -> Option<&str> {
        let at = line.find(&format!("{k}="))? + k.len() + 1;
        let rest = &line[at..];
        Some(rest[..rest.find([',', '>']).unwrap_or(rest.len())].trim())
    };
    for (kind, is_format) in [("##FORMAT=<", true), ("##INFO=<", false)] {
        if line.starts_with(kind) {
            if let (Some(id), Some(number), Some(ty)) = (attr("ID"), attr("Number"), attr("Type")) {
                if let Some(std) = STANDARD_LINES.iter().find(|s| s.0 == is_format && s.1 == id) {
                    if number != std.2 || ty != std.3 {
                        return format!("{kind}ID={},Number={},Type={},Description=\"{}\">", std.1, std.2, std.3, std.4);
                    }
                }
            }
        }
    }
    if line.starts_with("##") && line.contains("=<") {
        if let Some(at) = line.find("Description=\"") {
            let start = at + "Description=\"".len();
            let bytes = line.as_bytes();
            let mut end = start;
            while end < bytes.len() && !(bytes[end] == b'"' && bytes[end - 1] != b'\\') {
                end += 1;
            }
            let inner = &line[start..end.min(line.len())];
            if inner.trim() != inner {
                return format!("{}{}{}", &line[..start], inner.trim(), &line[end.min(line.len())..]);
            }
        }
    }
    line.to_string()
}

pub struct VcfRenderer {
    w: Box<dyn Write + Send>,
    header: VcfHeader,
    fields: Vec<String>,
    manual: Vec<(String, String)>,
}

impl VcfRenderer {
    pub fn new(input: &VcfFile, factories: &[Factory], manual: Vec<(String, String)>, excluded: &[String], tool_lines: &[String], output: &Path) -> FRes<VcfRenderer> {
        let fields: Vec<String> = factories.iter().flat_map(|f| f.supported_fields()).chain(manual.iter().map(|(k, _)| k.clone())).filter(|f| !excluded.contains(f)).collect();
        let info = factories.iter().map(|f| f.info_string()).collect::<Vec<_>>().join(" | ");
        let mut add: Vec<String> = tool_lines.to_vec();
        add.push(format!("##Funcotator Version={TOOL_VERSION} | {info}"));
        add.push(format!("##INFO=<ID={FUNCOTATION},Number=A,Type=String,Description=\"Functional annotation from the Funcotator tool.  Funcotation fields are: {}\">", fields.join("|")));
        // a header that is annotated again keeps its old lines next to the new ones, unless they are equal
        let kept: Vec<String> = input.header.meta_lines.iter().map(|l| htsjdk_header_line(l)).collect();
        let lines = merged_sorted_header(&kept, &[], &add);
        let mut header = VcfHeader { meta_lines: lines.clone(), ..Default::default() };
        for l in &lines {
            header.parse_info_line(l);
        }
        let mut w = m2_tools::vcf_index::create_vcf(output, false).map_err(|e| FErr::Fatal(format!("{}: {e}", output.display())))?;
        for l in &lines {
            writeln!(w, "{l}")?;
        }
        writeln!(w, "{}", input.header.chrom_line)?;
        Ok(VcfRenderer { w, header, fields, manual })
    }

    pub fn write(&mut self, r: &Record, samples: &[String], out_contig: &str, v: &Var, map: &FuncotationMap) -> FRes<()> {
        let mut site = Site::from_record(r, samples).map_err(|e| FErr::Fatal(e.to_string()))?;
        // `existingAnnotation.toString()` split at the commas: a list of several values is "[a, b]" in Java, and
        // its brackets and spaces stay in the pieces
        let existing: Vec<String> = match site.attr(FUNCOTATION) {
            Some(x) if x.contains(',') => format!("[{}]", x.split(',').collect::<Vec<_>>().join(", ")).split(',').map(|s| s.to_string()).collect(),
            Some(x) => vec![x.to_string()],
            None => Vec::new(),
        };
        let manual_names: Vec<String> = self.manual.iter().map(|(k, _)| k.clone()).collect();
        let manual_values: Vec<String> = self.manual.iter().map(|(_, x)| x.clone()).collect();
        let mut sb = String::new();
        for (ai, alt) in v.alts.iter().enumerate() {
            if ai < existing.len() {
                sb.push_str(&existing[ai]);
                sb.push('|');
            }
            for (_, funcotations) in &map.entries {
                sb.push('[');
                let manual = Funcotation::Table(TableFuncotation::create(&manual_names, &manual_values, alt, "UnaccountedManualAnnotations")?);
                let mut parts: Vec<String> = Vec::new();
                for f in funcotations.iter().chain(std::iter::once(&manual)) {
                    if f.alt_allele() != alt || f.data_source_name() == "INPUT_VCF" {
                        continue;
                    }
                    let names = f.field_names();
                    if names.is_empty() {
                        continue;
                    }
                    let f = adjust_indel(f)?;
                    // renderSanitizedFuncotationForVcf
                    let mut rendered: Vec<String> = Vec::new();
                    if !self.fields.is_empty() {
                        for n in &names {
                            if self.fields.contains(n) {
                                rendered.push(sanitize(&f.field(n)?));
                            }
                        }
                    }
                    parts.push(rendered.join("|"));
                }
                sb.push_str(&parts.join("|"));
                sb.push_str("]#");
            }
            if sb.pop().is_none() {
                return Err(FErr::Fatal("java.lang.StringIndexOutOfBoundsException: index -1,length 0".to_string()));
            }
            sb.push(',');
        }
        if sb.pop().is_none() {
            return Err(FErr::Fatal("java.lang.StringIndexOutOfBoundsException: index -1,length 0".to_string()));
        }
        site.set_attr(FUNCOTATION, sb);
        site.contig = out_contig.to_string();
        let line = site.to_line(&self.header.info).map_err(|e| FErr::Fatal(e.to_string()))?;
        writeln!(self.w, "{line}")?;
        Ok(())
    }

    pub fn finish(&mut self) -> FRes<()> {
        self.w.flush()?;
        Ok(())
    }
}
