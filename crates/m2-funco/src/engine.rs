//! `Funcotator` / `FuncotatorEngine`: the traversal of the input VCF.

use crate::datasources::{self, Factory, FactoryArgs};
use crate::fasta::Fasta;
use crate::funcotation::{Funcotation, GencodeFuncotation, Vc};
use crate::gencode::{Mode, RefCtx};
use crate::variant::Var;
use crate::vcf_out::VcfRenderer;
use crate::{FErr, FRes};
use m2_filter::vcf::VcfFile;
use std::collections::HashSet;
use std::path::{Path, PathBuf};

pub const TOOL_VERSION: &str = "4.6.1.0";

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum OutputFormat {
    Vcf,
    Maf,
}

pub struct FuncoArgs {
    pub ref_version: String,
    pub data_sources: Vec<String>,
    pub reference: PathBuf,
    pub output_format: OutputFormat,
    pub mode: Mode,
    pub transcript_list: Vec<String>,
    pub annotation_defaults: Vec<String>,
    pub annotation_overrides: Vec<String>,
    pub exclude_fields: Vec<String>,
    pub remove_filtered_variants: bool,
    pub five_prime_flank: i64,
    pub three_prime_flank: i64,
    pub splice_site_window: i64,
    pub prefer_mane: bool,
    pub custom_variant_classification_order: Option<String>,
    pub reannotate_vcf: bool,
    pub force_b37_to_hg19: bool,
    pub disable_sequence_dictionary_validation: bool,
    pub tool_header_lines: Vec<String>,
    /// the input as given on the command line, for messages
    pub variant_path: String,
}

impl Default for FuncoArgs {
    fn default() -> FuncoArgs {
        FuncoArgs {
            ref_version: String::new(),
            data_sources: Vec::new(),
            reference: PathBuf::new(),
            output_format: OutputFormat::Vcf,
            mode: Mode::Canonical,
            transcript_list: Vec::new(),
            annotation_defaults: Vec::new(),
            annotation_overrides: Vec::new(),
            exclude_fields: Vec::new(),
            remove_filtered_variants: false,
            five_prime_flank: 5000,
            three_prime_flank: 0,
            splice_site_window: 2,
            prefer_mane: false,
            custom_variant_classification_order: None,
            reannotate_vcf: false,
            force_b37_to_hg19: false,
            disable_sequence_dictionary_validation: false,
            tool_header_lines: Vec::new(),
            variant_path: String::new(),
        }
    }
}

pub struct Summary {
    pub records: usize,
    pub written: usize,
    pub only_igrs: bool,
}

fn user(m: String) -> FErr {
    FErr::Fatal(format!("A USER ERROR has occurred: {m}"))
}

/// `FuncotatorEngine.splitAnnotationArgsIntoMap`
pub fn split_annotation_args(args: &[String]) -> FRes<Vec<(String, String)>> {
    let mut map: Vec<(String, String)> = Vec::new();
    for s in args {
        // ParsingUtils.split drops nothing; a trailing empty token is kept only when it is not the last
        let mut parts: Vec<&str> = s.split(':').collect();
        if parts.len() > 1 && parts.last() == Some(&"") {
            parts.pop();
        }
        if parts.len() != 2 {
            return Err(user(format!("Bad input: Argument annotation incorrectly formatted: {s}")));
        }
        match map.iter_mut().find(|(k, _)| k == parts[0]) {
            Some(e) => e.1 = parts[1].to_string(),
            None => map.push((parts[0].to_string(), parts[1].to_string())),
        }
    }
    Ok(map)
}

/// `FuncotatorEngine.processTranscriptList`
fn process_transcript_list(raw: &[String]) -> HashSet<String> {
    let set: HashSet<String> = raw.iter().cloned().collect();
    if set.len() == 1 {
        if let Ok(text) = std::fs::read_to_string(&raw[0]) {
            return text.lines().map(|l| l.to_string()).collect();
        }
        eprintln!("WARN  FuncotatorEngine - Could not open transcript selection list as a file.  Using it as a singleton list of transcript IDs: [{}]", raw[0]);
    }
    set
}

/// `FuncotationMap`: transcript id to its funcotations, both in insertion order, equal funcotations kept once.
#[derive(Default)]
pub struct FuncotationMap {
    pub entries: Vec<(String, Vec<Funcotation>)>,
}

impl FuncotationMap {
    pub(crate) fn add(&mut self, tx: &str, funcotations: Vec<Funcotation>) {
        let at = match self.entries.iter().position(|(t, _)| t == tx) {
            Some(i) => i,
            None => {
                self.entries.push((tx.to_string(), Vec::new()));
                self.entries.len() - 1
            }
        };
        for f in funcotations {
            if !self.entries[at].1.contains(&f) {
                self.entries[at].1.push(f);
            }
        }
    }
}

/// The contig lines of a VCF header as (name, length, md5).
fn header_dict(meta_lines: &[String]) -> Vec<(String, i64, Option<String>)> {
    let attr = |l: &str, k: &str| -> Option<String> {
        let at = l.find(&format!("{k}="))? + k.len() + 1;
        let rest = &l[at..];
        Some(rest[..rest.find([',', '>']).unwrap_or(rest.len())].to_string())
    };
    meta_lines
        .iter()
        .filter(|l| l.starts_with("##contig=<"))
        .filter_map(|l| {
            let body = &l["##contig=<".len()..];
            Some((attr(body, "ID")?, attr(body, "length").and_then(|x| x.parse().ok()).unwrap_or(0), attr(body, "md5")))
        })
        .collect()
}

pub fn run(input: &VcfFile, traversed: &dyn Fn(usize) -> bool, a: &FuncoArgs, output: &Path) -> FRes<Summary> {
    let dict = header_dict(&input.header.meta_lines);
    if !a.disable_sequence_dictionary_validation && dict.is_empty() {
        return Err(user(
            "Bad input: Funcotator by default requires that the variant input have a sequence dictionary in its header. To disable this safety check, use argument --disable-sequence-dictionary-validation".to_string(),
        ));
    }
    let mut fasta = Fasta::open(&a.reference)?;
    if !a.disable_sequence_dictionary_validation {
        // SequenceDictionaryUtils.validateDictionaries(reference, variants, requireSuperset = true, checkContigOrdering = false)
        if let Some(d) = dict.iter().find(|d| fasta.length(&d.0).is_some_and(|l| l != d.1 && d.1 != 0)) {
            return Err(user(format!("Input files Reference and Driving Variants have incompatible contigs: Found contigs with the same name but different lengths:\n  contig Reference = {} / {}\n  contig Driving Variants = {} / {}.", d.0, fasta.length(&d.0).unwrap_or(0), d.0, d.1)));
        }
        if !dict.iter().any(|d| fasta.length(&d.0).is_some()) {
            return Err(user("Input files Reference and Driving Variants have incompatible contigs: No overlapping contigs found.".to_string()));
        }
        let missing: Vec<&str> = dict.iter().filter(|d| fasta.length(&d.0).is_none()).map(|d| d.0.as_str()).collect();
        if !missing.is_empty() {
            return Err(user(format!("Input files Reference and Driving Variants have incompatible contigs: Dictionary Reference is missing contigs found in dictionary Driving Variants.  Missing contigs: \n {}", missing.join(", "))));
        }
    }
    let user_transcripts = process_transcript_list(&a.transcript_list);
    let defaults = split_annotation_args(&a.annotation_defaults)?;
    let overrides = split_annotation_args(&a.annotation_overrides)?;
    if !a.reannotate_vcf && input.header.meta_lines.iter().any(|l| l.starts_with("##Funcotator Version=")) {
        return Err(user(format!("Bad input: Given VCF {} has already been annotated!", a.variant_path)));
    }
    let mut dirs = a.data_sources.clone();
    dirs.sort_by(|x, y| m2_tools::vcfrt::java_cmp(x, y));
    // FuncotatorUtils.setVariantClassificationCustomSeverity
    let mut severities: Vec<(Vc, i32)> = Vec::new();
    if let Some(file) = &a.custom_variant_classification_order {
        if !Path::new(file).exists() {
            return Err(user(format!("Custom severity file does not exist: {file}")));
        }
        let text = std::fs::read(file).map_err(|e| user(format!("Could not read from custom Variant Classification file: {file}: {e}")))?;
        let text = String::from_utf8_lossy(&text);
        let mut lines: Vec<&str> = text.split('\n').map(|l| l.strip_suffix('\r').unwrap_or(l)).collect();
        if lines.last() == Some(&"") {
            lines.pop();
        }
        // the line number of the messages does not count empty lines
        let mut line_num = 1;
        for line in lines.into_iter().filter(|l| !l.is_empty()) {
            let f: Vec<&str> = line.split('\t').collect();
            if f.len() != 2 {
                return Err(user(format!("Unknown file is malformed: {file}:{line_num} has {} fields!  Each TSV line must have 2 fields!", f.len())));
            }
            let sev: i32 = f[1].parse().map_err(|_| user(format!("Unknown file is malformed: {file}:{line_num}: severity is not an integer  ({})!  Custom severities must be integer values!", f[1])))?;
            let vc = Vc::from_name(f[0]).ok_or_else(|| user(format!("Unknown file is malformed: {file}:{line_num}: invalid/unknown variant classification specified (possible typo): {}", f[0])))?;
            severities.push((vc, sev));
            line_num += 1;
        }
    }
    let fargs = FactoryArgs { mode: a.mode, user_transcripts, five_prime_flank: a.five_prime_flank, three_prime_flank: a.three_prime_flank, splice_site_window: a.splice_site_window, prefer_mane: a.prefer_mane, severities, overrides: overrides.clone() };
    let mut factories = datasources::load(&a.ref_version, &dirs, &fargs)?;
    // determineReferenceAndDatasourceCompatibility
    let input_is_b37 = datasources::is_b37(&dict);
    let convert_to_hg19 = a.force_b37_to_hg19 || (a.ref_version == "hg19" && input_is_b37);
    if convert_to_hg19 {
        eprintln!("WARN  FuncotatorEngine - WARNING: You are using B37 as a reference.  Funcotator will convert your variants to GRCh37, and this will be fine in the vast majority of cases.  There MAY be some errors (e.g. in the Y chromosome, but possibly in other places as well) due to changes between the two references.");
    }
    let revert_to_b37 = convert_to_hg19 && input_is_b37;

    // getUnaccountedForAnnotations
    let unaccounted = |map: &[(String, String)], factories: &[Factory]| -> Vec<(String, String)> { map.iter().filter(|(k, _)| !factories.iter().any(|f| f.supported_fields().contains(k))).cloned().collect() };
    let mut manual: Vec<(String, String)> = unaccounted(&defaults, &factories);
    for (k, v) in unaccounted(&overrides, &factories) {
        match manual.iter_mut().find(|(n, _)| *n == k) {
            Some(e) => e.1 = v,
            None => manual.push((k, v)),
        }
    }
    enum Renderer {
        Vcf(VcfRenderer),
        Maf(Box<crate::maf_out::MafRenderer>),
    }
    let mut renderer = match a.output_format {
        OutputFormat::Vcf => Renderer::Vcf(VcfRenderer::new(input, &factories, manual, &a.exclude_fields, &a.tool_header_lines, output)?),
        OutputFormat::Maf => Renderer::Maf(Box::new(crate::maf_out::MafRenderer::new(input, &factories, unaccounted(&defaults, &factories), unaccounted(&overrides, &factories), &a.exclude_fields, &a.tool_header_lines, &a.ref_version, output)?)),
    };
    // the INFO lines of the input header, in its order: the fields of the funcotations of the input VCF
    let header_info: Vec<String> = input.header.meta_lines.iter().filter_map(|l| l.strip_prefix("##INFO=<ID=")).map(|r| r[..r.find([',', '>']).unwrap_or(r.len())].to_string()).fold(Vec::new(), |mut acc, k| {
        if !acc.contains(&k) {
            acc.push(k);
        }
        acc
    });
    let info_keys: HashSet<&str> = input.header.info.keys().map(|k| k.as_str()).collect();
    let mut summary = Summary { records: 0, written: 0, only_igrs: true };
    for (i, r) in input.records.iter().enumerate() {
        if !traversed(i) {
            continue;
        }
        summary.records += 1;
        if a.remove_filtered_variants && !matches!(r.cols[6].as_str(), "." | "PASS") {
            continue;
        }
        let contig = if convert_to_hg19 { datasources::b37_to_hg19(&r.contig) } else { r.contig.clone() };
        let ref_contig = if convert_to_hg19 { datasources::hg19_to_b37(&contig) } else { contig.clone() };
        let end = m2_tools::vcfio::record_end(r.pos, r.reference(), &r.cols[7]);
        let v = Var { contig, ref_contig: ref_contig.clone(), start: r.pos, end, ref_allele: r.reference().to_string(), alts: r.alt_alleles().to_vec() };
        let mut reference = RefCtx { fasta: &mut fasta, contig: &ref_contig, start: v.start, end: v.end };

        // FuncotatorEngine.createFuncotationMapForVariant
        let mut gencode: Vec<GencodeFuncotation> = Vec::new();
        for f in factories.iter_mut().filter(|f| f.is_gencode()) {
            gencode.extend(f.create_gencode(&v, &mut reference)?);
        }
        if gencode.iter().any(|g| g.variant_classification != Some(Vc::Igr)) {
            summary.only_igrs = false;
        }
        for (x, g) in gencode.iter().enumerate() {
            if gencode[..x].contains(g) {
                return Err(FErr::Fatal(format!(
                    "java.lang.IllegalArgumentException: Duplicate transcript ID entries were found in input: {}",
                    gencode.iter().map(|g| g.annotation_transcript.clone().unwrap_or_else(|| "null".to_string())).collect::<Vec<_>>().join(",")
                )));
            }
        }
        let mut map = FuncotationMap::default();
        for g in &gencode {
            let tx = g.annotation_transcript.clone().unwrap_or_default();
            map.add(&tx, vec![Funcotation::Gencode(Box::new(g.clone()))]);
        }
        for f in factories.iter_mut().filter(|f| !f.is_gencode()) {
            for t in 0..map.entries.len() {
                let created = {
                    let gs: Vec<&GencodeFuncotation> = map.entries[t]
                        .1
                        .iter()
                        .filter_map(|x| match x {
                            Funcotation::Gencode(g) => Some(g.as_ref()),
                            _ => None,
                        })
                        .collect();
                    f.create(&v, &gs)?
                };
                let tx = map.entries[t].0.clone();
                map.add(&tx, created);
            }
        }
        // the funcotations of the input VCF are not written to a VCF; their check is
        let missing: Vec<&str> = r.info.iter().map(|(k, _)| k.as_str()).filter(|k| !info_keys.contains(k)).collect();
        if !missing.is_empty() && !map.entries.is_empty() {
            return Err(user(format!(
                "Not all attributes in the variant context appear in the metadata: {} .... Please add these attributes to the input metadata (e.g. VCF Header).",
                missing.join(", ")
            )));
        }
        // FuncotatorUtils.createFuncotations(variant, inputMetadata, "INPUT_VCF")
        let input_values: Vec<String> = header_info
            .iter()
            .map(|k| match r.info.iter().find(|(n, _)| n == k) {
                None => String::new(),
                Some((_, None)) => "true".to_string(),
                Some((_, Some(val))) if val.contains(',') => format!("[{}]", val.split(',').collect::<Vec<_>>().join(", ")),
                Some((_, Some(val))) => val.clone(),
            })
            .collect();
        for t in 0..map.entries.len() {
            let mut created = Vec::with_capacity(v.alts.len());
            for alt in &v.alts {
                created.push(Funcotation::Table(crate::funcotation::TableFuncotation::create(&header_info, &input_values, alt, "INPUT_VCF")?));
            }
            let tx = map.entries[t].0.clone();
            map.add(&tx, created);
        }
        let out_contig = if revert_to_b37 { datasources::hg19_to_b37(&v.contig) } else { v.contig.clone() };
        match &mut renderer {
            Renderer::Vcf(w) => w.write(r, &input.header.samples, &out_contig, &v, &map)?,
            Renderer::Maf(w) => w.write(r, &v, &mut map)?,
        }
        summary.written += 1;
    }
    match &mut renderer {
        Renderer::Vcf(w) => w.finish()?,
        Renderer::Maf(w) => w.finish()?,
    }
    if summary.only_igrs {
        eprintln!("WARN  Funcotator - Only IGRs were produced for this dataset.  This STRONGLY indicates that this run was misconfigured. You MUST check your data sources to make sure they are correct for these data.");
    }
    Ok(summary)
}
