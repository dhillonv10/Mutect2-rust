//! VCF and `.stats` output, byte-compatible with what GATK 4.6.1.0 Mutect2 writes through htsjdk
//! (`VCFEncoder`, `VCFWriter.writeHeader`, `MutectStats.writeToFile`).

use crate::javafmt::format_vcf_double;
use crate::params::GenotypingContext;
use crate::record::{Value, VariantRecord};
use m2_core::types::SeqDict;
use std::cmp::Ordering;
use std::collections::BTreeSet;
use std::io::{self, Write};
use std::path::Path;

/// The ##FORMAT / ##INFO / ##MutectVersion / ##filtering_status / ##source lines of a GATK 4.6.1.0 Mutect2
/// header (`Mutect2Engine.writeHeader`), verbatim.
pub const STATIC_HEADER_LINES: &[&str] = &[
    r##"##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for the ref and alt alleles in the order listed">"##,
    r##"##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele fractions of alternate alleles in the tumor">"##,
    r##"##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth (reads with MQ=255 or with bad mates are filtered)">"##,
    r##"##FORMAT=<ID=F1R2,Number=R,Type=Integer,Description="Count of reads in F1R2 pair orientation supporting each allele">"##,
    r##"##FORMAT=<ID=F2R1,Number=R,Type=Integer,Description="Count of reads in F2R1 pair orientation supporting each allele">"##,
    r##"##FORMAT=<ID=FAD,Number=R,Type=Integer,Description="Count of fragments supporting each allele.">"##,
    r##"##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">"##,
    r##"##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">"##,
    r##"##FORMAT=<ID=PGT,Number=1,Type=String,Description="Physical phasing haplotype information, describing how the alternate alleles are phased in relation to one another; will always be heterozygous and is not intended to describe called alleles">"##,
    r##"##FORMAT=<ID=PID,Number=1,Type=String,Description="Physical phasing ID information, where each unique ID within a given sample (but not across samples) connects records within a phasing group">"##,
    r##"##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Normalized, Phred-scaled likelihoods for genotypes as defined in the VCF specification">"##,
    r##"##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phasing set (typically the position of the first variant in the set)">"##,
    r##"##FORMAT=<ID=SB,Number=4,Type=Integer,Description="Per-sample component statistics which comprise the Fisher's Exact Test to detect strand bias.">"##,
    r##"##INFO=<ID=AS_SB_TABLE,Number=1,Type=String,Description="Allele-specific forward/reverse read counts for strand bias tests. Includes the reference and alleles separated by |.">"##,
    r##"##INFO=<ID=AS_UNIQ_ALT_READ_COUNT,Number=A,Type=Integer,Description="Number of reads with unique start and mate end positions for each alt at a variant site">"##,
    r##"##INFO=<ID=CONTQ,Number=1,Type=Float,Description="Phred-scaled qualities that alt allele are not due to contamination">"##,
    r##"##INFO=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth; some reads may have been filtered">"##,
    r##"##INFO=<ID=ECNT,Number=1,Type=Integer,Description="Number of potential somatic events in the assembly region">"##,
    r##"##INFO=<ID=ECNTH,Number=A,Type=Integer,Description="Number of somatic events in best supporting haplotype for each alt allele">"##,
    r##"##INFO=<ID=GERMQ,Number=1,Type=Integer,Description="Phred-scaled quality that alt alleles are not germline variants">"##,
    r##"##INFO=<ID=MBQ,Number=R,Type=Integer,Description="median base quality by allele">"##,
    r##"##INFO=<ID=MFRL,Number=R,Type=Integer,Description="median fragment length by allele">"##,
    r##"##INFO=<ID=MMQ,Number=R,Type=Integer,Description="median mapping quality by allele">"##,
    r##"##INFO=<ID=MPOS,Number=A,Type=Integer,Description="median distance from end of read">"##,
    r##"##INFO=<ID=NALOD,Number=A,Type=Float,Description="Log 10 odds of artifact in normal with same allele fraction as tumor">"##,
    r##"##INFO=<ID=NCount,Number=1,Type=Integer,Description="Count of N bases in the pileup">"##,
    r##"##INFO=<ID=NLOD,Number=A,Type=Float,Description="Normal log 10 likelihood ratio of diploid het or hom alt genotypes">"##,
    r##"##INFO=<ID=OCM,Number=1,Type=Integer,Description="Number of alt reads whose original alignment doesn't match the current contig.">"##,
    r##"##INFO=<ID=PON,Number=0,Type=Flag,Description="site found in panel of normals">"##,
    r##"##INFO=<ID=POPAF,Number=A,Type=Float,Description="negative log 10 population allele frequencies of alt alleles">"##,
    r##"##INFO=<ID=ROQ,Number=1,Type=Float,Description="Phred-scaled qualities that alt allele are not due to read orientation artifact">"##,
    r##"##INFO=<ID=RPA,Number=R,Type=Integer,Description="Number of times tandem repeat unit is repeated, for each allele (including reference)">"##,
    r##"##INFO=<ID=RU,Number=1,Type=String,Description="Tandem repeat unit (bases)">"##,
    r##"##INFO=<ID=SEQQ,Number=1,Type=Integer,Description="Phred-scaled quality that alt alleles are not sequencing errors">"##,
    r##"##INFO=<ID=STR,Number=0,Type=Flag,Description="Variant is a short tandem repeat">"##,
    r##"##INFO=<ID=STRANDQ,Number=1,Type=Integer,Description="Phred-scaled quality of strand bias artifact">"##,
    r##"##INFO=<ID=STRQ,Number=1,Type=Integer,Description="Phred-scaled quality that alt alleles in STRs are not polymerase slippage errors">"##,
    r##"##INFO=<ID=TLOD,Number=A,Type=Float,Description="Log 10 likelihood ratio score of variant existing versus not existing">"##,
    r##"##MutectVersion=2.2"##,
    r##"##filtering_status=Warning: unfiltered Mutect 2 calls.  Please run FilterMutectCalls to remove false positives."##,
    r##"##source=Mutect2"##
];

/// All header lines (without the `#CHROM` line) in htsjdk's order: `##fileformat` first, then the metadata
/// lines sorted as `VCFHeader.getMetaDataInSortedOrder` does (string order; contig lines in dictionary order).
///
/// `contig_assemblies[tid]` is the `AS` attribute of the BAM `@SQ` line (GATK copies it to `assembly=`), if any.
/// `command_line`, if given, is written as `##GATKCommandLine=<ID=Mutect2,CommandLine="...">`-style line verbatim.
pub fn header_lines(seq_dict: &SeqDict, contig_assemblies: Option<&[Option<String>]>, samples: &[String], is_normal: &[bool], extra_lines: &[String]) -> Vec<String> {
    header_lines_with(STATIC_HEADER_LINES, seq_dict, contig_assemblies, samples, is_normal, extra_lines)
}

/// `--add-output-vcf-command-line false`: GATK then writes neither the command-line line nor `##source`.
pub static OMIT_SOURCE_LINE: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

/// [`header_lines`] with another set of `##FORMAT` / `##INFO` / ... lines (a non-default annotation set).
pub fn header_lines_with(static_lines: &[&str], seq_dict: &SeqDict, contig_assemblies: Option<&[Option<String>]>, samples: &[String], is_normal: &[bool], extra_lines: &[String]) -> Vec<String> {
    enum L { Plain(String), Contig(usize, String) }
    let omit_source = OMIT_SOURCE_LINE.load(std::sync::atomic::Ordering::Relaxed);
    let mut lines: Vec<L> = static_lines.iter().filter(|s| !(omit_source && s.starts_with("##source="))).map(|s| L::Plain(s.to_string())).collect();
    for (i, name) in seq_dict.names.iter().enumerate() {
        let mut s = format!("##contig=<ID={},length={}", name, seq_dict.lengths[i]);
        if let Some(Some(a)) = contig_assemblies.map(|c| c.get(i).cloned().flatten()) {
            s.push_str(&format!(",assembly={a}"));
        }
        s.push('>');
        lines.push(L::Contig(i, s));
    }
    for (s, name) in samples.iter().enumerate() {
        lines.push(L::Plain(format!("##{}={}", if is_normal[s] { "normal_sample" } else { "tumor_sample" }, name)));
    }
    for e in extra_lines {
        lines.push(L::Plain(e.clone()));
    }
    lines.sort_by(|a, b| match (a, b) {
        (L::Contig(i, _), L::Contig(j, _)) => i.cmp(j),
        (L::Plain(x), L::Plain(y)) | (L::Plain(x), L::Contig(_, y)) | (L::Contig(_, x), L::Plain(y)) => {
            // Java String.compareTo (UTF-16 code units; identical to byte order for ASCII)
            let o = x.encode_utf16().cmp(y.encode_utf16());
            if o == Ordering::Equal { Ordering::Equal } else { o }
        }
    });
    let mut out = vec!["##fileformat=VCFv4.2".to_string()];
    let mut seen = BTreeSet::new();
    for l in lines {
        let s = match l { L::Plain(s) | L::Contig(_, s) => s };
        if seen.insert(s.clone()) {
            out.push(s);
        }
    }
    out
}

/// htsjdk `VCFEncoder.formatVCFField`; `None` for a value that is not written (never produced here).
pub fn format_value(v: &Value) -> String {
    fn join<T>(xs: &[T], f: impl Fn(&T) -> String) -> String {
        if xs.is_empty() { ".".to_string() } else { xs.iter().map(f).collect::<Vec<_>>().join(",") }
    }
    match v {
        Value::Flag => String::new(),
        Value::Int(i) => i.to_string(),
        Value::Ints(xs) => join(xs, |x| x.to_string()),
        Value::Double(d) => format_vcf_double(*d),
        Value::Doubles(xs) => join(xs, |x| format_vcf_double(*x)),
        Value::Str(s) => s.clone(),
        Value::Missing => ".".to_string(),
    }
}

/// htsjdk `VCFEncoder.write(vcfOutput, context)`: one record line without the trailing newline.
pub fn format_record(rec: &VariantRecord, contig_name: &str) -> String {
    let mut s = String::with_capacity(256);
    s.push_str(contig_name);
    s.push('\t');
    s.push_str(&rec.start.to_string());
    // ID, REF
    s.push_str("\t.\t");
    s.push_str(&rec.alleles[0].display());
    s.push('\t');
    if rec.alleles.len() > 1 {
        for (i, a) in rec.alleles[1..].iter().enumerate() {
            if i > 0 {
                s.push(',');
            }
            s.push_str(&a.display());
        }
    } else {
        s.push('.');
    }
    // QUAL (no log10PError) and FILTER (filters never applied)
    s.push_str("\t.\t.\t");
    // INFO: TreeMap order
    if rec.info.is_empty() {
        s.push('.');
    } else {
        for (i, (k, v)) in rec.info.iter().enumerate() {
            if i > 0 {
                s.push(';');
            }
            s.push_str(k);
            let val = format_value(v);
            if !val.is_empty() {
                s.push('=');
                s.push_str(&val);
            }
        }
    }
    // FORMAT: VariantContext.calcVCFGenotypeKeys - GT first, then the other keys sorted
    let mut keys: BTreeSet<&str> = BTreeSet::new();
    for g in &rec.genotypes {
        keys.extend(g.attributes.keys().map(|k| k.as_str()));
        if g.dp.is_some() {
            keys.insert("DP");
        }
        if g.ad.is_some() {
            keys.insert("AD");
        }
    }
    if rec.genotypes.is_empty() {
        return s;
    }
    s.push_str("\tGT");
    for k in &keys {
        s.push(':');
        s.push_str(k);
    }
    for g in &rec.genotypes {
        // AllelePseudoDepth values that depend on the records written before (see `ann_ext::resolve_apd`)
        let apd = crate::ann_ext::resolve_apd(g);
        s.push('\t');
        // writeGtField
        for (i, a) in g.alleles.iter().enumerate() {
            if i > 0 {
                s.push(if g.phased { '|' } else { '/' });
            }
            s.push_str(&a.to_string());
        }
        let mut attrs: Vec<String> = keys
            .iter()
            .map(|&k| match k {
                "AD" => g.ad.as_ref().map_or(".".to_string(), |ad| format_value(&Value::Ints(ad.clone()))),
                "DP" => g.dp.map_or(".".to_string(), |d| d.to_string()),
                "DD" if apd.is_some() => apd.as_ref().unwrap().0.clone(),
                "DF" if apd.is_some() => apd.as_ref().unwrap().1.clone(),
                _ => g.attributes.get(k).map_or(".".to_string(), format_value),
            })
            .collect();
        // strip off trailing missing values
        while attrs.last().is_some_and(|a| a == ".") {
            attrs.pop();
        }
        for a in attrs {
            s.push(':');
            s.push_str(&a);
        }
    }
    s
}

/// Streaming VCF writer: header at construction, then records.
pub struct VcfWriter<W: Write> {
    out: W,
    contig_names: Vec<String>,
}

impl<W: Write> VcfWriter<W> {
    /// Writes the header. `contig_assemblies` / `extra_header_lines`: see [`header_lines`].
    pub fn new(mut out: W, ctx: &GenotypingContext, contig_assemblies: Option<&[Option<String>]>, extra_header_lines: &[String]) -> io::Result<Self> {
        let lines = match &ctx.params.annotations {
            None => header_lines(&ctx.seq_dict, contig_assemblies, &ctx.samples, &ctx.is_normal, extra_header_lines),
            Some(cfg) => {
                crate::ann_ext::reset_apd_state();
                let mut st: Vec<&str> = crate::ann_header::BASE_HEADER_LINES.to_vec();
                st.extend(cfg.header_lines());
                // (the OCM line is only added by the caller for the default set)
                let extra: Vec<String> = extra_header_lines.iter().filter(|l| !l.starts_with("##INFO=<ID=OCM,") || cfg.has(crate::ann_config::Ann::OriginalAlignment)).cloned().collect();
                header_lines_with(&st, &ctx.seq_dict, contig_assemblies, &ctx.samples, &ctx.is_normal, &extra)
            }
        };
        for l in lines {
            out.write_all(l.as_bytes())?;
            out.write_all(b"\n")?;
        }
        out.write_all(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT")?;
        for s in &ctx.samples {
            out.write_all(b"\t")?;
            out.write_all(s.as_bytes())?;
        }
        out.write_all(b"\n")?;
        Ok(VcfWriter { out, contig_names: ctx.seq_dict.names.clone() })
    }

    pub fn write_record(&mut self, rec: &VariantRecord) -> io::Result<()> {
        let line = format_record(rec, &self.contig_names[rec.tid as usize]);
        self.out.write_all(line.as_bytes())?;
        self.out.write_all(b"\n")
    }

    pub fn write_records<'a>(&mut self, recs: impl IntoIterator<Item = &'a VariantRecord>) -> io::Result<()> {
        for r in recs {
            self.write_record(r)?;
        }
        Ok(())
    }

    pub fn finish(mut self) -> io::Result<W> {
        self.out.flush()?;
        Ok(self.out)
    }
}

/// `Double.toString(d)` for the non-negative integral values of the stats file.
fn java_double_to_string_integral(v: f64) -> String {
    if v < 1e7 {
        format!("{:.1}", v)
    } else {
        // computerized scientific notation: d.ddd...E<exp> with at least one fractional digit
        let s = format!("{:e}", v);
        let (m, e) = s.split_once('e').unwrap();
        let m = if m.contains('.') { m.to_string() } else { format!("{m}.0") };
        format!("{m}E{e}")
    }
}

/// `MutectStats.writeToFile`: the `<out>.vcf.stats` table with the single `callable` statistic
/// (`TraversalStats::callable_sites` of `m2-active`).
pub fn format_stats(callable_sites: u64) -> String {
    format!("statistic\tvalue\ncallable\t{}\n", java_double_to_string_integral(callable_sites as f64))
}

/// Writes [`format_stats`] to `path` (GATK names it `<output vcf>.stats`).
pub fn write_stats<P: AsRef<Path>>(path: P, callable_sites: u64) -> io::Result<()> {
    std::fs::write(path, format_stats(callable_sites))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stats_format() {
        assert_eq!(format_stats(83277), "statistic\tvalue\ncallable\t83277.0\n");
        // Double.toString(1.2345678E7), Double.toString(3.0E9)
        assert_eq!(format_stats(12345678), "statistic\tvalue\ncallable\t1.2345678E7\n");
        assert_eq!(format_stats(3_000_000_000), "statistic\tvalue\ncallable\t3.0E9\n");
        assert_eq!(format_stats(9_999_999), "statistic\tvalue\ncallable\t9999999.0\n");
    }
}
