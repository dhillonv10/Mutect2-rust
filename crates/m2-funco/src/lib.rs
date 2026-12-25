//! Port of GATK 4.6.1.0 `Funcotator` (`org.broadinstitute.hellbender.tools.funcotator`): functional annotation of
//! a VCF from a directory of data sources (GENCODE GTF + transcript FASTA, simple / locatable XSV tables, VCFs),
//! written as a VCF with a `FUNCOTATION` INFO field or as a MAF.
//!
//! The modules follow the Java classes: `gtf` (`GencodeGtfCodec`), `gencode` (`GencodeFuncotationFactory`,
//! `FuncotatorUtils`, `ProteinChangeInfo`, `TranscriptSelectionMode`), `xsv` and `vcfds` (the other factories),
//! `datasources` (`DataSourceUtils`), `engine` (`FuncotatorEngine`), `vcf_out` / `maf_out` (the renderers).

pub mod aa;
pub mod cosmic;
pub mod datasources;
pub mod engine;
pub mod fasta;
pub mod funcotation;
pub mod gencode;
pub mod gtf;
pub mod maf_out;
pub mod maf_tables;
pub mod props;
pub mod sqlite;
pub mod variant;
pub mod vcf_out;
pub mod vcfds;
pub mod xsv;

/// An error of the tool. `Tcs` is `FuncotatorUtils.TranscriptCodingSequenceException`, which the GENCODE factory
/// catches per transcript (the funcotation becomes `COULD_NOT_DETERMINE`); everything else stops the run, as an
/// uncaught Java exception does.
#[derive(Debug)]
pub enum FErr {
    Tcs(String),
    Fatal(String),
}

impl std::fmt::Display for FErr {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            FErr::Tcs(m) | FErr::Fatal(m) => f.write_str(m),
        }
    }
}

impl std::error::Error for FErr {}

impl From<String> for FErr {
    fn from(m: String) -> FErr {
        FErr::Fatal(m)
    }
}
impl From<&str> for FErr {
    fn from(m: &str) -> FErr {
        FErr::Fatal(m.to_string())
    }
}
impl From<std::io::Error> for FErr {
    fn from(e: std::io::Error) -> FErr {
        FErr::Fatal(e.to_string())
    }
}

pub type FRes<T> = Result<T, FErr>;

/// Java `String.substring(a, b)`; out of range is the uncaught `StringIndexOutOfBoundsException`.
pub(crate) fn sub(s: &str, a: i64, b: i64) -> FRes<&str> {
    if a < 0 || b < a || b > s.len() as i64 {
        return Err(FErr::Fatal(format!("java.lang.StringIndexOutOfBoundsException: begin {a}, end {b}, length {}", s.len())));
    }
    Ok(&s[a as usize..b as usize])
}

/// Java `String.substring(a)`
pub(crate) fn sub_from(s: &str, a: i64) -> FRes<&str> {
    sub(s, a, s.len() as i64)
}
