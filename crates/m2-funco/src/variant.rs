//! The view of a variant the factories work on, and htsjdk's `Allele` notions for alleles kept as text.

pub use m2_filter::vcf::is_symbolic;

pub const SPAN_DEL: &str = "*";

/// `Allele.length()`: 0 for symbolic alleles.
pub fn allele_len(a: &str) -> i64 {
    if is_symbolic(a) {
        0
    } else {
        a.len() as i64
    }
}

/// `Allele.getBaseString()`: empty for symbolic alleles.
pub fn base_string(a: &str) -> &str {
    if is_symbolic(a) {
        ""
    } else {
        a
    }
}

/// `ReadUtils.getBasesReverseComplement`
pub fn revcomp(s: &str) -> String {
    s.bytes()
        .rev()
        .map(|b| match b {
            b'A' | b'a' => 'T',
            b'C' | b'c' => 'G',
            b'G' | b'g' => 'C',
            b'T' | b't' => 'A',
            other => other as char,
        })
        .collect()
}

/// `VariantContext.Type` of the whole record.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum VcType {
    NoVariation,
    Snp,
    Mnp,
    Indel,
    Symbolic,
    Mixed,
}

#[derive(Clone, Debug)]
pub struct Var {
    /// the contig the data sources are asked for (hg19 name when a b37 input is converted)
    pub contig: String,
    /// the contig of the reference FASTA
    pub ref_contig: String,
    pub start: i64,
    pub end: i64,
    pub ref_allele: String,
    pub alts: Vec<String>,
}

impl Var {
    /// `VariantContext.getType()`
    pub fn vc_type(&self) -> VcType {
        let mut t: Option<VcType> = None;
        for a in &self.alts {
            let bt = if is_symbolic(a) {
                VcType::Symbolic
            } else if a.len() == self.ref_allele.len() {
                if a.len() == 1 {
                    VcType::Snp
                } else {
                    VcType::Mnp
                }
            } else {
                VcType::Indel
            };
            match t {
                None => t = Some(bt),
                Some(prev) if prev != bt => return VcType::Mixed,
                _ => {}
            }
        }
        t.unwrap_or(VcType::NoVariation)
    }

    /// `variant.toString()` is only used in messages; a short form stands in for it.
    pub fn describe(&self) -> String {
        format!("{}:{}-{} {} -> {}", self.contig, self.start, self.end, self.ref_allele, self.alts.join(","))
    }
}
