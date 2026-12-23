//! Output record model: the subset of htsjdk `VariantContext` / `Genotype` that Mutect2 produces.

use crate::allele::VAllele;
use std::collections::BTreeMap;

/// An INFO or FORMAT value, typed the way GATK stores it (which decides how `VCFEncoder` prints it).
#[derive(Clone, Debug, PartialEq)]
pub enum Value {
    /// `Boolean.TRUE` (INFO flag)
    Flag,
    Int(i64),
    Ints(Vec<i32>),
    Double(f64),
    Doubles(Vec<f64>),
    Str(String),
    /// Java `null` (printed as `.`)
    Missing,
}

/// One sample column.
#[derive(Clone, Debug, PartialEq)]
pub struct Genotype {
    /// allele indices into `VariantRecord::alleles` (tumor: every emitted allele; normal: `[0, 0]`)
    pub alleles: Vec<usize>,
    pub phased: bool,
    /// AD (`GenotypeBuilder.AD`)
    pub ad: Option<Vec<i32>>,
    /// DP (`GenotypeBuilder.DP`)
    pub dp: Option<i32>,
    /// extended attributes (AF, F1R2, F2R1, FAD, SB, PGT, PID, PS)
    pub attributes: BTreeMap<String, Value>,
}

/// One VCF record (`VariantContext`), alleles with the reference first.
#[derive(Clone, Debug, PartialEq)]
pub struct VariantRecord {
    pub tid: i32,
    /// 1-based start
    pub start: i64,
    /// `start + ref.len() - 1`
    pub end: i64,
    pub alleles: Vec<VAllele>,
    /// INFO attributes (sorted by key, as the VCF encoder writes them)
    pub info: BTreeMap<String, Value>,
    /// one genotype per sample, in sample-index order
    pub genotypes: Vec<Genotype>,
}

impl VariantRecord {
    pub fn reference(&self) -> &VAllele { &self.alleles[0] }
    pub fn alternate_alleles(&self) -> &[VAllele] { &self.alleles[1..] }
    /// htsjdk `VariantContext.isIndel()`: every alternate allele is of type INDEL (length differs from the
    /// reference; `*` counts as a length-1 allele, symbolic alleles make the record SYMBOLIC/MIXED).
    pub fn is_indel(&self) -> bool {
        let r = self.alleles[0].len();
        self.alleles.len() > 1 && self.alleles[1..].iter().all(|a| !a.is_symbolic() && a.len() != r)
    }
}
