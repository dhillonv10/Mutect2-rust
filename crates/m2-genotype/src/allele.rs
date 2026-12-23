//! Minimal stand-in for htsjdk `Allele` (bases + reference flag) as needed by the genotyping stage.

/// An allele: its bases and whether it is the reference allele. `*` (htsjdk `Allele.SPAN_DEL`) is the
/// non-reference allele with bases `b"*"`. Equality = htsjdk `Allele.equals` (bases and reference flag).
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct VAllele {
    pub bases: Vec<u8>,
    pub is_ref: bool,
}

impl VAllele {
    pub fn new(bases: &[u8], is_ref: bool) -> Self { VAllele { bases: bases.to_vec(), is_ref } }
    pub fn reference(bases: &[u8]) -> Self { Self::new(bases, true) }
    pub fn alt(bases: &[u8]) -> Self { Self::new(bases, false) }
    /// htsjdk `Allele.SPAN_DEL`
    pub fn span_del() -> Self { VAllele { bases: b"*".to_vec(), is_ref: false } }
    pub fn is_span_del(&self) -> bool { !self.is_ref && self.bases == b"*" }
    /// htsjdk `Allele.NON_REF_ALLELE` (`<NON_REF>`), the symbolic allele of reference-confidence records
    pub fn non_ref() -> Self { VAllele { bases: b"<NON_REF>".to_vec(), is_ref: false } }
    pub fn is_non_ref(&self) -> bool { !self.is_ref && self.bases == b"<NON_REF>" }
    /// htsjdk `Allele.isSymbolic()` (`<...>`, breakends); never produced by the default Mutect2 path.
    pub fn is_symbolic(&self) -> bool { m2_core::haplotype::would_be_symbolic_allele(&self.bases) }
    /// htsjdk `Allele.length()`: 0 for symbolic alleles, otherwise the number of bases (`*` has length 1).
    pub fn len(&self) -> usize { if self.is_symbolic() { 0 } else { self.bases.len() } }
    pub fn is_empty(&self) -> bool { self.len() == 0 }
    /// htsjdk `Allele.getDisplayString()`
    pub fn display(&self) -> String { String::from_utf8_lossy(&self.bases).into_owned() }
    /// htsjdk `Allele.extend(left, right)`
    pub fn extend(&self, right: &[u8]) -> VAllele {
        let mut b = self.bases.clone();
        b.extend_from_slice(right);
        VAllele { bases: b, is_ref: self.is_ref }
    }
}

impl m2_likelihood::Allele for VAllele {
    fn is_reference(&self) -> bool { self.is_ref }
}
