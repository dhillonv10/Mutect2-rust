//! Force-calling (`--alleles`): the given-alleles side of `Mutect2Engine.callRegion` and
//! `SomaticGenotypingEngine.callMutations` (GATK 4.6.1.0).

use crate::allele::VAllele;
use crate::resources::VcfSites;
use crate::vcutils;
use m2_core::haplotype::{would_be_symbolic_allele, Event};
use m2_core::types::Loc;

/// The `givenAlleles` of `Mutect2Engine.callRegion`:
///
/// ```java
/// featureContext.getValues(MTAC.alleles).stream()
///     .filter(vc -> MTAC.forceCallFiltered || vc.isNotFiltered())
///     .flatMap(vc -> GATKVariantContextUtils.splitVariantContextToEvents(vc, false, BEST_MATCH_TO_ORIGINAL, false).stream())
/// ```
///
/// `padded_span` is the padded span of the ORIGINAL assembly region (the `FeatureContext` interval of an
/// `AssemblyRegionWalker`); records overlapping it are taken in file order. A monomorphic record (ALT `.`) yields
/// no event (but still makes its loci active). Events whose alleles htsjdk/GATK would refuse (`Allele.create`
/// on an empty allele after right-trimming, identical ref and alt) abort a GATK run; here they are skipped.
pub fn given_alleles_for_region(alleles: &VcfSites, force_call_filtered: bool, padded_span: Loc) -> Vec<Event> {
    let mut out = Vec::new();
    for rec in alleles.records_overlapping(padded_span.tid, padded_span.start, padded_span.end).iter() {
        if rec.filtered && !force_call_filtered { continue; }
        split_variant_context_to_events(padded_span.tid, rec.start, rec.ref_allele, rec.alt_alleles, &mut out);
    }
    out
}

/// `GATKVariantContextUtils.splitVariantContextToEvents(vc, trimLeft = false, ..)`: a biallelic record is taken as
/// is, a multi-allelic one is split into one record per ALT whose alleles are right-trimmed (`trimAlleles(vc,
/// false, true)`); `new Event(..)` then right-trims to the minimal representation in both cases.
pub fn split_variant_context_to_events(tid: i32, start: i64, ref_allele: &[u8], alt_alleles: &[Vec<u8>], out: &mut Vec<Event>) {
    let usable = |r: &[u8], a: &[u8]| -> bool {
        if r.is_empty() || a.is_empty() || r == a { return false; }
        if a.len() == 1 || r.len() == 1 || would_be_symbolic_allele(a) { return true; }
        // `Event.makeMinimalRepresentation` strips the common suffix without keeping a base; an allele that is a
        // suffix of the other would become empty (Java: IllegalArgumentException)
        let mut k = 0;
        let m = r.len().min(a.len());
        while k < m && r[r.len() - 1 - k] == a[a.len() - 1 - k] { k += 1; }
        k < m
    };
    if alt_alleles.len() == 1 {
        if usable(ref_allele, &alt_alleles[0]) { out.push(Event::new(tid, start, ref_allele, &alt_alleles[0])); }
        return;
    }
    for alt in alt_alleles {
        if ref_allele == alt.as_slice() { continue; }
        // NOTE: a `*` or symbolic ALT is not left alone: `trimAlleles` normalizes the remaining sequences, i.e. the
        // reference allele by itself, which is right-trimmed down to its first base (`T...A -> *` becomes `T -> *`,
        // no longer an indel for `AssemblyRegionTrimmer`).
        let (trimmed, new_start) = vcutils::trim_alleles(&[VAllele::reference(ref_allele), VAllele::alt(alt)], start, false, true);
        if usable(&trimmed[0].bases, &trimmed[1].bases) { out.push(Event::new(tid, new_start, &trimmed[0].bases, &trimmed[1].bases)); }
    }
}

/// `AssemblyBasedCallerUtils.allelesAreConsistent(ref1, alt1, ref2, alt2)`: could two alleles from different
/// variant contexts (possibly with different reference alleles) be the same? One must be a prefix of the other
/// and the length change must be equal. NOTE: positions are not compared (GATK does not either).
fn alleles_are_consistent(ref1: &[u8], alt1: &[u8], ref2: &[u8], alt2: &[u8]) -> bool {
    let symbolic = |a: &[u8]| would_be_symbolic_allele(a);
    if symbolic(alt1) || symbolic(alt2) { return false; }
    let size_diff1 = alt1.len() as i64 - ref1.len() as i64;
    let size_diff2 = alt2.len() as i64 - ref2.len() as i64;
    size_diff1 == size_diff2 && if alt1.len() < alt2.len() { alt1 == &alt2[..alt1.len()] } else { alt2 == &alt1[..alt2.len()] }
}

/// `AssemblyBasedCallerUtils.allelesConsistentWithGivenAlleles(givenAlleles, mergedVC)`: per alternate allele
/// of the merged context (`alt_alleles`, with reference allele `ref_allele`), is it forced?
pub fn alleles_consistent_with_given_alleles(given_alleles: &[Event], ref_allele: &[u8], alt_alleles: &[&VAllele]) -> Vec<bool> {
    alt_alleles.iter().map(|a| given_alleles.iter().any(|ga| alleles_are_consistent(&ga.ref_allele, &ga.alt_allele, ref_allele, &a.bases))).collect()
}

#[cfg(test)]
mod span_del_tests {
    use super::*;

    /// Regression (found with `--alleles very-small-gnomad.vcf` on NA12878 20:10036000-10039000): GATK's
    /// `splitVariantContextToBiallelics` right-trims the reference allele of a multi-allelic record's `*`
    /// (or symbolic) alternative to one base, so the event is not an indel and gets SNP padding in
    /// `AssemblyRegionTrimmer`. A biallelic record is not trimmed.
    #[test]
    fn span_del_of_multiallelic_record_is_trimmed_to_one_reference_base() {
        let mut out = Vec::new();
        split_variant_context_to_events(0, 10037110, b"TGATAGATAGATAGATGATA", &[b"TGATAGATAGATGATA".to_vec(), b"*".to_vec()], &mut out);
        assert_eq!(out.len(), 2);
        assert_eq!((out[0].start, out[0].ref_allele.as_slice(), out[0].alt_allele.as_slice()), (10037110, b"TGATA".as_slice(), b"T".as_slice()));
        assert_eq!((out[1].start, out[1].ref_allele.as_slice(), out[1].alt_allele.as_slice()), (10037110, b"T".as_slice(), b"*".as_slice()));
        assert!(!out[1].is_indel());

        let mut out = Vec::new();
        split_variant_context_to_events(0, 100, b"TGATA", &[b"*".to_vec()], &mut out);
        assert_eq!((out[0].ref_allele.as_slice(), out[0].alt_allele.as_slice()), (b"TGATA".as_slice(), b"*".as_slice()));
    }
}
