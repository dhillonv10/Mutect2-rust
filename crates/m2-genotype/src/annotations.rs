//! The annotations Mutect2 emits by default (`StandardMutectAnnotation` group), as applied by
//! `VariantAnnotatorEngine.annotateContext` to the trimmed call:
//!
//! * FORMAT: AD (`DepthPerAlleleBySample`), DP (`DepthPerSampleHC`), SB (`StrandBiasBySample`),
//!   FAD (`FragmentDepthPerAlleleBySample`), F1R2/F2R1 (`OrientationBiasReadCounts`)
//! * INFO: DP (`Coverage`), MBQ (`BaseQuality`), MFRL (`FragmentLength`), MMQ (`MappingQuality`),
//!   MPOS (`ReadPosition`), AS_SB_TABLE (`AS_StrandBiasMutectAnnotation`), STR/RU/RPA (`TandemRepeat`)

use crate::engine::Ev;
use crate::record::{Value, VariantRecord};
use crate::vcutils;
use m2_core::read_utils;
use m2_core::types::{CigarOp, Loc, Read};
use m2_likelihood::{AlleleLikelihoods, BestAllele, Fragment};
use m2_math::mathutils::{MAPPING_QUALITY_UNAVAILABLE, median_int};

use crate::allele::VAllele;

/// Likelihoods and evidence handed to the annotations. In both likelihood collections the allele order is the
/// allele order of the record and `Ev::idx` indexes the per-sample `reads` / `fragments` lists.
pub struct AnnotationData<'a> {
    /// `trimmedLikelihoodsForAnnotation` (reads x alleles)
    pub read_likelihoods: &'a AlleleLikelihoods<Ev, VAllele>,
    /// `trimmedLikelihoods` (fragments x alleles)
    pub fragment_likelihoods: &'a AlleleLikelihoods<Ev, VAllele>,
    pub reads: &'a [Vec<Read>],
    pub fragments: &'a [Vec<Fragment>],
    /// whole contig sequence of the record's contig (index = position - 1)
    pub contig_reference: &'a [u8],
    /// window of the `ReferenceContext` passed to `callRegion` (padded span of the assembly region)
    pub reference_context_window: Loc,
}

/// `PerAlleleAnnotation.isUsableRead` / `OrientationBiasReadCounts.isUsableRead`
fn is_usable_read(read: &Read) -> bool {
    read.mapq != 0 && read.mapq as i32 != MAPPING_QUALITY_UNAVAILABLE
}

/// `BaseQuality.getBaseQuality(read, vc)`
pub fn get_base_quality(read: &Read, vc_start: i64) -> Option<i32> {
    if vc_start < read_utils::get_start(read) || read_utils::get_end(read) < vc_start {
        return None;
    }
    // BaseQualityRankSumTest.getReadBaseQuality -> ReadUtils.getReadBaseQualityAtReferenceCoordinate;
    // FastMath.round of an integral double is the identity
    read_utils::get_read_base_quality_at_reference_coordinate(read, vc_start).map(|q| q as i32)
}

/// `ReadPosRankSumTest.getReadPosition(read, vc)`
pub fn get_read_position(read: &Read, vc_start: i64, vc_end: i64) -> Option<f64> {
    // edge case: a read starting with an insertion right after the variant's end
    if read_utils::get_start(read) == vc_end + 1
        && read.cigar.iter().map(|e| e.op).find(|o| !o.is_clipping()) == Some(CigarOp::I)
    {
        return Some(0.0);
    }
    let (offset, _) = read_utils::get_read_index_for_reference_coordinate_read(read, vc_start);
    if offset == read_utils::READ_INDEX_NOT_FOUND {
        return None;
    }
    // hard clips at this point are perfectly good bases that were clipped to make the read fit the assembly region
    let leading_hard_clips = match read.cigar.first() { Some(e) if e.op == CigarOp::H => e.len as i32, _ => 0 };
    let trailing_hard_clips = match read.cigar.last() { Some(e) if e.op == CigarOp::H => e.len as i32, _ => 0 };
    let left_distance = leading_hard_clips + offset;
    let right_distance = read.len() as i32 - 1 - offset + trailing_hard_clips;
    Some(left_distance.min(right_distance) as f64)
}

/// `ReadPosition.getPosition(read, vc)`
pub fn get_position(read: &Read, vc_start: i64, vc_end: i64) -> Option<i32> {
    if vc_start < read_utils::get_start(read) || read_utils::get_end(read) < vc_start {
        return None;
    }
    get_read_position(read, vc_start, vc_end).map(|v| v as i32)
}

fn ints(v: Vec<i32>) -> Value { Value::Ints(v) }

/// `VariantAnnotatorEngine.annotateContext(trimmedCall, ...)` for the default Mutect2 annotation set.
/// Adds FORMAT and INFO annotations to `rec` (whose genotypes already carry GT and AF).
pub fn annotate_context(rec: &mut VariantRecord, data: &AnnotationData) {
    let n_alleles = rec.alleles.len();
    let n_samples = data.read_likelihoods.number_of_samples();
    debug_assert_eq!(data.read_likelihoods.number_of_alleles(), n_alleles);
    debug_assert_eq!(data.fragment_likelihoods.number_of_alleles(), n_alleles);
    let vc_start = rec.start;
    let vc_end = rec.end;

    // per-allele INFO statistics over all samples (PerAlleleAnnotation)
    let mut mbq: Vec<Vec<i32>> = vec![Vec::new(); n_alleles];
    let mut mfrl: Vec<Vec<i32>> = vec![Vec::new(); n_alleles];
    let mut mmq: Vec<Vec<i32>> = vec![Vec::new(); n_alleles];
    let mut mpos: Vec<Vec<i32>> = vec![Vec::new(); n_alleles];
    // AS_SB_TABLE: per allele forward / reverse
    let mut as_sb = vec![[0i32; 2]; n_alleles];

    for s in 0..n_samples {
        let best: Vec<BestAllele> = data.read_likelihoods.best_alleles_breaking_ties_for_sample(s);
        let evidence = data.read_likelihoods.sample_evidence(s);
        let mut ad = vec![0i32; n_alleles];
        let mut sb = [0i32; 4];
        let mut sample_as_sb = vec![[0i32; 2]; n_alleles];
        for ba in &best {
            if !ba.is_informative() {
                continue;
            }
            let Some(a) = ba.allele_index else { continue };
            let read = &data.reads[s][evidence[ba.evidence_index].idx as usize];
            // DepthPerAlleleBySample / DepthPerSampleHC
            ad[a] += 1;
            // StrandBiasBySample (FisherStrand.getContingencyTable): ref vs any alt, forward vs reverse
            let strand = if read.is_reverse() { 1 } else { 0 };
            sb[(if a == 0 { 0 } else { 2 }) + strand] += 1;
            // StrandBiasUtils.getStrandCountsFromLikelihoodMap
            sample_as_sb[a][strand] += 1;
            // PerAlleleAnnotation
            if is_usable_read(read) {
                if let Some(q) = get_base_quality(read, vc_start) {
                    mbq[a].push(q);
                }
                mfrl[a].push(read.tlen.abs());
                mmq[a].push(read.mapq as i32);
                if let Some(p) = get_position(read, vc_start, vc_end) {
                    mpos[a].push(p);
                }
            }
        }
        // StrandBiasUtils.passesMinimumThreshold(sampleTable, MIN_COUNT = 2)
        let total: i32 = sample_as_sb.iter().map(|x| x[0] + x[1]).sum();
        if total > 2 {
            for a in 0..n_alleles {
                as_sb[a][0] += sample_as_sb[a][0];
                as_sb[a][1] += sample_as_sb[a][1];
            }
        }

        // jumbo genotype annotations on the fragment likelihoods
        let fbest: Vec<BestAllele> = data.fragment_likelihoods.best_alleles_breaking_ties_for_sample(s);
        let fevidence = data.fragment_likelihoods.sample_evidence(s);
        let mut fad = vec![0i32; n_alleles];
        let mut f1r2 = vec![0i32; n_alleles];
        let mut f2r1 = vec![0i32; n_alleles];
        for ba in &fbest {
            if !ba.is_informative() {
                continue;
            }
            let Some(a) = ba.allele_index else { continue };
            fad[a] += 1;
            // OrientationBiasReadCounts: orientation is a property of the fragment; take its first read
            let first = &data.fragments[s][fevidence[ba.evidence_index].idx as usize].reads[0];
            const MINIMUM_BASE_QUALITY: i32 = 20;
            let bq = read_utils::get_read_base_quality_at_reference_coordinate(first, vc_start).map_or(0, |q| q as i32);
            if is_usable_read(first) && bq >= MINIMUM_BASE_QUALITY {
                if read_utils::is_f2r1(first) { f2r1[a] += 1 } else { f1r2[a] += 1 }
            }
        }

        let g = &mut rec.genotypes[s];
        // DepthPerSampleHC: 0 without reads, else the number of informative reads (= sum of AD)
        g.dp = Some(ad.iter().sum());
        g.ad = Some(ad);
        // FisherStrand.getContingencyTable(likelihoods, vc, minCount = 0, [sample]): kept only if non-empty
        g.attributes.insert("SB".to_string(), ints(sb.to_vec()));
        g.attributes.insert("FAD".to_string(), ints(fad));
        g.attributes.insert("F1R2".to_string(), ints(f1r2));
        g.attributes.insert("F2R1".to_string(), ints(f2r1));
    }

    // Coverage: String.format("%d", likelihoods.evidenceCount()); nothing without evidence
    let depth = data.read_likelihoods.evidence_count();
    if depth > 0 {
        rec.info.insert("DP".to_string(), Value::Int(depth as i64));
    }
    let agg = |values: &Vec<i32>, empty: i32| if values.is_empty() { empty } else { median_int(values) };
    rec.info.insert("MBQ".to_string(), ints(mbq.iter().map(|v| agg(v, 0)).collect()));
    rec.info.insert("MFRL".to_string(), ints(mfrl.iter().map(|v| agg(v, 0)).collect()));
    rec.info.insert("MMQ".to_string(), ints(mmq.iter().map(|v| agg(v, 60)).collect()));
    // ReadPosition does not include the reference allele
    rec.info.insert("MPOS".to_string(), ints(mpos.iter().skip(1).map(|v| agg(v, 50)).collect()));
    let as_sb_string = as_sb.iter().map(|x| format!("{},{}", x[0], x[1])).collect::<Vec<_>>().join("|");
    rec.info.insert("AS_SB_TABLE".to_string(), Value::Str(as_sb_string));

    // TandemRepeat
    if rec.is_indel() {
        // ref.getBases() covers the context window; startIndex = vc.getStart() + 1 - window.getStart()
        let from = (vc_start + 1 - 1) as usize; // 0-based index of position vc_start + 1
        let to = (data.reference_context_window.end as usize).min(data.contig_reference.len()); // exclusive
        if from <= to {
            let ref_bases = &data.contig_reference[from..to];
            if let Some((num_units, repeat_unit)) = vcutils::get_num_tandem_repeat_units(&rec.alleles[0], &rec.alleles[1..], ref_bases) {
                rec.info.insert("STR".to_string(), Value::Flag);
                rec.info.insert("RU".to_string(), Value::Str(String::from_utf8_lossy(&repeat_unit).into_owned()));
                rec.info.insert("RPA".to_string(), ints(num_units));
            }
        }
    }
}

/// `OriginalAlignment.annotate` (INFO `OCM`): the number of informative reads (all samples) whose best allele is the
/// alt allele with the highest tumor LOD and whose `OA` tag names another contig than the one they are aligned to.
/// `tumor_lods` are the `TLOD` values of the alt alleles.
pub fn original_alignment(tumor_lods: &[f64], read_likelihoods: &AlleleLikelihoods<Ev, VAllele>, reads: &[Vec<Read>]) -> i64 {
    let alt_allele = 1 + m2_math::mathutils::max_element_index(tumor_lods);
    let mut n = 0;
    for s in 0..read_likelihoods.number_of_samples() {
        let evidence = read_likelihoods.sample_evidence(s);
        for ba in read_likelihoods.best_alleles_breaking_ties_for_sample(s) {
            if !ba.is_informative() || ba.allele_index != Some(alt_allele) { continue; }
            let read = &reads[s][evidence[ba.evidence_index].idx as usize];
            if m2_active::bam_input::original_alignment::has_oa_with_other_contig(&read.name, read.flags) { n += 1; }
        }
    }
    n
}
