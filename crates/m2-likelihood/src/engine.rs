//! `tools/walkers/haplotypecaller/PairHMMLikelihoodCalculationEngine.java` (+ the parts of
//! `ReadLikelihoodCalculationEngine`, `StandardPairHMMInputScoreImputator`, `PairHMM.computeLog10Likelihoods`
//! and `VectorLoglessPairHMM` it relies on), default Mutect2 path.
//!
//! Mutect2 creates the engine through `AssemblyBasedCallerUtils.createLikelihoodCalculationEngine(MTAC.likelihoodArgs,
//! MTAC.fbargs, handleSoftclips = true, PairHMM)`; `M2ArgumentCollection` does not override any
//! `LikelihoodEngineArgumentCollection` default, so [`LikelihoodParams::default`] holds those defaults.

use crate::allele_likelihoods::AlleleLikelihoods;
use crate::kernel::{self, HmmScratch, ProcessedRead};
use m2_core::haplotype::Haplotype;
use m2_core::read_utils;
use m2_core::types::Read;
use m2_math::mathutils::{self, MIN_USABLE_Q_SCORE};
use m2_math::sw::{self, SWParameters};

/// `ReadLikelihoodCalculationEngine.MAX_STR_UNIT_LENGTH`
pub const MAX_STR_UNIT_LENGTH: usize = 8;
/// `ReadLikelihoodCalculationEngine.MAX_REPEAT_LENGTH`
pub const MAX_REPEAT_LENGTH: usize = 20;
/// `PairHMMLikelihoodCalculationEngine.MIN_ADJUSTED_QSCORE`
const MIN_ADJUSTED_QSCORE: i32 = 10;
/// `PairHMMLikelihoodCalculationEngine.INITIAL_QSCORE`
const INITIAL_QSCORE: f64 = 40.0;
/// `ReadLikelihoodCalculationEngine.DEFAULT_EXPECTED_ERROR_RATE_PER_BASE`
pub const DEFAULT_EXPECTED_ERROR_RATE_PER_BASE: f64 = 0.02;

/// Which PairHMM kernel computes the read-vs-haplotype likelihoods (`--pair-hmm-implementation`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PairHmmImpl {
    /// Java `LOGLESS_CACHING` (`LoglessPairHMM`), double precision.
    JavaExact,
    /// Model of the Intel GKL native PairHMM that the default `FASTEST_AVAILABLE` selects on x86, as it
    /// behaves on AVX-512 hardware (single precision with fused multiply-adds, double precision fallback).
    /// This is what a default GATK run on a current server CPU computes, and the default here.
    GklLike,
    /// The GKL native PairHMM as it behaves on AVX/AVX2-only hardware (same, but without fused multiply-adds).
    /// Results differ from [`PairHmmImpl::GklLike`] only in the last float digits.
    GklAvxLike,
}

/// `PairHMMLikelihoodCalculationEngine.PCRErrorModel` (`--pcr-indel-model`)
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PcrErrorModel {
    None,
    Hostile,
    Aggressive,
    Conservative,
}

impl PcrErrorModel {
    /// `getRateFactor()`
    pub fn rate_factor(self) -> f64 {
        match self {
            PcrErrorModel::None => 0.0,
            PcrErrorModel::Hostile => 1.0,
            PcrErrorModel::Aggressive => 2.0,
            PcrErrorModel::Conservative => 3.0,
        }
    }
    pub fn has_rate_factor(self) -> bool { self.rate_factor() != 0.0 }
}

/// The likelihood-related arguments of Mutect2 (`LikelihoodEngineArgumentCollection` + the read-to-haplotype
/// Smith-Waterman parameters of `AssemblyBasedCallerArgumentCollection`). `Default` = GATK 4.6.1.0 defaults.
#[derive(Clone, Debug)]
pub struct LikelihoodParams {
    /// `--pair-hmm-implementation` (default FASTEST_AVAILABLE = GKL native on x86)
    pub pair_hmm: PairHmmImpl,
    /// `--pair-hmm-gap-continuation-penalty` (10)
    pub constant_gcp: u8,
    /// `--phred-scaled-global-read-mismapping-rate` (45); negative disables the capping
    pub phred_scaled_global_read_mismapping_rate: i32,
    /// `--pcr-indel-model` (CONSERVATIVE)
    pub pcr_error_model: PcrErrorModel,
    /// `--base-quality-score-threshold` (18)
    pub base_quality_score_threshold: u8,
    /// `--expected-mismatch-rate-for-read-disqualification` (0.02)
    pub expected_error_rate_per_base: f64,
    /// `!--disable-symmetric-hmm-normalizing` (true)
    pub symmetrically_normalize_alleles_to_reference: bool,
    /// `--disable-cap-base-qualities-to-map-quality` (false)
    pub disable_cap_read_qualities_to_map_q: bool,
    /// `--smith-waterman-read-to-haplotype-*` (10, -15, -30, -5)
    pub read_to_haplotype_sw_parameters: SWParameters,
    // Hard-coded defaults of options that are not ported:
    //   --enable-dynamic-read-disqualification-for-genotyping false (dynamic threshold table not ported)
    //   --dragstr-params-path null (DRAGstr imputator not ported)
    //   --likelihood-calculation-engine PairHMM (flow based engines not ported)
    //   handleSoftclips/modifySoftclippedBases = true for Mutect2: reads are NOT hard-clipped of soft clips here
}

impl Default for LikelihoodParams {
    fn default() -> Self {
        LikelihoodParams {
            pair_hmm: PairHmmImpl::GklLike,
            constant_gcp: 10,
            phred_scaled_global_read_mismapping_rate: 45,
            pcr_error_model: PcrErrorModel::Conservative,
            base_quality_score_threshold: m2_math::pairhmm::BASE_QUALITY_SCORE_THRESHOLD,
            expected_error_rate_per_base: DEFAULT_EXPECTED_ERROR_RATE_PER_BASE,
            symmetrically_normalize_alleles_to_reference: true,
            disable_cap_read_qualities_to_map_q: false,
            read_to_haplotype_sw_parameters: sw::READ_TO_HAPLOTYPE_SW_PARAMETERS,
        }
    }
}

impl LikelihoodParams {
    /// `AssemblyBasedCallerUtils.getGlobalMismatchingRateFromArgs`: `-inf` (no capping) if the phred value is
    /// negative, else `QualityUtils.qualToErrorProbLog10(phred)`.
    pub fn log10_global_read_mismapping_rate(&self) -> f64 {
        if self.phred_scaled_global_read_mismapping_rate < 0 {
            f64::NEG_INFINITY
        } else {
            mathutils::qual_to_error_prob_log10(self.phred_scaled_global_read_mismapping_rate as f64)
        }
    }
}

/// `Utils.equalRange`
#[inline]
fn equal_range(left: &[u8], left_offset: usize, right: &[u8], right_offset: usize, length: usize) -> bool {
    left[left_offset..left_offset + length] == right[right_offset..right_offset + length]
}

/// `GATKVariantContextUtils.findNumberOfRepetitions(repeatUnitFull, offsetInRepeatUnitFull, repeatUnitLength,
/// testStringFull, offsetInTestStringFull, testStringLength, leadingRepeats)`
pub fn find_number_of_repetitions(repeat_unit_full: &[u8], offset_in_repeat_unit_full: usize, repeat_unit_length: usize, test_string_full: &[u8], offset_in_test_string_full: usize, test_string_length: usize, leading_repeats: bool) -> i32 {
    if test_string_length == 0 {
        return 0;
    }
    if test_string_length < repeat_unit_length {
        return 0;
    }
    let length_difference = test_string_length - repeat_unit_length;
    let mut num_repeats = 0;
    if leading_repeats {
        let mut start = 0usize;
        while start <= length_difference {
            if equal_range(test_string_full, start + offset_in_test_string_full, repeat_unit_full, offset_in_repeat_unit_full, repeat_unit_length) {
                num_repeats += 1;
            } else {
                return num_repeats;
            }
            start += repeat_unit_length;
        }
    } else {
        let mut start = length_difference as isize;
        while start >= 0 {
            if equal_range(test_string_full, start as usize + offset_in_test_string_full, repeat_unit_full, offset_in_repeat_unit_full, repeat_unit_length) {
                num_repeats += 1;
            } else {
                return num_repeats;
            }
            start -= repeat_unit_length as isize;
        }
    }
    num_repeats
}

/// `ReadLikelihoodCalculationEngine.findTandemRepeatUnits(readBases, offset)`: returns the best repeat unit as
/// a range of `read_bases` and the repeat length (capped at [`MAX_REPEAT_LENGTH`]).
pub fn find_tandem_repeat_units(read_bases: &[u8], offset: usize) -> (std::ops::Range<usize>, i32) {
    let len = read_bases.len();
    let mut max_bw = 0;
    let mut best_bw_repeat_unit = offset..offset + 1;
    for str_len in 1..=MAX_STR_UNIT_LENGTH {
        // edge case: if candidate tandem repeat unit falls beyond edge of read, skip
        if offset + 1 < str_len {
            break;
        }
        // get backward repeat unit and # repeats
        max_bw = find_number_of_repetitions(read_bases, offset + 1 - str_len, str_len, read_bases, 0, offset + 1, false);
        if max_bw > 1 {
            best_bw_repeat_unit = offset + 1 - str_len..offset + 1;
            break;
        }
    }
    let mut best_repeat_unit = best_bw_repeat_unit.clone();
    let mut max_rl = max_bw;

    if offset + 1 < len {
        let mut best_fw_repeat_unit = offset + 1..offset + 2;
        let mut max_fw = 0;
        for str_len in 1..=MAX_STR_UNIT_LENGTH {
            if offset + str_len + 1 > len {
                break;
            }
            // get forward repeat unit and # repeats
            max_fw = find_number_of_repetitions(read_bases, offset + 1, str_len, read_bases, offset + 1, len - offset - 1, true);
            if max_fw > 1 {
                best_fw_repeat_unit = offset + 1..offset + str_len + 1;
                break;
            }
        }
        // if FW repeat unit = BW repeat unit it means we're in the middle of a tandem repeat - add FW and BW components
        if read_bases[best_fw_repeat_unit.clone()] == read_bases[best_bw_repeat_unit.clone()] {
            max_rl = max_bw + max_fw;
        } else {
            // tandem repeat starting forward from current offset: check if the BW side still contains the FW unit
            let unit_len = best_fw_repeat_unit.len();
            max_bw = find_number_of_repetitions(read_bases, best_fw_repeat_unit.start, unit_len, read_bases, 0, offset + 1, false);
            max_rl = max_fw + max_bw;
        }
        best_repeat_unit = best_fw_repeat_unit;
    }

    if max_rl > MAX_REPEAT_LENGTH as i32 {
        max_rl = MAX_REPEAT_LENGTH as i32;
    }
    (best_repeat_unit, max_rl)
}

/// Reusable buffers of [`tandem_repeat_lengths`].
#[derive(Default)]
pub struct RepeatScratch {
    padded: Vec<u8>,
    /// byte `p - 1` of `fwd[i]`: run of true `e_p` starting at `i` (clamped to 191..=192 when longer)
    fwd: Vec<u64>,
}

/// The repeat length `findTandemRepeatUnits(readBases, offset).getRight()` for every `offset < len - 1`
/// (the offsets `applyPCRErrorModel` asks for), computed for the whole read at once.
///
/// For those offsets the Java result reduces to `min(20, maxFW + trailing repeats of the forward unit in
/// readBases[0..=offset])`: when the backward and forward units are equal, `maxBW` is exactly that trailing
/// count. With `e_p[i] = (b[i] == b[i + p])`, the number of copies of the length-`p` unit starting at `offset + 1`
/// is `1 + (run of true e_p starting at offset + 1) / p` and the trailing count is `(run of true e_p ending at
/// offset) / p`. The eight forward runs (p = 1..=8) are tracked together in the bytes of one `u64`.
/// Verified against the literal port [`find_tandem_repeat_units`] in the unit tests.
pub fn tandem_repeat_lengths(read_bases: &[u8], scratch: &mut RepeatScratch, out: &mut Vec<u8>) {
    const _: () = assert!(MAX_STR_UNIT_LENGTH == 8);
    const ONES: u64 = 0x0101_0101_0101_0101;
    const LOW7: u64 = 0x7F7F_7F7F_7F7F_7F7F;
    const HIGH: u64 = 0x8080_8080_8080_8080;
    let len = read_bases.len();
    out.clear();
    if len < 2 {
        return;
    }
    scratch.padded.clear();
    scratch.padded.extend_from_slice(read_bases);
    scratch.padded.extend_from_slice(&[0u8; 8]);
    scratch.fwd.clear();
    scratch.fwd.resize(len, 0);
    let mut runs = 0u64;
    for i in (0..len - 1).rev() {
        let w = u64::from_le_bytes(scratch.padded[i + 1..i + 9].try_into().expect("8 bytes"));
        // 0xFF in every byte p - 1 with b[i] == b[i + p]
        let x = w ^ (read_bases[i] as u64).wrapping_mul(ONES);
        let zero = !(((x & LOW7) + LOW7) | x | LOW7);
        let mut eq = (zero >> 7).wrapping_mul(0xFF);
        // positions beyond the end of the read never match
        let valid = len - 1 - i;
        if valid < 8 {
            eq &= (1u64 << (8 * valid)) - 1;
        }
        runs = (runs + ONES) & eq;
        // keep every byte <= 192 (anything >= 19 * 8 = 152 already saturates the repeat length cap)
        runs -= (runs & (runs << 1) & HIGH) >> 7;
        scratch.fwd[i] = runs;
    }
    const CAP: usize = MAX_REPEAT_LENGTH;
    for offset in 0..len - 1 {
        // forward unit: the shortest period with more than one copy, else the single next base
        let mut unit = 1usize;
        let mut max_fw = 1usize;
        let mut w = scratch.fwd[offset + 1];
        if w != 0 {
            for p in 1..=MAX_STR_UNIT_LENGTH {
                // copies = 1 + run / p > 1  <=>  run >= p
                let run = (w & 0xFF) as usize;
                if run >= p {
                    unit = p;
                    max_fw = 1 + run / p;
                    break;
                }
                w >>= 8;
            }
        }
        let mut rl = max_fw;
        if rl < CAP {
            // trailing copies of the unit in read_bases[0..=offset]: run of true e_unit ending at offset;
            // no need to look further back than the cap
            let wanted = (CAP - rl) * unit;
            let mut run = 0usize;
            let mut i = offset;
            while run < wanted && read_bases[i] == read_bases[i + unit] {
                run += 1;
                if i == 0 {
                    break;
                }
                i -= 1;
            }
            rl += run / unit;
        }
        out.push(rl.min(CAP) as u8);
    }
}

/// `PairHMMLikelihoodCalculationEngine.getErrorModelAdjustedQual(repeatLength, rateFactor)`
pub fn get_error_model_adjusted_qual(repeat_length: usize, rate_factor: f64) -> u8 {
    MIN_ADJUSTED_QSCORE.max(mathutils::fast_round(INITIAL_QSCORE - (repeat_length as f64 / (rate_factor * std::f64::consts::PI)).exp() + 1.0)) as u8
}

/// Reusable buffers for [`PairHmmLikelihoodCalculationEngine`]; one per thread.
#[derive(Default)]
pub struct EngineScratch {
    pub(crate) hmm: HmmScratch,
    processed: Vec<ProcessedRead>,
    repeats: RepeatScratch,
    repeat_lengths: Vec<u8>,
}

/// `PairHMMLikelihoodCalculationEngine`. Immutable after construction; share freely between threads and give
/// each thread its own [`EngineScratch`].
#[derive(Clone, Debug)]
pub struct PairHmmLikelihoodCalculationEngine {
    params: LikelihoodParams,
    log10_global_read_mismapping_rate: f64,
    /// `pcrIndelErrorModelCache`
    pcr_indel_error_model_cache: [u8; MAX_REPEAT_LENGTH + 1],
}

impl PairHmmLikelihoodCalculationEngine {
    pub fn new(params: &LikelihoodParams) -> Self {
        let log10_global_read_mismapping_rate = params.log10_global_read_mismapping_rate();
        assert!(log10_global_read_mismapping_rate <= 0.0, "log10globalReadMismappingRate must be negative");
        assert!(params.constant_gcp <= 127, "gap continuation penalty must be non-negative");
        assert!(params.base_quality_score_threshold >= MIN_USABLE_Q_SCORE, "baseQualityScoreThreshold must be greater than or equal to {MIN_USABLE_Q_SCORE} (QualityUtils.MIN_USABLE_Q_SCORE)");
        let mut cache = [0u8; MAX_REPEAT_LENGTH + 1];
        if params.pcr_error_model.has_rate_factor() {
            let rate_factor = params.pcr_error_model.rate_factor();
            for (i, c) in cache.iter_mut().enumerate() {
                *c = get_error_model_adjusted_qual(i, rate_factor);
            }
        }
        PairHmmLikelihoodCalculationEngine { params: params.clone(), log10_global_read_mismapping_rate, pcr_indel_error_model_cache: cache }
    }

    pub fn params(&self) -> &LikelihoodParams { &self.params }

    /// `applyPCRErrorModel(readBases, readInsQuals, readDelQuals)`: caps the insertion / deletion gap-open
    /// qualities by a value that decreases with the length of the tandem repeat the base sits in.
    pub fn apply_pcr_error_model(&self, read_bases: &[u8], read_ins_quals: &mut [u8], read_del_quals: &mut [u8]) {
        if self.params.pcr_error_model == PcrErrorModel::None {
            return;
        }
        for i in 1..read_bases.len() {
            let repeat_length = find_tandem_repeat_units(read_bases, i - 1).1 as usize;
            let adj = self.pcr_indel_error_model_cache[repeat_length];
            read_ins_quals[i - 1] = read_ins_quals[i - 1].min(adj);
            read_del_quals[i - 1] = read_del_quals[i - 1].min(adj);
        }
    }

    /// [`Self::apply_pcr_error_model`] using [`tandem_repeat_lengths`] (same result, one pass over the read
    /// per repeat unit length instead of a search per base).
    fn apply_pcr_error_model_fast(&self, read_bases: &[u8], read_ins_quals: &mut [u8], read_del_quals: &mut [u8], scratch: &mut RepeatScratch, lengths: &mut Vec<u8>) {
        if self.params.pcr_error_model == PcrErrorModel::None {
            return;
        }
        tandem_repeat_lengths(read_bases, scratch, lengths);
        for (i, &repeat_length) in lengths.iter().enumerate() {
            let adj = self.pcr_indel_error_model_cache[repeat_length as usize];
            read_ins_quals[i] = read_ins_quals[i].min(adj);
            read_del_quals[i] = read_del_quals[i].min(adj);
        }
    }

    /// `capMinimumReadQualities(read, readQuals, readInsQuals, readDelQuals, baseQualityScoreThreshold, disableCapReadQualitiesToMapQ)`
    pub fn cap_minimum_read_qualities(&self, mapq: u8, read_quals: &mut [u8], read_ins_quals: &mut [u8], read_del_quals: &mut [u8]) {
        // Java compares signed bytes (`currentVal < minQual`): a quality above 127 counts as "too low".
        #[inline]
        fn set_to_fixed_value_if_too_low(current: u8, min_qual: u8, fixed: u8) -> u8 {
            if (current as i8) < (min_qual as i8) { fixed } else { current }
        }
        let threshold = self.params.base_quality_score_threshold;
        for i in 0..read_quals.len() {
            if !self.params.disable_cap_read_qualities_to_map_q {
                // cap base quality by mapping quality, as in UG
                read_quals[i] = read_quals[i].min(mapq);
            }
            read_quals[i] = set_to_fixed_value_if_too_low(read_quals[i], threshold, MIN_USABLE_Q_SCORE);
            read_ins_quals[i] = set_to_fixed_value_if_too_low(read_ins_quals[i], MIN_USABLE_Q_SCORE, MIN_USABLE_Q_SCORE);
            read_del_quals[i] = set_to_fixed_value_if_too_low(read_del_quals[i], MIN_USABLE_Q_SCORE, MIN_USABLE_Q_SCORE);
        }
    }

    /// `modifyReadQualities` for one read + `StandardPairHMMInputScoreImputator`: fills `out` with the bases,
    /// the modified base / insertion / deletion qualities and the flat gap continuation penalties handed to the
    /// PairHMM. (Mutect2 runs with `modifySoftclippedBases = true`, i.e. soft clips are kept.)
    pub fn modify_read_qualities(&self, read: &Read, out: &mut ProcessedRead) {
        let (mut scratch, mut lengths) = (RepeatScratch::default(), Vec::new());
        self.modify_read_qualities_with(read, out, &mut scratch, &mut lengths);
    }

    fn modify_read_qualities_with(&self, read: &Read, out: &mut ProcessedRead, repeat_scratch: &mut RepeatScratch, lengths: &mut Vec<u8>) {
        out.bases.clear();
        out.bases.extend_from_slice(&read.bases);
        out.quals.clear();
        out.quals.extend_from_slice(&read.quals);
        let n = read.bases.len();
        out.ins.clear();
        match &read.base_ins_quals {
            Some(q) => out.ins.extend_from_slice(q),
            None => out.ins.resize(n, read_utils::DEFAULT_INSERTION_DELETION_QUAL),
        }
        out.del.clear();
        match &read.base_del_quals {
            Some(q) => out.del.extend_from_slice(q),
            None => out.del.resize(n, read_utils::DEFAULT_INSERTION_DELETION_QUAL),
        }
        assert!(out.quals.len() == n && out.ins.len() == n && out.del.len() == n,
            "Read bases and read quality arrays aren't the same size: Bases: {} vs Base Q's: {} vs Insert Q's: {} vs Delete Q's: {}.", n, out.quals.len(), out.ins.len(), out.del.len());
        self.apply_pcr_error_model_fast(&out.bases, &mut out.ins, &mut out.del, repeat_scratch, lengths);
        self.cap_minimum_read_qualities(read.mapq, &mut out.quals, &mut out.ins, &mut out.del);
        out.gcp.clear();
        out.gcp.resize(n, self.params.constant_gcp);
    }

    /// `log10MinTrueLikelihood(expectedErrorRatePerBase, capLikelihoods = true)` for a read of the given length
    /// (the `HMMQuals` transient attribute has the read's length).
    pub fn log10_min_true_likelihood(&self, read_length: usize) -> f64 {
        let max_errors_for_read = 2.0f64.min((read_length as f64 * self.params.expected_error_rate_per_base).ceil());
        let log10_qual_per_base = -4.0;
        max_errors_for_read * log10_qual_per_base
    }

    /// `computeReadLikelihoods(haplotypeList, hdr, samples, perSampleReadList, filterPoorly)`: PairHMM of every
    /// read against every haplotype, `normalizeLikelihoods(log10globalReadMismappingRate, symmetric)` and
    /// `filterPoorlyModeledEvidence`. The result is in log10 units; evidence order = input order per sample.
    pub fn compute_read_likelihoods(&self, haplotypes: &[Haplotype], per_sample_read_list: Vec<Vec<Read>>, scratch: &mut EngineScratch) -> AlleleLikelihoods<Read, Haplotype> {
        let mut result = AlleleLikelihoods::new(haplotypes.to_vec(), per_sample_read_list);
        let hap_bases: Vec<&[u8]> = haplotypes.iter().map(|h| h.bases.as_slice()).collect();
        for s in 0..result.number_of_samples() {
            let mut matrix = result.sample_matrix_mut(s);
            let n = matrix.evidence_count();
            if n == 0 {
                continue;
            }
            // Modify the read qualities by applying the PCR error model and capping the minimum base,
            // insertion and deletion qualities
            if scratch.processed.len() < n {
                scratch.processed.resize_with(n, ProcessedRead::default);
            }
            for i in 0..n {
                self.modify_read_qualities_with(&matrix.evidence()[i], &mut scratch.processed[i], &mut scratch.repeats, &mut scratch.repeat_lengths);
            }
            // Run the PairHMM to calculate the log10 likelihood of each (processed) read arising from each haplotype
            kernel::compute_log10_likelihoods(self.params.pair_hmm, &hap_bases, &scratch.processed[..n], matrix.values_mut(), &mut scratch.hmm);
        }
        if haplotypes.is_empty() {
            return result;
        }
        result.normalize_likelihoods(self.log10_global_read_mismapping_rate, self.params.symmetrically_normalize_alleles_to_reference);
        // filterPoorlyModeledEvidence(result, dynamicDisqualification = false, expectedErrorRatePerBase, ..)
        result.filter_poorly_modeled_evidence(|read| self.log10_min_true_likelihood(read.len()));
        result
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// xorshift
    fn next(state: &mut u64) -> u64 {
        *state ^= *state << 13;
        *state ^= *state >> 7;
        *state ^= *state << 17;
        *state
    }

    #[test]
    fn tandem_repeat_lengths_matches_literal_port() {
        let mut st = 0x9E3779B97F4A7C15u64;
        let mut scratch = RepeatScratch::default();
        let mut out = Vec::new();
        for case in 0..20000 {
            let len = (next(&mut st) % if case % 5 == 0 { 12 } else if case % 7 == 0 { 900 } else { 160 }) as usize;
            let alphabet: &[u8] = match case % 4 { 0 => b"A", 1 => b"AC", 2 => b"ACGT", _ => b"ACGTN" };
            let mut s = Vec::with_capacity(len);
            while s.len() < len {
                // random stretches and tandem repeats of random units
                let unit_len = 1 + (next(&mut st) % 10) as usize;
                let unit: Vec<u8> = (0..unit_len).map(|_| alphabet[(next(&mut st) % alphabet.len() as u64) as usize]).collect();
                let copies = 1 + (next(&mut st) % if case % 7 == 0 { 400 } else { 26 }) as usize;
                for _ in 0..copies { s.extend_from_slice(&unit); }
            }
            s.truncate(len);
            tandem_repeat_lengths(&s, &mut scratch, &mut out);
            assert_eq!(out.len(), len.saturating_sub(1));
            for (offset, &rl) in out.iter().enumerate() {
                assert_eq!(rl as i32, find_tandem_repeat_units(&s, offset).1, "{} offset {offset}", String::from_utf8_lossy(&s));
            }
        }
    }

    #[test]
    fn pcr_error_model_cache_values() {
        // PairHMMLikelihoodCalculationEngine.getErrorModelAdjustedQual(i, 3.0) for i = 0..=20 (GATK 4.6.1.0)
        let e = PairHmmLikelihoodCalculationEngine::new(&LikelihoodParams::default());
        let expected: Vec<u8> = (0..=20).map(|i| get_error_model_adjusted_qual(i, 3.0)).collect();
        assert_eq!(e.pcr_indel_error_model_cache.to_vec(), expected);
        assert_eq!(e.pcr_indel_error_model_cache[0], 40);
        assert_eq!(e.pcr_indel_error_model_cache[20], 33);
        assert_eq!(e.log10_min_true_likelihood(100), -8.0);
        assert_eq!(e.log10_min_true_likelihood(40), -4.0);
        assert_eq!(e.log10_min_true_likelihood(0), 0.0);
    }
}
