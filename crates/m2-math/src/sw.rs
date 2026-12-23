//! Port of `utils/smithwaterman/SmithWatermanJavaAligner.java` (GATK 4.6.1.0) together with
//! `SWParameters`, `SWOverhangStrategy` and the parameter sets of `SmithWatermanAlignmentConstants`.
//!
//! Two implementations with identical results are provided:
//! * [`align_reference`]: a line-by-line transcription of the Java code (full `sw`/`btrack` matrices),
//!   kept as the oracle for tests;
//! * [`SmithWatermanAligner`]: the production aligner. Same recurrences and tie-breaking, but it keeps only
//!   the score rows it needs and reuses its buffers between calls.
//!
//! Mutect2's default `--smith-waterman FASTEST_AVAILABLE` picks the Intel GKL native aligner when AVX is
//! available. GKL is specified to return the same alignments as the Java aligner, and it does for the
//! `SOFTCLIP`, `INDEL` and `LEADING_INDEL` strategies (the only ones Mutect2 uses) on every fixture in
//! `tests/data/sw.txt`. For `IGNORE` the GKL library emits a trailing soft clip where Java folds the
//! overhang into the final `M` element; that GKL quirk is deliberately not reproduced (see NOTES.md).

use m2_core::types::{Cigar, CigarElement, CigarOp};

/// `org.broadinstitute.gatk.nativebindings.smithwaterman.SWParameters`
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct SWParameters {
    pub match_value: i32,
    pub mismatch_penalty: i32,
    pub gap_open_penalty: i32,
    pub gap_extend_penalty: i32,
}

impl SWParameters {
    /// `new SWParameters(matchValue, mismatchPenalty, gapOpenPenalty, gapExtendPenalty)`;
    /// the match value must be >= 0 and the penalties <= 0, as in GATK.
    pub const fn new(match_value: i32, mismatch_penalty: i32, gap_open_penalty: i32, gap_extend_penalty: i32) -> Self {
        SWParameters { match_value, mismatch_penalty, gap_open_penalty, gap_extend_penalty }
    }
}

/// `SmithWatermanAlignmentConstants.ORIGINAL_DEFAULT`
pub const ORIGINAL_DEFAULT: SWParameters = SWParameters::new(3, -1, -4, -3);
/// `SmithWatermanAlignmentConstants.STANDARD_NGS`
pub const STANDARD_NGS: SWParameters = SWParameters::new(25, -50, -110, -6);
/// `SmithWatermanAlignmentConstants.NEW_SW_PARAMETERS`
pub const NEW_SW_PARAMETERS: SWParameters = SWParameters::new(200, -150, -260, -11);
/// `SmithWatermanAlignmentConstants.ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS`
pub const ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS: SWParameters = SWParameters::new(10, -15, -30, -5);

/// Mutect2 default for aligning dangling tails/heads to the reference path
/// (`AssemblyBasedCallerArgumentCollection.DEFAULT_DANGLING_END_SMITH_WATERMAN_PARAMETERS`,
/// `--smith-waterman-dangling-end-*`; used with [`SWOverhangStrategy::LeadingIndel`]).
pub const DANGLING_END_SW_PARAMETERS: SWParameters = STANDARD_NGS;
/// Mutect2 default for aligning assembled haplotypes to the reference
/// (`DEFAULT_HAPLOTYPE_TO_REFERENCE_SMITH_WATERMAN_PARAMETERS`, `--smith-waterman-haplotype-to-reference-*`;
/// used with `SOFTCLIP` then `INDEL` in `ReadThreadingAssembler.findBestPaths`).
pub const HAPLOTYPE_TO_REFERENCE_SW_PARAMETERS: SWParameters = NEW_SW_PARAMETERS;
/// Mutect2 default for realigning reads to their best haplotype
/// (`DEFAULT_READ_TO_HAPLOTYPE_SMITH_WATERMAN_PARAMETERS`, `--smith-waterman-read-to-haplotype-*`;
/// used with `SOFTCLIP` in `AlignmentUtils.createReadAlignedToRef`).
pub const READ_TO_HAPLOTYPE_SW_PARAMETERS: SWParameters = ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS;

/// `org.broadinstitute.gatk.nativebindings.smithwaterman.SWOverhangStrategy`
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum SWOverhangStrategy {
    /// Add softclips for the overhangs
    SoftClip,
    /// Treat the overhangs as proper insertions/deletions
    Indel,
    /// Treat the overhangs as proper insertions/deletions for leading (but not trailing) overhangs
    LeadingIndel,
    /// Just ignore the overhangs
    Ignore,
}

/// `SmithWatermanAlignment`: the CIGAR of `alternate` against `reference` and the 0-based offset into the
/// reference at which the alignment starts.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SWAlignment {
    pub cigar: Cigar,
    pub alignment_offset: i32,
}

/// `Utils.lastIndexOf(byte[] reference, byte[] query)`: start of the LAST exact occurrence, or -1.
pub fn last_index_of(reference: &[u8], query: &[u8]) -> i32 {
    let ql = query.len();
    if ql > reference.len() {
        return -1;
    }
    if ql == 0 {
        return reference.len() as i32;
    }
    let first = query[0];
    let last = query[ql - 1];
    let mut r = reference.len() - ql;
    loop {
        if reference[r] == first && reference[r + ql - 1] == last && reference[r..r + ql] == *query {
            return r as i32;
        }
        if r == 0 {
            return -1;
        }
        r -= 1;
    }
}

const MATRIX_MIN_CUTOFF: i32 = -100_000_000; // (int) -1.0e8
const LOW_INIT_VALUE: i32 = i32::MIN / 2;

#[derive(Clone, Copy, PartialEq, Eq)]
enum State {
    Match,
    Insertion,
    Deletion,
    Clip,
}

#[inline]
fn make_element(state: State, length: i32) -> CigarElement {
    let op = match state {
        State::Match => CigarOp::M,
        State::Insertion => CigarOp::I,
        State::Deletion => CigarOp::D,
        State::Clip => CigarOp::S,
    };
    CigarElement::new(length as u32, op)
}

// ------------------------------------------------------------------------------------------------
// reference implementation: literal transcription of the Java code
// ------------------------------------------------------------------------------------------------

/// `SmithWatermanJavaAligner.align(reference, alternate, parameters, overhangStrategy)` transcribed
/// literally (allocates full matrices on every call). Both sequences must be non-empty (Java throws).
pub fn align_reference(reference: &[u8], alternate: &[u8], parameters: &SWParameters, overhang_strategy: SWOverhangStrategy) -> SWAlignment {
    assert!(!reference.is_empty() && !alternate.is_empty(), "Non-null, non-empty sequences are required for the Smith-Waterman calculation");
    let mut match_index = -1;
    if overhang_strategy == SWOverhangStrategy::SoftClip || overhang_strategy == SWOverhangStrategy::Ignore {
        match_index = last_index_of(reference, alternate);
    }
    if match_index != -1 {
        return SWAlignment { cigar: vec![CigarElement::new(alternate.len() as u32, CigarOp::M)], alignment_offset: match_index };
    }
    let n = reference.len() + 1;
    let m = alternate.len() + 1;
    let mut sw = vec![vec![0i32; m]; n];
    let mut btrack = vec![vec![0i32; m]; n];
    calculate_matrix_reference(reference, alternate, &mut sw, &mut btrack, overhang_strategy, parameters);
    calculate_cigar_reference(&sw, &btrack, overhang_strategy)
}

fn calculate_matrix_reference(
    reference: &[u8],
    alternate: &[u8],
    sw: &mut [Vec<i32>],
    btrack: &mut [Vec<i32>],
    overhang_strategy: SWOverhangStrategy,
    parameters: &SWParameters,
) {
    let ncol = sw[0].len();
    let nrow = sw.len();
    let mut best_gap_v = vec![LOW_INIT_VALUE; ncol + 1];
    let mut gap_size_v = vec![0i32; ncol + 1];
    let mut best_gap_h = vec![LOW_INIT_VALUE; nrow + 1];
    let mut gap_size_h = vec![0i32; nrow + 1];

    if overhang_strategy == SWOverhangStrategy::Indel || overhang_strategy == SWOverhangStrategy::LeadingIndel {
        sw[0][1] = parameters.gap_open_penalty;
        let mut current_value = parameters.gap_open_penalty;
        for i in 2..ncol {
            current_value = current_value.wrapping_add(parameters.gap_extend_penalty);
            sw[0][i] = current_value;
        }
        sw[1][0] = parameters.gap_open_penalty;
        current_value = parameters.gap_open_penalty;
        for i in 2..nrow {
            current_value = current_value.wrapping_add(parameters.gap_extend_penalty);
            sw[i][0] = current_value;
        }
    }
    let w_open = parameters.gap_open_penalty;
    let w_extend = parameters.gap_extend_penalty;
    let w_match = parameters.match_value;
    let w_mismatch = parameters.mismatch_penalty;

    for i in 1..nrow {
        let a_base = reference[i - 1];
        for j in 1..ncol {
            let b_base = alternate[j - 1];
            let step_diag = sw[i - 1][j - 1].wrapping_add(if a_base == b_base { w_match } else { w_mismatch });

            let mut prev_gap = sw[i - 1][j].wrapping_add(w_open);
            best_gap_v[j] = best_gap_v[j].wrapping_add(w_extend);
            if prev_gap > best_gap_v[j] {
                best_gap_v[j] = prev_gap;
                gap_size_v[j] = 1;
            } else {
                gap_size_v[j] += 1;
            }
            let step_down = best_gap_v[j];
            let kd = gap_size_v[j];

            prev_gap = sw[i][j - 1].wrapping_add(w_open);
            best_gap_h[i] = best_gap_h[i].wrapping_add(w_extend);
            if prev_gap > best_gap_h[i] {
                best_gap_h[i] = prev_gap;
                gap_size_h[i] = 1;
            } else {
                gap_size_h[i] += 1;
            }
            let step_right = best_gap_h[i];
            let ki = gap_size_h[i];

            let diag_highest_or_equal = step_diag >= step_down && step_diag >= step_right;
            if diag_highest_or_equal {
                sw[i][j] = MATRIX_MIN_CUTOFF.max(step_diag);
                btrack[i][j] = 0;
            } else if step_right >= step_down {
                sw[i][j] = MATRIX_MIN_CUTOFF.max(step_right);
                btrack[i][j] = -ki;
            } else {
                sw[i][j] = MATRIX_MIN_CUTOFF.max(step_down);
                btrack[i][j] = kd;
            }
        }
    }
}

fn calculate_cigar_reference(sw: &[Vec<i32>], btrack: &[Vec<i32>], overhang_strategy: SWOverhangStrategy) -> SWAlignment {
    let ref_length = (sw.len() - 1) as i32;
    let alt_length = (sw[0].len() - 1) as i32;
    let last_col: Vec<i32> = sw.iter().map(|row| row[alt_length as usize]).collect();
    let bottom_row = &sw[ref_length as usize];
    backtrack(ref_length, alt_length, &last_col, bottom_row, overhang_strategy, |p1, p2| btrack[p1][p2])
}

/// `SmithWatermanJavaAligner.calculateCigar`, parameterised over how the matrices are stored:
/// `last_col[i] == sw[i][altLength]`, `bottom_row[j] == sw[refLength][j]`, `bt(i, j) == btrack[i][j]`.
#[inline(always)]
fn backtrack(
    ref_length: i32,
    alt_length: i32,
    last_col: &[i32],
    bottom_row: &[i32],
    overhang_strategy: SWOverhangStrategy,
    bt: impl Fn(usize, usize) -> i32,
) -> SWAlignment {
    let mut p1: i32 = 0;
    let mut p2: i32;
    let mut maxscore = i32::MIN;
    let mut segment_length: i32 = 0;

    if overhang_strategy == SWOverhangStrategy::Indel {
        p1 = ref_length;
        p2 = alt_length;
    } else {
        // look for the largest score on the rightmost column. >= combined with the traversal direction
        // ensures that if two scores are equal, the one closer to the diagonal gets picked
        p2 = alt_length;
        for i in 1..=ref_length {
            let cur_score = last_col[i as usize];
            if cur_score >= maxscore {
                p1 = i;
                maxscore = cur_score;
            }
        }
        // now look for a larger score on the bottom-most row
        if overhang_strategy != SWOverhangStrategy::LeadingIndel {
            for j in 1..=alt_length {
                let cur_score = bottom_row[j as usize];
                if cur_score > maxscore || (cur_score == maxscore && (ref_length - j).abs() < (p1 - p2).abs()) {
                    p1 = ref_length;
                    p2 = j;
                    maxscore = cur_score;
                    segment_length = alt_length - j; // end of sequence 2 is overhanging; we will just record it as 'M' segment
                }
            }
        }
    }

    let mut lce: Vec<CigarElement> = Vec::with_capacity(8);
    if segment_length > 0 && overhang_strategy == SWOverhangStrategy::SoftClip {
        lce.push(make_element(State::Clip, segment_length));
        segment_length = 0;
    }

    // we will be placing all insertions and deletions into sequence b, so the states are named w/regard
    // to that sequence
    let mut state = State::Match;
    loop {
        let btr = bt(p1 as usize, p2 as usize);
        let new_state;
        let mut step_length = 1;
        if btr > 0 {
            new_state = State::Deletion;
            step_length = btr;
        } else if btr < 0 {
            new_state = State::Insertion;
            step_length = -btr;
        } else {
            new_state = State::Match;
        }
        match new_state {
            State::Match => {
                p1 -= 1;
                p2 -= 1;
            }
            State::Insertion => p2 -= step_length,
            State::Deletion => p1 -= step_length,
            State::Clip => {}
        }
        if new_state == state {
            segment_length += step_length;
        } else {
            if segment_length > 0 {
                lce.push(make_element(state, segment_length));
            }
            segment_length = step_length;
            state = new_state;
        }
        if !(p1 > 0 && p2 > 0) {
            break;
        }
    }

    let alignment_offset;
    match overhang_strategy {
        SWOverhangStrategy::SoftClip => {
            lce.push(make_element(state, segment_length));
            if p2 > 0 {
                lce.push(make_element(State::Clip, p2));
            }
            alignment_offset = p1;
        }
        SWOverhangStrategy::Ignore => {
            lce.push(make_element(state, segment_length + p2));
            alignment_offset = p1 - p2;
        }
        SWOverhangStrategy::Indel | SWOverhangStrategy::LeadingIndel => {
            lce.push(make_element(state, segment_length));
            if p1 > 0 {
                lce.push(make_element(State::Deletion, p1));
            } else if p2 > 0 {
                lce.push(make_element(State::Insertion, p2));
            }
            alignment_offset = 0;
        }
    }
    lce.reverse();
    SWAlignment { cigar: lce, alignment_offset }
}

// ------------------------------------------------------------------------------------------------
// production aligner
// ------------------------------------------------------------------------------------------------

/// Reusable Smith-Waterman aligner equivalent to `SmithWatermanJavaAligner` (results are identical to
/// [`align_reference`]); buffers are kept between calls so that steady-state alignment does not allocate
/// apart from the returned CIGAR.
///
/// The matrix is filled along anti-diagonals: every cell of a diagonal depends only on the two previous
/// diagonals, so a whole diagonal is computed by one branch-free loop that the compiler vectorises
/// (AVX2 / AVX-512 versions are selected at run time). Each cell is still computed by exactly the
/// integer operations of `calculateMatrix`, so scores, back-pointers and tie-breaking are unchanged.
#[derive(Default)]
pub struct SmithWatermanAligner {
    /// back-track values, stored diagonal by diagonal (see `diag_start`)
    btrack: Vec<i32>,
    /// offset in `btrack` of the first interior cell of diagonal `d = i + j`
    diag_start: Vec<usize>,
    /// score on diagonals d-2, d-1, d, indexed by row
    h0: Vec<i32>,
    h1: Vec<i32>,
    h2: Vec<i32>,
    /// best vertical gap score / length on diagonals d-1, d
    v1: Vec<i32>,
    v2: Vec<i32>,
    vs1: Vec<i32>,
    vs2: Vec<i32>,
    /// best horizontal gap score / length on diagonals d-1, d
    g1: Vec<i32>,
    g2: Vec<i32>,
    gs1: Vec<i32>,
    gs2: Vec<i32>,
    alt_rev: Vec<u8>,
    /// sw[i][alt_len] for every i
    last_col: Vec<i32>,
    /// sw[ref_len][j] for every j
    bottom_row: Vec<i32>,
    /// test hook: cap on the SIMD level (0 = portable, 1 = AVX2, anything else = best available)
    max_simd: Option<u8>,
}

/// Inputs and outputs of one anti-diagonal segment (all slices have the same length).
struct DiagSlices<'a> {
    up: &'a [i32],
    left: &'a [i32],
    diag: &'a [i32],
    v_prev: &'a [i32],
    vs_prev: &'a [i32],
    g_prev: &'a [i32],
    gs_prev: &'a [i32],
    ref_bases: &'a [u8],
    alt_bases_rev: &'a [u8],
    h_out: &'a mut [i32],
    v_out: &'a mut [i32],
    vs_out: &'a mut [i32],
    g_out: &'a mut [i32],
    gs_out: &'a mut [i32],
    bt_out: &'a mut [i32],
}

/// The body of `calculateMatrix`'s inner loop for all cells of one anti-diagonal.
#[inline(always)]
fn diag_kernel(s: DiagSlices<'_>, p: &SWParameters) {
    let n = s.h_out.len();
    let (up, left, diag, v_prev, vs_prev, g_prev, gs_prev) = (&s.up[..n], &s.left[..n], &s.diag[..n], &s.v_prev[..n], &s.vs_prev[..n], &s.g_prev[..n], &s.gs_prev[..n]);
    let (ref_bases, alt_bases_rev) = (&s.ref_bases[..n], &s.alt_bases_rev[..n]);
    let (v_out, vs_out, g_out, gs_out, bt_out) = (&mut s.v_out[..n], &mut s.vs_out[..n], &mut s.g_out[..n], &mut s.gs_out[..n], &mut s.bt_out[..n]);
    let (w_match, w_mismatch, w_open, w_extend) = (p.match_value, p.mismatch_penalty, p.gap_open_penalty, p.gap_extend_penalty);
    for k in 0..n {
        let step_diag = diag[k].wrapping_add(if ref_bases[k] == alt_bases_rev[k] { w_match } else { w_mismatch });

        // vertical gap
        let prev_gap_v = up[k].wrapping_add(w_open);
        let ext_v = v_prev[k].wrapping_add(w_extend);
        let open_v = prev_gap_v > ext_v;
        let step_down = if open_v { prev_gap_v } else { ext_v };
        let kd = if open_v { 1 } else { vs_prev[k].wrapping_add(1) };
        v_out[k] = step_down;
        vs_out[k] = kd;

        // horizontal gap
        let prev_gap_h = left[k].wrapping_add(w_open);
        let ext_h = g_prev[k].wrapping_add(w_extend);
        let open_h = prev_gap_h > ext_h;
        let step_right = if open_h { prev_gap_h } else { ext_h };
        let ki = if open_h { 1 } else { gs_prev[k].wrapping_add(1) };
        g_out[k] = step_right;
        gs_out[k] = ki;

        // priority here will be step diagonal, step right, step down
        let diag_wins = (step_diag >= step_down) & (step_diag >= step_right);
        let right_wins = step_right >= step_down;
        let score = if diag_wins { step_diag } else if right_wins { step_right } else { step_down };
        let bt = if diag_wins { 0 } else if right_wins { ki.wrapping_neg() } else { kd };
        s.h_out[k] = score.max(MATRIX_MIN_CUTOFF);
        bt_out[k] = bt;
    }
}

fn diag_kernel_base(s: DiagSlices<'_>, p: &SWParameters) {
    diag_kernel(s, p)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn diag_kernel_avx2(s: DiagSlices<'_>, p: &SWParameters) {
    diag_kernel(s, p)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx512f,avx512bw,avx512vl,avx512dq,avx2")]
unsafe fn diag_kernel_avx512(s: DiagSlices<'_>, p: &SWParameters) {
    diag_kernel(s, p)
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum SwSimd {
    Base,
    #[cfg(target_arch = "x86_64")]
    Avx2,
    #[cfg(target_arch = "x86_64")]
    Avx512,
}

fn detect_sw_simd() -> SwSimd {
    #[cfg(target_arch = "x86_64")]
    {
        if std::is_x86_feature_detected!("avx512f") && std::is_x86_feature_detected!("avx512bw") && std::is_x86_feature_detected!("avx512vl") && std::is_x86_feature_detected!("avx512dq") {
            return SwSimd::Avx512;
        }
        if std::is_x86_feature_detected!("avx2") {
            return SwSimd::Avx2;
        }
    }
    SwSimd::Base
}

impl SmithWatermanAligner {
    pub fn new() -> Self {
        Self::default()
    }

    /// Restricts the instruction set used (0 = portable code, 1 = at most AVX2, 2 = best available).
    /// Results never depend on it; this exists so tests can exercise every code path.
    #[doc(hidden)]
    pub fn set_max_simd_level(&mut self, level: u8) {
        self.max_simd = Some(level);
    }

    /// `SmithWatermanAligner.align(ref, alt, parameters, overhangStrategy)`.
    /// Both sequences must be non-empty (Java throws IllegalArgumentException).
    pub fn align(&mut self, reference: &[u8], alternate: &[u8], params: &SWParameters, strategy: SWOverhangStrategy) -> SWAlignment {
        assert!(!reference.is_empty() && !alternate.is_empty(), "Non-null, non-empty sequences are required for the Smith-Waterman calculation");
        // avoid running full Smith-Waterman if there is an exact match of alternate in reference
        if strategy == SWOverhangStrategy::SoftClip || strategy == SWOverhangStrategy::Ignore {
            let match_index = last_index_of(reference, alternate);
            if match_index != -1 {
                return SWAlignment { cigar: vec![CigarElement::new(alternate.len() as u32, CigarOp::M)], alignment_offset: match_index };
            }
        }
        self.calculate_matrix(reference, alternate, strategy, params);
        let m = alternate.len();
        let btrack = &self.btrack;
        let diag_start = &self.diag_start;
        // cell (p1, p2) lives on diagonal d = p1 + p2, whose first interior row is max(1, d - m)
        let bt = |p1: usize, p2: usize| {
            let d = p1 + p2;
            btrack[diag_start[d] + p1 - d.saturating_sub(m).max(1)]
        };
        backtrack(reference.len() as i32, alternate.len() as i32, &self.last_col, &self.bottom_row, strategy, bt)
    }

    /// `SmithWatermanJavaAligner.calculateMatrix`, evaluated along anti-diagonals. Leaves the bottom score
    /// row in `self.bottom_row`, the last score column in `self.last_col` and the back-track values in
    /// `self.btrack`.
    fn calculate_matrix(&mut self, reference: &[u8], alternate: &[u8], strategy: SWOverhangStrategy, parameters: &SWParameters) {
        let n = reference.len();
        let m = alternate.len();
        let w_open = parameters.gap_open_penalty;
        let w_extend = parameters.gap_extend_penalty;
        let simd = match (detect_sw_simd(), self.max_simd) {
            (_, Some(0)) => SwSimd::Base,
            #[cfg(target_arch = "x86_64")]
            (SwSimd::Avx512, Some(1)) => SwSimd::Avx2,
            (best, _) => best,
        };

        if self.btrack.len() < n * m {
            self.btrack.resize(n * m, 0);
        }
        self.diag_start.clear();
        self.diag_start.resize(n + m + 1, 0);
        for v in [&mut self.h0, &mut self.h1, &mut self.h2, &mut self.v1, &mut self.v2, &mut self.vs1, &mut self.vs2, &mut self.g1, &mut self.g2, &mut self.gs1, &mut self.gs2] {
            v.clear();
            v.resize(n + 1, 0);
        }
        self.alt_rev.clear();
        self.alt_rev.extend(alternate.iter().rev());
        self.last_col.clear();
        self.last_col.resize(n + 1, 0);
        self.bottom_row.clear();
        self.bottom_row.resize(m + 1, 0);

        // sw[0][j] and sw[i][0]
        let init_edges = strategy == SWOverhangStrategy::Indel || strategy == SWOverhangStrategy::LeadingIndel;
        let edge = |k: usize| -> i32 {
            if init_edges && k >= 1 { w_open.wrapping_add(w_extend.wrapping_mul(k as i32 - 1)) } else { 0 }
        };
        self.last_col[0] = edge(m);
        self.bottom_row[0] = edge(n);

        // diagonal 0 is the single cell sw[0][0] = 0 (h0); diagonal 1 holds sw[0][1] (row 0) and sw[1][0] (row 1)
        self.h0[0] = 0;
        self.h1[0] = edge(1);
        self.h1[1] = edge(1);
        self.v1[0] = LOW_INIT_VALUE;
        self.vs1[0] = 0;
        self.g1[1] = LOW_INIT_VALUE;
        self.gs1[1] = 0;

        let mut bt_pos = 0usize;
        for d in 2..=(n + m) {
            let lo = d.saturating_sub(m).max(1);
            let hi = n.min(d - 1);
            let len = hi + 1 - lo;
            self.diag_start[d] = bt_pos;
            let slices = DiagSlices {
                up: &self.h1[lo - 1..hi],
                left: &self.h1[lo..=hi],
                diag: &self.h0[lo - 1..hi],
                v_prev: &self.v1[lo - 1..hi],
                vs_prev: &self.vs1[lo - 1..hi],
                g_prev: &self.g1[lo..=hi],
                gs_prev: &self.gs1[lo..=hi],
                ref_bases: &reference[lo - 1..hi],
                // alt[j-1] with j = d - i is alt_rev[m - d + i]
                alt_bases_rev: &self.alt_rev[m + lo - d..m + hi + 1 - d],
                h_out: &mut self.h2[lo..=hi],
                v_out: &mut self.v2[lo..=hi],
                vs_out: &mut self.vs2[lo..=hi],
                g_out: &mut self.g2[lo..=hi],
                gs_out: &mut self.gs2[lo..=hi],
                bt_out: &mut self.btrack[bt_pos..bt_pos + len],
            };
            match simd {
                SwSimd::Base => diag_kernel_base(slices, parameters),
                // SAFETY: the features were detected at run time by `detect_sw_simd`.
                #[cfg(target_arch = "x86_64")]
                SwSimd::Avx2 => unsafe { diag_kernel_avx2(slices, parameters) },
                #[cfg(target_arch = "x86_64")]
                SwSimd::Avx512 => unsafe { diag_kernel_avx512(slices, parameters) },
            }
            bt_pos += len;
            // border cells of this diagonal: sw[0][d] (top row) and sw[d][0] (first column)
            if d <= m {
                self.h2[0] = edge(d);
                self.v2[0] = LOW_INIT_VALUE;
                self.vs2[0] = 0;
            }
            if d <= n {
                self.h2[d] = edge(d);
                self.g2[d] = LOW_INIT_VALUE;
                self.gs2[d] = 0;
            }
            if d >= m && d - m >= 1 {
                self.last_col[d - m] = self.h2[d - m];
            }
            if d >= n && d - n >= 1 {
                self.bottom_row[d - n] = self.h2[n];
            }
            // rotate the diagonals
            std::mem::swap(&mut self.h0, &mut self.h1);
            std::mem::swap(&mut self.h1, &mut self.h2);
            std::mem::swap(&mut self.v1, &mut self.v2);
            std::mem::swap(&mut self.vs1, &mut self.vs2);
            std::mem::swap(&mut self.g1, &mut self.g2);
            std::mem::swap(&mut self.gs1, &mut self.gs2);
        }
    }
}

/// One-shot convenience wrapper around [`SmithWatermanAligner::align`] (allocates a fresh aligner; prefer
/// keeping a [`SmithWatermanAligner`] around in hot code).
pub fn align(reference: &[u8], alternate: &[u8], params: &SWParameters, strategy: SWOverhangStrategy) -> SWAlignment {
    SmithWatermanAligner::new().align(reference, alternate, params, strategy)
}
