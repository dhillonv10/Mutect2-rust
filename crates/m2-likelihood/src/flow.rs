//! Flow-based likelihood arguments (`tools/FlowBasedArgumentCollection` +
//! `tools/walkers/haplotypecaller/FlowBasedAlignmentArgumentCollection`, GATK 4.6.1.0).

/// `FlowBasedAlignmentArgumentCollection` (Mutect2's `MTAC.fbargs`); `Default` = the GATK defaults.
#[derive(Clone, Debug, PartialEq)]
pub struct FlowBasedArgs {
    /// `--flow-use-t0-tag` (false)
    pub use_t0_tag: bool,
    /// `--flow-remove-non-single-base-pair-indels` (false)
    pub remove_longer_than_one_indels: bool,
    /// `--flow-remove-one-zero-probs` (false)
    pub remove_one_to_zero_probs: bool,
    /// `--flow-quantization-bins` (121)
    pub probability_quantization: i32,
    /// `--flow-fill-empty-bins-value` (0.001)
    pub filling_value: f64,
    /// `--flow-symmetric-indel-probs` (false)
    pub symmetric_indels: bool,
    /// `--flow-report-insertion-or-deletion` (false)
    pub only_ins_or_del: bool,
    /// `--flow-disallow-probs-larger-than-call` (false)
    pub disallow_larger_probs: bool,
    /// `--flow-lump-probs` (false)
    pub lump_probs: bool,
    /// `--flow-retain-max-n-probs-base-format` (false)
    pub retain_max_n_probs: bool,
    /// `--flow-probability-scaling-factor` (10)
    pub probability_scaling_factor: i32,
    /// `--flow-order-cycle-length` (4)
    pub flow_order_cycle_length: i32,
    /// `--flow-matrix-mods` (none)
    pub flow_matrix_mods: Option<String>,
    /// `--keep-boundary-flows` (false)
    pub keep_boundary_flows: bool,
    /// `--flow-likelihood-parallel-threads` (0): no effect on the results
    pub flow_likelihood_parallel_threads: i32,
    /// `--flow-likelihood-optimized-comp` (false)
    pub flow_likelihood_optimized_comp: bool,
    /// `--trim-to-haplotype` (true)
    pub trim_to_haplotype: bool,
    /// `--exact-matching` (false)
    pub exact_matching: bool,
}

impl Default for FlowBasedArgs {
    fn default() -> Self {
        FlowBasedArgs {
            use_t0_tag: false, remove_longer_than_one_indels: false, remove_one_to_zero_probs: false, probability_quantization: 121,
            filling_value: 0.001, symmetric_indels: false, only_ins_or_del: false, disallow_larger_probs: false, lump_probs: false,
            retain_max_n_probs: false, probability_scaling_factor: 10, flow_order_cycle_length: 4, flow_matrix_mods: None,
            keep_boundary_flows: false, flow_likelihood_parallel_threads: 0, flow_likelihood_optimized_comp: false,
            trim_to_haplotype: true, exact_matching: false,
        }
    }
}

// ---------------------------------------------------------------------------------------------------------------
// Flow-based reads, haplotypes and the two flow likelihood engines
// (`utils/read/FlowBasedRead`, `FlowBasedKeyCodec`, `FlowBasedReadUtils`, `utils/haplotype/FlowBasedHaplotype`,
// `FlowBasedAlignmentLikelihoodEngine`, `FlowBasedHMMEngine`, `utils/pairhmm/FlowBasedPairHMM`).
// ---------------------------------------------------------------------------------------------------------------

use crate::allele_likelihoods::AlleleLikelihoods;
use crate::engine::{LikelihoodEngineImplementation, LikelihoodParams, PairHmmLikelihoodCalculationEngine, PcrErrorModel};
use m2_core::cigar::{count_clipped_bases_tail_op, Tail};
use m2_core::types::CigarOp;
use m2_core::haplotype::Haplotype;
use m2_core::read_utils;
use m2_core::types::Read;
use m2_math::pairhmm;

/// `FlowBasedReadUtils.ReadGroupInfo` of one read group of the merged header (indexed like `Read::read_group`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct FlowReadGroupInfo {
    /// the `FO` attribute if this is a flow platform
    pub flow_order: Option<String>,
    /// the `mc` attribute (12 if absent); 0 if not a flow platform
    pub max_class: i32,
    pub is_flow_platform: bool,
}

impl FlowReadGroupInfo {
    /// `new ReadGroupInfo(readGroup)`; `Err` is the `RuntimeException` for an Ultima read group without a flow order.
    pub fn new(id: &str, platform: Option<&str>, flow_order: Option<&str>, mc: Option<&str>) -> Result<Self, String> {
        // NGSPlatform.fromReadGroupPL: the first platform (in enum order) one of whose names the upper-cased PL contains
        const NAMES: [(&[&str], u8); 10] = [(&["ILLUMINA", "SLX", "SOLEXA"], 0), (&["SOLID"], 0), (&["454", "LS454"], 1), (&["COMPLETE"], 0), (&["PACBIO"], 0),
            (&["IONTORRENT"], 0), (&["CAPILLARY"], 0), (&["HELICOS"], 0), (&["ULTIMA"], 2), (&["UNKNOWN"], 0)];
        let kind = match platform {
            None => 0,
            Some(pl) => { let pl = pl.to_uppercase(); NAMES.iter().find(|(names, _)| names.iter().any(|n| pl.contains(n))).map(|x| x.1).unwrap_or(0) }
        };
        let is_flow_platform = match kind {
            1 => true,
            2 => { if flow_order.is_none() { return Err(format!("Malformed Ultima read group identified, aborting: {id}")); } true }
            _ => false,
        };
        if !is_flow_platform { return Ok(FlowReadGroupInfo { flow_order: None, max_class: 0, is_flow_platform: false }); }
        let max_class = match mc { None => MAX_CLASS, Some(s) => s.parse::<i32>().map_err(|_| format!("For input string: \"{s}\""))? };
        Ok(FlowReadGroupInfo { flow_order: flow_order.map(str::to_string), max_class, is_flow_platform: true })
    }
}

/// `FlowBasedRead.MAX_CLASS`
pub const MAX_CLASS: i32 = 12;
/// marks an absent `t0` tag in `Read::base_del_quals` of a flow read (see [`flow_tags`])
pub const NO_T0: u8 = 0xFF;

/// Where the flow tags of a read travel. `m2_core::types::Read` has no tag storage, so when a flow engine is
/// selected the reader puts the `tp` array (signed bytes, one per base) into `base_ins_quals` and the phred values
/// of the `t0` string (or [`NO_T0`]) into `base_del_quals`. Both are clipped with the bases exactly like GATK clips
/// `FlowBasedRead.HARD_CLIPPED_TAGS` (`SAMRecordToGATKReadAdapter.hardClipAttributes`), and no flow code path reads
/// the BI / BD qualities.
pub mod flow_tags {
    use m2_core::types::Read;
    use m2_core::flow_tags::TI_FORMAT;
    use m2_core::read_tags::KrTags;
    fn is_ti(read: &Read) -> bool { read.base_del_quals.as_deref().and_then(|q| q.first()) == Some(&TI_FORMAT) }
    /// the `tp` values of the read, `None` if the read has no flow matrix tag
    pub fn tp(read: &Read) -> Option<&[u8]> { read.base_ins_quals.as_deref().filter(|_| !is_ti(read)) }
    /// the phred values of the `t0` tag
    pub fn t0(read: &Read) -> Option<&[u8]> { read.base_del_quals.as_deref().filter(|q| q.first() != Some(&super::NO_T0) && q.first() != Some(&TI_FORMAT)) }
    /// the `ti` values of a read of the vestigial per-base format (no `tp`)
    pub fn ti(read: &Read) -> Option<&[u8]> { read.base_ins_quals.as_deref().filter(|_| is_ti(read)) }
    /// the tags of a read of the vestigial sparse format (`kr`, no `tp`)
    pub fn kr(read: &Read) -> Option<std::sync::Arc<KrTags>> {
        if m2_core::read_tags::wanted() & m2_core::read_tags::FLOW_KR == 0 { return None; }
        m2_core::read_tags::get(&read.name, read.flags, read.tid, read.start).kr
    }
    /// `FlowBasedReadUtils.hasFlowTags`
    pub fn has_flow_tags(read: &Read) -> bool { read.base_ins_quals.is_some() || kr(read).is_some() }
}

/// `FlowBasedKeyCodec.baseArrayToKey(bases, flowOrder)`; `Err` is GATK's exception text.
pub fn base_array_to_key(bases: &[u8], flow_order: &[u8]) -> Result<Vec<i32>, String> {
    let mut result = Vec::with_capacity(bases.len() * 2);
    let (mut loc, mut flow_number, mut period_guard) = (0usize, 0usize, 0usize);
    let period = flow_order.len();
    while loc < bases.len() {
        let flow_base = flow_order[flow_number % period];
        if bases[loc] != flow_base && bases[loc] != b'N' {
            result.push(0);
            period_guard += 1;
            if period_guard > period {
                return Err(format!("baseArrayToKey periodGuard tripped, on {}, flowOrder: {} This probably indicates the presence of a base (value) in the sequence that is not included in the provided flow order",
                    String::from_utf8_lossy(bases), String::from_utf8_lossy(flow_order)));
            }
        } else {
            let mut count = 0;
            while loc < bases.len() && (bases[loc] == flow_base || bases[loc] == b'N') { loc += 1; count += 1; }
            result.push(count);
            period_guard = 0;
        }
        flow_number += 1;
    }
    Ok(result)
}

/// `FlowBasedKeyCodec.getKeyToBase(key)` (Java throws on an empty key; here an empty result)
pub fn get_key_to_base(key: &[i32]) -> Vec<i32> {
    let mut result = vec![0i32; key.len()];
    if key.is_empty() { return result; }
    result[0] = -1;
    for i in 1..key.len() { result[i] = result[i - 1] + key[i - 1]; }
    result
}

/// `FlowBasedKeyCodec.getFlowToBase(flowOrder, expectedLength)`
pub fn get_flow_to_base(flow_order: &[u8], expected_length: usize) -> Vec<u8> { (0..expected_length).map(|i| flow_order[i % flow_order.len()]).collect() }

/// `FlowBasedKeyCodec.baseArrayToKeySpace(bases, keyLength, array, defaultQual, flowOrder)`
pub fn base_array_to_key_space(bases: &[u8], key_length: usize, base_spaced: &[u8], default_qual: u8, flow_order: &[u8]) -> Vec<u8> {
    assert!(bases.len() == base_spaced.len(), "Read and qual arrays do not match");
    let mut result = vec![0u8; key_length];
    let (mut loc, mut flow_number) = (0usize, 0usize);
    let mut last_qual = default_qual;
    let period = flow_order.len();
    while loc < bases.len() {
        let flow_base = flow_order[flow_number % period];
        if bases[loc] != flow_base && bases[loc] != b'N' {
            result[flow_number] = last_qual;
        } else {
            let mut qual = i8::MAX;
            while loc < bases.len() && (bases[loc] == flow_base || bases[loc] == b'N') { qual = qual.min(base_spaced[loc] as i8); loc += 1; }
            result[flow_number] = qual as u8;
            last_qual = qual as u8;
        }
        flow_number += 1;
    }
    result
}

/// `FlowBasedReadUtils.findLeftClipping(baseClipping, flow2base, key)` (also `findRightClipping` on the reversed arrays)
pub fn find_clipping(base_clipping: i32, flow2base: &[i32], key: &[i32]) -> [i32; 2] {
    if base_clipping == 0 { return [0, 0]; }
    let mut stop_clip = 0usize;
    for i in 0..flow2base.len() {
        if flow2base[i] + key[i] >= base_clipping { stop_clip = i; break; }
    }
    [stop_clip as i32, base_clipping - flow2base[stop_clip] - 1]
}

/// `FlowBasedReadUtils.getFlowMatrixModsInstructions(flowMatrixMods, maxHmer)`
pub fn get_flow_matrix_mods_instructions(flow_matrix_mods: Option<&str>, max_hmer: i32) -> Result<Option<Vec<i32>>, String> {
    let Some(mods) = flow_matrix_mods else { return Ok(None) };
    let mut instructions = vec![0i32; max_hmer as usize + 1];
    let toks: Vec<&str> = mods.split(',').collect();
    let mut i = 0;
    while i + 1 < toks.len() {
        let hmer: i64 = toks[i].parse().map_err(|_| format!("For input string: \"{}\"", toks[i]))?;
        if hmer < 0 || hmer as usize >= instructions.len() { return Err(format!("The index {hmer} must be >= 0 and < {}", instructions.len())); }
        instructions[hmer as usize] = toks[i + 1].parse().map_err(|_| format!("For input string: \"{}\"", toks[i + 1]))?;
        i += 2;
    }
    Ok(Some(instructions))
}

/// `FlowBasedRead`: built from the production (`tp`) flow matrix format, or from one of the vestigial formats
/// (`kr` with `kh` / `kf` / `kd`, else `ti`) when the read has no `tp` tag.
#[derive(Clone, Debug)]
pub struct FlowRead {
    /// `seqLength()`: the number of bases of the read
    pub seq_length: usize,
    /// `getStart()` / `getEnd()` of the read
    pub start: i64,
    pub end: i64,
    pub key: Vec<i32>,
    pub flow2base: Vec<i32>,
    pub flow_order: Vec<u8>,
    /// `flowMatrix[hmer][flow]`
    pub flow_matrix: Vec<Vec<f64>>,
    pub max_hmer: usize,
    pub valid_key: bool,
    pub base_clipped: bool,
    pub trim_left_base: i32,
    pub trim_right_base: i32,
    per_hmer_min_error_prob: f64,
    /// `direction == Direction.SYNTHESIS`: key and matrix are in the order of the flows (the vestigial `kr`
    /// format until `applyAlignment`); the `tp` and `ti` formats are always in reference order
    synthesis_direction: bool,
    /// `isBaseFormat()`: the read has a `tp` or `ti` tag
    base_format: bool,
    /// `isReverseStrand()`
    reverse_strand: bool,
    /// lengths of the hard clips at the ends of the cigar (0 if none)
    hard_clip: (i32, i32),
}

const MINIMAL_READ_LENGTH: i32 = 10;
const MINIMAL_CALL_PROB: f64 = 0.1;

/// Lengths of the hard clips at the start and end of the cigar (`findLeftClippingFromCigar`: 0 unless the first /
/// last element is `H`).
fn hard_clips(read: &Read) -> (i32, i32) {
    let c = &read.cigar;
    let len = |e: Option<&m2_core::types::CigarElement>| e.filter(|e| e.op == CigarOp::H).map_or(0, |e| e.len as i32);
    (len(c.first()), len(c.last()))
}

fn find_first_non_zero(a: &[i32]) -> Option<usize> { a.iter().position(|&x| x != 0) }
fn find_last_non_zero(a: &[i32]) -> Option<usize> { a.iter().rposition(|&x| x != 0) }

impl FlowRead {
    /// `new FlowBasedRead(read, flowOrder, maxHmer, fbargs)`; errors are GATK's exceptions.
    pub fn new(read: &Read, flow_order: &[u8], max_hmer: i32, fbargs: &FlowBasedArgs) -> Result<FlowRead, String> {
        let Some(tp) = flow_tags::tp(read) else {
            // the vestigial formats: `kr` first, then `ti`
            let mut r = if let Some(kr) = flow_tags::kr(read) {
                Self::from_kr(read, &kr, flow_order, max_hmer, fbargs)?
            } else if let Some(ti) = flow_tags::ti(read) {
                Self::from_ti(read, ti, flow_order, max_hmer, fbargs)?
            } else {
                return Err(format!("FlowBasedRead can only be used on flow reads. failing read: {}", read.name));
            };
            r.finish_construction(read, max_hmer, fbargs)?;
            return Ok(r);
        };
        let max_hmer_u = max_hmer as usize;
        let mut per_hmer_min_error_prob = fbargs.filling_value;
        let mut total_min_error_prob = per_hmer_min_error_prob;
        // readFlowMatrix
        let key = base_array_to_key(&read.bases, flow_order)?;
        let flow2base = get_key_to_base(&key);
        let flow_order_array = get_flow_to_base(flow_order, key.len());
        let quals = &read.quals;
        if per_hmer_min_error_prob == 0.0 {
            // estimateMinErrorProb
            let mut max_qual = 0.0f64;
            for &q in quals { if (q as i8 as f64) > max_qual { max_qual = q as i8 as f64; } }
            if max_qual == 0.0 { max_qual = 40.0; }
            total_min_error_prob = 10f64.powf(-max_qual / 10.0);
            per_hmer_min_error_prob = total_min_error_prob / max_hmer as f64;
        }
        let mut flow_matrix = vec![vec![per_hmer_min_error_prob; key.len()]; max_hmer_u + 1];
        let t0 = flow_tags::t0(read);
        let mut special_treatment_for_zero_calls = false;
        if let (Some(t0), true) = (t0, fbargs.use_t0_tag) {
            special_treatment_for_zero_calls = true;
            if t0.len() != tp.len() { return Err(format!("Illegal read len(t0)!=len(qual): {}", read.name)); }
        }
        let probs: Vec<f64> = quals.iter().map(|&q| 10f64.powf(-(q as i8 as f64) / 10.0)).collect();
        let t0probs: Vec<f64> = if special_treatment_for_zero_calls { (0..quals.len()).map(|i| 10f64.powf(-(t0.unwrap()[i] as i8 as f64) / 10.0)).collect() } else { vec![0.0; quals.len()] };
        let mut r = FlowRead { seq_length: read.bases.len(), start: read_utils::get_start(read), end: read_utils::get_end(read), key, flow2base, flow_order: flow_order_array,
            flow_matrix: Vec::new(), max_hmer: max_hmer_u, valid_key: true, base_clipped: false, trim_left_base: 0, trim_right_base: 0, per_hmer_min_error_prob,
            synthesis_direction: false, base_format: true, reverse_strand: read.is_reverse(), hard_clip: hard_clips(read) };
        let mut qual_ofs = 0usize;
        for i in 0..r.key.len() {
            let run = r.key[i];
            if run > 0 {
                // parseSingleHmer
                for b in qual_ofs..qual_ofs + run as usize {
                    let t = tp[b] as i8 as i32;
                    if t != 0 {
                        let loc = (run + t).min(max_hmer).max(0) as usize;
                        if flow_matrix[loc][i] == per_hmer_min_error_prob { flow_matrix[loc][i] = probs[b]; } else { flow_matrix[loc][i] += probs[b]; }
                    }
                }
            }
            if run == 0 && special_treatment_for_zero_calls {
                // parseZeroQuals
                if !(qual_ofs == 0 || qual_ofs == t0probs.len()) {
                    let mut prob0 = t0probs[qual_ofs - 1].min(t0probs[qual_ofs]);
                    if prob0 <= total_min_error_prob * 3.0 { prob0 = 0.0; }
                    flow_matrix[1][i] = flow_matrix[1][i].max(prob0);
                }
            }
            let mut total_error_prob = 0.0;
            for row in flow_matrix.iter().take(max_hmer_u) { total_error_prob += row[i]; }
            let call_prob = MINIMAL_CALL_PROB.max(1.0 - total_error_prob);
            flow_matrix[(run.min(max_hmer)) as usize][i] = call_prob;
            qual_ofs += run as usize;
        }
        r.flow_matrix = flow_matrix;
        r.apply_filtering_flow_matrix(fbargs);
        r.finish_construction(read, max_hmer, fbargs)?;
        Ok(r)
    }

    /// The end of the constructor, common to all formats: `implementMatrixMods` and the spreading of the boundary
    /// flows.
    fn finish_construction(&mut self, read: &Read, max_hmer: i32, fbargs: &FlowBasedArgs) -> Result<(), String> {
        let r = self;
        // implementMatrixMods
        if let Some(instr) = get_flow_matrix_mods_instructions(fbargs.flow_matrix_mods.as_deref(), max_hmer)? {
            for hmer in 0..instr.len() {
                let hmer2 = instr[hmer];
                if hmer2 != 0 {
                    let hmer2 = hmer2 as usize;
                    for pos in 0..r.key.len() {
                        if r.flow_matrix[hmer][pos] > r.flow_matrix[hmer2][pos] { r.flow_matrix[hmer2][pos] = r.flow_matrix[hmer][pos]; }
                        if hmer > hmer2 { r.flow_matrix[hmer][pos] = 0.0; }
                    }
                }
            }
        }
        // spread the boundary flow probabilities when the read is not hard clipped on that side
        if !fbargs.keep_boundary_flows {
            let unmapped = read.is_unmapped();
            if unmapped || count_clipped_bases_tail_op(&read.cigar, Tail::Left, CigarOp::H) == 0 { r.spread_flow_length_probs_across_counts_at_flow(find_first_non_zero(&r.key)); }
            if unmapped || count_clipped_bases_tail_op(&read.cigar, Tail::Right, CigarOp::H) == 0 { r.spread_flow_length_probs_across_counts_at_flow(find_last_non_zero(&r.key)); }
        }
        Ok(())
    }

    fn empty(read: &Read, key: Vec<i32>, flow_order: &[u8], max_hmer: i32, synthesis_direction: bool, base_format: bool) -> FlowRead {
        let max_hmer_u = max_hmer as usize;
        let flow2base = get_key_to_base(&key);
        let flow_order_array = get_flow_to_base(flow_order, key.len());
        // perHmerMinErrorProb is only set on the `tp` path: the vestigial formats fill the matrix with 0
        let flow_matrix = vec![vec![0.0; key.len()]; max_hmer_u + 1];
        FlowRead { seq_length: read.bases.len(), start: read_utils::get_start(read), end: read_utils::get_end(read), key, flow2base, flow_order: flow_order_array,
            flow_matrix, max_hmer: max_hmer_u, valid_key: true, base_clipped: false, trim_left_base: 0, trim_right_base: 0, per_hmer_min_error_prob: 0.0,
            synthesis_direction, base_format, reverse_strand: read.is_reverse(), hard_clip: hard_clips(read) }
    }

    /// `readVestigialFlowMatrixFromTI`: base qualities plus a `ti` flag per base that says whether the alternative
    /// to the called hmer is one base shorter (0) or longer.
    fn from_ti(read: &Read, ti: &[u8], flow_order: &[u8], max_hmer: i32, fbargs: &FlowBasedArgs) -> Result<FlowRead, String> {
        let key = base_array_to_key(&read.bases, flow_order)?;
        let mut r = Self::empty(read, key, flow_order, max_hmer, false, true);
        let quals = &read.quals;
        // QualityUtils.qualToErrorProb((double) qual) * 2
        let mut probs: Vec<f64> = quals.iter().map(|&q| 10f64.powf(q as i8 as f64 / -10.0) * 2.0).collect();
        let mut qual_ofs = 0usize;
        for i in 0..r.key.len() {
            let run = r.key[i];
            if run == 1 { probs[qual_ofs] /= 2.0; }
            if run <= max_hmer {
                let call = if run > 0 { 1.0 - probs[qual_ofs] } else { 1.0 };
                r.flow_matrix[run as usize][i] = MINIMAL_CALL_PROB.max(call);
            }
            if run != 0 {
                if quals[qual_ofs] != 40 {
                    let run1 = if ti[qual_ofs] == 0 { run - 1 } else { run + 1 };
                    if run1 <= max_hmer && run <= max_hmer { r.flow_matrix[run1 as usize][i] = probs[qual_ofs] / r.flow_matrix[run as usize][i]; }
                    if run <= max_hmer { let v = r.flow_matrix[run as usize][i]; r.flow_matrix[run as usize][i] = v / v; }
                }
                qual_ofs += run as usize;
            }
        }
        r.apply_filtering_flow_matrix(fbargs);
        Ok(r)
    }

    /// `readVestigialFlowMatrixFromKR`: the key itself (`kr`) and a sparse list of matrix cells: hmer (`kh`), flow
    /// (`kf`) and phred-like probability (`kd`).
    fn from_kr(read: &Read, tags: &m2_core::read_tags::KrTags, flow_order: &[u8], max_hmer: i32, fbargs: &FlowBasedArgs) -> Result<FlowRead, String> {
        use m2_core::read_tags::IntArrayTag;
        // getAttributeAsIntArray(name, isSigned): only a byte[] is affected by isSigned
        let ints = |t: &IntArrayTag, name: &str, signed: bool| -> Result<Option<Vec<i32>>, String> {
            match t {
                IntArrayTag::Absent => Ok(None),
                IntArrayTag::Values { values, bytes } => Ok(Some(if *bytes && !signed { values.iter().map(|&v| v & 0xff).collect() } else { values.clone() })),
                IntArrayTag::WrongType => Err(format!("Attribute {name} not of (or convertible to) type integer array")),
            }
        };
        let key = ints(&tags.kr, "kr", true)?.ok_or_else(|| format!("read missing flow matrix attribute: tp ({})", read.name))?;
        if let Some(&bad) = key.iter().find(|&&k| k < 0) { return Err(format!("{}: negative hmer length {bad} in the kr tag (GATK: NegativeArraySizeException or ArrayIndexOutOfBoundsException)", read.name)); }
        let n_flows = key.len();
        let mut r = Self::empty(read, key, flow_order, max_hmer, true, false);
        // ArrayUtils.addAll(tag, key part): an absent tag is just the key part
        let mut kh = ints(&tags.kh, "kh", true)?.unwrap_or_default();
        let mut kf = ints(&tags.kf, "kf", false)?.unwrap_or_default();
        let mut kd = ints(&tags.kd, "kd", true)?.unwrap_or_default();
        kh.extend_from_slice(&r.key);
        kf.extend(0..n_flows as i32);
        kd.extend(std::iter::repeat(0).take(n_flows));
        // quantizeProbs: 6 * int / (float) int is a float
        let bin_size = ((6 * fbargs.probability_scaling_factor) as f32 / fbargs.probability_quantization as f32) as f64;
        let java_byte = |x: f64| -> i32 { (x as i32) as i8 as i32 };  // (byte) of a double: to int (saturating), then the low 8 bits
        for v in kd.iter_mut() {
            if *v > 0 { *v = java_byte(bin_size * java_byte(*v as f64 / bin_size) as f64 + 1.0); }
        }
        // phredToProb, fillFlowMatrix
        let max_hmer_u = max_hmer as usize;
        for i in 0..kh.len() {
            let (Some(&pos), Some(&d)) = (kf.get(i), kd.get(i)) else {
                return Err(format!("{}: Index {i} out of bounds: the kh, kf and kd tags have different lengths (GATK: ArrayIndexOutOfBoundsException)", read.name));
            };
            let prob = 10f64.powf(-(d as f64) / fbargs.probability_scaling_factor as f64).max(r.per_hmer_min_error_prob);
            let hmer = (kh[i] & 0xff) as usize;
            if pos < 0 || pos as usize >= n_flows { return Err(format!("{}: Index {pos} out of bounds for length {n_flows} (kf tag; GATK: ArrayIndexOutOfBoundsException)", read.name)); }
            let cell = &mut r.flow_matrix[hmer.min(max_hmer_u)][pos as usize];
            *cell = cell.max(prob);
        }
        r.apply_filtering_flow_matrix(fbargs);
        Ok(r)
    }

    fn spread_flow_length_probs_across_counts_at_flow(&mut self, flow_to_spread: Option<usize>) {
        let Some(f) = flow_to_spread else { return };
        let call = self.key[f];
        assert!(call != 0, "Boundary key value should not be zero for the spreading");
        let call = call as usize;
        // Java: for (i = call; i < maxHmer + 1; i++)
        let number_to_fill = self.max_hmer as i64 - call as i64 + 1;
        let mut total = 0.0;
        for i in call..self.max_hmer + 1 { total += self.flow_matrix[i][f]; }
        let fill_prob = (total / number_to_fill as f64).max(self.per_hmer_min_error_prob);
        for i in call..self.max_hmer + 1 { self.flow_matrix[i][f] = fill_prob; }
    }

    fn n_flows(&self) -> usize { self.key.len() }

    fn apply_filtering_flow_matrix(&mut self, fbargs: &FlowBasedArgs) {
        let (mh, nf, min) = (self.max_hmer, self.n_flows(), self.per_hmer_min_error_prob);
        if fbargs.disallow_larger_probs {
            for i in 0..nf { for j in 0..mh + 1 { if self.flow_matrix[j][i] > 1.0 { self.flow_matrix[j][i] = 1.0; } } }
        }
        if fbargs.remove_longer_than_one_indels {
            for i in 0..nf { for j in 0..mh + 1 { if (j as i32 - self.key[i]).abs() > 1 { self.flow_matrix[j][i] = min; } } }
        }
        if fbargs.remove_one_to_zero_probs {
            for i in 0..nf { if self.key[i] == 0 { for j in 1..mh + 1 { self.flow_matrix[j][i] = min; } } }
        }
        if fbargs.lump_probs {
            for i in 0..mh {
                for j in 0..nf {
                    let fkey = self.key[j];
                    if self.flow_matrix[i][j] <= min { continue; }
                    if (i as i32 - fkey) < -1 {
                        self.flow_matrix[(fkey - 1) as usize][j] += self.flow_matrix[i][j];
                        self.flow_matrix[i][j] = min;
                    } else if (i as i32 - fkey) > 1 {
                        self.flow_matrix[(fkey + 1) as usize][j] += self.flow_matrix[i][j];
                        self.flow_matrix[i][j] = min;
                    }
                }
            }
        }
        // clipProbs
        let probability_threshold = min * 3.0;
        for i in 0..mh { for j in 0..nf { if self.flow_matrix[i][j] <= probability_threshold && self.key[j] != i as i32 { self.flow_matrix[i][j] = min; } } }
        if fbargs.symmetric_indels {
            for i in 0..nf {
                let idx = self.key[i];
                if idx > 1 && (idx as usize) < mh {
                    let idx = idx as usize;
                    let prob = (self.flow_matrix[idx - 1][i] + self.flow_matrix[idx + 1][i]) / 2.0;
                    self.flow_matrix[idx - 1][i] = prob;
                    self.flow_matrix[idx + 1][i] = prob;
                }
            }
        }
        if fbargs.only_ins_or_del {
            for i in 0..nf {
                let idx = self.key[i];
                if idx > 1 && (idx as usize) < mh {
                    let idx = idx as usize;
                    if self.flow_matrix[idx - 1][i] > min && self.flow_matrix[idx + 1][i] > min {
                        let fix_cell = if self.flow_matrix[idx - 1][i] > self.flow_matrix[idx + 1][i] { idx + 1 } else { idx - 1 };
                        self.flow_matrix[fix_cell][i] = min;
                    }
                }
            }
        }
        if fbargs.retain_max_n_probs {
            // reportMaxNProbsHmer: keep the (key + 1) / 2 + 1 highest probabilities of rows 0 .. maxHmer - 1
            for i in 0..nf {
                let mut tmp: Vec<f64> = (0..mh).map(|j| self.flow_matrix[j][i]).collect();
                let k = ((self.key[i] + 1) / 2 + 1) as usize;
                // findKthLargest: a min-heap capped at k elements; its head is the k-th largest (the smallest if fewer)
                tmp.sort_by(|a, b| b.partial_cmp(a).unwrap_or(std::cmp::Ordering::Equal));
                let Some(&kth_highest) = tmp.get(k.min(tmp.len()).saturating_sub(1)) else { continue };
                for j in 0..mh { if self.flow_matrix[j][i] < kth_highest { self.flow_matrix[j][i] = min; } }
            }
        }
    }

    /// `getProb(flow, hmer)`
    #[inline]
    pub fn get_prob(&self, flow: usize, hmer: i32) -> f64 {
        let prob = self.flow_matrix[if (hmer as i64) < self.max_hmer as i64 { hmer as usize } else { self.max_hmer }][flow];
        if prob <= 1.0 { prob } else { 1.0 }
    }

    /// `applyAlignment()`. A base-format (`tp`, `ti`) read: `applyClipping(0, 0, 0, 0, false)`. A `kr` read is first
    /// turned into reference order if it is on the reverse strand, and then loses the flows of the bases its
    /// cigar says were hard clipped.
    pub fn apply_alignment(&mut self) {
        if self.synthesis_direction && self.reverse_strand {
            for row in self.flow_matrix.iter_mut() { row.reverse(); }
            self.key.reverse();
            self.flow2base = get_key_to_base(&self.key);
            // SequenceUtil.reverseComplement
            self.flow_order.reverse();
            for b in self.flow_order.iter_mut() {
                *b = match *b { b'A' => b'T', b'T' => b'A', b'C' => b'G', b'G' => b'C', b'a' => b't', b't' => b'a', b'c' => b'g', b'g' => b'c', o => o };
            }
        }
        let (mut l, mut r) = ([0, 0], [0, 0]);
        if !self.base_format {
            if self.hard_clip.0 > 0 { l = find_clipping(self.hard_clip.0, &self.flow2base, &self.key); }
            if self.hard_clip.1 > 0 {
                let rkey: Vec<i32> = self.key.iter().rev().copied().collect();
                r = find_clipping(self.hard_clip.1, &get_key_to_base(&rkey), &rkey);
            }
        }
        self.apply_clipping(l[0], l[1], r[0], r[1], false);
        self.synthesis_direction = false;
    }

    /// `applyBaseClipping(clipLeftBase, clipRightBase, spread)`; `read_length` is `getLength()`
    pub fn apply_base_clipping(&mut self, clip_left_base: i32, clip_right_base: i32, spread: bool) {
        let l = find_clipping(clip_left_base, &self.flow2base, &self.key);
        let rkey: Vec<i32> = self.key.iter().rev().copied().collect();
        let r = find_clipping(clip_right_base, &get_key_to_base(&rkey), &rkey);
        if (self.seq_length as i32) - clip_left_base - clip_right_base < MINIMAL_READ_LENGTH {
            self.valid_key = false;
        } else {
            self.apply_clipping(l[0], l[1], r[0], r[1], spread);
            self.valid_key = true;
        }
        self.base_clipped = true;
        self.trim_left_base = clip_left_base;
        self.trim_right_base = clip_right_base;
    }

    fn apply_clipping(&mut self, clip_left: i32, left_hmer_clip: i32, clip_right: i32, right_hmer_clip: i32, spread: bool) {
        let kl = self.key.len() as i32;
        if clip_left < 0 || clip_right < 0 || clip_left >= kl || clip_right >= kl {
            panic!("Weird read clip calculated: left/right/keyLength {clip_left}/{clip_right}/{kl}");
        }
        let mh2 = self.max_hmer as i32 + 2;
        if left_hmer_clip < 0 || right_hmer_clip < 0 || left_hmer_clip >= mh2 || right_hmer_clip >= mh2 {
            panic!("Weird read clip calculated: left/right/maxHmer+2 {left_hmer_clip}/{right_hmer_clip}/{mh2}");
        }
        let original_length = self.key.len();
        let (mut clip_left, mut clip_right) = (clip_left as usize, clip_right as usize);
        self.key[clip_left] -= left_hmer_clip;
        let mut shift_left = true;
        while self.key[clip_left] == 0 { clip_left += 1; shift_left = false; }
        self.key[original_length - clip_right - 1] -= right_hmer_clip;
        let mut shift_right = true;
        while self.key[original_length - 1 - clip_right] == 0 { clip_right += 1; shift_right = false; }
        self.key = self.key[clip_left..original_length - clip_right].to_vec();
        self.flow2base = get_key_to_base(&self.key);
        self.flow_order = self.flow_order[clip_left..original_length - clip_right].to_vec();
        for row in self.flow_matrix.iter_mut() { *row = row[clip_left..original_length - clip_right].to_vec(); }
        if shift_left { self.shift_column_up(0, left_hmer_clip as usize); }
        if shift_right { let last = self.key.len() - 1; self.shift_column_up(last, right_hmer_clip as usize); }
        if spread {
            self.spread_flow_length_probs_across_counts_at_flow(find_first_non_zero(&self.key));
            self.spread_flow_length_probs_across_counts_at_flow(find_last_non_zero(&self.key));
        }
    }

    fn shift_column_up(&mut self, colnum: usize, shift: usize) {
        let n = self.flow_matrix.len();
        for i in 0..n - shift { self.flow_matrix[i][colnum] = self.flow_matrix[i + shift][colnum]; }
        for i in n - shift..n { self.flow_matrix[i][colnum] = 0.0; }
    }

    pub fn trimmed_start(&self) -> i64 { self.trim_left_base as i64 + self.start }
    pub fn trimmed_end(&self) -> i64 { self.end - self.trim_right_base as i64 }
    /// `getFlowOrder()`: the first `flowOrderCycleLength` flows of the (clipped) flow order array
    pub fn flow_order_cycle(&self, cycle_length: usize) -> &[u8] { &self.flow_order[..cycle_length.min(self.flow_order.len())] }
}

/// `FlowBasedHaplotype`
#[derive(Clone, Debug)]
pub struct FlowHaplotype {
    pub key: Vec<i32>,
    r_key: Vec<i32>,
    flow2base: Vec<i32>,
    r_flow2base: Vec<i32>,
    pub flow_order: Vec<u8>,
}

impl FlowHaplotype {
    pub fn new(haplotype: &Haplotype, flow_order: &[u8]) -> Result<FlowHaplotype, String> {
        let key = base_array_to_key(&haplotype.bases, flow_order)?;
        let flow2base = get_key_to_base(&key);
        let r_key: Vec<i32> = key.iter().rev().copied().collect();
        let r_flow2base = get_key_to_base(&r_key);
        let flow_order = get_flow_to_base(flow_order, key.len());
        Ok(FlowHaplotype { key, r_key, flow2base, r_flow2base, flow_order })
    }
    pub fn find_left_clipping(&self, base_clipping: i32) -> [i32; 2] { find_clipping(base_clipping, &self.flow2base, &self.key) }
    pub fn find_right_clipping(&self, base_clipping: i32) -> [i32; 2] { find_clipping(base_clipping, &self.r_flow2base, &self.r_key) }
}

const ALIGNMENT_UNCERTAINTY: usize = 4;
const COMMON_PROB_VALUE_1: f64 = 0.988;
const COMMON_PROB_VALUE_2: f64 = 0.001;

/// commons-math `Precision.equals(x, y)` (within 1 ULP)
fn precision_equals(x: f64, y: f64) -> bool {
    const SGN_MASK: i64 = i64::MIN;
    let mut xi = x.to_bits() as i64;
    let mut yi = y.to_bits() as i64;
    if xi < 0 { xi = SGN_MASK.wrapping_sub(xi); }
    if yi < 0 { yi = SGN_MASK.wrapping_sub(yi); }
    (xi.wrapping_sub(yi)).abs() <= 1 && !x.is_nan() && !y.is_nan()
}

/// `FlowBasedAlignmentLikelihoodEngine.haplotypeReadMatching(haplotype, read)` (and `haplotypeReadMatchingExactLength`)
pub fn haplotype_read_matching(hap: &Haplotype, fh: &FlowHaplotype, read: &FlowRead, fbargs: &FlowBasedArgs) -> f64 {
    assert!(read.base_clipped || !fbargs.trim_to_haplotype, "Reads should be trimmed to the haplotype");
    if !read.valid_key { return f64::NEG_INFINITY; }
    if fbargs.exact_matching { return flow_likelihood_score(fh, read, 0, fh.key.len(), fbargs.flow_likelihood_optimized_comp); }
    let cigar = hap.cigar.as_deref().expect("haplotype without a cigar");
    let haplotype_start = read_utils::get_read_index_for_reference_coordinate(hap.get_start(), cigar, read.trimmed_start()).0;
    let haplotype_end = read_utils::get_read_index_for_reference_coordinate(hap.get_start(), cigar, read.trimmed_end()).0;
    let haplotype_length = haplotype_end - haplotype_start;
    let read_length = read.seq_length as i32;
    let hap_len = hap.bases.len() as i32;
    let uncertainty = (read_length - haplotype_length).max(0);
    let left_clip = (haplotype_start - uncertainty).max(0);
    let right_clip = (hap_len - haplotype_end - 1 - uncertainty).max(0);
    if left_clip >= hap_len || right_clip >= hap_len { return f64::NEG_INFINITY; }
    let l = fh.find_left_clipping(left_clip);
    let r = fh.find_right_clipping(right_clip);
    let (mut clip_left, mut clip_right) = (l[0], r[0]);
    let key_len = fh.key.len() as i32;
    if clip_left >= key_len || clip_right >= key_len { return f64::NEG_INFINITY; }
    assert!(l[1] >= 0 && r[1] >= 0, "Negative hmer clips found. Check");
    let unc = ALIGNMENT_UNCERTAINTY as i32;
    clip_left = if clip_left - unc > 0 { clip_left - unc } else { 0 };
    clip_right = if key_len - clip_right + unc < key_len { key_len - clip_right + unc } else { key_len };
    flow_likelihood_score(fh, read, clip_left as usize, clip_right as usize, fbargs.flow_likelihood_optimized_comp)
}

/// `flowLikelihoodScore` / `optimizedFlowLikelihoodScore` (they differ in the log10 of the two common values only)
fn flow_likelihood_score(fh: &FlowHaplotype, read: &FlowRead, clip_left: usize, clip_right: usize, optimized: bool) -> f64 {
    let key_len = clip_right as i64 - clip_left as i64;
    if key_len <= 0 { return f64::NEG_INFINITY; }
    let key = &fh.key[clip_left..clip_right];
    let flow_order = &fh.flow_order[clip_left..clip_right];
    let read_flow_0 = read.flow_order[0];
    let starting_point = flow_order.iter().position(|&b| b == read_flow_0).unwrap_or(0);
    let mut best_alignment = f64::NEG_INFINITY;
    let read_key_len = read.key.len();
    let max_hmer_1 = read.max_hmer as i32 + 1;
    let log1 = COMMON_PROB_VALUE_1.log10();
    let log2 = COMMON_PROB_VALUE_2.log10();
    let mut s = starting_point;
    while s + read_key_len <= key.len() {
        let mut result = 0.0f64;
        for i in 0..read_key_len {
            let mut loc = key[s + i] & 0xff;
            if loc >= max_hmer_1 { loc = max_hmer_1; }
            let prob = read.get_prob(i, loc);
            let log10 = if optimized {
                if precision_equals(prob, COMMON_PROB_VALUE_1) { log1 } else if precision_equals(prob, COMMON_PROB_VALUE_2) { log2 } else { prob.log10() }
            } else { prob.log10() };
            result += log10;
            // shortcut of the optimized version: the result will never rise
            if optimized && result < best_alignment { break; }
        }
        if result > best_alignment { best_alignment = result; }
        s += ALIGNMENT_UNCERTAINTY;
    }
    best_alignment
}

/// The flow order and maximal hmer class of a sample's reads: `FlowBasedReadUtils.getReadGroupInfo(hdr, firstRead)`
/// and `rgInfo.flowOrder.substring(0, fbargs.flowOrderCycleLength)`.
fn sample_flow_order(first: &Read, params: &LikelihoodParams) -> Result<(Vec<u8>, i32), String> {
    if !flow_tags::has_flow_tags(first) { return Err(format!("read must be flow based: {}", first.name)); }
    let info = params.flow_read_groups.get(first.read_group as usize).ok_or_else(|| format!("read {} has no read group", first.name))?;
    let Some(fo) = &info.flow_order else { return Err(format!("the read group of read {} has no flow order (FO); cannot run a flow based likelihood engine", first.name)) };
    let n = params.flow.flow_order_cycle_length as usize;
    if fo.len() < n { return Err(format!("begin 0, end {n}, length {}", fo.len())); }
    Ok((fo.as_bytes()[..n].to_vec(), info.max_class))
}

/// `FlowBasedAlignmentLikelihoodEngine.computeReadLikelihoods` / `FlowBasedHMMEngine.computeReadLikelihoods`
/// (`filterPoorly` and `normalizeLikelihoods` true). The result is in log10 units. Panics with GATK's message where
/// GATK throws.
pub fn compute_read_likelihoods(haplotypes: &[Haplotype], per_sample_read_list: Vec<Vec<Read>>, params: &LikelihoodParams) -> AlleleLikelihoods<Read, Haplotype> {
    let hmm = params.implementation == LikelihoodEngineImplementation::FlowBasedHmm;
    let fbargs = &params.flow;
    if hmm && fbargs.flow_order_cycle_length != 4 {
        panic!("FlowBasedHMMEngine requires flow order of 4 elements but cycle length is specified as {}", fbargs.flow_order_cycle_length);
    }
    let mut result = AlleleLikelihoods::new(haplotypes.to_vec(), per_sample_read_list);
    for s in 0..result.number_of_samples() {
        let mut matrix = result.sample_matrix_mut(s);
        let n = matrix.evidence_count();
        if n == 0 { continue; }
        let (flow_order, max_class) = sample_flow_order(&matrix.evidence()[0], params).unwrap_or_else(|e| panic!("{e}"));
        let mut reads: Vec<FlowRead> = Vec::with_capacity(n);
        for rd in matrix.evidence() {
            let mut fb = FlowRead::new(rd, &flow_order, max_class, fbargs).unwrap_or_else(|e| panic!("{e}"));
            fb.apply_alignment();
            reads.push(fb);
        }
        let haps: Vec<FlowHaplotype> = haplotypes.iter().map(|h| FlowHaplotype::new(h, &flow_order).unwrap_or_else(|e| panic!("{e}"))).collect();
        if hmm {
            let engine = FlowHmm::new(params);
            let evidence = matrix.evidence();
            let values: Vec<Vec<f64>> = reads.iter().zip(evidence).map(|(fr, rd)| engine.read_likelihoods(fr, rd, &haps)).collect();
            for (j, v) in values.iter().enumerate() { for (i, &x) in v.iter().enumerate() { matrix.set(i, j, x); } }
            continue;
        }
        if fbargs.trim_to_haplotype {
            // NOTE: we assume all haplotypes start and end on the same place!
            let (haplotype_start, haplotype_end) = (haplotypes[0].get_start(), haplotypes[0].get_end());
            for fbr in reads.iter_mut() {
                let diff_left = haplotype_start - fbr.start;
                let diff_right = fbr.end - haplotype_end;
                fbr.apply_base_clipping(diff_left.max(0) as i32, diff_right.max(0) as i32, true);
            }
        }
        for (i, (h, fh)) in haplotypes.iter().zip(&haps).enumerate() {
            for (j, fr) in reads.iter().enumerate() { matrix.set(i, j, haplotype_read_matching(h, fh, fr, fbargs)); }
        }
    }
    if haplotypes.is_empty() { return result; }
    let log10_global_read_mismapping_rate = params.log10_global_read_mismapping_rate();
    result.normalize_likelihoods(log10_global_read_mismapping_rate, true);
    // filterPoorlyModeledEvidence(result, dynamicReadDisqualification, expectedErrorRatePerBase, readDisqualificationScale)
    let expected_error_rate = params.expected_error_rate_per_base;
    let log10_error_rate = expected_error_rate.log10();
    let large_event_error_rate = if hmm { 0.001 } else { fbargs.filling_value.max(0.000001) };
    let log10_catastrophic_error_rate = large_event_error_rate.log10();
    let min_true = |read: &Read, cap: bool| -> f64 {
        let len = read.bases.len() as f64;
        let (e, c) = ((len * expected_error_rate).ceil(), (len * large_event_error_rate).ceil());
        let (max_errors, max_catastrophic) = if cap || hmm { (e.max(3.0), c.max(2.0)) } else { (e, c) };
        max_errors * log10_error_rate + max_catastrophic * log10_catastrophic_error_rate
    };
    if params.dynamic_read_disqualification {
        result.filter_poorly_modeled_evidence(|read| {
            // no HMMQuals transient attribute in the flow engines: the base qualities of the read
            let dynamic = PairHmmLikelihoodCalculationEngine::calculate_log10_dynamic_read_qual_threshold(&read.quals, params.read_disqualification_threshold_constant);
            let standard = min_true(read, false);
            if dynamic < standard { dynamic } else { standard }
        });
    } else {
        result.filter_poorly_modeled_evidence(|read| min_true(read, true));
    }
    result
}

/// `FlowBasedHMMEngine` + `FlowBasedPairHMM`
struct FlowHmm<'a> {
    params: &'a LikelihoodParams,
    pcr_indel_error_model_cache: [u8; crate::engine::MAX_REPEAT_LENGTH + 1],
}

const FLOW_SIZE: usize = 4;
const DEFAULT_INDEL_NO_DATA_FILL: u8 = 40;
const DEFAULT_MATCH_NO_DATA_FILL: u8 = 10;

impl<'a> FlowHmm<'a> {
    fn new(params: &'a LikelihoodParams) -> Self {
        let mut cache = [0u8; crate::engine::MAX_REPEAT_LENGTH + 1];
        if params.pcr_error_model.has_rate_factor() {
            let rate_factor = params.pcr_error_model.rate_factor();
            let min = params.flow_hmm_min_usable_indel_score as i8 as i32;
            for (i, c) in cache.iter_mut().enumerate() {
                // getErrorModelAdjustedQual(repeatLength, rateFactor, minUsableIndelScoreToUse)
                *c = min.max(m2_math::mathutils::fast_round(crate::engine::INITIAL_QSCORE - (i as f64 / (rate_factor * std::f64::consts::PI)).exp() + 1.0)) as u8;
            }
        }
        FlowHmm { params, pcr_indel_error_model_cache: cache }
    }

    fn read_likelihoods(&self, fr: &FlowRead, read: &Read, haps: &[FlowHaplotype]) -> Vec<f64> {
        let p = self.params;
        let n = read.bases.len();
        // inputScoreImputator.impute(fbRead)
        let (mut ins, mut del, gcp) = match &p.dragstr_params {
            Some(d) => { let (mut gop, mut gcp) = (Vec::new(), Vec::new()); crate::dragstr::impute(d, &read.bases, &mut gop, &mut gcp); (gop.clone(), gop, gcp) }
            None => (vec![p.flow_hmm_flat_insertion_penalty as u8; n], vec![p.flow_hmm_flat_deletion_penalty as u8; n], vec![p.constant_gcp; n]),
        };
        // applyPCRErrorModel
        if p.pcr_error_model != PcrErrorModel::None {
            for i in 1..n {
                let repeat_length = crate::engine::find_tandem_repeat_units(&read.bases, i - 1).1 as usize;
                let c = self.pcr_indel_error_model_cache[repeat_length];
                ins[i - 1] = ins[i - 1].min(c);
                del[i - 1] = del[i - 1].min(c);
            }
        }
        // capMinimumReadIndelQualities (signed byte comparison)
        let min = p.flow_hmm_min_usable_indel_score as i8;
        for q in ins.iter_mut().chain(del.iter_mut()) { *q = (*q as i8).max(min) as u8; }
        let cycle = fr.flow_order_cycle(p.flow.flow_order_cycle_length as usize).to_vec();
        let key_len = fr.key.len();
        let flow_ins = base_array_to_key_space(&read.bases, key_len, &ins, DEFAULT_INDEL_NO_DATA_FILL, &cycle);
        let flow_del = base_array_to_key_space(&read.bases, key_len, &del, DEFAULT_INDEL_NO_DATA_FILL, &cycle);
        let flow_gcp = base_array_to_key_space(&read.bases, key_len, &gcp, DEFAULT_MATCH_NO_DATA_FILL, &cycle);
        // PairHMMModel.qualToTransProbs(transition, ins, del, gcp): transition[i + 1] of flow i
        let transition: Vec<[f64; pairhmm::TRANS_PROB_ARRAY_LENGTH]> = std::iter::once([0.0; pairhmm::TRANS_PROB_ARRAY_LENGTH])
            .chain((0..key_len).map(|i| pairhmm::qual_to_trans_probs(flow_ins[i], flow_del[i], flow_gcp[i]))).collect();
        haps.iter().map(|h| {
            let starting_point = h.flow_order.iter().position(|&b| b == fr.flow_order[0]).unwrap_or(0);
            Self::sub_compute(starting_point, h, fr, &transition)
        }).collect()
    }

    /// `subComputekeayLikelihoodGivenHaplotypeKeysLog10`; the matrices GATK reuses hold nothing that a later
    /// computation reads, so fresh ones give the same numbers.
    fn sub_compute(hap_start_index: usize, h: &FlowHaplotype, read: &FlowRead, transition: &[[f64; pairhmm::TRANS_PROB_ARRAY_LENGTH]]) -> f64 {
        use pairhmm::{DELETION_TO_DELETION, INDEL_TO_MATCH, INSERTION_TO_INSERTION, MATCH_TO_DELETION, MATCH_TO_INSERTION, MATCH_TO_MATCH};
        let rows = read.key.len() + 1 + FLOW_SIZE;
        let cols = h.key.len() + 1 + FLOW_SIZE;
        let idx = |i: usize, j: usize| i * cols + j;
        let mut m = vec![0.0f64; rows * cols];
        let mut ins = vec![0.0f64; rows * cols];
        let mut del = vec![0.0f64; rows * cols];
        let initial_value = pairhmm::INITIAL_CONDITION / h.key.len() as f64;
        for r in 0..5.min(rows) { for j in 0..cols { del[idx(r, j)] = initial_value; } }
        for i in 1 + FLOW_SIZE..rows {
            let t = &transition[i - FLOW_SIZE];
            let ri = i - 1 - FLOW_SIZE;
            let mut j = ((hap_start_index + i) % FLOW_SIZE) + FLOW_SIZE;
            while j < cols {
                // prior[i][j] (initializePriors); columns FLOW_SIZE and below hold no haplotype flow
                let prior = if j > FLOW_SIZE {
                    let hj = j - 1 - FLOW_SIZE;
                    if h.flow_order[hj] == read.flow_order[ri] { read.get_prob(ri, h.key[hj]) } else { 0.0 }
                } else { 0.0 };
                m[idx(i, j)] = prior * (m[idx(i - 1, j - 1)] * t[MATCH_TO_MATCH] + ins[idx(i - 1, j - 1)] * t[INDEL_TO_MATCH] + del[idx(i - 1, j - 1)] * t[INDEL_TO_MATCH]);
                ins[idx(i, j)] = m[idx(i - FLOW_SIZE, j)] * t[MATCH_TO_INSERTION] + ins[idx(i - FLOW_SIZE, j)] * t[INSERTION_TO_INSERTION];
                del[idx(i, j)] = m[idx(i, j - FLOW_SIZE)] * t[MATCH_TO_DELETION] + del[idx(i, j - FLOW_SIZE)] * t[DELETION_TO_DELETION];
                j += FLOW_SIZE;
            }
        }
        let end_i = rows - 1;
        let mut final_sum_probabilities = 0.0;
        for j in 1..cols { final_sum_probabilities += m[idx(end_i, j)] + ins[idx(end_i, j)]; }
        final_sum_probabilities.log10() - pairhmm::initial_condition_log10()
    }
}
