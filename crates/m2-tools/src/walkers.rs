//! The other `LocusWalker` tools around Mutect2: `CollectF1R2Counts` and `GetNormalArtifactData`
//! (+ `GatherNormalArtifactData`), and the table tool `MergeMutectStats`.

use crate::intervals;
use crate::locus::{LocusWalker, State};
use crate::Res;
use m2_active::bam_input::{MergedBamReader, RecordExtra};
use m2_active::f1r2::F1r2Params;
use m2_active::f1r2_standalone::StandaloneF1r2;
use m2_active::filters::{first_failing_filter, FilterCounts};
use m2_active::libs::PileupElement;
use m2_active::MergedHeader;
use m2_core::types::*;
use m2_filter::cmath::BinomialDistribution;
use m2_filter::jmath::{self, double_to_string};
use m2_filter::tables::Table;
use m2_math::random::JavaRandom;
use std::path::{Path, PathBuf};

fn err(e: impl std::fmt::Display) -> Box<dyn std::error::Error + Send + Sync> {
    e.to_string().into()
}

/// Inputs shared by the walkers.
#[derive(Clone, Debug, Default)]
pub struct WalkerInputs {
    /// `-I`
    pub inputs: Vec<PathBuf>,
    /// `-R`
    pub reference: PathBuf,
    /// `-L`, `-XL`, `-ip`, `-ixp`
    pub intervals: Vec<String>,
    pub exclude_intervals: Vec<String>,
    pub interval_padding: i64,
    pub interval_exclusion_padding: i64,
    /// `--interval-set-rule`, `--interval-merging-rule`
    pub interval_rules: crate::intervals::IntervalRules,
    /// `--max-depth-per-sample`
    pub max_depth_per_sample: i32,
    /// the read-filter arguments (`-RF`, `-XRF`, `-DF`, ... and the arguments of the filters), if any were given
    pub read_filters: Option<m2_active::read_filters::ToolReadFilters>,
}

/// The read-filter counts of a walker run, with the summary GATK logs for them.
#[derive(Clone, Debug, Default)]
pub struct WalkCounts {
    pub counts: FilterCounts,
    text: String,
}

impl WalkCounts {
    /// `CountingReadFilter.getSummaryLine()` of the filters that ran
    pub fn summary(&self) -> &str { &self.text }
}

/// `PileupElement` of a walker state (for a deletion the offset is that of the last base before it, as in GATK).
fn element_of(st: &State) -> PileupElement {
    PileupElement { read_id: 0, offset: st.read_offset as i32, cigar_index: st.elem as u32, offset_in_cigar: st.off as u32, current: st.read.cigar[st.elem as usize] }
}

/// Opens the reads, resolves the intervals and runs `on_locus` over every covered locus with Mutect2's standard
/// read filters (`Mutect2Engine.makeStandardMutect2ReadFilters`). Returns the header and the filter counts.
fn walk_with_mutect_filters(w: &WalkerInputs, on_locus: &mut dyn FnMut(&MergedHeader, i32, i64, &crate::locus::Pileup) -> Res<()>) -> Res<(MergedHeader, WalkCounts)> {
    walk_with_mutect_filters_and_apply(w, on_locus, &mut |_| Ok(()))
}

/// [`walk_with_mutect_filters`] with the `apply` hook of [`LocusWalker::walk_with_apply`].
fn walk_with_mutect_filters_and_apply(w: &WalkerInputs, on_locus: &mut dyn FnMut(&MergedHeader, i32, i64, &crate::locus::Pileup) -> Res<()>,
                                      on_apply: &mut dyn FnMut(&mut JavaRandom) -> Res<()>) -> Res<(MergedHeader, WalkCounts)> {
    if w.max_depth_per_sample < 0 {
        return Err(format!("Argument max-depth-per-sample has a bad value: {} should be a positive number", w.max_depth_per_sample).into());
    }
    let (reader, header) = MergedBamReader::open_with_reference(&w.inputs, Some(w.reference.as_path())).map_err(err)?;
    let locs = intervals::resolve_with(&w.intervals, &w.exclude_intervals, w.interval_padding, w.interval_exclusion_padding, &header, w.interval_rules)?;
    let mut params = m2_active::Params::default();
    if let Some(rf) = &w.read_filters {
        // the tool default filters are Mutect2's; anything but a changed mapping quality goes through the configurable chain
        params.min_mapping_quality = rf.args.min_mapping_quality;
        params.max_mapping_quality = rf.args.max_mapping_quality.unwrap_or(i32::MAX);
        if !rf.only_mapping_quality {
            let chain = rf.chain(&m2_active::read_filters::TOOL_DEFAULT_FILTERS, &mut |s| intervals::resolve(s, &[], 0, 0, &header).map_err(|e| e.to_string()))?;
            params.read_filter_chain = Some(std::sync::Arc::new(chain));
        }
    }
    let mut counts = FilterCounts::default();
    {
        let filter = |read: &Read, extra: &RecordExtra, header: &MergedHeader| -> bool {
            counts.processed += 1;
            match first_failing_filter(read, extra, header, &params) {
                Some(i) => {
                    counts.bump(i);
                    false
                }
                None => true,
            }
        };
        let hdr = header.clone();
        let mut walker = LocusWalker::new(reader, header.clone(), locs, w.max_depth_per_sample as usize, Box::new(filter))?;
        // userIntervals != null: -L or -XL given
        let lookahead = !w.intervals.is_empty() || !w.exclude_intervals.is_empty();
        walker.walk_with_apply(lookahead, &mut |tid, pos, pileup| on_locus(&hdr, tid, pos, pileup), on_apply)?;
    }
    let text = counts.summary_for(&params);
    Ok((header, WalkCounts { counts, text }))
}

/// GATK `CollectF1R2Counts`: writes the `.tar.gz` that `LearnReadOrientationModel` reads.
pub fn run_collect_f1r2_counts(w: &WalkerInputs, params: &F1r2Params, output: &Path) -> Res<WalkCounts> {
    let mut reference = m2_active::reference::Reference::open(&w.reference).map_err(err)?;
    let mut collector: Option<StandaloneF1r2> = None;
    let mut contig: Option<(i32, std::sync::Arc<Vec<u8>>)> = None;
    let mut ref_tid_of: Vec<Option<i32>> = Vec::new();
    let (header, counts) = walk_with_mutect_filters(w, &mut |header, tid, pos, pileup| {
        if collector.is_none() {
            collector = Some(StandaloneF1r2::new(params.clone(), &header.samples).map_err(err)?);
            ref_tid_of = header.seq_dict.names.iter().map(|n| reference.dict().tid(n)).collect();
        }
        if contig.as_ref().map(|c| c.0) != Some(tid) {
            let rt = ref_tid_of[tid as usize].ok_or_else(|| format!("contig {} is not in the reference", header.seq_dict.names[tid as usize]))?;
            contig = Some((tid, reference.contig(rt).map_err(err)?));
        }
        let mut elements: Vec<(&Read, PileupElement)> = Vec::new();
        pileup.for_each(|st| elements.push((&st.read, element_of(st))));
        collector.as_mut().unwrap().process(&elements, pos, &contig.as_ref().unwrap().1).map_err(err)
    })?;
    let collector = match collector {
        Some(c) => c,
        None => StandaloneF1r2::new(params.clone(), &header.samples).map_err(err)?,
    };
    collector.finish(output).map_err(err)?;
    Ok(counts)
}

/// One line of the `GetNormalArtifactData` table
#[derive(Clone, Debug, PartialEq)]
pub struct NormalArtifactRecord {
    pub normal_alt_count: i32,
    pub normal_depth: i32,
    pub tumor_alt_count: i32,
    pub tumor_depth: i32,
    pub downsampling: f64,
    pub kind: String,
}

pub const NORMAL_ARTIFACT_COLUMNS: [&str; 6] = ["normal_alt", "normal_dp", "tumor_alt", "tumor_dp", "downsampling", "type"];

fn normal_artifact_text(records: &[NormalArtifactRecord]) -> String {
    let mut s = NORMAL_ARTIFACT_COLUMNS.join("\t");
    s.push('\n');
    for r in records {
        s.push_str(&format!("{}\t{}\t{}\t{}\t{}\t{}\n", r.normal_alt_count, r.normal_depth, r.tumor_alt_count, r.tumor_depth, double_to_string(r.downsampling), r.kind));
    }
    s
}

/// `GetNormalArtifactData.getBaseCounts`: A, C, G, T (non-reference bases only), before insertion, before deletion
fn artifact_base_counts(counts: &mut [i32; 6], st: &State, ref_base: u8) {
    let e = st.read.cigar[st.elem as usize];
    if e.op == CigarOp::D {
        return;
    }
    let at_end = st.off == e.len as i64 - 1;
    let ci = st.elem as usize;
    // isBeforeInsertion: atEndOfCurrentCigar && the adjacent next element is an insertion
    if at_end && st.read.cigar.get(ci + 1).is_some_and(|n| n.op == CigarOp::I) {
        counts[4] += 1;
    } else if at_end && st.read.cigar[ci + 1..].iter().find(|x| matches!(x.op, CigarOp::M | CigarOp::Eq | CigarOp::X | CigarOp::D | CigarOp::N)).is_some_and(|x| x.op == CigarOp::D) {
        // isBeforeDeletionStart: the next on-genome element is a deletion
        counts[5] += 1;
    } else {
        let b = st.read.bases[st.read_offset as usize];
        if b != ref_base {
            let idx = match b {
                b'A' | b'a' | b'*' => 0,
                b'C' | b'c' => 1,
                b'G' | b'g' => 2,
                b'T' | b't' => 3,
                _ => return,
            };
            counts[idx] += 1;
        }
    }
}

/// GATK `GetNormalArtifactData`
pub fn run_get_normal_artifact_data(w: &WalkerInputs, normal_samples: &[String], error_prob: f64, output: &Path) -> Res<(usize, WalkCounts)> {
    let mut reference = m2_active::reference::Reference::open(&w.reference).map_err(err)?;
    let mut contig: Option<(i32, std::sync::Arc<Vec<u8>>)> = None;
    let mut data: Vec<NormalArtifactRecord> = Vec::new();
    let mut is_normal: Vec<bool> = Vec::new();
    // what `apply` knows about the locus when it reaches `rng.nextDouble()` (nothing if it returns before): the
    // draw comes from the generator the downsamplers of --max-depth-per-sample use, at GATK's point in time
    let pending: std::cell::Cell<Option<(f64, i32, i32, i32, i32, bool)>> = std::cell::Cell::new(None);
    let data_cell: std::cell::RefCell<&mut Vec<NormalArtifactRecord>> = std::cell::RefCell::new(&mut data);
    let (_, counts) = walk_with_mutect_filters_and_apply(w, &mut |header, tid, pos, pileup| {
        if is_normal.is_empty() {
            is_normal = header.samples.iter().map(|s| normal_samples.contains(s)).collect();
        }
        if contig.as_ref().map(|c| c.0) != Some(tid) {
            let rt = reference.dict().tid(&header.seq_dict.names[tid as usize]).ok_or_else(|| format!("contig {} is not in the reference", header.seq_dict.names[tid as usize]))?;
            contig = Some((tid, reference.contig(rt).map_err(err)?));
        }
        let ref_base = contig.as_ref().unwrap().1.get(pos as usize - 1).copied().unwrap_or(b'N');
        let (mut normal_counts, mut tumor_counts) = ([0i32; 6], [0i32; 6]);
        let (mut normal_size, mut tumor_size) = (0i32, 0i32);
        pileup.for_each(|st| {
            if is_normal[st.read.sample as usize] {
                normal_size += 1;
                artifact_base_counts(&mut normal_counts, st, ref_base);
            } else {
                tumor_size += 1;
                artifact_base_counts(&mut tumor_counts, st, ref_base);
            }
        });
        // MathUtils.maxElementIndex: first maximum
        let mut best = 0;
        for i in 1..6 {
            if normal_counts[i] > normal_counts[best] {
                best = i;
            }
        }
        let normal_alt = normal_counts[best];
        if normal_alt == 0 || normal_alt as f64 > 0.2 * normal_size as f64 {
            return Ok(());
        }
        let tumor_alt = tumor_counts[best];
        let tumor_p_value = 1.0 - BinomialDistribution::new(tumor_size, error_prob).cumulative_probability(tumor_alt - 1);
        let downsample_prob = jmath::jmax(1.0 - tumor_p_value, 0.05);
        pending.set(Some((downsample_prob, normal_alt, normal_size, tumor_alt, tumor_size, best < 4)));
        Ok(())
    }, &mut |rng| {
        let Some((downsample_prob, normal_alt, normal_size, tumor_alt, tumor_size, snv)) = pending.take() else { return Ok(()) };
        if rng.next_double() > downsample_prob {
            return Ok(());
        } else if tumor_alt as f64 > 0.5 * tumor_size as f64 {
            return Ok(());
        }
        data_cell.borrow_mut().push(NormalArtifactRecord { normal_alt_count: normal_alt, normal_depth: normal_size, tumor_alt_count: tumor_alt, tumor_depth: tumor_size, downsampling: downsample_prob, kind: if snv { "SNV" } else { "INDEL" }.to_string() });
        Ok(())
    })?;
    drop(data_cell);
    std::fs::write(output, normal_artifact_text(&data)).map_err(|e| format!("{}: {e}", output.display()))?;
    Ok((data.len(), counts))
}

/// GATK `GatherNormalArtifactData`: the records of all inputs, in order, in one table.
pub fn gather_normal_artifact_data(inputs: &[PathBuf], output: &Path) -> Res<()> {
    let mut all = Vec::new();
    for p in inputs {
        let t = Table::read(p).map_err(err)?;
        let c: Vec<usize> = NORMAL_ARTIFACT_COLUMNS.iter().map(|n| t.col(n)).collect::<Result<_, _>>().map_err(err)?;
        for r in 0..t.rows.len() {
            let int = |i: usize| -> Res<i32> { t.rows[r][c[i]].parse::<i32>().map_err(|_| err(format!("{}: '{}' is not an integer", t.source, t.rows[r][c[i]]))) };
            all.push(NormalArtifactRecord { normal_alt_count: int(0)?, normal_depth: int(1)?, tumor_alt_count: int(2)?, tumor_depth: int(3)?, downsampling: t.double(r, c[4]).map_err(err)?, kind: t.rows[r][c[5]].clone() });
        }
    }
    std::fs::write(output, normal_artifact_text(&all)).map_err(|e| format!("{}: {e}", output.display()).into())
}

/// GATK `MergeMutectStats`: sums the `callable` statistic of the scattered `.stats` files.
pub fn merge_mutect_stats(stats: &[PathBuf], output: &Path) -> Res<()> {
    // LinkedHashSet<File>: duplicates are read once
    let mut seen: Vec<&PathBuf> = Vec::new();
    for p in stats {
        if !seen.contains(&p) {
            seen.push(p);
        }
    }
    let mut keys: Vec<String> = Vec::new();
    let mut values: Vec<Vec<f64>> = Vec::new();
    for p in seen {
        let t = Table::read(p).map_err(err)?;
        let (cs, cv) = (t.col("statistic").map_err(err)?, t.col("value").map_err(err)?);
        for r in 0..t.rows.len() {
            let key = &t.rows[r][cs];
            let i = match keys.iter().position(|k| k == key) {
                Some(i) => i,
                None => {
                    keys.push(key.clone());
                    values.push(Vec::new());
                    keys.len() - 1
                }
            };
            values[i].push(t.double(r, cv).map_err(err)?);
        }
    }
    let mut text = String::from("statistic\tvalue\n");
    // HashMap<String, _> iteration order
    let order = m2_likelihood::java_hash::java_grouping_by_order(&keys);
    for i in order {
        if keys[i] != "callable" {
            return Err(format!("aggregations list missing key {}", keys[i]).into());
        }
        text.push_str(&format!("{}\t{}\n", keys[i], double_to_string(jmath::stream_sum(values[i].iter().copied()))));
    }
    std::fs::write(output, text).map_err(|e| format!("{}: {e}", output.display()).into())
}
