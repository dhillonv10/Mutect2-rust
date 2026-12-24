//! `FilterAlignmentArtifacts` (GATK 4.6.1.0, `tools/walkers/realignmentfilter`): marks variants whose supporting
//! reads, collapsed into consensus "unitigs", realign with BWA-MEM equally well somewhere else. See NOTES.md.

pub mod joint;
pub mod support;
pub mod unitig;

use m2_active::bam_input::MergedBamReader;
use m2_active::filters::first_failing_filter;
use m2_active::{MergedHeader, Params};
use m2_assembly::prep::finalize_region;
use m2_bwa::{BwaMemAligner, BwaMemIndex, MEM_F_ALL};
use m2_core::types::{Loc, Read};
use m2_filter::vcf::{self, Record, VcfFile};
use std::io::Write;
use std::path::Path;

pub type Res<T> = Result<T, Box<dyn std::error::Error + Send + Sync>>;

pub const ALIGNMENT_ARTIFACT_FILTER_NAME: &str = "alignment";
pub const HEADER_LINES: [&str; 4] = [
    "##FILTER=<ID=alignment,Description=\"Alignment artifact\">",
    "##INFO=<ID=UNITIGS,Number=.,Type=Integer,Description=\"Sizes of reassembled unitigs\">",
    "##INFO=<ID=ALIGN_DIFF,Number=1,Type=Integer,Description=\"Difference in alignment score between best and next-best alignment\">",
    "##INFO=<ID=NALIGNS,Number=1,Type=Integer,Description=\"Number of joint alignments\">",
];
/// `FilterAlignmentArtifacts.ASSEMBLY_PADDING`
const ASSEMBLY_PADDING: i64 = 50;

/// Arguments of the tool with GATK's defaults.
#[derive(Clone, Debug)]
pub struct FaaArgs {
    /// `--indel-start-tolerance` (5)
    pub indel_start_tolerance: i32,
    /// `--dont-skip-filtered-variants`
    pub dont_skip_filtered_variants: bool,
    /// `--max-reasonable-fragment-length` (100000)
    pub max_reasonable_fragment_length: i32,
    /// `--min-aligner-score-difference-per-base` (0.2)
    pub min_aligner_score_difference_per_base: f64,
    /// `--min-mismatch-difference-per-base` (0.02)
    pub min_mismatch_difference_per_base: f64,
    /// `--num-regular-contigs` (250000)
    pub num_regular_contigs: i32,
    /// `--minimum-seed-length` (14)
    pub min_seed_length: i32,
    /// `--drop-ratio` (0.2)
    pub drop_ratio: f64,
    /// `--seed-split-factor` (0.5)
    pub split_factor: f64,
    /// `--combine-variants-distance` (1000)
    pub distance_to_combine_variants: i64,
    /// `--max-distance` (10000)
    pub max_combined_distance: i64,
    /// `-L`: only variants overlapping one of these intervals (tid of the BAM dictionary); empty = all
    pub intervals: Vec<Loc>,
    /// `--ignore-variants-starting-outside-interval`
    pub ignore_variants_starting_outside_interval: bool,
}

impl Default for FaaArgs {
    fn default() -> Self {
        FaaArgs {
            indel_start_tolerance: 5,
            dont_skip_filtered_variants: false,
            max_reasonable_fragment_length: 100_000,
            min_aligner_score_difference_per_base: 0.2,
            min_mismatch_difference_per_base: 0.02,
            num_regular_contigs: 250_000,
            min_seed_length: 14,
            drop_ratio: 0.2,
            split_factor: 0.5,
            distance_to_combine_variants: 1000,
            max_combined_distance: 10_000,
            intervals: Vec::new(),
            ignore_variants_starting_outside_interval: false,
        }
    }
}

#[derive(Debug, Default, Clone)]
pub struct FaaSummary {
    pub input_records: usize,
    pub output_records: usize,
    /// records that received the `alignment` filter
    pub artifacts: usize,
}

/// `VariantContext.getEnd()`: the `END` attribute if present, else start + reference length - 1.
fn variant_end(vc: &Record) -> i64 {
    vc.attribute("END").and_then(|v| v.parse::<i64>().ok()).unwrap_or(vc.pos + vc.reference().len() as i64 - 1)
}

/// `vc.isNotFiltered()`
fn is_not_filtered(vc: &Record) -> bool {
    matches!(vc.cols[6].as_str(), "." | "PASS" | "")
}

/// `ReadsContext` of one variant: the reads overlapping it that pass the Mutect2 read filters.
fn reads_overlapping(reader: &mut MergedBamReader, header: &MergedHeader, params: &Params, loc: Loc) -> Res<Vec<Read>> {
    reader.set_traversal_bounds(&[loc], header).map_err(|e| e.0)?;
    let mut out = Vec::new();
    while let Some((read, extra)) = reader.next_read(header).map_err(|e| e.0)? {
        if first_failing_filter(&read, &extra, header, params).is_none() {
            out.push(read);
        }
    }
    Ok(out)
}

/// `makeAssemblyRegionFromVariantReads` + `finalizeRegion`: the reads the unitigs are built from.
pub fn region_reads(contexts: &[Vec<Read>], vc: &Record, tid: i32, contig_len: i64, indel_start_tolerance: i32) -> Vec<Read> {
    let mut names: std::collections::HashSet<&str> = std::collections::HashSet::new();
    for r in contexts.iter().flatten() {
        if support::supports_variant(r, vc, indel_start_tolerance) {
            names.insert(r.name.as_str());
        }
    }
    let mut variant_reads: Vec<Read> = contexts.iter().flatten().filter(|r| names.contains(r.name.as_str())).cloned().collect();
    variant_reads.sort_by_key(|r| r.start); // stable, as Stream.sorted
    let first = variant_reads.iter().map(|r| r.start).min().unwrap_or(vc.pos);
    let last = variant_reads.iter().map(|r| r.end()).max().unwrap_or_else(|| variant_end(vc));
    // AssemblyRegion trims its padded span (extension 0) to the contig
    let padded = Loc::new(tid, (first - ASSEMBLY_PADDING).max(1), (last + ASSEMBLY_PADDING).min(contig_len));
    // (byte)(minBaseQualityScore - 1) with Mutect2's default of 10
    finalize_region(&variant_reads, padded, 9)
}

/// Runs the tool. `ref_contigs` are the contig names of the `-R` reference in order (the index of the variant's
/// contig among them is compared with the contig index of the best realignment in the BWA image).
#[allow(clippy::too_many_arguments)]
pub fn run_filter_alignment_artifacts(
    input: &VcfFile,
    reader: &mut MergedBamReader,
    header: &MergedHeader,
    read_params: &Params,
    ref_contigs: &[String],
    index: &BwaMemIndex,
    args: &FaaArgs,
    extra_header_lines: &[String],
    out_vcf: &Path,
) -> Res<FaaSummary> {
    let mut aligner = BwaMemAligner::new(index);
    aligner.set_min_seed_length(args.min_seed_length);
    aligner.set_drop_ratio(args.drop_ratio as f32);
    aligner.set_split_factor(args.split_factor as f32);
    aligner.set_flag(MEM_F_ALL);

    let mut add: Vec<String> = HEADER_LINES.iter().map(|s| s.to_string()).collect();
    add.push("##source=FilterAlignmentArtifacts".to_string());
    add.extend(extra_header_lines.iter().cloned());
    let header_lines = vcf::merged_sorted_header(&input.header.meta_lines, &["source"], &add);
    let mut w = vcf::create_text(out_vcf).map_err(|e| format!("{}: {e}", out_vcf.display()))?;
    for l in &header_lines {
        writeln!(w, "{l}")?;
    }
    writeln!(w, "{}", input.header.chrom_line)?;

    let mut summary = FaaSummary { input_records: input.records.len(), ..Default::default() };
    // variants the walker sees: the variant filter, then -L
    let mut selected: Vec<(&Record, i32)> = Vec::new();
    for vc in &input.records {
        if !(args.dont_skip_filtered_variants || is_not_filtered(vc)) {
            continue;
        }
        let tid = header.seq_dict.tid(&vc.contig).ok_or_else(|| format!("contig {} of the VCF is not in the reads' sequence dictionary", vc.contig))?;
        if !args.intervals.is_empty() {
            let span = Loc::new(tid, vc.pos, variant_end(vc));
            let start = Loc::new(tid, vc.pos, vc.pos);
            if !args.intervals.iter().any(|iv| iv.overlaps(&span)) {
                continue;
            }
            if args.ignore_variants_starting_outside_interval && !args.intervals.iter().any(|iv| iv.overlaps(&start)) {
                continue;
            }
        }
        selected.push((vc, tid));
    }

    // MultiVariantWalkerGroupedOnStart: groups of nearby variants share their reads
    let mut i = 0;
    while i < selected.len() {
        let (first_vc, tid) = selected[i];
        let mut j = i + 1;
        let mut last_start = first_vc.pos;
        while j < selected.len() {
            let (vc, t) = selected[j];
            if t != tid || last_start < vc.pos - args.distance_to_combine_variants || first_vc.pos < vc.pos - args.max_combined_distance {
                break;
            }
            last_start = vc.pos;
            j += 1;
        }
        let group = &selected[i..j];
        let mut contexts: Vec<Vec<Read>> = Vec::with_capacity(group.len());
        for (vc, _) in group {
            contexts.push(reads_overlapping(reader, header, read_params, Loc::new(tid, vc.pos, variant_end(vc)))?);
        }
        let contig_len = header.seq_dict.len(tid);
        let variant_contig_index = ref_contigs.iter().position(|c| *c == first_vc.contig).map(|p| p as i32).unwrap_or(-1);
        for (vc, _) in group {
            let reads = region_reads(&contexts, vc, tid, contig_len, args.indel_start_tolerance);
            let unitigs = unitig::get_unitigs(&reads);
            let alignments: Vec<Vec<m2_bwa::BwaMemAlignment>> =
                unitigs.iter().map(|u| joint::keep_realignments(aligner.align_seqs(&[u.as_slice()]).swap_remove(0), args.num_regular_contigs)).collect();
            let joint_alignments = joint::find_joint_alignments(alignments, args.max_reasonable_fragment_length);
            let total_bases: usize = unitigs.iter().map(|u| u.len()).sum();
            let verdict = joint::judge(joint_alignments, variant_contig_index, total_bases, args.min_aligner_score_difference_per_base, args.min_mismatch_difference_per_base);

            let mut info = vc.info.clone();
            let mut set = |k: &str, v: String| match info.iter_mut().find(|(key, _)| key == k) {
                Some(e) => e.1 = Some(v),
                None => info.push((k.to_string(), Some(v))),
            };
            // an empty int[] is written as the missing value
            set("UNITIGS", if unitigs.is_empty() { ".".to_string() } else { unitigs.iter().map(|u| u.len().to_string()).collect::<Vec<_>>().join(",") });
            set("NALIGNS", verdict.joint_alignment_count.to_string());
            if let Some(d) = verdict.score_difference {
                set("ALIGN_DIFF", d.to_string());
            }
            let mut cols: Vec<&str> = vc.cols.iter().map(|s| s.as_str()).collect();
            let filter_str;
            if verdict.is_artifact {
                summary.artifacts += 1;
                // VariantContextBuilder.filter adds to the existing filters; VCFEncoder writes them sorted
                let mut filters: Vec<&str> = if is_not_filtered(vc) { Vec::new() } else { vc.cols[6].split(';').collect() };
                if !filters.contains(&ALIGNMENT_ARTIFACT_FILTER_NAME) {
                    filters.push(ALIGNMENT_ARTIFACT_FILTER_NAME);
                }
                filters.sort_by(|a, b| a.as_bytes().cmp(b.as_bytes()));
                filter_str = filters.join(";");
                cols[6] = &filter_str;
            }
            let info_str = vcf::encode_info(&info, &input.header.info);
            cols[7] = &info_str;
            writeln!(w, "{}", cols.join("\t"))?;
            summary.output_records += 1;
        }
        i = j;
    }
    w.flush()?;
    Ok(summary)
}
