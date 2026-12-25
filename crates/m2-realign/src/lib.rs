//! `FilterAlignmentArtifacts` (GATK 4.6.1.0, `tools/walkers/realignmentfilter`): marks variants whose supporting
//! reads, collapsed into consensus "unitigs", realign with BWA-MEM equally well somewhere else. See NOTES.md.

pub mod bamout;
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
    /// write `##source=FilterAlignmentArtifacts` (GATK omits it with `--add-output-vcf-command-line false`)
    pub source_line: bool,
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
            source_line: true,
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
    region_reads_and_window(contexts, vc, tid, contig_len, indel_start_tolerance).0
}

/// GATK's failure for a variant whose reads include an unmapped one (a read placed at its mate's position, which
/// only gets this far with the mapped-read filter disabled): `AssemblyRegion.add` builds `new SimpleInterval(read)`
/// and an unmapped read has no contig.
pub fn variant_reads_unmapped_error(contexts: &[Vec<Read>], vc: &Record, indel_start_tolerance: i32) -> Option<String> {
    let names: std::collections::HashSet<&str> = contexts.iter().flatten().filter(|r| support::supports_variant(r, vc, indel_start_tolerance)).map(|r| r.name.as_str()).collect();
    contexts.iter().flatten().any(|r| r.is_unmapped() && names.contains(r.name.as_str())).then(|| {
        format!("{}:{}: a read of this variant is unmapped (placed at its mate's position). GATK fails here with java.lang.IllegalArgumentException: Invalid interval. Contig:null start:0 end:0 (its message names the next variant); keep MappedReadFilter on", vc.contig, vc.pos)
    })
}

/// [`region_reads`] with the assembly window: `AssemblyRegion.getSpan()` (as constructed, not clipped to the
/// contig) and `getPaddedSpan()` (extension 0, clipped to the contig).
pub fn region_reads_and_window(contexts: &[Vec<Read>], vc: &Record, tid: i32, contig_len: i64, indel_start_tolerance: i32) -> (Vec<Read>, Loc, Loc) {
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
    let span = Loc::new(tid, (first - ASSEMBLY_PADDING).max(1), last + ASSEMBLY_PADDING);
    // AssemblyRegion trims its padded span (extension 0) to the contig
    let padded = Loc::new(tid, span.start, span.end.min(contig_len));
    // (byte)(minBaseQualityScore - 1) with Mutect2's default of 10
    (finalize_region(&variant_reads, padded, 9), span, padded)
}

/// `java.util.PriorityQueue` of the per-file iterators of `MergingIterator`: which of several files with a variant
/// at the same position comes first is decided by the heap, so the heap is reproduced.
struct JavaPriorityQueue<K: Ord + Copy> {
    /// (key of the iterator's next element, file)
    heap: Vec<(K, usize)>,
}

impl<K: Ord + Copy> JavaPriorityQueue<K> {
    fn offer(&mut self, e: (K, usize)) {
        // siftUp
        let mut k = self.heap.len();
        self.heap.push(e);
        while k > 0 {
            let parent = (k - 1) >> 1;
            if e.0 >= self.heap[parent].0 {
                break;
            }
            self.heap[k] = self.heap[parent];
            k = parent;
        }
        self.heap[k] = e;
    }

    fn poll(&mut self) -> Option<(K, usize)> {
        let result = *self.heap.first()?;
        let x = self.heap.pop().expect("non-empty");
        let n = self.heap.len();
        if n > 0 {
            // siftDown(0, x)
            let mut k = 0;
            let half = n >> 1;
            while k < half {
                let mut child = (k << 1) + 1;
                let right = child + 1;
                if right < n && self.heap[child].0 > self.heap[right].0 {
                    child = right;
                }
                if x.0 <= self.heap[child].0 {
                    break;
                }
                self.heap[k] = self.heap[child];
                k = child;
            }
            self.heap[k] = x;
        }
        Some(result)
    }
}

/// The driving variants of a `MultiVariantWalker`: the records of all `-V` files merged by (contig, start) as
/// `MultiVariantDataSource` / htsjdk's `MergingIterator` do. `contig_index`: position of a contig in the merged dictionary.
pub fn merged_records<'a>(inputs: &'a [VcfFile], contig_index: &dyn Fn(&str) -> i64) -> Vec<&'a Record> {
    if inputs.len() == 1 {
        return inputs[0].records.iter().collect();
    }
    let key = |f: usize, i: usize| {
        let r = &inputs[f].records[i];
        (contig_index(&r.contig), r.pos)
    };
    let mut next = vec![0usize; inputs.len()];
    let mut queue = JavaPriorityQueue { heap: Vec::new() };
    for (f, input) in inputs.iter().enumerate() {
        if !input.records.is_empty() {
            queue.offer((key(f, 0), f));
        }
    }
    let mut out = Vec::with_capacity(inputs.iter().map(|i| i.records.len()).sum());
    while let Some((_, f)) = queue.poll() {
        out.push(&inputs[f].records[next[f]]);
        next[f] += 1;
        if next[f] < inputs[f].records.len() {
            queue.offer((key(f, next[f]), f));
        }
    }
    out
}

/// `VCFUtils.smartMergeHeaders` as `MultiVariantDataSource.getMergedHeader` uses it for several `-V` files: the lines
/// of every header in sorted order; of the lines with the same key (key and ID for INFO, FORMAT, FILTER, contig and
/// ALT lines) the first one stays. (The promotion of differing `Number` / `Type` fields is not reproduced.)
pub fn smart_merge_header_lines(inputs: &[VcfFile]) -> Vec<String> {
    let mut seen: std::collections::HashSet<String> = std::collections::HashSet::new();
    let mut out = Vec::new();
    for input in inputs {
        let mut lines: Vec<&String> = input.header.meta_lines.iter().filter(|l| !l.starts_with("##fileformat=")).collect();
        lines.sort_by(|a, b| a.as_bytes().cmp(b.as_bytes())); // stable: contig lines stay in their order only if equal; the output is sorted again
        // getMetaDataInSortedOrder keeps the contig lines in dictionary order
        let contigs: Vec<&String> = input.header.meta_lines.iter().filter(|l| l.starts_with("##contig=")).collect();
        let mut contig_iter = contigs.into_iter();
        for l in lines {
            let l = if l.starts_with("##contig=") { contig_iter.next().expect("contig line") } else { l };
            let body = &l[2..];
            let key_name = body.split('=').next().unwrap_or("");
            let mut key = key_name.to_string();
            if matches!(key_name, "INFO" | "FORMAT" | "FILTER" | "contig" | "ALT") {
                if let Some(id) = body.split_once("<ID=").map(|(_, r)| r.split([',', '>']).next().unwrap_or("")) {
                    key = format!("{key_name}-{id}");
                }
            }
            if seen.insert(key) {
                out.push(l.clone());
            }
        }
    }
    out
}

/// Runs the tool. `inputs`: the `-V` files in command-line order. `ref_contigs` are the contig names of the `-R`
/// reference in order (the index of the variant's contig among them is compared with the contig index of the best
/// realignment in the BWA image).
#[allow(clippy::too_many_arguments)]
pub fn run_filter_alignment_artifacts(
    inputs: &[VcfFile],
    reader: &mut MergedBamReader,
    header: &MergedHeader,
    read_params: &Params,
    ref_contigs: &[String],
    index: &BwaMemIndex,
    args: &FaaArgs,
    extra_header_lines: &[String],
    out_vcf: &Path,
    mut bamout: Option<&mut bamout::FaaBamout>,
) -> Res<FaaSummary> {
    let mut aligner = BwaMemAligner::new(index);
    aligner.set_min_seed_length(args.min_seed_length);
    aligner.set_drop_ratio(args.drop_ratio as f32);
    aligner.set_split_factor(args.split_factor as f32);
    aligner.set_flag(MEM_F_ALL);

    let mut add: Vec<String> = HEADER_LINES.iter().map(|s| s.to_string()).collect();
    if args.source_line {
        add.push("##source=FilterAlignmentArtifacts".to_string());
    }
    add.extend(extra_header_lines.iter().cloned());
    // one -V: the header of the file; several: the merged header, which has no samples (the records keep their
    // genotype columns, as htsjdk writes the unparsed genotypes of a lazily decoded record)
    let merged_meta;
    let (meta_lines, chrom_line): (&[String], &str) = if inputs.len() == 1 {
        (&inputs[0].header.meta_lines, &inputs[0].header.chrom_line)
    } else {
        merged_meta = smart_merge_header_lines(inputs);
        (&merged_meta, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
    };
    let mut info_meta = inputs[0].header.info.clone();
    for input in &inputs[1..] {
        for (k, v) in &input.header.info {
            info_meta.entry(k.clone()).or_insert_with(|| v.clone());
        }
    }
    let header_lines = vcf::merged_sorted_header(meta_lines, &[], &add);
    let mut w = vcf::create_text(out_vcf).map_err(|e| format!("{}: {e}", out_vcf.display()))?;
    for l in &header_lines {
        writeln!(w, "{l}")?;
    }
    writeln!(w, "{chrom_line}")?;

    let mut summary = FaaSummary { input_records: inputs.iter().map(|i| i.records.len()).sum(), ..Default::default() };
    // the merged dictionary of the variants: the contig lines of the headers, else the reads' dictionary
    let mut contig_order: std::collections::HashMap<String, i64> = std::collections::HashMap::new();
    for l in smart_merge_header_lines(inputs).iter().filter(|l| l.starts_with("##contig=")) {
        if let Some(id) = l.split_once("<ID=").map(|(_, r)| r.split([',', '>']).next().unwrap_or("")) {
            let n = contig_order.len() as i64;
            contig_order.entry(id.to_string()).or_insert(n);
        }
    }
    let contig_index = |c: &str| match contig_order.get(c) {
        Some(&i) => i,
        None => header.seq_dict.tid(c).map_or(i64::MAX, |t| contig_order.len() as i64 + t as i64),
    };
    // variants the walker sees: the variant filter, then -L
    let mut selected: Vec<(&Record, i32)> = Vec::new();
    for vc in merged_records(inputs, &contig_index) {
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
            if let Some(e) = variant_reads_unmapped_error(&contexts, vc, args.indel_start_tolerance) {
                w.flush().map_err(|e| e.to_string())?;
                return Err(e.into());
            }
            let (reads, span, padded) = region_reads_and_window(&contexts, vc, tid, contig_len, args.indel_start_tolerance);
            if let Some(b) = bamout.as_deref_mut() {
                b.add_variant(header, &reads, span, padded)?;
            }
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
            let info_str = vcf::encode_info(&info, &info_meta);
            cols[7] = &info_str;
            writeln!(w, "{}", cols.join("\t"))?;
            summary.output_records += 1;
        }
        i = j;
    }
    w.flush()?;
    Ok(summary)
}
