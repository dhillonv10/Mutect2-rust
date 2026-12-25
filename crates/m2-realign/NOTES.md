# m2-realign

Port of GATK 4.6.1.0 `FilterAlignmentArtifacts` (`tools/walkers/realignmentfilter`: `FilterAlignmentArtifacts`,
`RealignmentEngine`, `RealignmentArgumentCollection`) and the part of `MultiVariantWalkerGroupedOnStart` it uses.

## Public API

```rust
pub struct FaaArgs { .. }            // every tool argument, GATK defaults in Default
pub fn run_filter_alignment_artifacts(input: &VcfFile, reader: &mut MergedBamReader, header: &MergedHeader,
    read_params: &m2_active::Params, ref_contigs: &[String], index: &BwaMemIndex, args: &FaaArgs,
    extra_header_lines: &[String], out_vcf: &Path) -> Res<FaaSummary>;
pub fn region_reads(contexts, vc, tid, contig_len, indel_start_tolerance) -> Vec<Read>;  // variant reads, finalized
pub fn support::supports_variant(read, vc, indel_start_tolerance) -> bool;                // RealignmentEngine.supportsVariant
pub fn unitig::get_unitigs(reads) -> Vec<Vec<u8>>;                                        // getUnitigs
pub fn joint::{keep_realignments, find_joint_alignments, judge};                          // realign filter, findJointAlignments, the decision
```

## What happens per variant (as in GATK)

1. Variants that are already filtered are dropped from the output unless `--dont-skip-filtered-variants`.
2. Variants are grouped (start within 1000 bp of the previous one, group span at most 10 kb). Each variant's reads
   are those overlapping it that pass the Mutect2 read filters. For one variant, the supporting read names are
   collected over the reads of the whole group, and every read of the group with such a name is used, so a read
   overlapping two variants of a group is used twice, as in GATK.
3. `finalizeRegion` on those reads in the window [first start - 50, last end + 50].
4. Unitigs: per locus the consensus base of the pileup (plus a consensus insertion), a new unitig at each coverage
   gap, kept if longer than 30 bases. Java quirks kept: a pileup of one read adds no base (`0 < 1/2` is false in
   integer arithmetic); insertion ties are broken in `java.util.HashMap` order of the inserted strings.
5. Each unitig is aligned with BWA-MEM (`MEM_F_ALL`, seed 14, drop ratio 0.2, split factor 0.5); joint alignments
   over the unitigs; `alignment` filter if the best joint alignment is on another contig, or if the best two are
   closer than the two per-base thresholds. INFO `UNITIGS`, `NALIGNS`, `ALIGN_DIFF` are added.

## Deviations / not ported

* **The re-assembly and likelihood step is not run.** GATK calls `assembleReads`, `computeReadLikelihoods` and
  `realignReadsToTheirBestHaplotype`, but their results only go to `--bam-output`; the unitigs are built from the
  region's finalized reads. (`--bam-output` was not ported at first for that reason; it is since stage 8, see below.) (If GATK's assembler threw on some input, GATK
  would stop where this port continues; not observed.)
* **Ties are not reproducible.** With two or more unitigs GATK picks "the best overlapping alignment" from a
  `HashSet<BwaMemAlignment>` and collects joint alignments in a `HashSet<List<BwaMemAlignment>>`; `BwaMemAlignment`
  has identity hash codes, so the order among equal scores depends on the JVM's earlier allocations. Shown with
  GATK itself: record 20:56887335 of the `tn_3_small` run is `slippage` in a whole-file run and
  `alignment;slippage` with `-L 20:56000000-57500000` (same group, same reads). Here candidates keep BWA's output
  order. Effect seen: 2 of 14,594 compared records.
* Engine-level GATK arguments other than `-L` and `--ignore-variants-starting-outside-interval` (read filter
  arguments, `--ref-padding`, interval padding/exclusion, multiple `-V`) are not accepted. `--kmer-size` and
  `--smith-waterman` do nothing in GATK either (`--kmer-size` is accepted and ignored here).
* `-R` is used for the contig order only (its `.fai`), and to decode CRAM.
* Records keep their genotype columns byte for byte; INFO is re-sorted as htsjdk does.

## How it was tested

Real GATK 4.6.1.0 against the port, non-`##` lines compared; image = chr20+21 of b37 built by GATK unless noted.

| run | options | records | `alignment` | multi-unitig records | result |
|---|---|--:|--:|--:|---|
| DREAM 1-4 tumor-normal | default | 75 / 87 / 326 / 501 | 0 / 1 / 1 / 7 | 0 | identical |
| DREAM 4 tumor-normal | `--dont-skip-filtered-variants` | 525 | 7 | 0 | identical |
| DREAM 3 tumor-normal | all thresholds and aligner options changed, don't-skip | 339 | 20 | 5 | identical |
| DREAM 3 tumor-normal | GATK's 1 Mb test image, don't-skip | 339 | 44 | 6 | 1 record differs (tie, see above) |
| DREAM 1 tumor-only | default | 141 | 0 | 36 | identical |
| DREAM 4 tumor-only | don't-skip | 1,256 | 10 | 167 | identical |
| HCC1143 tumor-normal | don't-skip | 249 | 18 | 19 | identical |
| HCC1143 tumor-only | don't-skip; also `--num-regular-contigs 1` | 1,698 (x2) | 6 | 81 | identical |
| NA12878 WGS | don't-skip | 472 | 0 | 322 | identical |
| NA12878 exome | default | 6,888 | 191 | 104 | 1 record differs (`NALIGNS` 2 vs 3, two unitigs) |

`crates/mutect2-rs/tests/faa_mito.rs` reruns two of these configurations on a 124-record fixture (12 and 20
filtered records) with an image built in the test. Unit tests cover the joint-alignment logic and the tie order
of insertions.

## Stage 8: `--bam-output`, several `-V`, read-filter and interval arguments

* **`--bam-output`** (`src/bamout.rs`, `FaaBamout`). For each variant GATK assembles the variant's reads
  (`AssemblyBasedCallerUtils.assembleReads` with a default `M2ArgumentCollection`), runs PairHMM, realigns each
  read to its best haplotype and hands everything to a `HaplotypeBAMWriter(ALL_POSSIBLE_HAPLOTYPES)`. None of this
  feeds the VCF. The port calls the same crates Mutect2 uses (`m2-assembly`, `m2-likelihood`, `m2-bamout`).
  Differences from Mutect2's bamout: the assembly window is the span of the variant's reads padded by 50 (not
  clipped to the contig for the haplotype records), reads carry `HC` only (no `AR`/`CR` region tags), and the
  header has the tool's own `@PG` record (`--add-output-sam-program-record`, default true) before
  `@PG ID:HaplotypeBAMWriter`.
* **GATK 4.6.1.0 leaves the file empty.** `closeTool` closes only the VCF writer and the BAM writer sorts in
  memory until it is closed, so stock GATK writes a 0-byte `.bam` and `.bai`. Ground truth came from GATK run
  through a subclass whose `closeTool` also closes the writer (nothing else changed).
* **Several `-V`** (`MultiVariantWalkerGroupedOnStart`). Records are merged as htsjdk's `MergingIterator` does: a
  `java.util.PriorityQueue` of the per-file iterators ordered by (contig index, start); its sift order decides
  which file comes first on a tie, so the heap is reproduced (`JavaPriorityQueue`). The header is
  `VCFUtils.smartMergeHeaders` of the inputs and has no sample columns, while the records keep their genotype
  columns (GATK does the same). With one `-V` the input header is used as is, `##source` lines included (stage 4
  dropped them; fixed).
* **Read filters:** the tool's defaults are those of `TOOL_DEFAULT_FILTERS`; `-RF`, `-DF`, `-XRF`,
  `--disable-tool-default-read-filters` and the filters' own arguments go through `ToolReadFilters`, as in the
  other walker tools. Also accepted now: `-XL`, `-ip`, `-ixp`, `-isr`, `-imr`, arguments files, `--sites-only-vcf-output`,
  `--create-output-variant-index/-md5`.
* **Unmapped reads.** With the mapped-read filter off, a read whose mate is unmapped brings that mate (placed at
  the same position) into the assembly region and GATK throws `IllegalArgumentException: Invalid interval.
  Contig:null start:0 end:0`. The port stops at the same variant with an error that says so; the records before
  it are written, as in GATK.

Compared with GATK (VCF body, every BAM record as raw bytes, header lines except the tool's `@PG`):

| run | VCF records | BAM records | result |
|---|--:|--:|---|
| DREAM 1, 2, 3 tumor-normal | 75 / 87 / 326 | 1,302 / 1,556 / 4,934 | identical |
| DREAM 4 tumor-normal, don't-skip | 525 | 4,901 | identical |
| DREAM 3, tumor and normal BAM, no program record | 339 | 5,249 | identical |
| DREAM 1 tumor-only; DREAM 4 tumor-only don't-skip | 141 / 1,256 | 4,001 / 32,697 | identical |
| HCC1143 tumor-normal, two BAMs; tumor-only don't-skip | 27 / 1,698 | 838 / 42,814 | identical |
| HCC1143 tumor-normal don't-skip | 249 | 10,448 | BAM identical; 1 VCF record differs from this GATK run and equals GATK's stage-4 run of the same command (the tie case) |
| NA12878 WGS don't-skip; exome | 472 / 6,888 | 47,026 / 75,343 | identical |
| `--minimum-mapping-quality 50 -L`; `-DF` x2; `-RF` x2 with arguments; `-XRF`, `-XL`, `-ip` | 434 / 434 / 434 / 560 | 11,109 / 11,281 / 4,425 / 6,036 | identical |
| two `-V` (odd/even records); the same file twice; two different call sets with `-L`; three files | 326 / 154 / 610 / 678 | 4,934 / 5,010 / 16,270 / 19,054 | identical |
| `--disable-tool-default-read-filters` | 455 before the failure | - | both fail at the same variant |

`tests/faa_mito.rs::filter_alignment_artifacts_bam_output_inputs_and_read_filters` reruns three of these on a
9-variant fixture in the coordinates of the 300 kb test reference.
