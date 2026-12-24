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
  region's finalized reads. `--bam-output` is therefore not ported. (If GATK's assembler threw on some input, GATK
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
