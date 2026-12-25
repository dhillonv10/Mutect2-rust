# Whole workflows: all-Rust against all-GATK

`mutect2_wdl.sh` and `mito_wdl.sh` run the commands of the Broad WDLs (`scripts/mutect2_wdl/mutect2.wdl` and
`scripts/mitochondria_m2_wdl/` of GATK 4.6.1.0) task by task, with the arguments the WDLs pass, in one of two
modes: `gatk` runs every step with the GATK 4.6.1.0 jar (GATK and its bundled Picard), `rust` runs every step
with `mutect2-rs`. Each run consumes only its own intermediates. `compare.py` then compares every file of the two
runs, and prints the wall time of every step.

```bash
benchmarks/workflows/mutect2_wdl.sh rust out.rust && benchmarks/workflows/mutect2_wdl.sh gatk out.gatk
benchmarks/workflows/compare.py out.gatk out.rust
BAM=chrM.bam SHIFTED_BAM=chrM.shifted.bam benchmarks/workflows/mito_wdl.sh rust mito.rust
benchmarks/workflows/run_all.sh WORK_DIR      # the ten configurations below
```

Inputs are set through environment variables (see the head of each script; defaults are the paths of the
development machine). `NO_COMMAND_LINE=1` adds `--add-output-vcf-command-line false` to the GATK tools that write
VCFs, so that the VCFs of the two runs have the same size and their Tribble indexes can be compared too.

## What is run

**`mutect2_wdl.sh`**: `SplitIntervals`; per shard `GetSampleName`, `Mutect2` with `--bam-output` and
`--f1r2-tar-gz`, `GetPileupSummaries` for tumor and normal; `MergeVcfs`; `GatherBamFiles`, `SortSam`,
`BuildBamIndex`; `MergeMutectStats`; `GatherPileupSummaries` twice; `LearnReadOrientationModel`;
`CalculateContamination`; `FilterMutectCalls`; `FilterAlignmentArtifacts`; and, when `FUNCO_DS` names a data sources
directory, `Funcotator` on the final VCF with the arguments of `scripts/funcotator_wdl/funcotator.wdl`
(`FUNCO_REF_VERSION`, `FUNCO_FORMAT` VCF or MAF, `FUNCO_EXTRA_ARGS`). Not run: the Mutect3 dataset options.

**`mito_wdl.sh`** (`AlignAndCall.wdl` from the calls on, and the last task of `MitochondriaPipeline.wdl`): `Mutect2
--mitochondria-mode` on chrM:576-16024 of the reference and on chrM:8025-9144 of the reference shifted by 8000
bases; `LiftoverVcf` of the shifted calls and `MergeVcfs`; `MergeMutectStats`; `FilterMutectCalls
--mitochondria-mode` and `VariantFiltration` with the blacklist (twice: initial, and with the contamination
estimate); `LeftAlignAndTrimVariants --split-multi-allelics` and `SelectVariants --exclude-filtered` (the
haplochecker input); `LeftAlignAndTrimVariants` again for the final VCF; then `NuMTFilterTool` and
`MTLowHeteroplasmyFilterTool`, which later versions of the WDL add. Not run, because not ported: the subsetting
and alignment tasks (`PrintReads`, `RevertSam`, `SamToFastq`, `bwa`, `MergeBamAlignment`, `MarkDuplicates`), the
coverage metrics, and haplochecker, whose contamination estimate is the `CONTAMINATION` variable. The driver
starts from the two aligned BAMs.

## Results (GATK 4.6.1.0, final build of stage 10, 4-core VM)

"Identical" follows `compare.py`: VCFs line by line without the `##...CommandLine` lines; BAMs as the whole
uncompressed stream; tables, interval lists, stats byte for byte; a `.bai` written by `SortSam` / `BuildBamIndex`
by letting Picard index the Rust BAM and comparing the bytes. "Equivalent" are the F1R2 archives: the alt
histogram columns are in another order (GATK writes them in hash-map order; a known difference of
`--f1r2-tar-gz`), the priors learned from them are identical. "Skipped" are Tribble indexes of VCFs whose
command-line header lines have different lengths (compared in the `NO_COMMAND_LINE` runs), and the four
per-shard `.bai` files that Mutect2 `--bam-output` writes through htslib (valid indexes with other chunk
boundaries than htsjdk's; the BAM streams themselves are identical).

| Configuration | Data | Final records | Files | Identical | Equivalent | Skipped | Different | GATK wall | Rust wall |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|
| `m2_dream4` | DREAM pair 4, tumor-normal, 20:10-11 Mb, 4 shards, contamination | 14 | 56 | 41 | 4 | 11 | 0 | 57.5 s | 2.1 s |
| `m2_dream4_nocl` | the same, `NO_COMMAND_LINE=1` | 14 | 56 | 48 | 4 | 4 | 0 | 57.0 s | 2.2 s |
| `m2_na12878` | NA12878 WGS, tumor-only, 20:10.00-10.24 Mb, 4 shards, contamination | 432 | 47 | 32 | 4 | 11 | 0 | 57.5 s | 4.7 s |
| `m2_na12878_nocl` | the same, `NO_COMMAND_LINE=1` | 432 | 47 | 39 | 4 | 4 | 0 | 56.2 s | 4.5 s |
| `m2_hcc1143` | HCC1143 exome, tumor-normal, 30 Mb of chr20+21, 4 shards, no contamination tables | 47 | 44 | 29 | 4 | 11 | 0 | 95.1 s | 6.0 s |
| `mito_na12878` | GATK's chrM test BAM (reads on chrM:1-1100), and the same reads placed on the shifted reference | 13 | 38 | 25 | 0 | 13 | 0 | 32.2 s | 2.6 s |
| `mito_na12878_nocl` | the same, `NO_COMMAND_LINE=1` | 13 | 38 | 38 | 0 | 0 | 0 | 32.6 s | 2.1 s |
| `mito_sim` | simulated chrM genome, 400x, 191 planted alleles | 1,102 | 38 | 25 | 0 | 13 | 0 | 72.3 s | 16.3 s |
| `mito_sim_nocl` | the same, `NO_COMMAND_LINE=1` | 1,102 | 38 | 38 | 0 | 0 | 0 | 72.3 s | 14.4 s |
| `mito_sim_contaminated` | the same with `CONTAMINATION=0.03 VAF_FILTER_THRESHOLD=0.05` | 1,102 | 38 | 25 | 0 | 13 | 0 | 77.4 s | 14.3 s |
| **Total** | | | **440** | **340** | **20** | **80** | **0** | | |

The per-file results and per-step times of each configuration are in `results/`. Wall times are single runs
(the Rust run first), not benchmarks; most of a GATK step under two seconds is JVM start-up. Two examples:

`m2_hcc1143`:

| step | GATK s | Rust s |
|---|---:|---:|
| SplitIntervals | 1.7 | 0.0 |
| GetSampleName (4) | 6.7 | 0.0 |
| Mutect2 (4 shards, bamout, F1R2) | 68.9 | 3.6 |
| MergeVcfs | 1.6 | 0.0 |
| GatherBamFiles, SortSam, BuildBamIndex | 4.9 | 0.1 |
| MergeMutectStats | 1.5 | 0.0 |
| LearnReadOrientationModel | 5.6 | 2.0 |
| FilterMutectCalls | 2.2 | 0.2 |
| FilterAlignmentArtifacts | 2.1 | 0.0 |
| total | 95.1 | 6.0 |

`mito_sim`:

| step | GATK s | Rust s |
|---|---:|---:|
| Mutect2, reference | 40.4 | 13.3 |
| Mutect2, shifted reference | 6.7 | 2.1 |
| LiftoverVcf, MergeVcfs, MergeMutectStats | 4.8 | 0.0 |
| IndexFeatureFile (blacklist) | 1.6 | 0.0 |
| FilterMutectCalls (2) | 5.7 | 0.8 |
| VariantFiltration (2) | 3.8 | 0.0 |
| LeftAlignAndTrimVariants (2), SelectVariants | 5.6 | 0.0 |
| NuMTFilterTool, MTLowHeteroplasmyFilterTool | 3.8 | 0.0 |
| total | 72.3 | 16.3 |

## Limits of these runs

- The inputs are small: slices of chr20/21 and chrM. `m2_dream4` ends with 14 records, and realignment keeps
  2-12 records per configuration.
- **There was no real whole-genome chrM alignment pair.** `mito_na12878` uses GATK's test BAM, whose reads cover
  chrM:1-1100 only; its shifted-reference BAM was made by moving the same alignments (`shift_sam.py`), not by
  aligning. `mito_sim` is simulated (`make_mito_sim.py`: uniform coverage, substitution errors only, single-end
  reads, planted SNVs, indels and two-alt sites at fractions from 0.01 to 1), so the 1,102 records exercise the
  tools, not the biology. In the simulated data the low-heteroplasmy filter never fires (the NuMT filter marks
  1,026 records).
- Shards run one after the other with all cores; the WDL runs them on separate machines.
- The two programs are given the same BWA index image, panel of normals and resources, made beforehand.

## Making the mitochondria inputs

```bash
# the GATK test BAM on the shifted reference
gatk PrintReads -I NA12878.bam -O na12878.sam
benchmarks/workflows/shift_sam.py na12878.sam shifted.unsorted.sam Homo_sapiens_assembly38.chrM.shifted_by_8000_bases.dict
gatk SortSam -I shifted.unsorted.sam -O na12878.shifted.bam --SORT_ORDER coordinate --CREATE_INDEX true
# simulated reads on both references
benchmarks/workflows/make_mito_sim.py chrM.fasta chrM.shifted_by_8000_bases.fasta blacklist_sites.hg38.chrM.bed sim 400 7
for x in sim sim.shifted; do gatk SamFormatConverter -I $x.sam -O $x.bam; gatk BuildBamIndex -I $x.bam -O $x.bam.bai; done
```
