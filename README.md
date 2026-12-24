# mutect2-rs

A Rust port of **GATK Mutect2** (GATK 4.6.1.0), the somatic short-variant caller.

On every dataset and mode tested, `mutect2-rs` writes VCF records and a `.stats` file that are **byte-identical** to GATK's, while running **11.6x-47.6x faster** in wall-clock time on 4 cores (4.4x-33x faster on a single thread) and using **2.3x-5.4x less memory**.

![Wall-clock speed-up over GATK](docs/figures/speedup.png)

> **Status:** research-grade port of the default short-read code path. Validated on human b37 chr20/21 data only (see [Scope and limitations](#scope-and-limitations)). Because the output is identical to GATK's, accuracy is *equal* to GATK Mutect2, not higher; the gains are speed and memory.

## Results

All numbers below come from `benchmarks/results/runs.tsv` (204 runs: 3 replicates of GATK and of `mutect2-rs` at 1, 2 and 4 threads, for 17 configurations) on a 4-core Intel Xeon 2.1 GHz VM with 15.7 GB RAM (`benchmarks/results/machine.json`). Values are medians of 3 replicates. GATK was run with its defaults (`java -Xmx8g`, native AVX-512 PairHMM with its default 4 OpenMP threads).

### Concordance with GATK

All **153 of 153** `mutect2-rs` benchmark runs produced records byte-identical to GATK's (`diff` of all non-`##` lines) and an identical `.stats` file: 17 configurations x 3 thread counts x 3 replicates, 17,415 records per sweep.

| Dataset | Mode | Reads | Records | GATK wall | mutect2-rs wall (4 thr) | Speed-up | mutect2-rs wall (1 thr) | GATK CPU | mutect2-rs CPU | GATK peak RSS | mutect2-rs peak RSS | Output vs GATK |
|---|---|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|---|
| DREAM 1 | tumor-normal | 47,632 | 77 | 15.2 s | 0.35 s | **43.4x** | 0.48 s | 31.7 s | 0.94 s | 1236 MB | 230 MB | byte-identical (9 runs) |
| DREAM 2 | tumor-normal | 69,653 | 90 | 17.4 s | 0.39 s | **44.6x** | 0.76 s | 36.8 s | 1.13 s | 1180 MB | 236 MB | byte-identical (9 runs) |
| DREAM 3 | tumor-normal | 262,206 | 339 | 26.1 s | 0.93 s | **28.0x** | 2.35 s | 58.1 s | 3.34 s | 1161 MB | 253 MB | byte-identical (9 runs) |
| DREAM 4 | tumor-normal | 342,595 | 525 | 35.5 s | 1.19 s | **29.9x** | 3.20 s | 75.3 s | 4.31 s | 987 MB | 248 MB | byte-identical (9 runs) |
| DREAM 1 | tumor-only | 23,832 | 156 | 15.2 s | 0.32 s | **47.6x** | 0.46 s | 32.6 s | 0.77 s | 1133 MB | 224 MB | byte-identical (9 runs) |
| DREAM 2 | tumor-only | 35,253 | 237 | 16.6 s | 0.47 s | **35.3x** | 0.95 s | 36.1 s | 1.20 s | 1134 MB | 228 MB | byte-identical (9 runs) |
| DREAM 3 | tumor-only | 130,702 | 846 | 24.3 s | 0.75 s | **32.4x** | 1.93 s | 58.1 s | 2.62 s | 1172 MB | 259 MB | byte-identical (9 runs) |
| DREAM 4 | tumor-only | 171,163 | 1,256 | 29.6 s | 0.97 s | **30.5x** | 2.79 s | 71.3 s | 3.47 s | 1019 MB | 265 MB | byte-identical (9 runs) |
| DREAM 4 | tumor-normal + germline resource | 342,595 | 525 | 32.7 s | 1.42 s | **23.0x** | 3.18 s | 72.5 s | 4.98 s | 960 MB | 287 MB | byte-identical (9 runs) |
| DREAM 3 | tumor-only + germline resource + PoN | 130,702 | 835 | 25.0 s | 0.95 s | **26.3x** | 2.28 s | 59.0 s | 2.97 s | 1162 MB | 309 MB | byte-identical (9 runs) |
| DREAM 3+4 | 2 tumors + 2 normals | 604,801 | 863 | 45.5 s | 2.03 s | **22.4x** | 4.83 s | 96.6 s | 7.56 s | 996 MB | 293 MB | byte-identical (9 runs) |
| DREAM 2 | tumor-normal, 4 intervals | 69,653 | 78 | 15.2 s | 0.39 s | **39.0x** | 0.65 s | 33.7 s | 1.11 s | 1196 MB | 231 MB | byte-identical (9 runs) |
| NA12878 WGS | tumor-only | 583,884 | 472 | 13.1 s | 1.13 s | **11.6x** | 1.98 s | 36.3 s | 3.06 s | 648 MB | 261 MB | byte-identical (9 runs) |
| NA12878 exome | tumor-only | 1,548,966 | 9,086 | 102.9 s | 4.17 s | **24.7x** | 13.2 s | 269.7 s | 15.4 s | 1116 MB | 414 MB | byte-identical (9 runs) |
| HCC1143 exome | tumor-normal | 6,648,152 | 249 | 148.6 s | 10.5 s | **14.2x** | 31.5 s | 308.2 s | 40.6 s | 1251 MB | 542 MB | byte-identical (9 runs) |
| HCC1143 exome | tumor-only | 4,391,880 | 1,698 | 39.2 s | 1.81 s | **21.6x** | 5.17 s | 91.6 s | 6.74 s | 906 MB | 338 MB | byte-identical (9 runs) |
| HCC1143 exome | tumor-normal + germline resource | 6,648,152 | 83 | 57.4 s | 4.29 s | **13.4x** | 13.1 s | 129.7 s | 16.5 s | 1429 MB | 411 MB | byte-identical (9 runs) |

The four DREAM sets are GATK's own integration-test BAMs (synthetic tumours with spiked-in truth); NA12878 WGS/exome are germline samples run tumor-only (a stress test with thousands of calls); HCC1143 is a real tumor/normal exome cell-line pair (chr20+21).

### Speed

![Wall-clock time](docs/figures/walltime.png)

The largest speed-ups are on the small DREAM sets, where GATK's run time is dominated by JVM start-up and warm-up. The larger exome runs (13x-25x) are the more representative figures. Comparing CPU time rather than wall time, single-threaded `mutect2-rs` uses 7.5x-49x less CPU than GATK (median 16x).

![Thread scaling](docs/figures/scaling.png)

### Memory

![Peak memory](docs/figures/memory.png)

### Where the time goes

![Stage breakdown](docs/figures/stages.png)

### Accuracy against truth

Because the calls are identical, accuracy is identical. For reference, on the DREAM sets (truth VCFs and masks from the GATK repository; "after filtering" = real GATK `FilterMutectCalls` run on each tool's output, PASS records only):

| DREAM set | Mode | Tool | Unfiltered TP / FN / FP | After FilterMutectCalls TP / FN / FP |
|---|---|---|---|---|
| DREAM 1 | tumor-normal | GATK | 75 / 1 / 4 | 75 / 1 / 0 |
| DREAM 1 | tumor-normal | mutect2-rs | 75 / 1 / 4 | 75 / 1 / 0 |
| DREAM 2 | tumor-normal | GATK | 87 / 1 / 3 | 87 / 1 / 0 |
| DREAM 2 | tumor-normal | mutect2-rs | 87 / 1 / 3 | 87 / 1 / 0 |
| DREAM 3 | tumor-normal | GATK | 259 / 6 / 9 | 256 / 9 / 1 |
| DREAM 3 | tumor-normal | mutect2-rs | 259 / 6 / 9 | 256 / 9 / 1 |
| DREAM 4 | tumor-normal | GATK | 368 / 59 / 7 | 360 / 67 / 1 |
| DREAM 4 | tumor-normal | mutect2-rs | 368 / 59 / 7 | 360 / 67 / 1 |
| DREAM 1 | tumor-only | GATK | 75 / 1 / 84 | 75 / 1 / 66 |
| DREAM 1 | tumor-only | mutect2-rs | 75 / 1 / 84 | 75 / 1 / 66 |
| DREAM 2 | tumor-only | GATK | 88 / 0 / 143 | 88 / 0 / 110 |
| DREAM 2 | tumor-only | mutect2-rs | 88 / 0 / 143 | 88 / 0 / 110 |
| DREAM 3 | tumor-only | GATK | 261 / 4 / 414 | 242 / 23 / 340 |
| DREAM 3 | tumor-only | mutect2-rs | 261 / 4 / 414 | 242 / 23 / 340 |
| DREAM 4 | tumor-only | GATK | 372 / 55 / 557 | 358 / 69 / 459 |
| DREAM 4 | tumor-only | mutect2-rs | 372 / 55 / 557 | 358 / 69 / 459 |
| DREAM 4 | tumor-normal + germline resource | GATK | 368 / 59 / 7 | 360 / 67 / 1 |
| DREAM 4 | tumor-normal + germline resource | mutect2-rs | 368 / 59 / 7 | 360 / 67 / 1 |
| DREAM 3 | tumor-only + germline resource + PoN | GATK | 261 / 4 / 403 | 242 / 23 / 331 |
| DREAM 3 | tumor-only + germline resource + PoN | mutect2-rs | 261 / 4 / 403 | 242 / 23 / 331 |

The DREAM BAMs cover only small windows around the truth sites, so the false-positive counts rest on few opportunities; tumor-only runs have many "false positives" because germline variants are not removed without a matched normal.

## Usage

```bash
cargo build --release
```

```bash
target/release/mutect2-rs -R ref.fasta -I tumor.bam -I normal.bam -normal NORMAL_SAMPLE -L 20 -O out.vcf
```

`mutect2-rs --help` lists every argument. Names, short names, meanings and defaults are GATK's; a GATK Mutect2 argument that is not supported is rejected with an error, never silently ignored. Extra options: `--threads`, `--pair-hmm-implementation {FASTEST_AVAILABLE,LOGLESS_CACHING}`, `--timing-json`.

The whole somatic workflow up to filtering runs without GATK:

```bash
target/release/mutect2-rs Mutect2 -R ref.fasta -I tumor.cram -I normal.bam -normal NORMAL_SAMPLE --germline-resource gnomad.vcf.gz --f1r2-tar-gz f1r2.tar.gz -O unfiltered.vcf
```

```bash
target/release/mutect2-rs LearnReadOrientationModel -I f1r2.tar.gz -O priors.tar.gz
```

```bash
target/release/mutect2-rs FilterMutectCalls -R ref.fasta -V unfiltered.vcf --orientation-bias-artifact-priors priors.tar.gz -O filtered.vcf
```

The contamination estimate and the other tools around the caller are subcommands too (GATK's argument names; `mutect2-rs <Tool> --help`):

```
target/release/mutect2-rs GetPileupSummaries -I tumor.bam -V common_sites.vcf.gz -L common_sites.vcf.gz -O tumor.pileups.table
target/release/mutect2-rs GetPileupSummaries -I normal.bam -V common_sites.vcf.gz -L common_sites.vcf.gz -O normal.pileups.table
target/release/mutect2-rs CalculateContamination -I tumor.pileups.table -matched normal.pileups.table -O contamination.table --tumor-segmentation segments.table
target/release/mutect2-rs FilterMutectCalls -R ref.fasta -V unfiltered.vcf.gz --contamination-table contamination.table --tumor-segmentation segments.table -ob-priors priors.tar.gz -O filtered.vcf.gz
```

Requirements: a Rust toolchain, a C compiler and the zlib, bzip2 and lzma headers (for htslib), coordinate-sorted indexed BAM or CRAM files, and a FASTA (plain, or bgzip-compressed with `.gzi`) with a `.fai` index.

## Features beyond the default path

Each feature was compared with GATK 4.6.1.0 run with the same arguments. "Identical" means every non-header VCF line (and the listed side files) is byte-identical. None of these features is part of the speed benchmarks above.

| Feature | Arguments | Compared with GATK on | Result |
|---|---|---|---|
| Filtering | `FilterMutectCalls` subcommand: all filters, three threshold strategies, contamination tables, tumor segmentation, orientation priors, mitochondria and microbial modes | 53 cases (77-9,086 records each) | records, added header lines and `.filteringStats.tsv` identical |
| Workflow tools | `GetPileupSummaries`, `GatherPileupSummaries`, `CalculateContamination`, `CollectF1R2Counts`, `GetNormalArtifactData`, `GatherNormalArtifactData`, `MergeMutectStats`, `CreateSomaticPanelOfNormals` (multi-sample VCF input), `IndexFeatureFile` (`.vcf.gz`); `.vcf.gz` output with `.tbi`, `--create-output-variant-md5`, `--create-output-bam-md5`, `--sites-only-vcf-output` | about 130 tool runs; the whole HCC1143 tumor-normal workflow all-Rust against all-GATK (see `crates/m2-tools/NOTES.md`) | tables and VCFs identical; `.tbi` identical for the same `.vcf.gz` |
| Orientation model | `LearnReadOrientationModel` subcommand | 3 archives, plus the full chains below | priors tables identical |
| F1R2 collection | `--f1r2-tar-gz`, `--f1r2-median-mq`, `--f1r2-min-bq`, `--f1r2-max-depth` | DREAM 1-4 (tumor-normal and tumor-only), NA12878 exome chr21, HCC1143 interval, multi-tumor | alt tables and ref histograms identical; alt histograms identical up to column order, which GATK itself does not keep stable |
| CRAM and compressed FASTA | `-I x.cram`, `-R x.fa.gz` | DREAM pairs 1 and 4 and an HCC1143 interval as CRAM 3.0 | identical. GATK 4.6.1.0 refuses CRAM 3.1; those files were checked against the BAM results instead |
| Force-calling | `--alleles`, `--force-call-filtered-alleles` | 14 runs (78-1,795 records) with called, uncalled, indel, MNP, multi-allelic, filtered and boundary alleles | identical |
| Mitochondria mode | `--mitochondria-mode` | DREAM, NA12878 and HCC1143 nuclear intervals; synthetic `OA`-tagged reads | identical; also on three real chrM BAMs from the GATK test data (see "Mitochondria tools") |
| Reference confidence | `-ERC GVCF`, `-ERC BP_RESOLUTION`, `--gvcf-lod-band`, `--minimum-allele-fraction` | 14 runs, 223,654 records | identical |
| Assembled-haplotype BAM | `--bam-output`, `--bam-writer-type`, `--create-output-bam-index` | 13 runs, 407,141 BAM records | header and every decoded record identical; BAM bytes are not (different compressor) |
| Other caller arguments | about 70 thresholds, assembly, likelihood, read-filter and interval options (see `--help`) | about 100 runs with non-default values | identical |
| Alignment-artifact filter | `FilterAlignmentArtifacts` subcommand (all tool-specific arguments, `-L`), `BwaMemIndexImageCreator` subcommand; BWA-MEM compiled in from the same Apache-2.0 bwa sources GATK's JNI library uses (cargo feature `bwa`, on by default) | 14 runs on DREAM 1-4, HCC1143 and NA12878 WGS/exome with a chr20+21 image and a 1 Mb image, default and non-default options: 14,594 records, 311 given the `alignment` filter; 6,000 query sequences (three option sets) also aligned through GATK's own JNI library | 12 runs identical; 1 record differs in each of the other 2 (see caveats). Alignments identical. Image identical except pointer bytes that also differ between GATK runs |
| Mitochondria tools | `NuMTFilterTool`, `MTLowHeteroplasmyFilterTool` subcommands | 42 tool runs on 6 VCFs (6-1,698 records); 5 chains call, filter, NuMT, low-het on real chrM reads (GATK test BAMs, 4-34 records each) | identical, every intermediate file |
| Combinations | mitochondria + GVCF, `--alleles` + GVCF or bamout, CRAM + bamout, F1R2 + GVCF, and others | 19 runs | identical |
| Full chains | call with F1R2, learn priors, filter; and mitochondria call, filter | DREAM pair 4, HCC1143 pair, NA12878, HCC1143 | every intermediate and final file identical to the all-GATK chain |

Known caveats of these features:

- **`FilterMutectCalls` exactness is x86-64 Linux only.** Java's `log`/`exp`/`pow` round differently from the C library on a few inputs; the port bundles the same Intel routines Java uses there. On other platforms it uses the system maths library and the last digits of the stats file (and, rarely, a threshold decision) can differ.
- **F1R2 collection removes the traversal speed-up:** with `--f1r2-tar-gz` the read-traversal stage runs at single-thread speed, because the counts depend on processing order.
- **Bamout haplotype order depends on GATK's Java version.** The default matches Java 19 and later (checked with Java 21); `--bamout-java-version 17` selects the older order and was not checked against a real Java 17.
- **`-ERC` works with a single sample only**, as in GATK.
- **`--independent-mates`:** GATK orders read pairs by an internal hash that cannot be reproduced; the two test runs were identical, but last-digit differences are possible elsewhere.
- **`FilterAlignmentArtifacts` ties:** when a variant's reads form two or more unitigs and several BWA alignments have the same score, GATK picks among them in the iteration order of hash sets keyed by object identity. That order depends on what the JVM did before (the same record changed its filter in GATK when only `-L` changed). The port takes candidates in BWA output order instead. 2 of 14,594 compared records differ for this reason (one `alignment` filter, one `NALIGNS` value).
- **`FilterAlignmentArtifacts` scope:** `--bam-output` is not ported (the re-assembly and PairHMM step GATK runs there only feeds that file, never the VCF), and of the engine-level arguments only `-L` is accepted. x86-64 only (bwa's SSE2 code), as GATK's native library.
- **Mitochondria data:** the real chrM inputs are small GATK test BAMs (at most 34 records per run). The steps of the GATK mitochondria workflow that are not Mutect2-specific (`VariantFiltration` with the blacklist mask, `LeftAlignAndTrimVariants`, `SelectVariants`, Picard liftover and merge) are not ported.
- **Untested inputs:** symbolic or `*` alleles in `--alleles` and in `FilterMutectCalls` input, more than one contamination table.
- The filtered VCF header carries `##Mutect2RsCommandLine` instead of `##GATKCommandLine`; `FilterMutectCalls` takes no `-L`.

## How it was validated

Each stage was ported from the GATK/htsjdk Java source and checked against the real Java code before the stages were joined:

| Crate | Ports | Stage-level check against GATK |
|---|---|---|
| `m2-core` | reads, CIGAR utilities, `ReadClipper`, `AlignmentUtils`, `Haplotype`/`EventMap`, FASTA access | 32,000-case differential test against the Java methods |
| `m2-math` | `MathUtils`, `java.util.Random`, `SomaticLikelihoodsEngine`, Smith-Waterman, PairHMM | bit-exact vs Java and vs GATK's native (GKL) PairHMM on the test fixtures |
| `m2-active` | BAM merge, read filters, `MutectDownsampler`, locus iteration, `Mutect2Engine.isActive`, activity profile | assembly regions and per-region reads byte-identical |
| `m2-assembly` | read preparation, read-threading assembler, graph pruning, k-best haplotypes, region trimming | all 1,574 active regions of the DREAM sets identical |
| `m2-likelihood` | `AlleleLikelihoods`, PairHMM likelihood engine, read realignment | all 409,156 likelihoods bit-identical on DREAM |
| `m2-genotype` | `SomaticGenotypingEngine`, Mutect2 annotations, phasing, VCF/stats writers | records byte-identical |
| `m2-refconf`, `m2-bamout` | reference-confidence model, GVCF block writer, `HaplotypeBAMWriter` | see the feature table |
| `m2-filter` | `FilterMutectCalls`, somatic clustering model, `LearnReadOrientationModel`, the Java maths they rely on | see the feature table |
| `m2-bwa`, `m2-realign`, `m2-mito` | `gatk-bwamem-jni` (`BwaMemIndex`, `BwaMemAligner`), `BwaMemIndexImageCreator`, `FilterAlignmentArtifacts`, `RealignmentEngine`, `NuMTFilterTool`, `MTLowHeteroplasmyFilterTool` | see the feature table |
| `mutect2-rs` | the threaded command-line pipeline and argument parser | end-to-end runs above |

`cargo test --release --workspace` runs 181 test functions (most are fixture-driven differential tests whose expected values were produced by the GATK jar). Each crate's `NOTES.md` lists what was ported, known deviations and what is unverified.

Reproducing the benchmarks (needs the GATK 4.6.1.0 jar and the test data; paths via `GATK_JAR` and `M2_DATA`):

```bash
python3 benchmarks/run_benchmarks.py --reps 3 --threads 1,2,4 --filter
```

```bash
python3 benchmarks/make_figures.py
```

## Scope and limitations

- **Ported:** Mutect2 for Illumina-style short reads (tumor-only, tumor-normal, multiple tumors/normals) with the features in the table above, `FilterMutectCalls` and `LearnReadOrientationModel`.
- **Not ported:** `FilterAlignmentArtifacts --bam-output`, GenomicsDB input for `CreateSomaticPanelOfNormals`, a Tribble `.idx` for uncompressed VCF output, flow-based and DRAGEN modes, the linked de Bruijn graph, pileup detection, Mutect3 dataset output, `--read-filter` and four of the twelve default filters in `--disable-read-filter`, non-default annotations other than `OriginalAlignment`, `--interval-set-rule`/`--interval-merging-rule`, inputs whose BAMs have different sequence dictionaries.
- **Validation breadth:** development used human b37 chr20/21 data from five sample sets. A later campaign ([docs/realism.md](docs/realism.md)) compared with GATK on hg38 (alt, decoy and HLA contigs, chrM), a 1000 Genomes exome, CRAM, the BAMs of GATK's own test suite, random argument combinations and malformed inputs; it lists the bugs that were fixed and the differences that remain. Whole genomes, long reads and other species are untested.
- **Hardware:** bit-identity with GATK's default native PairHMM was established on an AVX-512 machine. GATK forced onto its AVX (non-512) kernel gives the same output as stock GATK on all 15 validation configurations ([docs/realism.md](docs/realism.md)); a machine without AVX-512 was not available; `--pair-hmm-implementation LOGLESS_CACHING` reproduces GATK's Java kernel (to 1 ulp).
- **Downsampling path:** the DREAM BAMs never trigger the default 50-reads-per-start downsampler; that code path was verified against GATK by forcing a lower threshold at the traversal stage, not through a default end-to-end run known to exercise it.
- **Resources and memory:** with `-L`/`-XL`, only the resource records near the intervals are read (through the tabix index if present). Without intervals a resource is loaded whole, so a whole-genome gnomAD file then needs a subset or more RAM.
- **Smith-Waterman:** the Rust kernel is about 6x faster than GATK's Java aligner but 25-35% slower than GATK's native AVX-512 aligner in isolation.
- **Benchmarks** are from one 4-core VM; absolute numbers will differ elsewhere.

## License and attribution

This is a derivative work of the [Genome Analysis Toolkit](https://github.com/broadinstitute/gatk) (Copyright Broad Institute, Apache License 2.0) and is distributed under the same license (see `LICENSE`). It is not affiliated with or endorsed by the Broad Institute. Test fixtures were generated with GATK 4.6.1.0 from data in the GATK repository.

`crates/m2-bwa/vendor/bwa` holds unmodified source files of [BWA](https://github.com/lh3/bwa) by Heng Li, taken from its `Apache2` branch at commit `cb950614` (Apache License 2.0, some files MIT; see `LICENSE.txt` and the file headers there). That is the commit GATK's `gatk-bwamem-jni` 1.0.4 builds. It is not the GPL-3 master branch of BWA. `crates/m2-bwa/vendor/shim/m2bwa_shim.c` is adapted from `gatk-bwamem-jni` (BSD 3-Clause, Broad Institute; licence text next to it). Building with `--no-default-features` leaves all of this out; `FilterAlignmentArtifacts` then reports that BWA-MEM is not built in.
