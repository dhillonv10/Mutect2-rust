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

Options mirror GATK's: `-R`, `-I` (repeatable), `-normal` (repeatable), `-L` (repeatable; `contig`, `contig:start-end`, or a `.list`/`.interval_list`/`.bed` file), `-O`, `--germline-resource`, `--panel-of-normals`, `--threads`, `--pair-hmm-implementation {FASTEST_AVAILABLE,LOGLESS_CACHING}`, `--timing-json`. The output VCF and `out.vcf.stats` can be passed directly to GATK `FilterMutectCalls`.

Requirements: a Rust toolchain, a C compiler (for htslib), coordinate-sorted indexed BAMs, and an uncompressed FASTA with a `.fai` index.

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
| `mutect2-rs` | the threaded command-line pipeline | end-to-end runs above |

`cargo test --release --workspace` runs 76 test functions (most are fixture-driven differential tests whose expected values were produced by the GATK jar). Each crate's `NOTES.md` lists what was ported, known deviations and what is unverified.

Reproducing the benchmarks (needs the GATK 4.6.1.0 jar and the test data; paths via `GATK_JAR` and `M2_DATA`):

```bash
python3 benchmarks/run_benchmarks.py --reps 3 --threads 1,2,4 --filter
```

```bash
python3 benchmarks/make_figures.py
```

## Scope and limitations

- **Ported:** the default Mutect2 path for Illumina-style short reads: tumor-only, tumor-normal, multiple tumors/normals, `--germline-resource`, `--panel-of-normals`, intervals.
- **Not ported:** `FilterMutectCalls` and the other filtering tools (use GATK's), GVCF/reference-confidence mode, mitochondria mode, force-calling (`--alleles`), `--bam-output`, F1R2 collection for the orientation-bias model, flow-based and DRAGEN modes, the linked de Bruijn graph, pileup detection, allele filtering, Mutect3 dataset output, CRAM input.
- **Validation breadth:** only human b37 chr20/21 data from five sample sets was compared with GATK. Other genomes, contigs, read technologies and non-default GATK arguments are untested end to end.
- **Hardware:** bit-identity with GATK's default native PairHMM was established on an AVX-512 machine. The kernel variant that models GATK on AVX2-only CPUs could not be checked against real GATK output; `--pair-hmm-implementation LOGLESS_CACHING` reproduces GATK's Java kernel (to 1 ulp).
- **Downsampling path:** the DREAM BAMs never trigger the default 50-reads-per-start downsampler; that code path was verified against GATK by forcing a lower threshold at the traversal stage, not through a default end-to-end run known to exercise it.
- **Resources are loaded fully into memory**, so a whole-genome gnomAD file needs a subset or more RAM.
- **Smith-Waterman:** the Rust kernel is about 6x faster than GATK's Java aligner but 25-35% slower than GATK's native AVX-512 aligner in isolation.
- **Benchmarks** are from one 4-core VM; absolute numbers will differ elsewhere.

## License and attribution

This is a derivative work of the [Genome Analysis Toolkit](https://github.com/broadinstitute/gatk) (Copyright Broad Institute, Apache License 2.0) and is distributed under the same license (see `LICENSE`). It is not affiliated with or endorsed by the Broad Institute. Test fixtures were generated with GATK 4.6.1.0 from data in the GATK repository.
