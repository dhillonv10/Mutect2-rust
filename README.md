# mutect2-rs

A Rust port of **GATK Mutect2** (GATK 4.6.1.0), the somatic short-variant caller, and of the GATK tools that are run around it: filtering, contamination, read-orientation model, panel of normals, alignment-artifact filter and the mitochondria filters, and of the other steps of the Broad Mutect2, panel-of-normals, mitochondria and Funcotator workflows (interval scattering, VCF and BAM merging, liftover, hard filtering, left-alignment, variant selection, the DRAGstr model tools, `GenomicsDBImport`, and `Funcotator` for functional annotation).

`mutect2-rs` writes VCF records and a `.stats` file that are **byte-identical** to GATK's. On the default caller path (17 benchmark configurations) it runs **11.6x-47.6x faster** in wall-clock time on 4 cores (4.4x-33x faster on a single thread) and uses **2.3x-5.4x less memory**. The other modes of the caller run 3.8x-13.9x faster and the 20 tools that were benchmarked 1.1x to over 100x faster; those measurements, and the few outputs that cannot be byte-identical, are under [Modes and companion tools](#modes-and-companion-tools).

![Wall-clock speed-up over GATK](docs/figures/speedup.png)

> **Status:** research-grade port. Every one of the 255 arguments of GATK 4.6.1.0 Mutect2 is accepted and 29 GATK and Picard tools are subcommands; what is still missing is listed under [Scope and limitations](#scope-and-limitations). Compared with GATK on human b37 and hg38 data, mostly chr20/21 slices; whole genomes are untested. Because the output is identical to GATK's, accuracy is *equal* to GATK Mutect2, not higher; the gains are speed and memory.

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

### Modes and companion tools

The table and figures above are for the default caller path. The other modes of Mutect2 and the tools around it were measured separately (`benchmarks/run_tool_benchmarks.py`, `benchmarks/results/tools_runs.tsv`: 263 runs, 3 replicates of GATK and of `mutect2-rs` per configuration, medians shown, same machine). Every tool gets the same arguments and the same input files as GATK; inputs that come from an earlier step (unfiltered calls, F1R2 counts, pileup tables, the BWA index image, the multi-sample VCF of normals) were made once with GATK. Each mode is shown next to the default run on the same data.

![Mutect2 modes: wall-clock time](docs/figures/modes_walltime.png)

| Mode | Data | Records | GATK wall | mutect2-rs wall (4 thr) | Speed-up | mutect2-rs wall (1 thr) | GATK peak RSS | mutect2-rs peak RSS | Output vs GATK |
|---|---|--:|--:|--:|--:|--:|--:|--:|---|
| `default` | NA12878 WGS, tumor-only, 231 kb | 472 | 13.0 s | 0.96 s | **13.6x** | 1.75 s | 551 MB | 260 MB | identical (6 runs) |
| `-ERC GVCF` | NA12878 WGS, tumor-only, 231 kb | 29,787 | 23.1 s | 2.00 s | **11.6x** | 4.89 s | 725 MB | 293 MB | identical (6 runs) |
| `--linked-de-bruijn-graph` | NA12878 WGS, tumor-only, 231 kb | 462 | 11.8 s | 0.85 s | **13.9x** | 1.34 s | 536 MB | 258 MB | identical (6 runs) |
| `--pileup-detection` | NA12878 WGS, tumor-only, 231 kb | 477 | 14.1 s | 1.06 s | **13.3x** | 2.26 s | 636 MB | 259 MB | identical (6 runs) |
| `--mitochondria-mode` | NA12878 WGS, tumor-only, 231 kb | 1,332 | 35.1 s | 9.21 s | **3.8x** | 24.3 s | 563 MB | 270 MB | identical (6 runs) |
| `default` | HCC1143 exome, tumor-only, 15 Mb | 1,698 | 37.6 s | 2.02 s | **18.6x** | 4.91 s | 822 MB | 333 MB | identical (6 runs) |
| `--bam-output` | HCC1143 exome, tumor-only, 15 Mb | 1,698 | 39.2 s | 2.89 s | **13.6x** | 6.92 s | 1640 MB | 408 MB | identical (6 runs) |
| `default` | HCC1143 exome, tumor-normal, chr20+21 | 249 | 140 s | 8.90 s | **15.7x** | 30.9 s | 1131 MB | 529 MB | identical (6 runs) |
| `--f1r2-tar-gz` | HCC1143 exome, tumor-normal, chr20+21 | 249 | 183 s | 16.1 s | **11.3x** | 35.8 s | 1200 MB | 571 MB | identical (6 runs) |
| `--mitochondria-mode` | chrM, GATK test BAM (11,135 reads) | 4 | 5.28 s | 1.08 s | **4.9x** | 0.98 s | 479 MB | 60 MB | identical (6 runs) |
| `default` | Ultima test BAM, hg38 chr9, 28 kb | 95 | 5.75 s | 0.72 s | **8.0x** | 1.04 s | 512 MB | 174 MB | identical (6 runs) |
| `--flow-mode STANDARD` | Ultima test BAM, hg38 chr9, 28 kb | 75 | 6.46 s | 0.74 s | **8.7x** | 1.23 s | 584 MB | 187 MB | identical (6 runs) |
| `--flow-mode ADVANCED` | Ultima test BAM, hg38 chr9, 28 kb | 75 | 6.01 s | 0.78 s | **7.7x** | 1.00 s | 600 MB | 185 MB | identical (6 runs) |

![Mutect2 modes: peak memory](docs/figures/modes_memory.png)

![Companion tools: wall-clock time](docs/figures/tools_walltime.png)

| Tool | Data | GATK wall | mutect2-rs wall | Speed-up | GATK CPU | mutect2-rs CPU | GATK peak RSS | mutect2-rs peak RSS | Output vs GATK |
|---|---|--:|--:|--:|--:|--:|--:|--:|---|
| `GetPileupSummaries` | HCC1143 tumor exome, chr20+21 | 3.04 s | 0.12 s | **25.3x** | 7.99 s | 0.11 s | 553 MB | 17 MB | identical (3 runs) |
| `GetPileupSummaries` | NA12878 exome, chr20+21 | 2.71 s | 0.11 s | **24.6x** | 7.27 s | 0.11 s | 587 MB | 16 MB | identical (3 runs) |
| `CalculateContamination` | HCC1143 tumor + matched normal | 1.72 s | < 0.01 s | **> 172x** | 3.99 s | < 0.01 s | 277 MB | 13 MB | identical (3 runs) |
| `LearnReadOrientationModel` | HCC1143 T/N F1R2 counts | 6.38 s | 2.14 s | **3.0x** | 10.3 s | 2.13 s | 633 MB | 13 MB | identical (3 runs) |
| `CreateSomaticPanelOfNormals` | 8 DREAM samples, 5,396 sites | 2.25 s | 0.02 s | **112x** | 5.59 s | 0.02 s | 281 MB | 13 MB | identical (3 runs) |
| `FilterMutectCalls` | HCC1143 T/N, priors + contamination | 3.02 s | 0.30 s | **10.1x** | 8.17 s | 0.30 s | 360 MB | 159 MB | identical (3 runs) |
| `FilterMutectCalls` | NA12878 exome tumor-only, 9,086 records | 8.24 s | 5.16 s | **1.6x** | 18.6 s | 5.15 s | 632 MB | 41 MB | identical (3 runs) |
| `BwaMemIndexImageCreator` | b37 chr20+21 (111 Mb) | 264 s | 248 s | **1.1x** | 266 s | 247 s | 687 MB | 423 MB | 39 pointer bytes of 194.5 MB differ; `FilterAlignmentArtifacts` output is the same with either image |
| `FilterAlignmentArtifacts` | HCC1143 T/N filtered calls | 3.33 s | 0.06 s | **55.5x** | 9.26 s | 0.07 s | 553 MB | 193 MB | identical (3 runs) |
| `FilterAlignmentArtifacts` | NA12878 exome filtered calls | 63.0 s | 6.88 s | **9.2x** | 162 s | 6.72 s | 851 MB | 229 MB | 6,887 of 6,888 records identical; 1 `NALIGNS` value differs (see caveats) |

![Companion tools: peak memory](docs/figures/tools_memory.png)

The DRAGstr tools, the other steps of the Broad workflows, GenomicsDB and Funcotator (the STR table, the two-contig call sets and the bamout BAM that some of them read were made once with GATK; Funcotator uses the complete GENCODE v19 with GATK's test data sources):

![Workflow tools: wall-clock time](docs/figures/wtools_walltime.png)

| Workflow tool | Data | GATK wall | mutect2-rs wall | Speed-up | GATK CPU | mutect2-rs CPU | GATK peak RSS | mutect2-rs peak RSS | Output vs GATK |
|---|---|--:|--:|--:|--:|--:|--:|--:|---|
| `ComposeSTRTableFile` | b37 chr20+21 (111 Mb) | 11.6 s | 5.61 s | **2.1x** | 14.8 s | 5.56 s | 372 MB | 129 MB | every file inside the zip identical (the zip carries time stamps) |
| `CalibrateDragstrModel` | NA12878 WGS, chr20+21 | 3.92 s | 0.52 s | **7.5x** | 9.38 s | 0.54 s | 801 MB | 24 MB | identical (3 runs) |
| `SplitIntervals` | chr20+21 into 50 lists | 1.87 s | < 0.01 s | **> 187x** | 4.53 s | < 0.01 s | 272 MB | 13 MB | identical (3 runs) |
| `GetSampleName` | HCC1143 tumor BAM | 1.84 s | < 0.01 s | **> 184x** | 4.25 s | < 0.01 s | 270 MB | 13 MB | identical (3 runs) |
| `MergeVcfs` | HCC1143 calls, 2 shards | 1.73 s | 0.01 s | **173x** | 4.22 s | < 0.01 s | 274 MB | 13 MB | identical (3 runs) |
| `GatherBamFiles` | NA12878 exome BAM (135 MB) + bamout BAM | 1.76 s | 0.05 s | **35.2x** | 4.13 s | 0.05 s | 281 MB | 13 MB | header and every record identical (BAM bytes: other compressor) |
| `SortSam` | NA12878 exome BAM (135 MB) | 13.6 s | 5.01 s | **2.7x** | 22.1 s | 12.6 s | 2251 MB | 568 MB | header and every record identical (BAM bytes: other compressor) |
| `BuildBamIndex` | NA12878 exome BAM (135 MB) | 4.07 s | 1.59 s | **2.6x** | 7.36 s | 1.59 s | 705 MB | 13 MB | identical (3 runs) |
| `VariantFiltration` | NA12878 exome calls, 9,086 records | 2.36 s | 0.09 s | **26.2x** | 6.11 s | 0.08 s | 330 MB | 47 MB | identical (3 runs) |
| `LeftAlignAndTrimVariants` | NA12878 exome calls, 9,086 records | 2.45 s | 0.26 s | **9.4x** | 6.41 s | 0.26 s | 390 MB | 195 MB | identical (3 runs) |
| `SelectVariants` | gnomAD subset, common biallelic SNPs | 2.53 s | 0.14 s | **18.1x** | 6.45 s | 0.15 s | 389 MB | 105 MB | identical (3 runs) |
| `GenomicsDBImport` | 8 DREAM samples, chr20 | 2.58 s | 0.10 s | **25.8x** | 6.37 s | 0.09 s | 393 MB | 21 MB | GATK exports the same VCF from either workspace |
| `CreateSomaticPanelOfNormals` | gendb:// workspace, 8 DREAM samples | 2.72 s | 0.15 s | **18.1x** | 5.99 s | 0.15 s | 1025 MB | 131 MB | identical (3 runs) |
| `Funcotator (VCF)` | NA12878 exome calls, GENCODE v19 | 14.3 s | 5.87 s | **2.4x** | 28.8 s | 5.79 s | 2081 MB | 1540 MB | identical (3 runs) |
| `Funcotator (MAF)` | NA12878 exome calls, GENCODE v19 | 14.2 s | 7.63 s | **1.9x** | 31.7 s | 7.62 s | 1956 MB | 1540 MB | identical apart from the date in the header |

![Workflow tools: peak memory](docs/figures/wtools_memory.png)

What these numbers say, including where the port gains little:

- **Modes of the caller** keep most of the default speed-up: 11x-14x for GVCF, bamout, F1R2 collection, linked graph and pileup detection on these data, about 8x on the small flow-based BAM.
- **Mitochondria mode is the weak case: 3.8x at 4 threads and 1.4x on one thread** on nuclear data (4.9x on the small chrM BAM). The mode turns off downsampling and recovers every dangling branch, which moves the time into assembly and PairHMM (29 of 30 CPU-seconds in the WGS run), where GATK already runs native AVX-512 code.
- **`--f1r2-tar-gz` costs the port more than it costs GATK** (8.9 s to 16.1 s, GATK 140 s to 183 s), because the counts are collected in traversal order on one thread.
- **Small tools are dominated by JVM start-up in GATK**, which is why `CalculateContamination`, `CreateSomaticPanelOfNormals`, `GetPileupSummaries` and `FilterAlignmentArtifacts` on 19 calls show ratios of 25x to over 100x. These are seconds saved per run, not hours. `CalculateContamination` finishes below the 0.01 s resolution of the timer, so its ratio is a lower bound.
- **`FilterMutectCalls` on 9,086 records is only 1.6x faster** in wall time (5.2 s against 8.2 s; 3.6x less CPU), and `LearnReadOrientationModel` 3.0x: both are single-threaded numerical loops ported one to one.
- **`BwaMemIndexImageCreator` is the same C code** in both programs (1.1x).
- **The workflow utilities are start-up bound too:** `SplitIntervals`, `GetSampleName`, `MergeVcfs`, `GatherBamFiles`, `VariantFiltration`, `SelectVariants`, `GenomicsDBImport` and the panel from a `gendb://` workspace take 1.7-2.7 s in GATK and 0.15 s or less in the port on these small inputs (18x to over 180x; `LeftAlignAndTrimVariants` 9.4x).
- **Where the work is real the gain is 2x-3x:** `SortSam` and `BuildBamIndex` on a 135 MB BAM (2.7x, 2.6x), `ComposeSTRTableFile` (2.1x), and `Funcotator` on 9,086 calls (2.4x for VCF, 1.9x for MAF; most of the port's 6-8 s and of its 1.5 GB is loading the complete GENCODE v19 annotation, which GATK reads through an index). `CalibrateDragstrModel` is 7.5x faster.
- Memory is lower throughout: 13-17 MB against 277-633 MB for the pileup, contamination, orientation-model and panel tools, 41-229 MB against 360-851 MB for the two filters, and 2x-4x lower for the caller modes (8x on the small chrM BAM).

All outputs were compared with GATK's in the same runs (last column). Two differ in content and are explained under the caveats: one `NALIGNS` value of 6,888 `FilterAlignmentArtifacts` records, and 39 bytes of the BWA index image. Four more are the same content in a container that cannot be the same bytes: the STR table zip (time stamps), the two BAMs (another compressor; header and records identical), the GenomicsDB workspace (GATK exports the same VCF from the port's workspace as from its own), and the MAF (the date in its header). Nine of the 29 tools were not timed (`LiftoverVcf`, `IndexFeatureFile`, `CollectF1R2Counts`, `GetNormalArtifactData`, the three gather and merge tools for scattered runs, and the two mitochondria filters); their outputs are compared with GATK's in the feature table below.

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

`mutect2-rs --help` lists every argument. Names, short names, meanings and defaults are GATK's, and all 255 arguments of GATK 4.6.1.0 Mutect2 are recognised. `--pair-hmm-implementation` takes GATK's values (`FASTEST_AVAILABLE`, `AVX_LOGLESS_CACHING`, `AVX_LOGLESS_CACHING_OMP`, `LOGLESS_CACHING`, and the slow log10-space `EXACT` and `ORIGINAL`). Extra options: `--threads`, `--timing-json`.

The whole somatic workflow runs without GATK. Each GATK tool is a subcommand with GATK's argument names (`mutect2-rs <Tool> --help`):

```bash
M=target/release/mutect2-rs
# call, collecting the read-orientation counts on the way
$M Mutect2 -R ref.fasta -I tumor.cram -I normal.bam -normal NORMAL_SAMPLE --germline-resource gnomad.vcf.gz --panel-of-normals pon.vcf.gz --f1r2-tar-gz f1r2.tar.gz -O unfiltered.vcf.gz
$M LearnReadOrientationModel -I f1r2.tar.gz -O priors.tar.gz
# contamination
$M GetPileupSummaries -I tumor.bam -V common_sites.vcf.gz -L common_sites.vcf.gz -O tumor.pileups.table
$M GetPileupSummaries -I normal.bam -V common_sites.vcf.gz -L common_sites.vcf.gz -O normal.pileups.table
$M CalculateContamination -I tumor.pileups.table -matched normal.pileups.table -O contamination.table --tumor-segmentation segments.table
# filter
$M FilterMutectCalls -R ref.fasta -V unfiltered.vcf.gz --contamination-table contamination.table --tumor-segmentation segments.table -ob-priors priors.tar.gz -O filtered.vcf.gz
# optional: realign the supporting reads of each call with BWA-MEM
$M BwaMemIndexImageCreator -I ref.fasta -O ref.fasta.img
$M FilterAlignmentArtifacts -R ref.fasta -V filtered.vcf.gz -I tumor.bam --bwa-mem-index-image ref.fasta.img -O realigned.vcf.gz
```

Scattered runs are gathered with `MergeMutectStats`, `GatherPileupSummaries` and `GatherNormalArtifactData`; `LearnReadOrientationModel` takes several `-I`:

```bash
$M MergeMutectStats -stats shard1.vcf.stats -stats shard2.vcf.stats -O merged.stats
$M GatherPileupSummaries --sequence-dictionary ref.dict -I shard1.table -I shard2.table -O tumor.pileups.table
$M CollectF1R2Counts -R ref.fasta -I tumor.bam -O f1r2.tar.gz          # the stand-alone form of --f1r2-tar-gz
$M GetNormalArtifactData -R ref.fasta -I tumor.bam -I normal.bam -normal NORMAL_SAMPLE -O normal_artifact.tsv
$M GatherNormalArtifactData -I shard1.normal_artifact.tsv -I shard2.normal_artifact.tsv -O normal_artifact.tsv
$M IndexFeatureFile -I calls.vcf.gz
```

Panel of normals (the normals are called with `--max-mnp-distance 0`, then imported into a GenomicsDB workspace as in the Broad panel-of-normals WDL, or merged into one multi-sample VCF):

```bash
$M Mutect2 -R ref.fasta -I normal1.bam --max-mnp-distance 0 -O normal1.vcf.gz
$M GenomicsDBImport --genomicsdb-workspace-path pon_db -R ref.fasta -V normal1.vcf.gz -V normal2.vcf.gz -L intervals.interval_list --merge-input-intervals
$M CreateSomaticPanelOfNormals -R ref.fasta -V gendb://pon_db -O pon.vcf.gz
$M SelectVariants -R ref.fasta -V gendb://pon_db -O normals.multisample.vcf.gz     # plain export of the workspace
$M CreateSomaticPanelOfNormals -V normals.multisample.vcf.gz -O pon.vcf.gz   # or from a merged VCF
```

Mitochondria:

```bash
$M Mutect2 -R chrM.fasta -I sample.bam -L chrM --mitochondria-mode -O mt.vcf
$M FilterMutectCalls -R chrM.fasta -V mt.vcf --mitochondria-mode -O mt.filtered.vcf
$M NuMTFilterTool -V mt.filtered.vcf --autosomal-coverage 30 -O mt.numt.vcf
$M MTLowHeteroplasmyFilterTool -V mt.numt.vcf -O mt.final.vcf
```

The other steps of the Broad workflows (`scripts/mutect2_wdl/mutect2.wdl` and `scripts/mitochondria_m2_wdl/` of GATK) are subcommands too, the Picard ones with Picard's argument syntax (`NAME=value`, or `-NAME value` as in the GATK jar):

```bash
# scatter, call per shard, gather
$M SplitIntervals -R ref.fasta -L targets.interval_list -scatter 4 -O interval-files
$M GetSampleName -I normal.bam -O normal_name.txt -encode
$M MergeVcfs -I shard0.vcf -I shard1.vcf -O unfiltered.vcf
$M GatherBamFiles -I shard0.bamout.bam -I shard1.bamout.bam -O unsorted.out.bam
$M SortSam -I unsorted.out.bam -O bamout.bam --SORT_ORDER coordinate -VALIDATION_STRINGENCY LENIENT
$M BuildBamIndex -I bamout.bam
# mitochondria: lift the calls on the shifted reference back, merge, mask, split, select
$M LiftoverVcf I=shifted.vcf O=shifted_back.vcf R=chrM.fasta CHAIN=ShiftBack.chain REJECT=rejected.vcf
$M MergeVcfs I=shifted_back.vcf I=mt.vcf O=merged.vcf
$M VariantFiltration -V mt.filtered.vcf -O mt.masked.vcf --apply-allele-specific-filters --mask blacklist.bed --mask-name blacklisted_site
$M LeftAlignAndTrimVariants -R chrM.fasta -V mt.masked.vcf -O split.vcf --split-multi-allelics --dont-trim-alleles --keep-original-ac
$M SelectVariants -V split.vcf -O pass.vcf --exclude-filtered
# resources
$M SelectVariants -V gnomad.vcf.gz -select-type SNP -restrict-alleles-to BIALLELIC -select "AF > 0.05" -O common.vcf.gz
```

Functional annotation (`scripts/funcotator_wdl/funcotator.wdl`), from an unpacked Funcotator data sources directory:

```bash
$M Funcotator -R ref.fasta -V filtered.vcf -O annotated.maf --output-file-format MAF \
    --data-sources-path funcotator_dataSources.v1.8.hg38.20230908s --ref-version hg38 \
    --transcript-selection-mode CANONICAL --annotation-default Center:Unknown --remove-filtered-variants
$M Funcotator -R ref.fasta -V filtered.vcf -O annotated.vcf --output-file-format VCF --data-sources-path DIR --ref-version hg19
$M IndexFeatureFile -I DIR/oreganno/hg19/oreganno.config   # only GATK needs it: the index of a locatable XSV table
```

Data sources have to be local and unpacked (no `.tar.gz`, no `gs://` paths inside config files, as the gnomAD sources of the Broad bundles have). Unlike GATK, the port needs no `.idx` files for the GTF and the tables and no `.dict` for the transcript FASTA, only the `.fai` files and the `.tbi` of bgzipped VCF sources.

`benchmarks/workflows/mutect2_wdl.sh` and `mito_wdl.sh` run the commands of the two workflows task by task (see [Whole workflows](#whole-workflows)); with `FUNCO_DS=<data sources directory>` the first also runs `Funcotator` on its final VCF.

DRAGstr parameters (the STR table is made once per reference; the parameter file once per sample):

```bash
$M ComposeSTRTableFile -R ref.fasta -O ref.str.zip
$M CalibrateDragstrModel -R ref.fasta -I sample.bam -str ref.str.zip -O sample.dragstr.txt   # --threads 4 for a parallel run
$M Mutect2 -R ref.fasta -I sample.bam --dragstr-params-path sample.dragstr.txt -O out.vcf
```

Other modes of the caller, all with GATK's arguments: `-ERC GVCF` / `BP_RESOLUTION`, `--bam-output`, `--alleles` (force-calling), `--linked-de-bruijn-graph`, `--pileup-detection`, `--flow-mode STANDARD|ADVANCED` for flow-based (Ultima) reads, `--dragstr-params-path`, `--mutect3-dataset`, `-RF` / `-DF` / `-XRF` read filters, `-A` / `-G` / `-AX` annotations.

Requirements: a Rust toolchain, a C compiler and the zlib, bzip2 and lzma headers (for htslib), `perl` and `make` (for the OpenSSL that the remote-file support builds into the binary; `cargo build --release --no-default-features --features bwa` leaves remote files out and does not need them), coordinate-sorted indexed BAM or CRAM files, and a FASTA (plain, or bgzip-compressed with `.gzi`) with a `.fai` index.

## Features beyond the default path

Each feature was compared with GATK 4.6.1.0 run with the same arguments. "Identical" means every non-header VCF line (and the listed side files) is byte-identical. The counts are those of the stage in which the feature was ported; all of it was run again on the final build (see "How it was validated").

| Feature | Arguments | Compared with GATK on | Result |
|---|---|---|---|
| Filtering | `FilterMutectCalls` subcommand: all filters, three threshold strategies, contamination tables, tumor segmentation, orientation priors, mitochondria and microbial modes | 53 cases (77-9,086 records each) | records, added header lines and `.filteringStats.tsv` identical |
| Workflow tools | `GetPileupSummaries`, `GatherPileupSummaries`, `CalculateContamination`, `CollectF1R2Counts`, `GetNormalArtifactData`, `GatherNormalArtifactData`, `MergeMutectStats`, `CreateSomaticPanelOfNormals` (multi-sample VCF input, `-L`), `IndexFeatureFile` (`.vcf.gz` and uncompressed VCF); `.vcf.gz` output with `.tbi`, uncompressed output with Tribble `.idx`, `--create-output-variant-md5`, `--create-output-bam-md5`, `--sites-only-vcf-output` | about 130 tool runs; the whole HCC1143 tumor-normal workflow all-Rust against all-GATK (see `crates/m2-tools/NOTES.md`) | tables and VCFs identical; `.tbi` identical for the same `.vcf.gz` |
| Orientation model | `LearnReadOrientationModel` subcommand | 3 archives, plus the full chains below | priors tables identical |
| F1R2 collection | `--f1r2-tar-gz`, `--f1r2-median-mq`, `--f1r2-min-bq`, `--f1r2-max-depth` | DREAM 1-4 (tumor-normal and tumor-only), NA12878 exome chr21, HCC1143 interval, multi-tumor | alt tables and ref histograms identical; alt histograms identical up to column order, which GATK itself does not keep stable |
| CRAM and compressed FASTA | `-I x.cram`, `-R x.fa.gz` | DREAM pairs 1 and 4 and an HCC1143 interval as CRAM 3.0 | identical. GATK 4.6.1.0 refuses CRAM 3.1; those files were checked against the BAM results instead |
| Remote inputs | `gs://`, `http://`, `https://` (as GATK) and `s3://` paths for `-I`, `-R`, the resources and the variant, interval and table inputs of every tool. Alignment files, the reference and indexed resources are read in place with range requests; other files are copied to the temporary directory first. Nothing is written into the working directory | 9 comparisons on the public `gatk-best-practices` buckets (b37 and hg38 HCC1143): Mutect2 tumor-normal and tumor-only with reference, BAMs, gnomAD and panel all remote, `GetPileupSummaries`, `FilterMutectCalls -R gs://` | identical (1-344 records, 202 and 340 table rows). `s3://` (which GATK cannot read) gave the 773 records of the local copy on a 1000 Genomes exome. GATK itself fails on an `https://` reference |
| Force-calling | `--alleles`, `--force-call-filtered-alleles` | 14 runs (78-1,795 records) with called, uncalled, indel, MNP, multi-allelic, filtered and boundary alleles | identical |
| Mitochondria mode | `--mitochondria-mode` | DREAM, NA12878 and HCC1143 nuclear intervals; synthetic `OA`-tagged reads | identical; also on three real chrM BAMs from the GATK test data (see "Mitochondria tools") |
| Reference confidence | `-ERC GVCF`, `-ERC BP_RESOLUTION`, `--gvcf-lod-band`, `--minimum-allele-fraction` | 14 runs, 223,654 records | identical |
| Assembled-haplotype BAM | `--bam-output`, `--bam-writer-type`, `--create-output-bam-index` | 13 runs, 407,141 BAM records | header and every decoded record identical; BAM bytes are not (different compressor) |
| Other caller arguments | about 70 thresholds, assembly, likelihood, read-filter and interval options (see `--help`) | about 100 runs with non-default values | identical |
| Read filters | `-RF` with all 56 GATK read filters and their arguments, `-XRF`, `-DF`, `--disable-tool-default-read-filters`; the same arguments in `GetPileupSummaries`, `CollectF1R2Counts`, `GetNormalArtifactData` | 76 Mutect2 runs, 21 tool runs | identical, or the same error. `--disable-tool-default-read-filters` alone crashes GATK on reads without a position (see caveats) |
| Annotations | `-A`, `-G`, `-AX`, `--disable-tool-default-annotations`, `--enable-all-annotations`, every annotation GATK offers for Mutect2 and its arguments | 85 runs (67 single annotations and groups on HCC1143, 18 combinations) | 77 identical, 8 with the same error |
| Engine arguments | `--interval-set-rule`, `--interval-merging-rule`, `--sequence-dictionary`, `--tumor-sample`, `--arguments_file`, `--tmp-dir`, `--lenient`, `--QUIET`, `--verbosity` and the other arguments every GATK tool takes | 41 runs | 28 identical, 13 with the same error |
| Inputs with different sequence dictionaries | several `-I` whose contig lists differ (for example a genome and an exome BAM) are merged as htsjdk does | 16 comparisons: VCF, GVCF, bamout, F1R2, pileup tables, 1 and 4 threads | 13 identical, 2 refused by both (a contig missing from the reference), 1 leniency (CRAM, see caveats) |
| Linked de Bruijn graph | `--linked-de-bruijn-graph` and the junction-tree arguments | NA12878 WGS and exome, HCC1143, DREAM: 48 runs, alone and with GVCF, bamout, `--alleles`, mitochondria mode, pileup detection | 42 identical; 6 are combinations both programs refuse |
| Pileup detection | `--pileup-detection` and its 12 arguments | the same sets: 66 runs | 64 identical; 2 are combinations both programs refuse |
| Advanced assembly and likelihood arguments | read error correction, dangling-end recovery, `--padding-around-*`, legacy trimming, `--soft-clip-low-quality-ends`, dynamic read disqualification, double-precision PairHMM and about 40 others | about 90 runs | identical |
| Debug outputs | `--graph-output`, `--debug-assembly`, `--pair-hmm-results-file`, `--assembly-region-out`, `--debug-assembly-variants-out` | 18 graph files, 3 PairHMM dumps, 6 event dumps | PairHMM and event dumps identical; graph files equal as graphs (GATK names vertices by JVM object identity) |
| Flow-based reads | `--flow-mode STANDARD` / `ADVANCED` and the 25 flow arguments, flow annotations, flow read filters | GATK's Ultima test BAM (hg38 chr9, 28 kb) and the flow steps forced onto Illumina data: 82 runs, 7 with bamout | identical |
| DRAGstr, pseudo-depth | `--dragstr-params-path`, `--dont-use-dragstr-pair-hmm-scores`, `--dirichlet-*`, `--pseudo-count-weight-decay-rate` | 32 runs | identical |
| Mutect3 dataset | `--mutect3-dataset`, `--mutect3-training-mode`, the three `--mutect3-*` limits | 24 runs | GATK completes 21: VCF and stats identical in all 21, dataset identical in 18; the other 3 datasets differ because GATK downsamples with an unseeded random generator (see caveats). Both programs stop on the remaining 3 inputs (unpaired reads) |
| Alignment-artifact filter | `FilterAlignmentArtifacts` subcommand (all tool-specific arguments, `--bam-output`, several `-V`, the read-filter and interval arguments), `BwaMemIndexImageCreator` subcommand; BWA-MEM compiled in from the same Apache-2.0 bwa sources GATK's JNI library uses (cargo feature `bwa` of the `mutect2-rs` crate, on by default) | 14 runs on DREAM 1-4, HCC1143 and NA12878 WGS/exome with a chr20+21 image and a 1 Mb image, default and non-default options: 14,594 records, 311 given the `alignment` filter; 6,000 query sequences (three option sets) also aligned through GATK's own JNI library | 12 runs identical; 1 record differs in each of the other 2 (see caveats). Alignments identical. Image identical except pointer bytes that also differ between GATK runs |
| Mitochondria tools | `NuMTFilterTool`, `MTLowHeteroplasmyFilterTool` subcommands | 42 tool runs on 6 VCFs (6-1,698 records); 5 chains call, filter, NuMT, low-het on real chrM reads (GATK test BAMs, 4-34 records each) | identical, every intermediate file |
| DRAGstr tools | `ComposeSTRTableFile` (`--decimation`, `--max-period`, `--max-repeats`, `--generate-sites-text-output`, intervals) and `CalibrateDragstrModel` (`--threads` / `--parallel` / `--shard-size`, `--force-estimation`, `--down-sample-size`, the grids and thresholds of the estimator, `--pileup-padding`, `--sampling-min-mq`, `-md`, `--debug-sites-output`, intervals, CRAM, several `-I`) | 12 STR tables (b37 and hg38, up to the whole hg38 genome: 6.9 million sites); 54 calibrations of 18 BAM and CRAM files (WGS, exome, DREAM, HCC1143, hg38 slices), 9 of them parallel; 10 chains table, parameters, Mutect2 against the all-GATK chain | every file inside the table zip identical (the zip itself differs: time stamps, compression, command line; see `crates/m2-tools/NOTES.md`); the whole-genome table also equals the one the Broad publishes for hg38; parameter files and per-site debug tables identical; the 10 Mutect2 VCFs and `.stats` identical |
| Workflow tools | `SplitIntervals` (five subdivision modes), `VariantFiltration` (expressions, genotype filters, masks, clusters, allele-specific filters), `LeftAlignAndTrimVariants` (splitting, trimming, `--keep-original-ac`), `SelectVariants` (expressions, samples, types, allele restriction, intervals, IDs, genotype-filter counts, random fraction, annotation dropping), `GetSampleName`; Picard `MergeVcfs`, `LiftoverVcf` (all options), `GatherBamFiles`, `SortSam`, `BuildBamIndex` | 384 tool runs against the GATK jar (GATK and Picard 3.3.0), up to 87,992 VCF records and 1,604,108 BAM records per run | 345 identical (VCF lines and the header except command lines, indexes, interval lists, BAMs as uncompressed streams, `.bai` bytes), 38 refused by both for the same cause, 1 JEXL literal (`400h`) GATK accepts and the port refuses |
| GenomicsDB | `GenomicsDBImport` (new workspaces from single-sample VCFs: `-V` or `--sample-name-map`, `-L`, `--merge-input-intervals`, `--batch-size`), `gendb://` input of `CreateSomaticPanelOfNormals`, plain export with `SelectVariants -V gendb://` | 5 workspaces (4-8 samples, 1-3 arrays, 1-3 fragments, 20-4,517 cells) written by both; 4 panels and 5 exports from GATK's workspaces; 3 panels by GATK from the port's workspaces | every cell and attribute of the workspaces equal, `callset.json` and `vidmap.json` byte-identical; panels and exports identical. The workspace is not byte-identical (compressed bytes, fragment names, command-line header line) |
| Funcotator | `Funcotator` subcommand: VCF and MAF output; GENCODE (GTF + transcript FASTA), simple and locatable XSV, VCF and COSMIC (SQLite, read by a reader written for it) data sources; `--transcript-selection-mode`, `--transcript-list`, `--annotation-default`, `--annotation-override`, `--exclude-field`, `--remove-filtered-variants`, the flank and splice-window sizes, `--prefer-mane-transcripts`, `--custom-variant-classification-order`, `--reannotate-vcf`, `--force-b37-to-hg19-reference-contig-conversion`, `-L` | 52 configurations, each as VCF and as MAF: GATK's Funcotator test inputs and data sources (hg19 and hg38: PIK3CA, MUC16, ClinVar, dbSNP, COSMIC), and the DREAM 1-4, HCC1143 and NA12878 WGS/exome call sets on GENCODE v19 with XSV and gnomAD sources (15-9,086 records) | 98 of 104 runs identical (MAF compared without the date of its header line); 5 stop in both programs with the same error; 1 differs: a malformed test VCF that GATK accepts in MAF mode only. Wall time 2.4 times lower than GATK's on the NA12878 exome with the complete GENCODE v19 (6.2 s against 14.8 s), 3-5 times on the other call sets, and 0.01-0.03 s against 2 s (JVM start) on the small test inputs (`crates/m2-funco/NOTES.md`) |
| Whole WDL workflows | `benchmarks/workflows/`: the tasks of `mutect2.wdl` (scatter, call with bamout and F1R2, merge, contamination, orientation model, filter, realignment) and of the mitochondria WDL from the calls on (shifted-reference call, liftover, merge, filter, blacklist, split, select, NuMT, low heteroplasmy) | 10 configurations, all-Rust chain against all-GATK chain, 440 files | 340 identical, 20 F1R2 archives equal up to histogram column order, 80 index files not comparable as bytes, 0 different (see [Whole workflows](#whole-workflows)) |
| Combinations | mitochondria + GVCF, `--alleles` + GVCF or bamout, CRAM + bamout, F1R2 + GVCF, and others | 19 runs | identical |
| Full chains | call with F1R2, learn priors, filter; and mitochondria call, filter | DREAM pair 4, HCC1143 pair, NA12878, HCC1143 | every intermediate and final file identical to the all-GATK chain |

Known caveats of these features:

- **`FilterMutectCalls` exactness is x86-64 Linux only.** Java's `log`/`exp`/`pow` round differently from the C library on a few inputs; the port bundles the same Intel routines Java uses there. On other platforms it uses the system maths library and the last digits of the stats file (and, rarely, a threshold decision) can differ.
- **F1R2 collection removes the traversal speed-up:** with `--f1r2-tar-gz` the read-traversal stage runs at single-thread speed, because the counts depend on processing order.
- **Bamout haplotype order depends on GATK's Java version.** The default matches Java 19 and later (checked with Java 21); `--bamout-java-version 17` selects the older order and was not checked against a real Java 17.
- **`-ERC` works with a single sample only**, as in GATK.
- **`--independent-mates`:** GATK orders read pairs by an internal hash that cannot be reproduced; the two test runs were identical, but last-digit differences are possible elsewhere.
- **`FilterAlignmentArtifacts` ties:** when a variant's reads form two or more unitigs and several BWA alignments have the same score, GATK picks among them in the iteration order of hash sets keyed by object identity. That order depends on what the JVM did before (the same record changed its filter in GATK when only `-L` changed). The port takes candidates in BWA output order instead. 2 of 14,594 compared records differ for this reason (one `alignment` filter, one `NALIGNS` value).
- **`FilterAlignmentArtifacts --bam-output`:** GATK 4.6.1.0 never closes that writer, so its own file stays empty (0 bytes). The port writes what GATK would write if it closed it; this was compared with GATK run through a three-line subclass that closes the writer (19 runs, 310,000 BAM records, all identical). With `--disable-tool-default-read-filters` GATK fails on the first variant that has a read with an unmapped mate placed on it; the port stops at the same variant with an error. x86-64 only (bwa's SSE2 code), as GATK's native library.
- **Mutect3 dataset:** GATK downsamples the reads of a datum, and picks the non-artifact training data, with a random generator it does not seed, so two GATK runs differ from each other there. The port's dataset is identical to GATK's whenever no downsampling happens (limits above the depth, or data below the limits) and has the same structure otherwise.
- **`--graph-output`:** GATK names the vertices of the `.dot` file by JVM object identity; the files are equal as graphs, not as bytes.
- **Flow-based reads** were compared on one small GATK test BAM (28 kb of chr9) and by forcing the flow steps onto Illumina data. A real Ultima sample was not available. The old flow matrix tag formats (`ti`; `kr` with `kh`, `kf`, `kd`) are read as GATK reads them, but GATK's test data has no such reads: they were compared on two flow BAMs rewritten into those formats by a script (28 runs, identical).
- **`--disable-tool-default-read-filters`** without other filters lets reads without a position through; GATK then stops with a NullPointerException, `mutect2-rs` writes calls. There is nothing to compare them with.
- **Leniencies:** `mutect2-rs` does not need an index for a resource or `-V` VCF, a `.dict` next to the reference, or `-R` for `FilterMutectCalls -L`; for CRAM input it does not check that the reference contains every contig of the merged dictionary. Where GATK can be made to run by adding the missing file, the outputs are the same.
- **Mitochondria data:** the real chrM inputs are small GATK test BAMs (at most 34 records per run); the whole-genome chrM input of the workflow runs is simulated (`benchmarks/workflows/make_mito_sim.py`). The alignment half of the mitochondria workflow (`RevertSam`, `bwa`, `MergeBamAlignment`, `MarkDuplicates`, the coverage metrics and haplochecker) is not ported.
- **Workflow tools:** the Picard-style BAM tools read and write BAM only, do not validate records (Picard's default `STRICT` would stop at an invalid record; the port goes on as with `LENIENT`), and `SortSam` sorts in memory. A BAM they write has the same uncompressed content as Picard's and other compressed bytes. The JEXL interpreter of `VariantFiltration` and `SelectVariants` covers comparisons, arithmetic, boolean operators, indexing and 56 methods of the variant and genotype objects; `=~`, the ternary operator, `empty()` / `size()`, bitwise operators and `h` / `b` literals are refused with an error. `SelectVariants` lacks `--concordance`, `--discordance`, `--mendelian-violation`, `--remove-fraction-genotypes` and `--fully-decode`; `LeftAlignAndTrimVariants` cannot split records with PLs at a ploidy above 2 or with `SAC`. Details: `crates/m2-tools/NOTES.md`.
- **`NuMTFilterTool` and `MTLowHeteroplasmyFilterTool`** write a `##Mutect2RsCommandLine` header line; GATK's two tools write no command-line line. With `--add-output-vcf-command-line false` the files are GATK's byte for byte.
- **Untested inputs:** more than one contamination table per sample set.
- The VCF headers carry `##Mutect2RsCommandLine` instead of `##GATKCommandLine`. An uncompressed VCF output gets a Tribble `.idx` and a `.vcf.gz` its `.tbi`, as in GATK; the `.idx` names the file's path, size and time stamp, so it is the same index as GATK's but not the same bytes unless the VCF is the same file.

## How it was validated

Each stage was ported from the GATK/htsjdk Java source and checked against the real Java code before the stages were joined:

| Crate | Ports | Stage-level check against GATK |
|---|---|---|
| `m2-core` | reads, CIGAR utilities, `ReadClipper`, `AlignmentUtils`, `Haplotype`/`EventMap`, FASTA access, flow-read tags | 32,000-case differential test against the Java methods |
| `m2-math` | `MathUtils`, `java.util.Random`, `SomaticLikelihoodsEngine`, Smith-Waterman, PairHMM | bit-exact vs Java and vs GATK's native (GKL) PairHMM on the test fixtures |
| `m2-active` | BAM/CRAM merge (including differing dictionaries), the 56 read filters, `MutectDownsampler`, locus iteration, `Mutect2Engine.isActive`, activity profile, F1R2 collection, forced alleles | assembly regions and per-region reads byte-identical |
| `m2-assembly` | read preparation, read-threading assembler, junction-tree (linked) graph, pileup-based haplotypes, read error correction, graph pruning, k-best haplotypes, region trimming, `.dot` output | all 1,574 active regions of the DREAM sets identical |
| `m2-likelihood` | `AlleleLikelihoods`, PairHMM likelihood engine, read realignment, flow-based likelihoods and haplotype collapsing, DRAGstr gap penalties | all 409,156 likelihoods bit-identical on DREAM |
| `m2-genotype` | `SomaticGenotypingEngine`, every Mutect2 annotation, phasing, flow allele filtering, Mutect3 dataset, VCF/stats writers | records byte-identical |
| `m2-refconf`, `m2-bamout` | reference-confidence model, GVCF block writer, `HaplotypeBAMWriter` | see the feature table |
| `m2-filter` | `FilterMutectCalls`, somatic clustering model, `LearnReadOrientationModel`, the Java maths they rely on | see the feature table |
| `m2-tools` | `GetPileupSummaries`, `CalculateContamination`, `CreateSomaticPanelOfNormals`, `ComposeSTRTableFile`, `CalibrateDragstrModel`, the locus walker of `CollectF1R2Counts` and `GetNormalArtifactData`, the gather tools, tabix index and MD5 outputs; the workflow tools `SplitIntervals`, `VariantFiltration` (with a JEXL interpreter), `LeftAlignAndTrimVariants`, `SelectVariants`, Picard `MergeVcfs`, `LiftoverVcf`, `GatherBamFiles`, `SortSam`, `BuildBamIndex` | see the feature table |
| `m2-bwa` | `gatk-bwamem-jni` (`BwaMemIndex`, `BwaMemAligner`) over the vendored bwa C sources, `BwaMemIndexImageCreator` | 6,000 query sequences aligned identically to GATK's JNI library |
| `m2-realign` | `FilterAlignmentArtifacts`, `RealignmentEngine` | see the feature table |
| `m2-mito` | `NuMTFilterTool`, `MTLowHeteroplasmyFilterTool` | see the feature table |
| `m2-gdb` | GenomicsDB workspaces as GATK 4.6.1.0 writes them (GenomicsDB 1.5.4 over its TileDB fork): `GenomicsDBImport`, the `gendb://` reader and the combine step that turns a workspace into multi-sample records; no native library | see the feature table |
| `m2-funco` | `Funcotator`: data source factories (GENCODE, XSV, VCF, COSMIC with an SQLite reader), transcript selection, protein change and classification, the VCF and MAF renderers | see the feature table |
| `mutect2-rs` | the threaded command-line pipeline, the argument parser, the subcommands | end-to-end runs above |

`cargo test --release --workspace` runs 281 test functions; most are fixture-driven differential tests whose expected values were produced by the GATK jar. Six more are ignored by default because they need large fixtures that are not in the repository. Each crate's `NOTES.md` lists what was ported, known deviations and what is unverified.

### Whole workflows

`benchmarks/workflows/mutect2_wdl.sh` and `mito_wdl.sh` run the commands of the Broad WDLs task by task with one engine, each run feeding on its own intermediates; `compare.py` compares every file of an all-GATK run and an all-Rust run. Ten configurations (three data sets for `mutect2.wdl` with 4 shards each, real and simulated chrM reads for the mitochondria WDL) gave 440 files: 340 identical, 20 F1R2 archives that differ only in the column order of the alt histograms, 80 index files that cannot be compared as bytes in that run (Tribble indexes of VCFs whose command-line header lines differ in length, all identical in the runs without that line; and the `.bai` of Mutect2's own bamout), none different. Wall time of the whole chain, single runs on 4 cores: 57-95 s with GATK and 2-6 s with `mutect2-rs` for the Mutect2 workflow on small slices, 32-77 s against 2-16 s for the mitochondria workflow. With `FUNCO_DS` set the Mutect2 driver also runs `Funcotator` on its final VCF (five more files in the re-run of the final build, all identical). The alignment half of the mitochondria workflow, which the port lacks, is not part of these runs, and the chrM data is small or simulated: [benchmarks/workflows/README.md](benchmarks/workflows/README.md).

### Re-verification of the final build

After the last feature was merged (stage 13), the comparison scripts of every porting stage were run again against GATK 4.6.1.0 with the final binary. The first table is the set of scripts that was also run at the end of stage 7; the second is one batch of scripts for each tool added after it:

| Area (scripts of the stage that ported it) | Comparisons | Identical | Both stop with the same error | Other |
|---|--:|--:|--:|---|
| Force-calling, mitochondria mode, caller arguments, feature combinations, full chains | 143 | 143 | 0 | - |
| Reference confidence (15 runs, 223,663 records) and bamout (13 runs, 407,141 BAM records) | 28 | 28 | 0 | - |
| CRAM, F1R2 collection, force-active, germline and panel sites, 1 and 4 threads | 14 | 14 | 0 | - |
| `FilterMutectCalls` on the 15 validation configurations (16,332 records) | 15 | 15 | 0 | - |
| `GetPileupSummaries`, `CalculateContamination` | 9 | 9 | 0 | - |
| Read filters, annotations, engine arguments | 211 | 182 | 24 | 5: two runs where only the log differs, one GATK crash, one where GATK demands `-R`, one compared shard by shard (19 of 19 shards identical) |
| Linked graph, pileup detection, advanced arguments, debug outputs | 241 | 232 | 9 | - |
| `FilterAlignmentArtifacts` | 19 | 16 | 0 | 3: one record differs in each (the tie case under caveats) |
| Flow mode, DRAGstr, pseudo-depth, pileup arguments, Mutect3 dataset | 173 | 165 | 3 | 5: Mutect3 datasets that GATK downsamples at random (VCF and stats identical) |
| GATK integration-test scenarios (`benchmarks/realism/c1.sh`, 25,272 records) | 83 | 83 | 0 | - |
| Every alignment file of the GATK test resources (`c2b.sh`) | 210 | 64 | 140 | 6: GATK demands a `.dict` |
| hg38 and other public data (`c3.sh`) | 14 | 14 | 0 | - |
| Companion tools (`c5.sh`, `c5b.sh`, `c6.sh`) | 77 | 70 | 4 | 3: two repeated arguments GATK refuses, one GATK crash |
| Inputs with different dictionaries | 16 | 13 | 2 | 1: CRAM leniency |
| Malformed inputs and bad arguments (`rob.sh`) | 91 | 21 | 54 | 16 where GATK is stricter (missing index, `.dict`, temporary directory). `--kmer-size 0`, the one case where the port was stricter, is identical since stage 8 |
| Random Mutect2 argument combinations (`fuzz.py`, seed 777) | 99 | 96 | 1 | 2: GATK crashes |
| Random `FilterMutectCalls` argument combinations (`ffuzz.py`, seed 77) | 40 | 34 | 4 | 2: GATK demands an index |
| Whole workflow, all-GATK against all-Rust, 1 and 8 shards, two pairs | 4 | 4 | 0 | - |
| **Total** | **1,487** | **1,203** | **241** | **43** |

| Area added in stages 8-12 | Comparisons | Identical | Both stop with the same error | Other |
|---|--:|--:|--:|---|
| `FilterAlignmentArtifacts` with `--bam-output`, read filters, several `-V` (VCF and realigned BAM, 303,000 BAM records) | 19 | 17 | 1 | 1: the BAM is identical, one VCF record is the tie case under caveats |
| `ComposeSTRTableFile` (11 tables), `CalibrateDragstrModel` (57 runs, 9 of them parallel), chains table, parameters, Mutect2 (10) | 78 | 75 | 3 | - |
| `LiftoverVcf` | 11 | 11 | 0 | - |
| `GatherBamFiles`, `SortSam`, `BuildBamIndex` | 28 | 22 | 6 | - |
| `gendb://` workspaces written by GATK, read by `CreateSomaticPanelOfNormals` and `SelectVariants` (7,134 records) | 5 | 5 | 0 | - |
| `Funcotator`, 52 configurations as VCF and as MAF | 104 | 98 | 5 | 1: the malformed test VCF that only GATK's lazy genotype parsing accepts in MAF mode |
| Whole workflows (`benchmarks/workflows/run_all.sh` with `FUNCO_DS`): files of the all-Rust chain against the all-GATK chain | 445 | 345 | 0 | 100: 20 F1R2 archives equal up to histogram column order, 80 index files not comparable as bytes |
| **Total** | **690** | **573** | **15** | **102** |

`SplitIntervals`, `GetSampleName`, `MergeVcfs`, `VariantFiltration`, `LeftAlignAndTrimVariants`, `SelectVariants` and `GenomicsDBImport` were run again as steps of the workflows and in the tool benchmarks (their outputs are compared with GATK's there). Nothing that was identical when its feature was ported differs now; this pass found no regression. "Comparisons" counts lines of the scripts' output: one per VCF with its `.stats`, plus one per compared side file (BAM, graph, PairHMM dump) where a script checks those separately. The stage 7 pass had found one hang and one missing input check, both fixed (bugs 13 and 14 in [docs/realism.md](docs/realism.md)), and the disputed `--alleles very-small-gnomad.vcf` run on NA12878 WGS 20:10.0-10.4 Mb is identical (22,764 records). The 15-configuration regression (`benchmarks/validation/validate_all.sh`) is byte-identical with identical `.stats` on this build.

Reproducing the benchmarks (needs the GATK 4.6.1.0 jar and the test data; paths via `GATK_JAR` and `M2_DATA`):

```bash
python3 benchmarks/run_benchmarks.py --reps 3 --threads 1,2,4 --filter
```

```bash
python3 benchmarks/make_figures.py
```

```bash
python3 benchmarks/run_tool_benchmarks.py && python3 benchmarks/make_tool_figures.py
```

## Scope and limitations

- **Ported:** Mutect2 with all of its arguments (tumor-only, tumor-normal, several tumors and normals; GVCF and BP_RESOLUTION, bamout, force-calling, mitochondria mode, F1R2 collection, linked de Bruijn graph, pileup detection, flow-based mode, DRAGstr parameters, Mutect3 dataset, every read filter and annotation, CRAM, differing sequence dictionaries), and 29 tools around it: `FilterMutectCalls`, `LearnReadOrientationModel`, `CollectF1R2Counts`, `GetPileupSummaries`, `GatherPileupSummaries`, `CalculateContamination`, `CreateSomaticPanelOfNormals`, `GetNormalArtifactData`, `GatherNormalArtifactData`, `MergeMutectStats`, `IndexFeatureFile`, `FilterAlignmentArtifacts`, `BwaMemIndexImageCreator`, `NuMTFilterTool`, `MTLowHeteroplasmyFilterTool`, `ComposeSTRTableFile`, `CalibrateDragstrModel`, `GenomicsDBImport` (with `gendb://` read by `CreateSomaticPanelOfNormals`), and the workflow tools `SplitIntervals`, `GetSampleName`, `VariantFiltration`, `LeftAlignAndTrimVariants`, `SelectVariants` and Picard's `MergeVcfs`, `LiftoverVcf`, `GatherBamFiles`, `SortSam`, `BuildBamIndex`, and `Funcotator` (VCF and MAF output). With these, every task of `mutect2.wdl` and of `funcotator.wdl`, and the variant-calling half of the mitochondria workflow, run without GATK.
- **Not ported:**
  - GenomicsDB beyond the panel-of-normals path: updating a workspace (`--genomicsdb-update-workspace-path`), `--merge-contigs-into-num-partitions`, `--header`, cloud workspaces, records with FILTER values; workspaces of HaplotypeCaller GVCFs (`PL`, the allele-specific raw annotations) are not read; `gendb://` with `-L`, genotype calling on export (`--call-genotypes`) and `gendb://` in tools other than `CreateSomaticPanelOfNormals` and the plain `SelectVariants` export. See `crates/m2-gdb/NOTES.md`.
  - Funcotator: segment annotation (`--output-file-format SEG`, `FuncotateSegments`), data sources packed in a `.tar.gz` or on `gs://`, Ensembl GTFs, regular-expression delimiters in XSV config files, and the helper tools `FuncotatorDataSourceDownloader` and `FilterFuncotations`. The complete Broad data source bundles were not downloaded; the comparisons used GATK's test data sources, which have the same layout, and GENCODE v19. See `crates/m2-funco/NOTES.md`.
  - The Mutect3 (Permutect) model itself.
  - The alignment half of the mitochondria workflow: `PrintReads`, `RevertSam`, `SamToFastq`, `bwa mem`, `MergeBamAlignment`, `MarkDuplicates`, `CollectWgsMetrics`, `CollectHsMetrics`, haplochecker. The workflow driver starts from the two aligned BAMs.
  - `MergeSamFiles` and `GatherVcfs` (neither workflow calls them), SAM and CRAM in the BAM tools, `SortSam SORT_ORDER=duplicate`, and the `SelectVariants`, `LeftAlignAndTrimVariants` and JEXL parts listed under the caveats.
  - Remote *outputs* (`-O gs://...`), requester-pays buckets and `hdfs://`. A remote CRAM needs a local reference. Remote reads use the credentials htslib finds (`GCS_OAUTH_TOKEN`, the AWS variables and files); anonymous access to public data works when none is set.
- **Cannot be reproduced exactly** (GATK itself is not deterministic there): Mutect3 dataset downsampling, the bytes of the `ComposeSTRTableFile` zip (time stamps; its contents are identical), vertex names in `--graph-output`, the choice among equally good realignments in `FilterAlignmentArtifacts` (2 of 14,594 records), `--independent-mates` pair order, the column order of F1R2 alt histograms.
- **Validation breadth:** development used human b37 chr20/21 data from five sample sets. A later campaign ([docs/realism.md](docs/realism.md)) compared with GATK on hg38 (alt, decoy and HLA contigs, chrM), a 1000 Genomes exome, CRAM, the BAMs of GATK's own test suite, random argument combinations and malformed inputs; it lists the 14 bugs that were fixed and the differences that remain. Whole genomes, deep whole exomes, long reads, real flow-based samples and other species are untested.
- **Hardware:** bit-identity with GATK's default native PairHMM was established on an AVX-512 machine. GATK forced onto its AVX (non-512) kernel gives the same output as stock GATK on all 15 validation configurations ([docs/realism.md](docs/realism.md)); a machine without AVX-512 was not available; `--pair-hmm-implementation LOGLESS_CACHING` reproduces GATK's Java kernel (to 1 ulp).
- **Downsampling path:** the DREAM BAMs never trigger the default 50-reads-per-start downsampler; that code path was verified against GATK by forcing a lower threshold at the traversal stage, not through a default end-to-end run known to exercise it.
- **Resources and memory:** a block-gzipped resource (`--germline-resource`, `--panel-of-normals`, `--alleles`) of 32 MB or more with a tabix index is read on demand through the index, as GATK reads it, with or without `-L`; the hg38 gnomAD without intervals needs no more memory than without the resource (about 2 GB with the hg38 reference). Smaller files are read into memory (only the records near the intervals when there are any). An uncompressed resource of that size with a Tribble index (`.idx`, as in the b37 best-practices bucket) is read on demand through that index in the same way. A large resource without any index (GATK refuses it) is still loaded whole, about 200 bytes per record.
- **Where the port gains little:** mitochondria mode on nuclear data (3.8x at 4 threads, 1.4x on one), `FilterMutectCalls` on thousands of records (1.6x), `Funcotator` (1.9x-2.4x), `ComposeSTRTableFile` (2.1x), `BwaMemIndexImageCreator` (1.1x); see the mode and tool benchmarks. Force-calling a dense allele list (`--alleles` with 22,764 records in 400 kb of NA12878 WGS) takes about 30 s at 4 threads and 93 s on one thread; GATK took about 95 s in the single run of the comparison harness, which is not a controlled benchmark.
- **Smith-Waterman:** the Rust kernel is about 6x faster than GATK's Java aligner but 25-35% slower than GATK's native AVX-512 aligner in isolation.
- **Open differences** in what the two programs accept (none changes a call on input both accept) are listed in [docs/realism.md](docs/realism.md); the porting history and what was carried forward are in [docs/PLAN.md](docs/PLAN.md).
- **Benchmarks** are from one 4-core VM; absolute numbers will differ elsewhere.

## License and attribution

This is a derivative work of the [Genome Analysis Toolkit](https://github.com/broadinstitute/gatk) (Copyright Broad Institute, Apache License 2.0) and is distributed under the same license (see `LICENSE`). It is not affiliated with or endorsed by the Broad Institute. Test fixtures were generated with GATK 4.6.1.0 from data in the GATK repository.

`crates/m2-bwa/vendor/bwa` holds unmodified source files of [BWA](https://github.com/lh3/bwa) by Heng Li, taken from its `Apache2` branch at commit `cb950614` (Apache License 2.0, some files MIT; see `LICENSE.txt` and the file headers there). That is the commit GATK's `gatk-bwamem-jni` 1.0.4 builds. It is not the GPL-3 master branch of BWA. `crates/m2-bwa/vendor/shim/m2bwa_shim.c` is adapted from `gatk-bwamem-jni` (BSD 3-Clause, Broad Institute; licence text next to it). The C sources are compiled only with the cargo feature `bwa` of the `mutect2-rs` crate (on by default; it turns on `m2-realign/bwa` and `m2-bwa/vendored-bwa`). `cargo build --release -p mutect2-rs --no-default-features` leaves all of it out of the binary; `FilterAlignmentArtifacts` and `BwaMemIndexImageCreator` then report that BWA-MEM is not built in.

Other third-party material:

- **Remote files.** With the default `remote` feature the binary contains libcurl (curl license, MIT-style) and OpenSSL (Apache License 2.0), linked statically from the `curl-sys` and `openssl-src` crates. `cargo build --release --no-default-features --features bwa` leaves both out.
- **GenomicsDB.** `crates/m2-gdb` links no native library and copies no code. The workspace formats and the combine logic were re-implemented from the sources of [GenomicsDB](https://github.com/GenomicsDB/GenomicsDB) and of its TileDB fork (both MIT License) and checked against workspaces written by GATK.
- **SQLite.** The COSMIC data source of Funcotator is read with a read-only reader of the SQLite file format written for this port (`crates/m2-funco/src/sqlite.rs`), from the published file-format description; no SQLite code is included or linked.
- **htslib** (MIT/Expat) is linked through the `rust-htslib` crate.
