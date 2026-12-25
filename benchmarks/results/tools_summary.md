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
