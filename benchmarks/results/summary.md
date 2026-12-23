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
