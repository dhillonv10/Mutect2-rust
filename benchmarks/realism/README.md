# Realism campaign drivers

Scripts behind `docs/realism.md`. They are kept as they were run: paths of the data (`/home/user/data`), of the
GATK jar and of the GATK source tree (`/home/user/ref`) are written into them.

* `m2cmp.py LABEL TOOL args...` runs GATK 4.6.1.0 and `mutect2-rs` (`$M2RS`) with the same arguments and compares
  the outputs; `sidecmp.py` compares tar and BAM side outputs; `mkcase.py` records a regression case.
* `c1.sh` GATK integration-test scenarios, `scan_bams.py` + `c2b.sh` sweep of the GATK test BAMs, `c3.sh` hg38,
  `c4.sh` PairHMM kernel check, `c5.sh` + `c5b.sh` companion tools, `c6.sh` read-filter arguments of the walker tools and panel-of-normals intervals (needs the outputs of `c5.sh`), `mkrob.py` + `rob.sh` malformed inputs,
  `fuzz.py` / `ffuzz.py` random arguments, `pipe.py` / `pipecmp.py` / `pipes.sh` whole workflow,
  `fetch_lfs.sh` / `slice.py` data download.
