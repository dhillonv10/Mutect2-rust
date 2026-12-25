# Realism campaign (stage 5)

What this is: a hunt for differences between `mutect2-rs` and GATK 4.6.1.0 on inputs and command lines
that the port had not been developed against. No features were added. Every difference found was either
fixed (one commit each, with a regression test) or is listed under "Open differences" with a reproducer.

"Identical" below always means: every non-`##` line of the VCF and the whole `.stats` file are byte-identical
to GATK's; for side outputs, the members of the F1R2 / priors tar are identical (histogram files up to
column order, which GATK itself does not fix) and the `--bam-output` records are identical after decoding.
All runs used the GATK 4.6.1.0 local jar on the same machine (4 cores, AVX-512).

## What was run

| Campaign | Comparisons | Identical | Both fail | Other | Records compared |
|---|---|---|---|---|---|
| 1. Scenarios of GATK's own integration tests (`Mutect2IntegrationTest`, `FilterMutectCallsIntegrationTest`, read-orientation tests) | 88 | 87 | 0 | 1 rejected | 23,237 |
| 2. Every BAM / SAM / CRAM in the GATK test resources that has a matching reference, tumour-only | 215 | 67 | 142 | 6 | 5,793 |
| 3. Other references and public data (hg38 with alt / decoy / HLA contigs, chrM, 1000 Genomes exome, CRAM) | 25 | 22 | 1 | 2 | 36,727 |
| 4. Companion tools | 67 | 54 | 6 | 7 | 23,599 |
| 5. Malformed and unusual inputs, bad arguments | 113 | 31 | 63 | 19 | 1,411 |
| 6. Random regions x random argument combinations, Mutect2 | 370 | 355 | 5 | 10 (GATK crashes) | 57,701 |
| 6b. The same 370 runs repeated with a different thread count | 365 | 365 | - | - | - |
| 7. Random argument combinations, FilterMutectCalls | 120 | 110 | 4 | 6 | 20,131 |
| 8. Whole workflow, all-GATK vs all-Rust, 1 and 8 shards, two pairs | 4 workflows | 4 | - | - | - |
| 9. GATK with the non-AVX-512 PairHMM kernel vs GATK with AVX-512, 15 validation configs | 15 | 15 | - | - | 16,332 |

The counts are the state at the end of the campaign (after the fixes below). "Both fail" means GATK and
`mutect2-rs` both stop with an error; the messages were read and describe the same problem.

### 1. GATK integration-test scenarios

Inputs fetched from the GATK repository (git-LFS objects, sha256 checked against the pointer files).
Covered: different alt alleles in tumour and normal, MNPs with five `--max-mnp-distance` values, force-calling
(`--alleles`, three k-mer settings, the "difficult" set, unparsimonious and zero-reference-length alleles),
haplotype filtering, soft-clip handling, missing AF in the germline resource, unpaired and repeated reads,
supplementary-only regions, mitochondria mode (whole chrM, GVCF with two `--tlod` settings, pileup
detection, the high-depth snippet), `--bam-output`, Smith-Waterman parameters, the four DREAM pairs as full
chains (call with F1R2, learn priors, filter with and without priors), read error correction, two tumours,
two normals, panel of normals, contamination filtering with segments, cfDNA-style and microbial / mitochondrial
filtering. One scenario was rejected by `mutect2-rs` at the time: `--mutect3-dataset` / `--mutect3-training-mode`. It was ported in stage 6 and is identical in the re-run on the final build (below).

### 2. Sweep of the GATK test resources

267 alignment files were found; 215 have a reference in the test resources or among the fetched ones.
Most of the 142 "both fail" cases are files without an index or with contigs the reference lacks. Notable
identical runs: the six-sample `multiSampleSubsetted.bam`, RNA-seq (`NA12878.RNAseq.bam`, K-562), the
`mmp2` BAM (4,239 records), and BAMs with unmapped reads.
The 6 "other" are files for which GATK demands a `.dict` next to the reference and `mutect2-rs` does not.
One file made `mutect2-rs` abort; that is fixed (bug 9).

### 3. Other references and data

* HCC1143 exome pair on hg38 (`gatk-best-practices/somatic-hg38`, sliced over HTTPS: 14.9 M + 9.9 M reads on
  chr1, the MHC, chr17, chr19, chrX, chrY, chrM and all 1,863 non-primary contigs with reads), with the
  bgzip-compressed full hg38 reference, the full `af-only-gnomad.hg38.vcf.gz` (3.2 GB) and `1000g_pon`:
  TP53 region as a full chain, chr17:1-12 Mb, chr1:1-6 Mb, the MHC (chr6:29.5-33.5 Mb), chrX + chrY, chr19
  tumour-only, chrM in normal and mitochondria mode with filtering, four alt contigs (178 records), HLA,
  EBV, decoy, unplaced and random contigs. All identical.
* `NA12878.alignedHg38` over the 241 contigs with reads: identical, 13,240 records. (Without `-L`, GATK ran
  out of memory at `-Xmx11g` on this 15 GB machine; `mutect2-rs` takes 13 s and 1.2 GB.)
* Six-sample hg38 BAM with two normals and the full gnomAD: identical.
* 1000 Genomes phase 3 NA12878 exome (hs37d5 alignment, a different aligner pipeline and dictionary than the
  reference): chr20:1-8 Mb (10,012 records), chr1 with a germline resource, MT in mitochondria mode, and the
  same against a two-contig reference. All identical.
* CRAM 3.0 written by samtools: identical, including `--bam-output` (20,382 records) and GetPileupSummaries.
  A CRAM written by GATK itself (with a `.bai`): fixed (bug 12). One old htsjdk CRAM: open difference 3.

### 4. Companion tools

GetPileupSummaries (b37 and hg38, two inputs, `-XL`, padding, AF limits, mapping-quality and read-filter
arguments, the Broad WDL command line), GatherPileupSummaries, CalculateContamination (tumour-only, matched,
segments, thresholds), CollectF1R2Counts, LearnReadOrientationModel (several inputs, EM parameters),
GetNormalArtifactData, GatherNormalArtifactData, MergeMutectStats, CreateSomaticPanelOfNormals (four normals,
with and without a germline resource), FilterMutectCalls with every numeric argument, NuMTFilterTool,
MTLowHeteroplasmyFilterTool, FilterAlignmentArtifacts (HCC1143, DREAM 4, and unfiltered NA12878 WGS calls:
the 463 on chr20 with default and with non-default arguments, and 30 on chr21 of which 5 get the `alignment`
filter; with the index image built by GATK and with the one built by `mutect2-rs`). The other 889 WGS calls
on chr21 lie next to the centromere, where GATK needed about 30 s per call; that run was stopped.
The 7 "other" in the table are open differences 2 and 6. The two index images differ in 41 bytes out of 194,523,770 (pointer
fields that the BWA C code dumps with the structures); GATK and `mutect2-rs` give identical
FilterAlignmentArtifacts output with either image.

### 5. Robustness

Truncated BAM, BAM without the EOF block, corrupted BAM blocks, missing / truncated / garbage index, empty
BAM, zero-byte file, text file named `.bam`, header without `@RG` or without `SM`, reads without an `RG` tag,
unsorted and queryname-sorted input, SAM text, the same input twice; resources that are truncated, garbage,
empty, header-only, unsorted, with a bad POS, with too few columns, plain-gzip or truncated gzip; references
that are truncated, lack the `.fai` or `.dict`, have a bad `.fai`, or do not match the reads; intervals out
of range, on unknown contigs, reversed, zero-based, with commas, in BED / interval_list / VCF / empty files,
excluded completely; unknown samples, bad numbers, bad enum values, unknown and repeated arguments, extreme
values; FilterMutectCalls with truncated VCF, missing or damaged stats, bad contamination table, junk
priors; LearnReadOrientationModel with junk. No panic and no hang in the final state; errors are one-line
messages. The 19 cases where only one of the two programs fails are open differences 5 to 7.

### 6. Fuzz

`fuzz.py`: 11 datasets (four DREAM pairs tumour-normal and tumour-only, two tumours + normal, NA12878 WGS
and exome, HCC1143 b37 pair and tumour-only, the mitochondrial test BAM, the 20-plex HapMap mixture, the
hg38 HCC1143 pair, the six-sample hg38 BAM), 1 to 3 random intervals of 300 bp to 20 kb around positions with
reads, a random subset of 78 Mutect2 arguments with random values, optionally a germline resource, a panel
of normals, `--alleles`, `--f1r2-tar-gz` (44 runs) and `--bam-output` (32 runs), a random thread count from
1 to 4, and a second `mutect2-rs` run with another thread count (1 to 7). 370 runs: 355 identical, 5 fail in
both with the same message (`--emit-ref-confidence` with more than one sample), 10 are GATK crashes (open
difference 4). All 365 thread-count comparisons, including the tar and BAM outputs, are identical.

Separately: NA12878 WGS chr20 + chr21 and the HCC1143 pair with 1, 3 and 4 threads and repeated runs give
the same bytes; the HCC1143 result equals GATK's.

### 8. Whole workflow

Mutect2 with `--f1r2-tar-gz` and a germline resource per shard, concatenation, MergeMutectStats,
LearnReadOrientationModel, GetPileupSummaries on tumour and normal, CalculateContamination with segments,
FilterMutectCalls with contamination, segments and priors. Run with GATK only and with `mutect2-rs` only,
unscattered and in 8 shards, on the HCC1143 pair (chr20 + chr21) and DREAM 4.

| | unfiltered VCF, stats, pileup tables, contamination, segments, priors, filtered VCF, filtering stats | PASS calls |
|---|---|---|
| DREAM 4, 1 shard, GATK vs Rust | all identical | 494 vs 494 |
| DREAM 4, 8 shards, GATK vs Rust | all identical | 494 vs 494 |
| HCC1143, 1 shard, GATK vs Rust | all identical | 19 vs 19 |
| HCC1143, 8 shards, GATK vs Rust | all identical | 19 vs 19 |

Scattering changes 6 of the 250 HCC1143 records (annotations of calls near shard borders) and the learned
priors, in GATK and in `mutect2-rs` alike, and no PASS call; DREAM 4 is identical scattered and unscattered.
DREAM 4 against the truth set (`scripts/eval_truth.py`, PASS calls, masked): SNV sensitivity 0.850 and
precision 0.995, indel 0.807 and 1.000, for all four runs.

Mutect2 time in the workflow, HCC1143 pair: GATK 228 s unscattered and 315 s in 8 shards; `mutect2-rs`
30 s and 35 s (4 threads, with other jobs running on the machine).

### 9. PairHMM kernel

GATK picks the AVX-512 kernel of the GKL library on this machine; `mutect2-rs` models that kernel. To see
what a machine with AVX2 only would give, the two conditional jumps that select AVX-512 in
`libgkl_pairhmm_omp.so` and `libgkl_pairhmm.so` were replaced by no-ops in a copy of the libraries and put
before the jar on the classpath; gdb confirmed that the patched library runs `compute_full_prob_avxs` and
the stock one `compute_full_prob_avx512s`. GATK with the patched library gives the same bytes as stock GATK
on all 15 validation configurations (16,332 records). So the kernel flavour did not change any output here.
The AVX-flavoured kernel of `mutect2-rs` (`GklAvxLike`) cannot be selected from the command line and was
not exercised.

## Bugs found and fixed

Each has its own commit and a regression test (`crates/mutect2-rs/tests/data/realism/<case>` run by
`tests/realism.rs` against output recorded from GATK, or a unit test).

1. **Force-calling with `*` or symbolic alleles** (`3ceae9a`). For a multi-allelic `--alleles` record with a
   spanning-deletion or symbolic alt, the reference allele was not right-trimmed as GATK does, so the site
   counted as an indel and got indel padding. Seen as 16 lines with a different last digit of AF on NA12878
   WGS 20:10036000-10039000 with `--alleles very-small-gnomad.vcf`. Now identical there and on
   20:10000000-10400000 (22,764 records).
2. **LearnReadOrientationModel tar layout** (`8f5cdd7`). Members are now named `./<file>` as GATK writes
   them, and names over 100 bytes get a GNU long-name entry instead of an error.
3. **FilterMutectCalls arguments** (`381229a`). `--mitochondria-mode true` and `--microbial-mode false` were
   rejected; `-L` was resolved against the reference index instead of the dictionary of the VCF header.
4. **Memory with a large germline resource** (`e539051`). The whole resource was loaded: the 3.2 GB gnomAD
   file ran out of memory on this machine. With `-L` / `-XL`, only the records near the traversal intervals
   are now read, through the tabix index when there is one (chr17:7.5-7.7 Mb with gnomAD and the PoN: 0.5 s,
   232 MB). Without `-L` the limit remains (open difference 1).
5. **bgzip-compressed reference** (`b4c4490`). `-R x.fasta.gz` failed in the default Mutect2 pipeline and in
   FilterMutectCalls with "non-IUPAC base".
6. **`-L` files without intervals** (`620dc2a`). An empty BED file or a VCF without records made Mutect2
   traverse the whole reference; GATK traverses nothing. An empty `.list` file is now the same user error
   as in GATK.
7. **Filter tools and junk input** (`12a5447`). A file that is not gzip was read as an empty archive by
   LearnReadOrientationModel and by FilterMutectCalls (`-ob-priors`), without an error. A `.stats` file with
   no data line made FilterMutectCalls fail where GATK continues.
8. **Mutect2 argument names** (`07ad9a3`). GATK takes every name with one or two dashes (`--emit-lod`,
   `-max-mnp-distance`, `--R`); the unlisted spellings were "unknown argument". A scalar argument given
   twice is an error in GATK and was silently accepted.
9. **Abort on a SAM file with an index next to it** (`50ed77b`). `revert_sam_basic.sam` (beside
   `revert_sam_basic.bai`) ended in `free(): invalid pointer` inside htslib. Now an error message.
10. **Interval rules in the locus-walker tools** (`310192f`). `--interval-set-rule` and
    `--interval-merging-rule` were unknown to GetPileupSummaries, CollectF1R2Counts and GetNormalArtifactData,
    so the GetPileupSummaries command of the Broad `mutect2.wdl`
    (`--interval-set-rule INTERSECTION -L intervals -V sites -L sites`) did not run. `-L` files without
    intervals were accepted there too.
11. **Companion-tool argument names and engine arguments** (`c938880`). As bug 8 for the other tools, and
    the tools of `tools_cmd.rs` rejected `--verbosity`, `--tmp-dir`, `--QUIET`, `--arguments_file` and the
    other arguments every GATK tool takes.
12. **CRAM with a BAI index** (`3eeff4d`). GATK 4.6.1.0 writes `x.cram.bai` next to a CRAM and reads CRAMs
    through it; htslib reads only `.crai`, so CRAMs written by GATK could not be opened. A CRAI is now built
    once by scanning the file (kept in the temporary directory) with a warning.

### Found in the final pass (stage 7)

13. **Hang when an output cannot be written** (`62fc4e4`). With `--bam-output` or `-ERC`, a failure of the
    writer thread (disk full, an index that cannot be built) or of every worker left the main thread blocked
    on a full queue: the run never ended. Now the error is reported and the exit status is 2. Found with
    `-O /dev/full`.

14. **FilterMutectCalls with the wrong reference** (found by the filter fuzz on the final build). GATK
    refuses a reference whose contigs have no name in common with the VCF header, or the same name with
    another length ("Input files reference and features have incompatible contigs"); `mutect2-rs` ran. It now
    stops with the same message unless `--disable-sequence-dictionary-validation` is given.

Not bugs, but closed in the same pass: inputs whose sequence dictionaries differ were refused ("merging
dictionaries is not supported") and are now merged the way htsjdk's `SamFileHeaderMerger` does it (`589f1f5`;
16 comparisons with GATK: 13 identical (VCF, GVCF, bamout, F1R2 archive, pileup and normal-artifact tables,
1 and 4 threads), 2 where both stop, 1 leniency, open difference 9);
open difference 2 below (`23f1a13`).

## Open differences

None of these changes a call on input that both programs accept. They are differences in what is accepted.

1. *(closed in stage 8)* **Large resource without `-L`.** `--germline-resource`, `--panel-of-normals` and
   `--alleles` were loaded whole without intervals (about 200 bytes per record), and
   `mutect2-rs Mutect2 -R Homo_sapiens_assembly38.fasta.gz -I hcc1143_T.slice.bam --germline-resource
   af-only-gnomad.hg38.vcf.gz -O x.vcf` was killed at 12 GB. A block-gzipped file of 32 MB or more with a tabix
   index is now read on demand in chunks of 262,144 bases, of which the least recently used are dropped; the
   reproducer runs in 159 s with a peak of 1.6 GB (59,031 records). What remains: a large resource without a
   `.tbi` or Tribble `.idx` (GATK refuses it for lack of an index) is still loaded whole.
2. *(closed in the final pass)* **Read-filter arguments in the locus-walker tools.** `--read-filter` / `-RF`,
   `-XRF`, `-DF`, `--disable-tool-default-read-filters` and the arguments of the filters are now accepted by
   GetPileupSummaries, CollectF1R2Counts and GetNormalArtifactData, and `CreateSomaticPanelOfNormals` takes
   `-L` / `-XL`. 25 runs compared with GATK (`benchmarks/realism/c6.sh`): 20 identical (tables, archives, filter
   summaries), 4 with the same error, 1 where GATK crashes (`--disable-tool-default-read-filters` with unmapped reads, see 4).
3. **Old htsjdk CRAM.** `CEUTrio.HiSeq.WGS.b37.NA12878.20.21.cram` from the GATK test resources (CRAM 2.x
   written by an old htsjdk, with a `.bai`) is read by GATK; htslib refuses its slice headers, so
   `mutect2-rs` stops with "cannot build a CRAI index ... rewrite the file with a current samtools".
4. **Inputs on which GATK crashes and `mutect2-rs` writes output.**
   `--disable-tool-default-read-filters` on a BAM with unmapped reads in the region (GATK:
   NullPointerException in `ReadStateManager`), 9 fuzz cases, for example `-I tumor_2.bam
   -L 20:22409601-22412601 --disable-tool-default-read-filters`; and `--germline-resource
   very-small-gnomad.vcf --genotype-germline-sites --emit-ref-confidence BP_RESOLUTION -L 20:10182674-10190674`
   on NA12878 WGS (GATK: IndexOutOfBoundsException in `getGermlineAltAlleleFrequencies`). There is nothing
   to compare the output with.
5. **Things GATK requires and `mutect2-rs` does not.** (The reference / VCF dictionary check of
   FilterMutectCalls was added in the final pass, bug 14; FilterAlignmentArtifacts, the mitochondria filters and
   CreateSomaticPanelOfNormals still do not make it.) An index for the resource VCFs and for `-V` when
   `-L` is given; a `.dict` next to the reference; an existing `--tmp-dir`; a VCF header in the input of
   FilterMutectCalls. `mutect2-rs` runs and, where GATK can be made to run by adding the index or the
   `.dict`, the outputs are the same. A consequence: `mutect2-rs` does not notice a resource VCF that is
   unsorted, empty, or cut off in the middle of a record, which GATK refuses because it cannot be indexed
   (`rob/unsorted.vcf`, `rob/empty.vcf`, `rob/trunc.vcf` from `benchmarks/realism/mkrob.py`).
6. **Repeated scalar arguments in the companion tools** are accepted (last value used); GATK reports
   "cannot be specified more than once". Reproducer: `mutect2-rs CalculateContamination -I a.table
   -I b.table -O x`. (Fixed for Mutect2 only, bug 8.) `-name=value` with a single dash is accepted by
   `mutect2-rs` and rejected by GATK.
7. *(closed in stage 8)* **`--kmer-size 0`** was rejected by `mutect2-rs`; GATK skips the size (a reference always "repeats" the empty kmer) and assembles with the other sizes or the +10 expansions. The port now does the same: 10 runs identical (DREAM 1 and 4, HCC1143, the `rob.sh` case with 115 records, with other sizes, `--dont-increase-kmer-sizes-for-cycles`, `--linked-de-bruijn-graph`), and with `--allow-non-unique-kmers-in-ref` both stop with "kmerSize must be > 0 but got 0".
8. *(closed in stage 6)* **Mutect3 dataset output** (`--mutect3-dataset`, `--mutect3-training-mode`) is ported. What remains: where GATK downsamples the reads of a datum it uses an unseeded random generator, so that part of the dataset cannot be reproduced (two GATK runs differ too).
9. **CRAM and merged dictionaries.** When several inputs have different contig lists and one is a CRAM, GATK requires the reference to contain every contig of the merged dictionary; `mutect2-rs` only needs the contigs it reads.

## Re-run on the final build (stage 7)

After stage 6 was merged, the drivers of this campaign were run again with the final binary (GATK outputs
cached from the campaign where the arguments are the same; `fuzz.py` and `ffuzz.py` with new seeds):

| Driver | Comparisons | Identical | Both fail | Other |
|---|---|---|---|---|
| `c1.sh` integration-test scenarios | 83 | 83 | 0 | 0 (the Mutect3 scenario is now identical) |
| `c2b.sh` sweep of the test resources | 210 | 64 | 140 | 6 (`.dict` required by GATK) |
| `c3.sh` hg38 and other data | 14 | 14 | 0 | 0 |
| `c5.sh`, `c5b.sh`, `c6.sh` companion tools | 77 | 70 | 4 | 3 (open differences 4 and 6) |
| `rob.sh` malformed inputs | 91 | 20 | 54 | 17 (open differences 5 and 7) |
| `fuzz.py 777 50` | 99 | 96 | 1 | 2 (GATK crashes, open difference 4) |
| `ffuzz.py 77 40` | 40 | 34 | 4 | 2 (index required by GATK) |
| `pipe.py` whole workflow, 1 and 8 shards, two pairs | 4 | 4 | 0 | 0 |
| inputs with different dictionaries | 16 | 13 | 2 | 1 (open difference 9) |

The row counts differ from the table at the top because the campaign table also counts runs made by hand
and repeated seeds. Nothing that was identical at the end of the campaign differs now. The scripts of the
porting stages were re-run as well; their counts are in the README ("Re-verification of the final build").

## Re-run on the final build (stage 13)

After stage 12 (Funcotator) was merged, the same drivers were run once more with the final binary (GATK
outputs cached where the arguments are the same; `c1.sh` and `c2b.sh` ran GATK again):

| Driver | Comparisons | Identical | Both fail | Other |
|---|---|---|---|---|
| `c1.sh` integration-test scenarios | 83 | 83 | 0 | 0 |
| `c2b.sh` sweep of the test resources | 210 | 64 | 140 | 6 (`.dict` required by GATK) |
| `c3.sh` hg38 and other data | 14 | 14 | 0 | 0 |
| `c5.sh`, `c5b.sh`, `c6.sh` companion tools | 77 | 70 | 4 | 3 (open differences 4 and 6) |
| `rob.sh` malformed inputs | 91 | 21 | 54 | 16 (open difference 5; `--kmer-size 0` is identical since stage 8) |
| `fuzz.py 777 50` | 99 | 96 | 1 | 2 (GATK crashes, open difference 4) |
| `ffuzz.py 77 40` | 40 | 34 | 4 | 2 (index required by GATK) |
| `pipe.py` whole workflow, 1 and 8 shards, two pairs | 4 | 4 | 0 | 0 |
| inputs with different dictionaries | 16 | 13 | 2 | 1 (open difference 9) |

Every line of every driver's output is the same as in the stage 7 run except the `--kmer-size 0` case of
`rob.sh`. The scripts of the porting stages, including those of stages 8-12 (alignment-artifact filter
leftovers, DRAGstr tools, workflow tools, GenomicsDB, Funcotator) and the whole-workflow drivers, were re-run
as well; their counts are in the README ("Re-verification of the final build"). No regression was found.

## Not tested, and why

* **A machine without AVX-512, or without AVX.** Only this machine was available. The kernel experiment
  above shows that GATK's two vector kernels agree on these data; GATK's pure-Java fallback
  (`LOGLESS_CACHING` when the native library does not load) was only compared through
  `--pair-hmm-implementation LOGLESS_CACHING` in the fuzz.
* **Whole genomes and deep whole exomes.** The largest inputs were 15 M reads (hg38 slices) and two
  chromosomes of a 60x genome. Runs of hours, and memory at that scale, were not measured.
* **GATK without `-L` on hg38.** GATK ran out of heap at 11 GB; the comparison used `-L` for every contig
  with reads instead.
* **Long reads, UMI / duplex consensus reads, real flow-based (Ultima) samples.** No such public data was fetched.
  Flow-based mode was ported in stage 6 and compared on the small Ultima BAM of the GATK test resources only.
* *(stage 8: remote inputs are ported and compared, see "Stage 8" below)* GenomicsDB workspaces (`gendb://`) as inputs.
* **Picard steps of the Broad workflow** (MergeVcfs, MergeBamOuts, SortSam): not ported; shard VCFs were
  concatenated with a script for both programs.
* **Funcotator and the Mutect3 tools.**
* **Other operating systems and CPU architectures** (only x86-64 Linux).

## Stage 8 (leftovers)

What was added after the campaign above, each item compared with GATK 4.6.1.0 on several data sets
(details in the `NOTES.md` of the crates named):

| Item | Comparisons | Result |
|---|---|---|
| `FilterAlignmentArtifacts --bam-output`, several `-V`, read-filter and interval arguments (`m2-realign`) | 20 runs (DREAM 1-4, HCC1143, NA12878 WGS and exome), VCF and every BAM record | 19 identical; 1 VCF record of 1 run differs where GATK differs from itself between two runs (equally good realignments). Stock GATK never closes this BAM (the file stays empty): the expectation comes from a 20-line Java harness that calls the tool and closes the writer |
| `GetNormalArtifactData --max-depth-per-sample` (`m2-tools`) | 12 runs | identical |
| Tribble `.idx` next to uncompressed VCF outputs, `IndexFeatureFile` on uncompressed VCF (`m2-tools`) | 1,831 index files written by GATK recomputed in place; 14 end-to-end outputs | 1,829 byte-identical, 2 are indexes of files that were moved afterwards; end to end the same fields (the bytes contain the output path and its modification time) |
| `ti` and `kr`/`kh`/`kf`/`kd` flow matrix tags (`m2-likelihood`) | 28 Mutect2 runs, 2 bamouts | identical. GATK's test data has no such reads: the inputs are two flow BAMs rewritten into these formats by a script |
| `--kmer-size 0` (open difference 7) | 10 runs | identical; with `--allow-non-unique-kmers-in-ref` both stop |
| `--pair-hmm-implementation ORIGINAL` and `EXACT` (`m2-math`) | 400 read/haplotype pairs against GATK's `Log10PairHMM` class, 8 Mutect2 runs | bit-identical; identical |
| Resources read on demand (open difference 1, `m2-genotype`) | 61 runs: 9 b37 and 8 hg38 configurations in three modes, 5 through a Tribble index in two modes | identical. Genome-wide on hg38 (`-L` for the 25 primary contigs): identical, GATK 501 s, port 7.8 s. Without any `-L` GATK runs out of heap (6 and 11 GB) in the decoy contigs |
| Remote inputs (`m2-core/src/remote.rs`) | 9 runs on `gs://gatk-best-practices` (b37 and hg38) with `gs://` and `https://` paths | identical. GATK fails on an `https://` reference ("non-IUPAC base '0'"), the port reads it. `s3://` cannot be compared (GATK has no S3 support): equal to the local copy |

Remaining differences found in this stage:

* When a run fails after the output was opened, GATK leaves a header-only VCF and its `.idx`; `mutect2-rs` leaves
  nothing.
* GATK clips a `kr`/`kh`/`kf`/`kd` array with the read when its length happens to equal the read length; not
  reproduced (no data).
* A large resource without any index, and the resource of `CreateSomaticPanelOfNormals`, are still read into
  memory.
* Remote outputs, requester-pays buckets, `hdfs://` and a remote reference for a remote CRAM are not supported.

## How to repeat

The drivers are in `benchmarks/realism/` (`m2cmp.py LABEL TOOL args...` runs GATK and `mutect2-rs` with the
same arguments and compares; the campaign scripts build on it; data paths are written into them). The
regression cases that came out of the campaign are in `crates/mutect2-rs/tests/data/realism/` and run with
`cargo test --release -p mutect2-rs --test realism`.
