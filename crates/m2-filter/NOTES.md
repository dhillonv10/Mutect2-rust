# m2-filter: FilterMutectCalls and LearnReadOrientationModel

Port of GATK 4.6.1.0 `FilterMutectCalls` (package `tools/walkers/mutect/filtering` and
`tools/walkers/mutect/clustering`) and `LearnReadOrientationModel` (`tools/walkers/readorientation`).

    mutect2-rs FilterMutectCalls -R ref.fasta -V unfiltered.vcf -O filtered.vcf [options]
    mutect2-rs LearnReadOrientationModel -I f1r2.tar.gz [-I ...] -O priors.tar.gz [options]

`mutect2-rs <no subcommand> ...` is unchanged; `mutect2-rs Mutect2 ...` is accepted as a synonym.

## Layout

| file | Java |
|---|---|
| `engine.rs` | `Mutect2FilteringEngine`, `ErrorProbabilities`, `ThresholdCalculator`, `FilteringOutputStats`, `FilterStats`, `M2FiltersArgumentCollection`, the pass structure of `FilterMutectCalls` |
| `filters.rs` | all `*Filter` classes (one enum `Filter`; the abstract `Mutect2AlleleFilter` / `Mutect2VariantFilter` / `Hard*Filter` wrappers are `Filter::error_probabilities`) |
| `model.rs` | `SomaticClusteringModel`, `BetaBinomialCluster`, `BinomialCluster`, `Datum` |
| `orientation.rs` | `ArtifactState`, `ArtifactPrior`, `ArtifactPriorCollection`, `F1R2FilterConstants`, `LearnReadOrientationModelEngine.computeResponsibilities` |
| `learn.rs` | `LearnReadOrientationModel`, `LearnReadOrientationModelEngine`, `AltSiteRecord`, htsjdk `MetricsFile` histogram reader |
| `vcf.rs` | the htsjdk behaviour the tool depends on: INFO/genotype parsing, `VariantContext` type, INFO re-encoding, sorted header; gzip/BGZF IO |
| `tables.rs`, `tar.rs` | GATK `TableReader` files (`.stats`, contamination, segmentation), ustar reader/writer |
| `cmath.rs` | commons-math3 3.5 `Gamma`, `Beta`, `ContinuedFraction`, `SaddlePointExpansion`, `BinomialDistribution`, `CombinatoricsUtils.binomialCoefficientLog`, `BrentOptimizer`; GATK `BetaBinomialDistribution` |
| `fastmath.rs`, `fastmath_tables.rs` | commons-math3 `FastMath.exp/log/log1p` (table driven; tables dumped from the jar) |
| `jmath.rs` | `NaturalLogUtils`, `MathUtils`, `Double.toString`, `Math.round/ulp/min/max`, `DoubleStream.sum` |
| `jintrinsics.rs`, `intel_libm_x86_64.rs` | `java.lang.Math.log/exp/log10/pow/log1p/expm1` (see below) |

The driver reads the whole VCF into memory (one `Record` per line) and makes the four passes of
`MultiplePassVariantWalker`: passes 0 and 1 `accumulateData` + `learnParameters`, pass 2 `accumulateData` +
`learnThreshold`, pass 3 `applyFiltersAndAccumulateOutputStats`, then `writeFilteringStats`.

## Floating point: why the output is bit-identical

The stats file prints learned parameters with 16-17 significant digits after two EM passes and ten SGD
epochs per pass, so one last-bit difference anywhere shows up. Three layers had to be reproduced:

1. **Operation order.** Every expression keeps Java's association; `DoubleStream.sum()` is the JDK's
   compensated (Kahan) sum (`jmath::stream_sum`) while `MathUtils.sum` and `+=` loops are plain.
2. **commons-math.** `Gamma.logGamma/digamma`, `Beta.logBeta/regularizedBeta`, the saddle-point binomial
   and `binomialCoefficientLog` do not call `java.lang.Math` but commons-math's own `FastMath`, which has
   its own table-driven `log`/`exp`. These are ported literally.
3. **`java.lang.Math`.** `Math.log/exp/log10/pow` are HotSpot intrinsics. On x86-64 they are stubs
   derived from Intel's LIBM, and they differ from glibc in the last bit for a small fraction of inputs
   (measured on 400k random inputs: log 0.02 %, exp 0.24 %, pow(10,x) 0.1 %, log10 7 %). With glibc
   2 of the first 15 validation files had stats files differing in the 12th-13th digit (records were
   still identical). The same Intel LIBM routines exist under a BSD licence in Android bionic
   (`libm/x86_64/e_{exp,log,log10,pow}.S`, branch `oreo-release`); `tools/gen_intel_libm.py` wraps them
   in `global_asm!` (label renaming only). Together with the two special cases HotSpot adds to `pow`
   (`y == 2`, `y == 0.5`) and Java's NaN rules, they match the JVM bit for bit: 1,000,000 inputs per function
   in a one-off run, 4,000 per function in the checked-in fixture (`tests/java_math.rs`).
   `Math.log1p/expm1` are fdlibm in Java and are ported from fdlibm.

   * The HotSpot stub sources themselves are GPL-2.0-only and were **not** used in this repository.
   * The Intel code is only linked on `x86_64` Linux. Elsewhere `jintrinsics` falls back to the platform
     libm: FILTER decisions are the same in practice, but the last digits of the stats file (and, in
     principle, a phred annotation sitting exactly on a rounding boundary) can differ. A JVM on such a
     platform would not match an x86-64 JVM either. `jintrinsics::JVM_EXACT_INTRINSICS` tells the tests
     which case applies.
   * The Intel routines use `rcpps`, whose result differs between CPU vendors. The ground truth for all
     tests was generated on the same Intel machine that ran the port; GATK itself may print different
     last digits on other CPUs.

## Java collection orders that matter

* `SomaticClusteringModel.performEMIteration` sums a `HashMap<Integer, MutableDouble>` with
  `DoubleStream.sum()`. The iteration order is reproduced (`java_int_hashmap_order`: bucket =
  `(h ^ h>>>16) & (capacity-1)`, insertion order inside a bucket, capacity doubling at load 0.75).
* `ArtifactPriorCollection.writeArtifactPriors` iterates a `HashMap<String, ArtifactPrior>`; rows are
  written in that order (64 keys, 128 buckets).
* `ErrorProbabilities` multiplies `(1 - p)` over the values of a `HashMap<ErrorType, ...>`. `ErrorType`
  is an enum without `hashCode`, so Java's order is the identity hash and is not defined. The port uses
  ARTIFACT, NON_SOMATIC, SEQUENCING. All tested outputs agree; a different JVM run could in principle
  differ from itself in the last bit here.
* `LearnReadOrientationModel` iterates samples in `HashMap` order and tars `File.listFiles()`; the port
  processes samples in order of first appearance and writes tar entries sorted by sample name. Table
  contents do not depend on it.
* `F1R2FilterConstants.ALL_KMERS` follows htsjdk `SequenceUtil.generateAllKmers` (AAA comes last).

## Deliberate differences from GATK

* Header: GATK adds `##GATKCommandLine=<ID=FilterMutectCalls,...>`; the port adds
  `##Mutect2RsCommandLine=<ID=FilterMutectCalls,Version=..,CommandLine=..>`. All other header lines,
  including their sorted order, are identical.
* Records are not re-encoded: only FILTER and INFO are rewritten (INFO keys sorted like htsjdk's
  `TreeMap`); the other columns are copied. GATK re-encodes every field, which is the identity for VCFs
  written by GATK or by mutect2-rs. A hand-edited VCF with, say, unsorted FORMAT keys keeps them.
* `.vcf.gz` output is BGZF like GATK's but no `.tbi`/`.idx` index is written.
* Where GATK throws (missing AD, list annotations of the wrong length, no TLOD) the port returns an error
  naming the record instead of an exception trace.
* A `.` inside an integer list annotation is read as the default value instead of failing.
* `--tumor-segmentation`: when several segments overlap a variant GATK takes whichever a `HashSet`
  yields first; the port takes the first in file order (CalculateContamination writes disjoint segments).
* Only the tool-specific arguments exist. GATK engine arguments (`-L`, `--exclude-intervals`,
  `--create-output-variant-index`, `--tmp-dir`, ...) are not accepted; `-R` is only read when
  orientation priors are given (GATK always requires it).

## Not ported

* `GetPileupSummaries`, `CalculateContamination` (their tables are consumed), `CollectF1R2Counts` and
  the `--f1r2-tar-gz` collector inside Mutect2 (its tar is consumed by `LearnReadOrientationModel`).
* The mitochondrial post-filters that are separate GATK tools (`NuMTFilterTool`,
  `MTLowHeteroplasmyFilterTool`) and `FilterAlignmentArtifacts`. `--mitochondria-mode` here does what it
  does in `FilterMutectCalls`: different priors and no clustered-events / multiallelic / fragment /
  slippage / haplotype / germline filters. The `possible_numt` FILTER header line is still declared, as
  in GATK.

## Verification against GATK 4.6.1.0

Compared for every case: each non-`##` line of the filtered VCF, each `##` line except the tool's own
command-line line, and the complete `.filteringStats.tsv`. Every case below is byte-identical.

| inputs | cases |
|---|---|
| 15 validation VCFs (`bench/val/*.gatk.vcf`: T/N, tumour-only, 2 tumours + 2 normals, germline resource, PoN, WGS, exome), default arguments | 15 (77 to 9,086 records) |
| 5 bench VCFs (`bench/gatk/tn_{1..4}.vcf`, `bench/gatk_hcc/hcc.vcf`) | 5 |
| non-default arguments: CONSTANT (0, 0.3, 1.0) / FALSE_DISCOVERY_RATE / F-beta strategies, all hard-filter thresholds, clustered-event and slippage settings, priors, contamination estimate, microbial mode, mitochondria flag | 13 |
| orientation priors (GATK `--f1r2-tar-gz` + `LearnReadOrientationModel`): T/N, tumour-only, 2 tumours; priors learned by GATK and by this port | 6 |
| contamination table + tumour segmentation from GATK `GetPileupSummaries` / `CalculateContamination` (matched and tumour-only) | 3 |
| GATK `Mutect2 --mitochondria-mode` VCFs (1,453 and 1,745 records) | 4 |
| GATK `Mutect2 -ERC GVCF` (444 records, 414 `<NON_REF>` blocks) | 1 |
| edge cases: header-only VCF, 3 records, multiallelic records only, hand-added `PON` / `NCount` / `AS_UNIQ_ALT_READ_COUNT` | 6 |
| VCFs written by mutect2-rs instead of GATK (records and stats compared with the GATK chain) | 4 |

`LearnReadOrientationModel`: the `.orientation_priors` tables are byte-identical to GATK's for three
archives (4 sample tables) and for a run with three input archives (two of the same sample, so the
histogram-summing path runs) and non-default `--num-em-iterations` / `--convergence-threshold`.

Every filter name has been seen firing in at least one compared case, `FAIL` included.

Not exercised by any input: spanning-deletion (`*`) alleles (Mutect2 does not emit them), more than
one contamination or segmentation table, `--max-depth` other than 200, and non-x86-64 targets.

## Tests

* `tests/java_math.rs`: bit-exactness of every ported numeric routine against values produced with the
  GATK jar (`tests/java/MathFixture.java`, `tests/java/IntrinsicsFixture.java`).
* `tests/filter_golden.rs`: eight end-to-end fixtures with real GATK output (`tests/data/golden`).
* `tests/learn_golden.rs`: `LearnReadOrientationModel` on a real `--f1r2-tar-gz` archive.
