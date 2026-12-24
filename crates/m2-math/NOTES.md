# m2-math - numerical kernels of the Mutect2 port

Faithful ports of the numerical building blocks of GATK 4.6.1.0 (Java sources under
`org/broadinstitute/hellbender/`), each verified against the real jar
(`gatk-package-4.6.1.0-local.jar`, Java 21) and, for PairHMM / Smith-Waterman, against the Intel GKL
native libraries bundled in that jar. Depends only on `m2_core::types` (`Cigar`, `CigarElement`, `CigarOp`).

## Public API by module

### `random` (java.util.Random, `Utils.getRandomGenerator`)
* `JavaRandom`: `new(seed)`, `gatk()`, `set_seed`, `next(bits)`, `next_int`, `next_int_bound`, `next_long`,
  `next_boolean`, `next_double`, `next_float`, `next_gaussian` - the exact LCG and derived algorithms.
* `GATK_RANDOM_SEED = 47382911`; the GATK global generator is a thread-local:
  `with_random_generator(|rng| ..)`, `reset_random_generator()` (= `Utils.resetRandomGenerator`).

### `mathutils` (MathUtils, NaturalLogUtils, QualityUtils, Dirichlet, BetaDistributionShape, commons-math 3.5 Gamma)
* Gamma family: `log_gamma`, `digamma`, `digamma_int` (cached table), `inv_gamma1p_m1`, `log_gamma1p`,
  `log10_gamma`, `factorial_log`, `binomial_coefficient_log`, `binomial_coefficient_double`.
* log10 space: exact `log10_sum_log10(_range/_2/_3)`, `log10sum_log10`, `sum_log10`; approximate (Jacobian
  table, step 1e-4, cut-off 8.0) `approximate_log10_sum_log10(_end/_range/_2/_3)`; `normalize_log10`,
  `normalize_from_log10_to_linear_space`, `scale_log_space_array_for_numerical_stability`,
  `log10_one_minus_pow10`, `log10_one_minus_x`, `dirichlet_multinomial`, `normalize_pls`.
* natural log space: `log_sum_exp`, `normalize_log`, `normalize_from_log_to_linear_space`, `posteriors`,
  `log1mexp`, `log_sum_log`, `log10_to_log`, `log_to_log10`.
* quality scores: `qual_to_error_prob(_f64/_table)`, `qual_to_prob(_f64)`, `qual_to_prob_log10`,
  `qual_to_error_prob_log10`, `qual_to_log_error_prob`, `qual_to_log_prob`, `log_prob_to_phred`,
  `bound_qual`, `error_prob_to_qual(_max)`, `true_prob_to_qual(_max)`, `phred_scale_*`, `phred_sum`.
* misc: `sum`, `java_double_stream_sum` (JDK 17+ Kahan `DoubleStream.sum`), `max_element_index*`,
  `array_max/min*`, `median_*`, `fast_round`, `round_to_n_decimal_places`, `java_math_round`, `ulp`,
  `compare_doubles`, `fast_bernoulli_entropy`, `RunningAverage`, `apply_to_array*`, `dot_product`,
  `normalize_sum_to_one`, `Dirichlet`, `BetaDistributionShape`, constants.

### `somatic_likelihoods` (SomaticLikelihoodsEngine, Mutect2Engine.logLikelihoodRatio)
* `LogLikelihoodMatrix { n_alleles, n_reads, data }` (row-major by allele; `get(allele, read)`).
* `allele_fractions_posterior`, `get_effective_counts`, `log_evidence`, `log_dirichlet_normalization`,
  `dirichlet_expectation_of_log`, `CONVERGENCE_THRESHOLD`.
* `log_likelihood_ratio`, `log_likelihood_ratio_repeat`, `log_likelihood_ratio_with_prior`,
  `log_likelihood_ratio_constant_error`.

### `sw` (SmithWatermanJavaAligner, SWParameters, SmithWatermanAlignmentConstants)
* `SWParameters`, `SWOverhangStrategy { SoftClip, Indel, LeadingIndel, Ignore }`, `SWAlignment { cigar, alignment_offset }`.
* Parameter sets `ORIGINAL_DEFAULT`, `STANDARD_NGS`, `NEW_SW_PARAMETERS`,
  `ALIGNMENT_TO_BEST_HAPLOTYPE_SW_PARAMETERS` and the Mutect2 defaults `DANGLING_END_SW_PARAMETERS`,
  `HAPLOTYPE_TO_REFERENCE_SW_PARAMETERS`, `READ_TO_HAPLOTYPE_SW_PARAMETERS`.
* `SmithWatermanAligner::new().align(reference, alternate, &params, strategy)` - production aligner
  (reusable buffers, anti-diagonal SIMD with run-time AVX2/AVX-512 dispatch); free function `align(..)`;
  `align_reference(..)` - literal transcription of the Java code (test oracle); `last_index_of`.

### `pairhmm` (PairHMMModel, PairHMM, N2MemoryPairHMM, LoglessPairHMM, GKL VectorLoglessPairHMM)
* `PairHmmImplementation { Logless, GklAvx512, GklAvx }` + `fastest_available_on_host()`.
* `PairHMM::new(imp)` / `with_simd_level(imp, SimdLevel)`:
  `compute_read_likelihood_given_haplotype_log10(hap, read_bases, read_quals, ins_gop, del_gop, gcp) -> f64`,
  `compute_log10_likelihoods(&[PairHmmRead], &[&[u8]]) -> Vec<f64>` (row-major by read),
  `compute_log10_likelihoods_into(.., &mut [f64])`.
* `LoglessPairHMM` - literal port of the Java class (full matrices); `reference_log10(imp, ..)` and
  `gkl_reference_double_log10(imp, ..)` - simple scalar models of every flavour (test oracles).
* `match_to_match_prob(_log10)`, `qual_to_trans_probs(_log10)`, `find_first_position_where_haplotypes_differ`,
  `BASE_QUALITY_SCORE_THRESHOLD`, `INITIAL_CONDITION`, `initial_condition_log10()`, `SimdLevel`.

## Which flavour reproduces default Mutect2?

GATK's defaults are `--pair-hmm-implementation FASTEST_AVAILABLE` and `--smith-waterman FASTEST_AVAILABLE`,
i.e. the GKL native code whenever the CPU has AVX. To be output-identical with a default GATK run on the same
hardware use `PairHmmImplementation::fastest_available_on_host()`; `Logless` reproduces
`--pair-hmm-implementation LOGLESS_CACHING`. The three flavours differ by up to 1.6e-5 in log10 likelihood
(see below), which can move borderline TLODs in the last printed digits.

## `Log10PairHMM` (`--pair-hmm-implementation EXACT` and `ORIGINAL`), `log10_pairhmm.rs`

GATK's two log10-space reference implementations: `EXACT` = `Log10PairHMM(true)` (`MathUtils.log10SumLog10`),
`ORIGINAL` = `Log10PairHMM(false)` (`approximateLog10SumLog10`, the Jacobian log table). Neither is the logless
kernel, so mapping `EXACT` to `Logless` (as the port did before stage 8) was wrong in the last digits.

* `PairHMM.computeLog10Likelihoods` always calls with `recacheReadValues = true`, so `hapStartIndex` is 0 and
  the cached state of the Java object (matrices, `previousHaplotypeBases`) never reaches a result: every cell
  that is read was written for the current pair, or still holds the minus infinity of `initialize` (row 0 of
  match / insertion, column 0 of all three). `log10_pair_hmm` is therefore a pure function with two rolling rows.
* The sums are the array versions (`myLog10SumLog10(double[])`): the first maximum is taken out, the others are
  added in index order. The final sum over the last row is `sum2(M[1], X[1])`, then `sum3(acc, M[j], X[j])`.
* `Math.log10` / `Math.pow` are called per cell (EXACT) or build the 80,001-entry table (ORIGINAL). The platform
  `libm` differs from the JVM's intrinsics in the last bit often enough (22,906 table entries; 22% of `log10`
  calls on [1,3]) that the binary injects the JVM-identical functions of `m2-filter` (`set_jvm_math`); this
  crate cannot depend on `m2-filter`. The module keeps its own Jacobian and match-to-match tables built with
  the injected functions; the tables of `mathutils` / `pairhmm` (Java constants) are not touched.
* Checked: 400 pseudo-random pairs through GATK's class (`crates/mutect2-rs/tests/data/hmm/Log10Dump.java`),
  both flavours bit-identical (`crates/mutect2-rs/tests/log10_pairhmm.rs`); Mutect2 with `ORIGINAL` and with
  `EXACT` on DREAM 1 (7 records), DREAM 4 20:1-2 Mb (47) and HCC1143 20:30.0-30.4 Mb (18): identical to GATK.
* Speed: scalar, about as slow as in GATK. Nobody should use it for production.

## What was learned about the GKL native PairHMM (not documented anywhere; established empirically)

Probing `com.intel.gkl.pairhmm.IntelPairHmm` through the jar and disassembling `libgkl_pairhmm.so`:
* default mode: single precision kernel, initial value `2^120 / hapLen`; the result is
  `(double)(log10f(sum) - log10f(2^120))`. If `sum < 1e-28f` the pair is recomputed in double precision
  (`2^1020`, `log10(sum) - log10(2^1020)`).
* tables: `ph2pr[q] = powf(10, -q/10)` (float) / `pow(10, -q/10)` (double); qualities are masked with 127;
  there is no clamping of low qualities (quality 0 gives -inf); mismatch prior = `ph2pr/3`.
* the match-to-match table is `pow(10, log1p(-min(1, 10^approxLog10Sum)) * 0.434294)`: GKL hard-codes
  `INV_LN10` with six digits. This alone changes log10 likelihoods by ~1e-6 relative to Java. In the float
  context the Jacobian log-sum is evaluated in single precision before the double precision `log1p`/`pow`.
* the AVX-512 kernels are compiled with FMA contraction: `X = fma(Xup, tXX, Mup*tMX)`,
  `Y = fma(Yleft, tYY, Mleft*tMY)`, `M = prior * fma(Ydiag, tGapM, fma(Xdiag, tGapM, Mdiag*tMM))`.
  The AVX kernels contain no FMA instructions.
* the final reduction is `(sum_j M[R][j]) + (sum_j X[R][j])`, not Java's `sum_j (M + X)`.
* flush-to-zero is enabled (MXCSR.FTZ).
With these rules the scalar model `reference_log10(GklAvx512, ..)` is bit-identical to the native library on
every fixture, in float mode and in double mode.

Smith-Waterman: the GKL aligner returns exactly the Java result for SOFTCLIP, INDEL and LEADING_INDEL
(2700/2700 fixture cases). For IGNORE it differs in 198/900 cases (a trailing overhang is emitted as `S`
instead of being folded into the last `M`); IGNORE is not used on the Mutect2 path, so the Java semantics
were ported and nothing else.

## Measured deviations (tests print these; `cargo test -p m2-math -- --nocapture`)

| item | cases | result |
|---|---|---|
| `java.util.Random` sequences (ints, bounded ints, longs, doubles, booleans, floats) | all | exact; `nextGaussian` within 4 ulp (uses `ln`/`sqrt`, StrictMath in Java) |
| `Gamma.digamma` | 4575 | all bit-exact |
| `Gamma.logGamma` | 4581 | 4563 bit-exact, max rel 2.1e-16 |
| `binomialCoefficientLog`, `factorialLog`, cached digamma, `logSumExp`, `log1mexp`, `normalizeLog`, Dirichlet weights, `logDirichletNormalization`, `dirichletMultinomial` | fixture | bit-exact |
| quality tables (`qualToErrorProb`, `qualToProbLog10`, `qualToLogProb` ...) | 2040 | bit-exact (JVM-computed tables are embedded in `java_tables.rs`) |
| functions built on `log10`/`pow` (log10 sums, normalisations, phred scaling) | fixture | <= 1 ulp typical (max rel 2.2e-16); worst `phredScaleLog10CorrectRate` 1.8e-14, `log10OneMinusX` 8.9e-16 |
| `PairHMMModel.matchToMatchProb` | 19148 | 19071 bit-exact, max rel 4.4e-16 |
| `SomaticLikelihoodsEngine` posterior / evidence | 300 matrices | within 1e-10 relative (tolerance of the test; iteration counts identical) |
| `Mutect2Engine.logLikelihoodRatio` | 1500 | 1499 bit-exact, max rel 5.7e-15 |
| Smith-Waterman vs Java | 3600 fixture (4 strategies x 6 parameter sets) + 12000 random vs literal port, three SIMD levels | identical CIGAR and offset |
| `LoglessPairHMM` vs Java (read 1..798, haplotype 1..785) | 2641 | bit-exact (literal port, scalar model and SIMD engine) |
| GKL emulation vs native, float mode and double mode | 13641 | bit-exact (12845 float-path results, 796 double fall-back) |
| SIMD engine vs scalar models, 3 flavours x 3 SIMD levels | 19809 + 11340 pairs | bit-exact |

Between the real implementations (2626 finite fixture cases): Java vs native default mode max abs 1.6e-5
(max rel 2.3e-6), Java vs native double mode max abs 1.5e-5; the non-FMA `GklAvx` model vs the AVX-512
library agrees on 2615/2626 with max abs 3.8e-6.

The remaining ulp-level deviations come from `log10`/`pow`: Java uses `Math.log10`/`Math.pow` and
commons-math `FastMath`, Rust the platform libm; `ln`, `exp` and `ln_1p` matched Java on every fixture value.

## Performance (4-core Xeon 2.1 GHz with AVX-512, single thread, best of 3-4 passes; +-20 % run-to-run)

PairHMM, 1000 reads x 151 bp against 16 haplotypes of 300-420 bp (870 M cells), identical data in
`tests/java_hmm.rs::bench_pairhmm_cells_per_second` and `tests/java/Bench.java` (checksums agree):

| implementation | M cells/s |
|---|---|
| Java `LoglessPairHMM` (with its haplotype-prefix caching) | ~200 |
| GKL native, float mode, 1 thread / 4 threads | 1280 / 1075 |
| GKL native, double mode, 1 thread | 403 |
| Rust `LoglessPairHMM` literal port (scalar) | 210-260 |
| Rust `PairHMM` `Logless` (f64): portable / AVX2 / AVX-512 | 540 / 1200-1570 / 1500-1900 |
| Rust `PairHMM` `GklAvx512` (f32 + FMA): AVX2 / AVX-512 host | 3400-3600 / 3400-3800 |
| Rust `PairHMM` `GklAvx` (f32): AVX2 / AVX-512 host | 2000-2500 / 2100-3100 |
| Rust `PairHMM` GKL flavours on the portable (SSE2) path | 70-170 (software FMA / software flush) |

So the bit-identical replacement of the default (native) kernel is roughly 2.7-3x faster per thread than GKL
and ~17x faster than the Java kernel; the Java-exact double precision flavour is ~7-9x faster than Java.

Smith-Waterman, 2000 haplotype-like alignments of 300-500 bp (324 M cells), `NEW_SW_PARAMETERS`, SOFTCLIP
(`tests/java_sw.rs::bench_smith_waterman`): Java 147, GKL native (AVX-512) 1212, Rust literal port 130-170,
Rust `SmithWatermanAligner` 800-910 M cells/s with AVX2/AVX-512 (167 on the portable SSE2 path). The Rust
aligner is ~6x faster than Java but still ~25-35 % slower than the native AVX-512 aligner.

## Design notes

* PairHMM engine: "inter-task" vectorisation - one (read, haplotype) pair per SIMD lane, pairs sorted by
  shape and packed into groups, structure-of-arrays tables, state kept per haplotype column (one row in
  memory), masked reduction on the row where a lane's read ends. The generic kernel is plain Rust; thin
  `#[target_feature]` wrappers make LLVM vectorise it for AVX2+FMA and AVX-512 and are chosen at run time.
  `unsafe` is limited to calling those wrappers after feature detection and to setting/restoring MXCSR.FTZ
  (`FtzGuard`) for the GKL flavours. The portable path flushes in software and gives the same bits.
* Java's haplotype-prefix caching (`hapStartIndex`) is not reproduced: it only skips work, results are
  identical with `recacheReadValues = true`, and every pair is independent here.
* Smith-Waterman: anti-diagonal evaluation with the exact per-cell integer arithmetic of `calculateMatrix`
  (including wrapping adds on the `LOW_INIT_VALUE` sentinels), back-pointers stored per diagonal.
* The GATK global RNG is thread-local here (Java's is a process-wide static).

## Deviations / not ported

* `SomaticLikelihoodsEngine` on a matrix with zero reads returns the prior-based result (Java would throw
  on an empty stream reduction in one helper); a NaN in the EM loop ends the iteration.
* `PairHMM` with an empty read or haplotype returns `-inf` (Java throws / is never called that way).
* GKL masks qualities with 127; `PairHmmRead` qualities must be < 128 for the Java flavour too.
* Not ported (not on the default Mutect2 calling path): `MathUtils.binomialProbability`, beta-binomial and
  `Beta.logBeta` helpers (FilterMutectCalls), `RandomDataGenerator`/Well19937c, Log10PairHMM,
  the IGNORE-strategy quirk of the native SW aligner, GKL's OpenMP scheduling (parallelism belongs to the caller).

## Not verified / caveats

* `PairHmmImplementation::GklAvx` (what GKL computes on AVX/AVX2-only CPUs) could not be compared with a
  real run: the test machine has AVX-512 and GKL always picks that kernel. The flavour is derived from the
  disassembly (no FMA in the AVX kernels) with all other rules shared; treat it as unverified.
* GKL equivalence was established on this machine's glibc: both the library and this crate call the
  platform `log10f`/`powf`/`pow`/`log1p`, so results on another libm are expected, not proven, to stay equal.
* Native fixtures cover reads up to 798 bp and haplotypes up to 785 bp, single pairs per native call;
  batched native calls were compared only through a checksum over 16000 pairs (equal to all printed digits).
* Lane counts / kernel choices were tuned with rustc 1.97 auto-vectorisation; another compiler version can
  change speed (never results). AVX-512 hosts currently run 256-bit vectors for the float kernel.
* The aarch64 / non-x86 path is the portable kernel; it compiles from the same generic code but was not run.

## How it was tested

* `tests/java/Gen.java` (run with `java -cp <gatk jar> tests/java/Gen.java tests/data [modes]`) writes the
  fixtures in `tests/data/`: `random.txt`, `gamma.txt`, `math.txt`, `somatic.txt`, `sw.txt` (Java and native
  results), `hmm.txt` (Java, native float mode, native double mode), `hmm_probe.txt` (tiny native probes).
  `hmm_native_probe.txt` is the output of the optional `hmmbig` mode with `-Dhmmbig.n=8000`
  (file `hmm_big.txt`, renamed). `tests/java/GenTables.java` produced `src/java_tables.rs`;
  `tests/java/Bench.java` is the Java side of the benchmarks.
* `tests/java_math.rs`, `tests/java_sw.rs`, `tests/java_hmm.rs` compare against those fixtures and print
  deviation statistics; benchmarks are `#[ignore]` tests:
  `cargo test -p m2-math --release -- --ignored --nocapture bench`.

## Double precision switch, `javafmt` (p3/graph)

* `PairHmm::set_double_precision(true)` (`--native-pair-hmm-use-double-precision`): every pair is computed in
  double, skipping the float pass, as GKL does with `useDoublePrecision`. Records identical to GATK on three data
  sets (see m2-likelihood notes).
* `javafmt` is a copy of the m2-genotype module of the same name (Java `%e` formatting), needed by the PairHMM
  results file.
