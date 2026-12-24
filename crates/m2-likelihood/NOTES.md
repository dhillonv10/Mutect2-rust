# m2-likelihood notes

Read-vs-haplotype likelihoods of the Mutect2 port (GATK 4.6.1.0, default path): the `AlleleLikelihoods`
container, `Fragment`, `PairHMMLikelihoodCalculationEngine`, and the read realignment step of
`Mutect2Engine.callRegion`. Depends on `m2-core` (reads, haplotypes, `create_read_aligned_to_ref`) and `m2-math`
(PairHMM kernels, Smith-Waterman, MathUtils).

## Public API

### Entry point (`lib.rs`)

```rust
pub fn compute_read_likelihoods(haplotypes: &[Haplotype], ref_hap_index: usize, padded_reference_loc: Loc,
                                reads: Vec<Read>, n_samples: usize, params: &LikelihoodParams)
    -> AlleleLikelihoods<Read, Haplotype>
pub fn compute_read_likelihoods_with(scratch: &mut LikelihoodScratch, /* same */) -> AlleleLikelihoods<Read, Haplotype>
pub struct LikelihoodScratch { pub engine: EngineScratch, pub aligner: SmithWatermanAligner }   // one per thread
```

Equivalent of this part of `Mutect2Engine.callRegion`:
`splitReadsBySample` -> `computeReadLikelihoods(assemblyResult, samplesList, reads, true)` -> `switchToNaturalLog()` ->
`realignReadsToTheirBestHaplotype` -> `changeEvidence`. Input reads = `regionForGenotyping.getReads()` after
`removeReadStubs`, in Java order, `Read::sample` = sample index. Output: natural-log likelihoods, alleles = clones of
the input haplotypes in the same order (so allele index == haplotype index), per sample the surviving reads in
input order and already realigned (new `start`/`cigar`, UNMAPPED flag cleared); disqualified reads are in
`filtered_sample_evidence(s)` (not realigned). No global state; thread-safe with one scratch per thread.
All other `Read` fields (incl. `id`) are preserved, so `id` can be used to map evidence back to the caller's reads.

### `allele_likelihoods` — `AlleleLikelihoods.java`, `LikelihoodMatrix`

`AlleleLikelihoods<E, A>`: samples are indices; alleles and evidence stored by value; values per sample are one
allele-major `Vec<f64>` (`values[s][allele * n_evidence + evidence]`). `A: Allele` (`trait Allele { fn is_reference(&self) -> bool }`,
implemented for `Haplotype`) is only needed where the reference index matters.

* `new(alleles, evidence_by_sample)` (zeros), `from_parts(alleles, evidence, filtered: Option<..>, values, is_natural_log)`,
  `into_parts()`.
* `number_of_samples`, `number_of_alleles`, `alleles`, `get_allele`, `index_of_allele` (`Option`), `index_of_reference`,
  `is_natural_log`, `sample_evidence(s) -> &[E]`, `filtered_sample_evidence(s)`, `sample_evidence_count(s)`,
  `evidence_count()`, `get(s, a, e)`, `set(s, a, e, v)`, `sample_values(s) -> &[f64]`, `evidence_mut(s, e)`.
* `sample_matrix(s) -> SampleMatrix` (`evidence`, `alleles`, `number_of_alleles`, `evidence_count`, `get(a, e)`,
  `allele_likelihoods(a) -> &[f64]` (a row; what `copyAlleleLikelihoods` copies), `copy_allele_likelihoods`,
  `evidence_likelihoods(e)`, `index_of_allele`), `sample_matrix_mut(s) -> SampleMatrixMut` (`set`, `get`,
  `allele_likelihoods_mut`, `values_mut`).
* `switch_to_natural_log()`, `normalize_likelihoods(cap, symmetrically_normalize_alleles_to_reference)`.
* `best_alleles_breaking_ties()` / `_for_sample(s)` (reference preferred), `best_alleles_breaking_ties_with(priority)` /
  `_for_sample_with(s, priority)`, `best_allele(s, e)` (no tie breaking) -> `BestAllele { sample_index, evidence_index,
  allele_index: Option, second_best_allele_index: Option, likelihood, second_best_likelihood, confidence }` +
  `is_informative()`. Exact `searchBestAllele` logic incl. the threshold that depends on `is_natural_log`
  (0.2 or 0.2*ln10) while `isInformative` always uses 0.2 (Java quirk, kept).
* `marginalize(Vec<(B, Vec<usize>)>) -> AlleleLikelihoods<E, B>`: max over old allele indices; **new allele order =
  order of the vector** (Java: `keySet()` iteration order of the map the caller passes — give the entries in the
  order the Java map would iterate; for the `LinkedHashMap`s of SomaticGenotypingEngine that is insertion order).
  Evidence and filtered evidence are cloned. `subset_alleles(&[usize])` = `removeAllelesToSubset`.
* `group_evidence(key_fn, gather)` (`K: JavaHashKey`) and `group_reads_into_fragments()`
  (= `groupEvidence(GATKRead::getName, Fragment::createAndAvoidFailure)`): likelihoods summed per group
  (`0.0 + m1 + m2..`), **new evidence order = Java `HashMap` iteration order** of `Collectors.groupingBy` (see below),
  members in original order, no filtered evidence in the result.
* `change_evidence(|sample, index, &E| -> Option<E>)`, `retain_evidence(pred)` (also filters the filtered list),
  `filter_poorly_modeled_evidence(|&E| -> f64)`, `remove_evidence_by_index(s, &[usize]) -> Vec<E>`,
  `maximum_likelihood_over_all_alleles(s, e)`, `change_alleles`.

### `fragment` — `Fragment.java`
`Fragment { reads: Vec<Read> (1 or 2, clones), interval: Loc }`, `from_read`, `from_pair`, `create`,
`create_and_avoid_failure`, `get_reads/get_start/get_end`; `trait Locatable { fn loc(&self) -> Loc }` for `Read`
(GATKRead start/end semantics, 0 for unmapped) and `Fragment` (e.g. `lk.retain_evidence(|f| f.loc().overlaps(&iv))`).

### `engine` — `PairHMMLikelihoodCalculationEngine.java`, `ReadLikelihoodCalculationEngine.java`
* `LikelihoodParams` (Default = GATK defaults; M2ArgumentCollection overrides none of them): `pair_hmm`,
  `constant_gcp` 10, `phred_scaled_global_read_mismapping_rate` 45 (negative disables capping), `pcr_error_model`
  CONSERVATIVE, `base_quality_score_threshold` 18, `expected_error_rate_per_base` 0.02,
  `symmetrically_normalize_alleles_to_reference` true, `disable_cap_read_qualities_to_map_q` false,
  `read_to_haplotype_sw_parameters` (10,-15,-30,-5).
* `PairHmmImpl { JavaExact, GklLike, GklAvxLike }`: Java `LOGLESS_CACHING`; GKL native as on AVX-512 hardware
  (FMA; **default**, what `FASTEST_AVAILABLE` runs on current servers and what produced `/home/user/bench/gatk`);
  GKL native as on AVX/AVX2-only hardware (no FMA). Maps to `m2_math::pairhmm::PairHmmImplementation`.
* `PairHmmLikelihoodCalculationEngine::new(&params)`, `compute_read_likelihoods(haplotypes, per_sample_reads, &mut EngineScratch)
  -> AlleleLikelihoods<Read, Haplotype>` (log10; after `normalizeLikelihoods` + `filterPoorlyModeledEvidence`),
  `modify_read_qualities(read, &mut ProcessedRead)`, `apply_pcr_error_model`, `cap_minimum_read_qualities`,
  `log10_min_true_likelihood(read_len)`; free fns `find_tandem_repeat_units` (literal port),
  `find_number_of_repetitions`, `get_error_model_adjusted_qual`, `tandem_repeat_lengths` (fast equivalent).
* Pipeline per sample, as Java: qualities = min(qual, MAPQ), then `< 18 -> 6`; ins/del GOP = BI/BD or Q45, capped by
  the PCR model (`min(q, cache[repeatLength])` for every base but the last), then `< 6 -> 6` (signed byte compare
  like Java); GCP flat 10; PairHMM for every (read, haplotype); cap at `best + log10(mismapping rate)` over all
  alleles; drop reads whose best likelihood `< min(2, ceil(len * 0.02)) * -4`. Mutect2 passes
  `handleSoftclips = true`, so soft-clipped bases are NOT clipped before the HMM (and 4.6.1.0 has no other
  read-vs-haplotype padding/clipping here).

### `realign` — `AssemblyBasedCallerUtils`
`split_reads_by_sample(reads, n_samples)`, `haplotype_alignment_tiebreaking_priority(&Haplotype)`,
`realign_reads_to_their_best_haplotype(&mut lk, ref_hap_index, padded_reference_loc, &mut aligner, &sw_params) -> Vec<Vec<usize>>`
(realigns in place = `changeEvidence`; returns the best haplotype index per read, e.g. for a bamout `HC` tag).

### `java_hash`
`JavaHashKey` (hashCode + compareTo; for `String`, `&str`, `i32`), `java_string_hash`, `java_string_compare`,
`java_grouping_by_order(keys)`, `java_grouping_by_order_by(hashes, compare)`.

### `kernel`
`ProcessedRead`, `HmmScratch`, `compute_log10_likelihoods(imp, haps, reads, out, scratch)`: thin driver over
`m2_math::pairhmm::PairHMM` (batch API; per-read tables computed once per read; buffers reused).

## HashMap iteration order (groupEvidence)

`groupEvidence` uses `Collectors.groupingBy(GATKRead::getName)`, i.e. a `HashMap<String, List>` filled with
`computeIfAbsent`, and the fragment order is `values()` iteration order. `java_hash` simulates OpenJDK 17/21
`HashMap` exactly for this usage: `String.hashCode`, hash spreading, default capacity 16 / load factor 0.75,
`computeIfAbsent` resizing *before* insertion when `size > threshold` and inserting new nodes at the **head** of
list bins, order-preserving bin split on resize, the extra resize when a bin reaches 8 nodes in a table < 64,
and real tree bins (red-black insertion ordered by hash then `compareTo`, new node linked after its tree parent,
`moveRootToFront`, split with untreeify <= 6 / re-treeify). Verified against Java, including engineered collisions.
The other key type of Java (`--independent-mates`: the read itself, identity-ish hash) is not supported.
`marginalize` takes its order from the caller (see above).

## Deviations / not ported

* `addNonReferenceAllele`, `updateNonRefAlleleLikelihoods`, `addMissingAlleles`, `addEvidence`,
  `contaminationDownsampling`, `evidenceByBestAlleleMap`, the subsetted-loc / filtered-haplotype-count fields:
  not used by default Mutect2, not ported. `combinedLikelihoodMatrix` is left to the genotyping crate
  (`from_parts`/`new` + `sample_matrix_mut` are enough).
* `changeEvidence` / `realignReadsToTheirBestHaplotype`: Java goes through a `HashMap<GATKRead, GATKRead>` keyed by
  read equality; here reads are replaced by position. Identical unless two distinct reads of one region are
  field-for-field equal SAM records.
* The vestigial flow matrix tag formats are ported (stage 8, see below).
* The `HMMQuals` transient attribute is not stored (its only use is its length = read length).
* Java throws if a PairHMM result is > 0 / not a valid log10 probability; not checked here.
* `Fragment` clones its reads (Java shares references).
* `JavaExact` is not bit exact everywhere: 0.02-0.03% of values differ from Java by 1 ulp (max abs diff 1.3e-13 in
  natural-log units) because `f64::log10` (libm) and the JVM's `Math.log10` intrinsic round differently on ~0.24% of
  inputs (measured separately: 474 of 200,000 random inputs differ, always by one ulp). Fixing it means porting
  HotSpot's `dlog10` to `m2-math`. The GKL flavours are unaffected (bit exact, see below).
* Haplotypes are not reordered to exploit shared prefixes: the `m2-math` kernel evaluates every pair independently
  in SIMD lanes (which is also what Java does: `LoglessPairHMM` is always called with `recacheReadValues = true`).

## Testing (all ground truth produced by running the real GATK 4.6.1.0 jar)

`cargo test -p m2-likelihood` (6 tests) and `cargo test --release -p m2-likelihood -- --include-ignored` (+2 that need
the large fixtures in `/tmp/claude-0/s/172531291293/scratchpad/likelihood` or `$M2_LIKELIHOOD_FIXTURES`).

* `tests/allele_likelihoods_java.rs` (`tests/data/java/AlGen.java` -> `tests/data/algen.txt`, 30 cases checked in;
  600 cases / samples of up to 700 reads in the ignored test): random matrices with ties, near-threshold values and
  `-inf`; 1-3 samples; 1-12 alleles; with/without reference allele. Bit-exact comparison of `normalizeLikelihoods`
  (symmetric and not), `bestAllelesBreakingTies` (default and custom priorities, log10 and natural log; allele,
  second-best allele, both likelihoods, confidence, isInformative), `switchToNaturalLog`, `marginalize` (+ best
  alleles on the result), `groupEvidence` by read name (fragment order, members, intervals, summed values; names
  are real read names, duplicated/tripled names, and names engineered to collide in HashMap buckets),
  `Fragment.createAndAvoidFailure` with >2 reads and duplicate/secondary/supplementary flags, `retainEvidence` on
  fragments by overlap and on reads, `filterPoorlyModeledEvidence` (kept and filtered lists).
* `tests/engine_java.rs` (`EngGen.java` -> `enggen.txt`): 720 strings for `findTandemRepeatUnits` (unit and length at
  every offset); 180 engine cases on synthetic haplotypes/reads vs Java `PairHMMLikelihoodCalculationEngine`
  with LOGLESS_CACHING, 2/3 default and 1/3 random arguments (GCP, mismapping rate incl. disabled, all four PCR
  models, base quality threshold, error rate, asymmetric normalisation, MAPQ capping off), reads with BI/BD, quals
  0..93, MAPQ 0..255: survivors, filtered reads (2,128), HMM base qualities and all 4,001 likelihoods **bit exact**.
* `tests/e2e.rs`: real data. `M2Dump.java` + a 3-line patch of `Mutect2Engine.callRegion` (`Mutect2Engine.patch`,
  compiled and put before the jar on the class path, `run_dump.sh`) dump for every called region the exact inputs of
  `computeReadLikelihoods` and the state after `changeEvidence`. The patched tool's VCFs are identical to
  `/home/user/bench/gatk/tn_{1..4}.vcf`. 1,406 regions (4 DREAM tumor/normal pairs), 149,243 reads (2,960
  filtered), 409,156 likelihoods:
  * surviving reads and their order, filtered reads, realigned start / cigar / flags: **identical for all reads**,
    both kernels.
  * `GklLike` vs default native run: **all 409,156 values bit exact** (max abs diff 0).
  * `JavaExact` vs `--pair-hmm-implementation LOGLESS_CACHING`: max abs diff **1.3e-13**, 409,065 of 409,156 bit
    exact (log10 ulp, see above).
  36 of the regions (16,558 values, 100 filtered reads) are checked in as `tests/data/regions_{gkl,logless}.txt`.
* Unit tests in `engine.rs`: fast `tandem_repeat_lengths` == literal `find_tandem_repeat_units` on 20,000 random
  repeat-rich strings (up to 900 bases, runs beyond the internal clamp), PCR cache values.

Not covered by a Java-derived test: `GklAvxLike` end to end (no AVX2-only machine to produce ground truth; the
kernel itself is m2-math's), `subset_alleles`, `into_parts`, `change_alleles`, `best_allele`, group keys other than
strings, BI/BD reads on real data (the BAMs have none; covered synthetically), reads from more than two samples
on real data, unmapped reads inside `Fragment`.

## Performance

`cargo run --release -p m2-likelihood --example bench_regions -- [--impl gkl|gklavx|java] [--threads T] dumps...`
on the 1,406 dumped regions (149,243 reads, 417,903 pairs, 3.6e9 HMM cells), AVX-512 4-core VM shared with other
jobs (timings vary +-15%):

* single thread: total ~2.7-3.0 s = likelihoods ~1.7-2.0 s (1.8-2.1e9 cells/s, both kernels; includes quality
  preprocessing, normalisation, filtering) + realignment ~1.0 s. 4 threads: ~1.0 s wall.
* GATK on the same regions reports 23.7 s (native GKL, OpenMP) / 18.2 s (LOGLESS_CACHING) in
  `PairHMM.computeLogLikelihoods` alone (sum of its own log lines over the four runs).
* Driver work: per-read HMM inputs are built once per read and reused for all haplotypes, all buffers live in
  the scratch struct, and the PCR-model repeat search was replaced by an equivalent whole-read pass
  (`tandem_repeat_lengths`, 8 run counters in one `u64`): 0.07 s instead of 0.50 s for the literal port.
* Remaining hot spot outside this crate: realignment is ~1/3 of the stage and almost all of it is
  `m2_math::sw::SmithWatermanAligner::align` on the 8% of reads that are not exact substrings of their best
  haplotype (11,853 alignments = 1.2 s, ~100 us each; the 92% exact matches are free). A faster SW (banded
  shortcut is not result-preserving; a SIMD/anti-diagonal kernel would be) is the next win.

## `<NON_REF>` likelihoods (reference-confidence mode)

`AlleleLikelihoods::add_non_reference_allele` / `update_non_ref_allele_likelihoods` port
`addNonReferenceAllele` / `updateNonRefAlleleLikelihoods`: a new last allele row holding, per evidence, the median of
the likelihoods of the other alleles that are strictly worse than the best one (best likelihood if there is none,
NaN with a single concrete allele). `tests/non_ref_allele_java.rs` compares 400 random matrices (ties, -inf, NaN)
bit for bit with the Java class (`tests/data/java/NonRefGen.java`). Not used unless `-ERC` is given.

## `--independent-mates` (feat/forcecall)

`AlleleLikelihoods::group_reads_independently` is `groupEvidence(read -> read, Fragment::createAndAvoidFailure)`.
The Java result is ordered by `HashMap<GATKRead, ..>` iteration (`SAMRecord.hashCode()` over every field and tag),
which is not reproducible from `m2_core::Read`; the fragments are created in read order instead. See the
m2-genotype notes for the verification status.

## Dynamic read disqualification, double precision, PairHMM results file (p3/graph)

* `--enable-dynamic-read-disqualification-for-genotyping` / `--dynamic-read-disqualification-threshold`
  (`LikelihoodParams::dynamic_read_disqualification`, `read_disqualification_threshold_constant`):
  `PairHMMLikelihoodCalculationEngine.daynamicLog10MinLiklihoodModel` with its 40-row lookup table
  (`DYNAMIC_READ_QUAL_THRESH_LOOKUP_TABLE`); a read is poorly modelled if its best likelihood is below
  `min(dynamic, uncapped expected-error threshold)`. The thresholds are computed from the base qualities the HMM saw
  and kept per read id for the filter.
* `--native-pair-hmm-use-double-precision`: the kernel skips the float pass and computes every pair in double
  (`m2_math::pairhmm::set_double_precision`), like GKL with `useDoublePrecision`.
* `--pair-hmm-results-file` (`collect_pair_hmm_results`): `PairHMM.writeToResultsFileIfApplicable`; the lines of a
  region go to `EngineScratch::results_text` (read-major, haplotypes in list order, `String.format("%e")` through
  `m2_math::javafmt`), the binary writes them in region order.
* Verified against GATK 4.6.1.0 (records and `.stats` byte-identical): dynamic disqualification with the default
  and with threshold 0.3, and double precision, each on NA12878 WGS 20:10.0-10.4 Mb (511 / 512 / 511 records),
  DREAM set 4 tumor-normal 20:1-12 Mb (118) and NA12878 exome 20:1-8 Mb (788 / - / 787); the results file byte
  for byte on WGS 20:10,000,000-10,030,000 (18.9 MB, 39,945 lines) with 1 and 4 threads and on the 1.5 kb fixture
  of `crates/mutect2-rs/tests/graph_features.rs`.
## DRAGstr PairHMM scores, flow-based engines, haplotype collapsing (p3/engine-b)

* `--dragstr-params-path` (`dragstr.rs`: `DragstrParamUtils.parse`, `DragstrReadSTRAnalyzer`): per read base the
  gap-open penalties come from the STR period / repeat length at that base; they replace the base insertion /
  deletion qualities BEFORE the PCR indel model and the base-quality cap (`PairHMMLikelihoodCalculationEngine.
  initializePCRErrorModel` / `applyPCRErrorModel` order), the gap-continuation penalty is the table's `gcp`.
  `--dragstr-het-hom-ratio` is parsed and unused by Mutect2 (it only feeds HaplotypeCaller's genotype priors);
  `--dont-use-dragstr-pair-hmm-scores` turns the scores off. `CalibrateDragstrModel` / `ComposeSTRTableFile` are
  ported in `m2-tools` (stage 9); `DragstrParams::default_params()` and `to_text()` here are what they write.
* `--likelihood-calculation-engine FlowBased` (`flow.rs`: `FlowBasedRead`, `FlowBasedHaplotype`,
  `FlowBasedAlignmentLikelihoodEngine`) and `FlowBasedHMM` (`FlowBasedHMMEngine` + `FlowBasedPairHMM`), with every
  `--flow-*` matrix argument. The reads carry their `tp` / `t0` tags in `Read::base_ins_quals` /
  `base_del_quals` (`m2_core::flow_tags`, see the m2-core notes); the read groups' `FO` (flow order) and `mc`
  (max hmer class) come from `LikelihoodParams::flow_read_groups`. A read without `tp` is "read must be flow
  based" in both programs.
* `collapse.rs`: `LongHomopolymerHaplotypeCollapsingEngine` (`--flow-assembly-collapse-hmer-size`, `-1` = the
  largest `mc` of the read groups; `--flow-assembly-collapse-partial-mode`): `needs_collapsing`,
  `uncollapse_hmers_in_haplotypes`, `identical_by_sequence` (first-seen order; the reference group is moved to
  the end when the reference is not its first member, as `Haplotype.equals` includes the reference flag and
  `uniquenessValue`), `uncollapse_likelihoods`.
* Verified against GATK 4.6.1.0, records and `.stats` byte-identical unless noted:
  * DRAGstr: two parameter files x five data sets (NA12878 WGS 495 / 506 records, HCC1143 T/N 9 / 11, DREAM 4 T/N
    119 / 122, DREAM 1 T/N 11 / 11, NA12878 exome 376 / 383), `--dont-use-dragstr-pair-hmm-scores` (511), with
    `--pcr-indel-model AGGRESSIVE --pair-hmm-gap-continuation-penalty 8` (506), `-ERC GVCF` (32,556 records) and
    `--bam-output` with the linked graph (484 records; 41,087 BAM records).
  * Flow engines on GATK's own Ultima test BAMs (hg38): `input_jukebox_for_test.bam` chr9:81149486-81177047
    (default engine 95 records, FlowBased 67, FlowBasedHMM 66, and 17 runs over `--flow-likelihood-optimized-comp`,
    `--keep-boundary-flows`, `--flow-use-t0-tag`, `--flow-fill-empty-bins-value`, `--exact-matching`,
    `--trim-to-haplotype false`, `--flow-matrix-mods`, the four lump / symmetric / remove / retain switches,
    `--min-base-quality-score 0`, dynamic read disqualification, the HMM penalties, `-ERC GVCF` 3,908 records);
    `add_flow_snvq_input.bam` chr1:10000-20500 (which has `t0`; 5 engine runs, 8-13 records); `sample.bam` /
    `sample.t0.bam` (10 runs, 1-4 records). `FlowBasedHaplotype_HC_flow_chr9.part.bam` has reads without `tp`:
    both programs fail on it in the flow engines (default engine: 57 records identical).
  * Collapsing: sizes 4, 6 (partial), 8, 12, -1 on the two larger Ultima BAMs and sizes 5, 6 on Illumina data
    (see the mutect2-rs notes for the `--flow-mode` runs).
* Not modelled: tree bins of `java.util.HashMap` (8 colliding keys in a table of 64 or more) in the two hash
  orders reproduced for the collapsing / allele-filtering code. GATK does not clip `tp` when the read group has
  no `FO` (it then cannot be a flow read anyway).
* Unit tests: `flow.rs`, `dragstr.rs`, `collapse.rs`; end to end in `crates/mutect2-rs/tests/engine_b.rs`.

## Vestigial flow matrix formats (stage 8)

A read without `tp` is read as `FlowBasedRead` does: `kr` first, then `ti`.

* **`ti`** (`readVestigialFlowMatrixFromTI`): per base; the call probability comes from the base quality (twice
  the error probability for hmers longer than one) and `ti` says whether the alternative hmer is one shorter (0)
  or one longer. The tag is clipped with the bases like `tp`, so it travels in the same slot of `Read`
  (`base_ins_quals`, with `m2_core::flow_tags::TI_FORMAT` in every element of `base_del_quals`). A base-format
  read: nothing happens in `applyAlignment`.
* **`kr`** with `kh`, `kf`, `kd` (`readVestigialFlowMatrixFromKR`): the key itself in synthesis direction plus
  sparse matrix cells (hmer, flow, phred-like value). The arrays are not per base and GATK does not clip them, so
  they are kept in the tag side table (`m2_core::read_tags`, user `FLOW_KR`, only for records that have `kr`).
  `quantizeProbs` and `phredToProb` are reproduced with Java's `(byte)` casts and the float bin size.
  `applyAlignment` then reverses key, matrix and flow order of a reverse-strand read and removes the flows of
  the bases the cigar lists as hard clipped (`findLeftClippingFromCigar` / `findRightClippingFromCigar`).
* In both, `perHmerMinErrorProb` is 0 (GATK sets it only on the `tp` path), which the later steps see.
* `getAttributeAsIntArray`: `B` arrays of 8, 16 and 32 bit integers; `kf` bytes are taken unsigned; an absent
  `kh` / `kf` / `kd` is an empty list; another tag type is GATK's `ReadAttributeTypeMismatch`. Tags of different
  lengths or a flow index outside the key fail in both tools (`ArrayIndexOutOfBoundsException` in GATK).
* `--bam-output` writes a `ti` read with its clipped `ti` tag.

**Test data.** GATK's test resources contain no read with these tags (279 SAM/BAM files and the LFS flow BAMs
were scanned), so the inputs are conversions: `tests/data/engb/make_vestigial_flow_bams.py` rewrites a `tp` BAM
into a `ti` BAM and three `kr` BAMs (different array types; `kr` only). GATK and the port were run on the same
converted files:

| data | runs | result |
|---|---|---|
| 19 kb Ultima fixture (3,518 reads): `ti`, `kr`, `kr` with other array types, `kr` alone; FlowBased and FlowBasedHMM | 8 | identical (10 to 13 records) |
| the same with three sets of non-default flow matrix arguments and `--flow-mode ADVANCED` (`ti`, `kr`, `kr` other types) | 12 | identical (12 to 31 records) |
| GATK's `input_jukebox_for_test.bam`, hg38 chr9 28 kb (4,543 reads), converted: `ti`, `kr`, `kr` other types x 2 engines; `ti` and `kr` in ADVANCED mode | 8 | identical (60 to 76 records) |
| `--bam-output` of the `ti` and the `kr` fixture | 2 | every record identical (448 / 453) |
| `kr` reads with `kd` missing on some | 1 | both fail on the first such read |

The outputs differ from those of the `tp` original, so the three readers are told apart.

Not reproduced: if one of the `kr` / `kh` / `kf` / `kd` arrays happens to have exactly as many elements as the
read has bases, GATK's hard clipping slices that array too (it clips every listed tag whose length equals the
read length). The port never clips them.
