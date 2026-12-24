# m2-assembly

Local assembly for the Mutect2 port: everything `Mutect2Engine.callRegion` (GATK 4.6.1.0) does between receiving an
active `AssemblyRegion` and calling `computeReadLikelihoods`, on the default Mutect2 code path.

## Public API

```rust
pub fn assemble_and_trim(region: RegionInput, reference: &[u8], contig_len: i64, params: &AssemblyParams)
    -> Option<AssembledRegion>;
pub fn assemble_and_trim_with(region, reference, contig_len, params, ws: &mut AssemblyWorkspace,
    observer: &mut dyn AssemblyObserver) -> Result<AssembledRegion, NoCall>;
```

* `RegionInput { loc, padded_loc, reads, sample_count }` - an ACTIVE region as produced by the traversal
  (`m2_active::AssemblyRegion`); `Read.sample` is the sample index. Inactive regions are `NO_CALLS` in Java and
  must not be passed.
* `reference` is the whole contig, upper case, index 0 = position 1.
* `None` / `Err(NoCall)` exactly when Java returns `NO_CALLS` before likelihoods: no reads (`Empty`), no event
  overlapping the active span (`NoVariationAfterTrimming`), only the reference haplotype left after trimming
  (`NoVariationInHaplotypes`).
* `AssembledRegion`:
  * `haplotypes` - `assemblyResult.getHaplotypeList()` after `trimTo`, i.e. the exact list and order handed to
    `computeReadLikelihoods` (sorted by `Haplotype.SIZE_AND_BASE_ORDER`), one flagged `is_ref`
    (`ref_haplotype` is its index). Each has bases, cigar, `genome_location` (= `genotyping_padded_span`),
    `alignment_start_hap_wrt_ref`, score (NaN for the reference), kmer size (0 for the reference). No event maps
    (Java builds them later).
  * `padded_reference_loc`, `full_reference_with_padding` - `getPaddedReferenceLoc()` / `getFullReferenceWithPadding()`.
  * `genotyping_span`, `genotyping_padded_span`, `reads` - `regionForGenotyping` after `removeReadStubs`, Java order.
  * extras for later stages: `original_loc`, `original_padded_loc`, `original_reads` (the finalized reads of the
    untrimmed region = `originalAssemblyRegion.getReads()` at genotyping time), `variation_events`
    (`getVariationEvents(maxMnpDistance)`), `untrimmed_haplotypes` (with event maps).
* No global mutable state except a write-once memo table of `log10(n)` values (atomics). `assemble_and_trim`
  creates its own workspace; `assemble_and_trim_with` lets a thread reuse one (`AssemblyWorkspace`: SW aligner and
  scratch buffers).
* `AssemblyParams::default()` are the Mutect2 defaults; the fields mirror the GATK arguments.

Binary `m2_assemble` (feature `traversal`, on by default, pulls in `m2-active`): runs traversal + assembly over
intervals, or assembly over a region/read dump written by the Java dumper, and writes the per-region dump described
below. `--repeat N` for profiling. It accepts the GATK assembly arguments (`--kmer-size`, ...).

## Modules and what they port

| module | Java |
|---|---|
| `prep` | `AssemblyBasedCallerUtils.cleanOverlappingReadPairs`, `FragmentCollection`, `FragmentUtils.adjustQualsOfOverlappingPairedFragments`, `Mutect2Engine.removeUnmarkedDuplicates`, `AssemblyBasedCallerUtils.finalizeRegion`, `ReadCoordinateComparator`, `ReadUtils.getSAMFlagsForRead`, `AssemblyRegion.removeAll` |
| `graph` | `BaseGraph` on top of JGraphT `DefaultDirectedGraph` (see "Iteration order") |
| `rt_graph` | `ReadThreadingGraph`, `AbstractReadThreadingGraph` (threading, non-unique kmers, dangling tail/head recovery incl. legacy and non-legacy head merging), `MultiDeBruijnVertex`, `Kmer` |
| `pruner` | `ChainPruner`, `AdaptiveChainPruner` |
| `seq_graph` | `SeqGraph` (`zipLinearChains`, `simplifyGraph`), `MergeDiamonds`, `MergeTails`, `SplitCommonSuffices`/`CommonSuffixSplitter`, `MergeCommonSuffices`/`SharedSequenceMerger`, `SharedVertexSequenceSplitter`, `GraphUtils` |
| `kbest` | `GraphBasedKBestHaplotypeFinder`, `KBestHaplotypeFinder` (cycle removal), `KBestHaplotype` |
| `cigar_calc` | `CigarUtils.calculateCigar` |
| `assembler` | `ReadThreadingAssembler` (`runLocalAssembly`, `assemble`, `createGraph`, `getAssemblyResult`, `cleanupSeqGraph`, `findBestPaths`), the haplotype bookkeeping of `AssemblyResultSet` |
| `trimmer` | `AssemblyRegionTrimmer.trim` (non-legacy), `TandemRepeat.getNumTandemRepeatUnits` + `GATKVariantContextUtils` helpers, `AssemblyRegion.trim`, `AssemblyResultSet.trimTo`, `Mutect2Engine.removeReadStubs` |
| `javamath` | `Math.log10` on integers (correctly rounded), `Double.compare` |
| `lib` | `callRegion` glue, `getPaddedReferenceLoc`, `createReferenceHaplotype`, `getVariationEvents` |
| `dump` | text dump shared by the binary and the tests |

Mutect2 defaults that were checked in the sources and are hard-coded (with comments at the place): adaptive
pruning on (`pruneFactor` passed to the graph code is 0, so `MultiSampleEdge`'s per-sample pruning multiplicity is
never consulted and is not modelled), `numPruningSamples = 1`, `pruneBeforeCycleCounting = true`,
`generateSeqGraph = true` (no linked de Bruijn graph / junction trees), `recoverDanglingBranches = true`,
`recoverAllDanglingBranches = false`, `removePathsNotConnectedToRef = true`, no read error correction,
`dontUseSoftClippedBases = false`, `softClipLowQualityEnds = false`, `overrideSoftclipFragmentCheck = false`,
`correctOverlappingBaseQualities = false`, non-legacy non-DRAGEN trimming, no pileup detection, no given alleles
(`--alleles`), no flow-based collapsing. The "hard clipped pileup reads" `finalizeRegion` also collects are only read
by pileup detection and are not produced.

## Iteration order (how JGraphT / Java collection behaviour is reproduced)

GATK's result depends on the iteration order of several collections. Decisions:

* **JGraphT 1.1.0 `DefaultDirectedGraph`** (verified with `javap` on the GATK jar): `vertexSet()` and `edgeSet()`
  are `LinkedHashMap` key sets (insertion order, removal keeps the rest in order); per-vertex incoming/outgoing
  edge sets are `ArrayUnenforcedSet`s (array lists: insertion order, order-preserving removal); `addEdge(s, t, e)`
  returns false without doing anything if `e` is already in the graph or an edge `s -> t` exists (no parallel edges;
  self loops allowed). `Graph` is an arena: vertex and edge ids are allocated at `add` time and never reused, so
  "iterate ids ascending, skip dead" is exactly the `LinkedHashMap` order; adjacency lists are small ordered
  vectors. Every transform creates vertices and edges in the same sequence of `addVertex`/`addEdge` calls as the
  Java code (e.g. `SharedVertexSequenceSplitter.updateGraph`: new middles, then prefix (+ edge from top), then
  suffix (+ edge to bottom), then the edges out of the top node, then the edges into the bottom node; the
  prefix->suffix edge object that Java offers a second time in `addEdgesToBottomNode` is the no-op it is in Java).
* `MultiDeBruijnVertex` and `SeqVertex` compare by identity in this configuration -> vertex ids.
* **`pending` in `AbstractReadThreadingGraph`** is a `LinkedHashMap` by sample name: the reference first, then
  the reads *grouped by sample* in order of each sample's first read that yields a usable segment (>= kmerSize
  good bases), within a sample in read order. `assembler::pending_sequences` rebuilds that order per kmer size.
* `ReadThreadingGraph.determineNonUniqueKmers` scans kmers from index 0 to `stop - kmerSize` of the *whole read*
  (not from the segment start) - reproduced. `findStart` uses `i < stop - kmerSize` (a segment of exactly
  kmerSize bases is never threaded) - reproduced.
* `kmerToVertexMap`: only `get`/`put`/`remove`/`size` matter (its iteration only decorates debug labels);
  implemented as an open-addressing table over the vertex arena. `removeVertex` removes the mapping of the
  vertex's kmer whichever vertex it points to, as in Java; `isLowQualityGraph` uses the size after pruning.
* `HashSet`/`HashMap` iterations whose order cannot influence the result (verified case by case):
  `removeAllVertices(HashSet)`, `cleanNonRefPaths` (closure), `AdaptiveChainPruner` seeding over
  `vertexToSeedableChains.keySet()` (everything goes through the priority queue), `splitReadsBySample`,
  `removeUnmarkedDuplicates` (result is a set of reads), `trimDownHaplotypes` (keys are sorted afterwards and are
  unique base strings).
* `Stream.max` ties (`getHeaviestIncomingEdge`, `getHeaviestOutgoingEdge`, `getMaxWeightChain`): the first
  maximal element in encounter order is kept (`BinaryOperator.maxBy` returns `a` when `compare(a, b) >= 0`).
* **Priority queues.** Java's `PriorityQueue` order among exactly tied elements is an implementation detail.
  `AdaptiveChainPruner`: comparator is (-score via `Double.compare`, first vertex sequence, `Path.getBases()`
  where the first vertex contributes its whole kmer only if it is a source); exact ties are the same chain
  queued twice (harmless) or two chains through duplicate-kmer vertices spelling the same bases - the port
  breaks those by chain index; this can only matter at the `maxUnprunedVariants` (100) boundary.
  `GraphBasedKBestHaplotypeFinder`: comparator is (score descending via `Double.compare`, bases descending);
  exact ties spell the same haplotype with the same score, so their order is unobservable.
* `KBestHaplotype.isReference` is never set to true by the graph-based finder (the field starts false and is only
  and-ed), so the reference path comes out as a non-reference haplotype, `refHaplotype.setScore` is never
  reached (the reference haplotype's score stays NaN) and `findBestPaths` removes the reference-bases haplotype
  via `tmpRefHaplotype` (`Haplotype.equals` compares bases *and* the reference flag). Resulting order of
  `AssemblyResultSet.getHaplotypeList()` (through `replaceAllHaplotypes`): non-reference haplotypes of the first
  graph that yields any, in k-best order; the reference haplotype; then haplotypes newly found by later graphs
  (the reference haplotype is not moved again). If no graph yields anything: just the reference.
* `KBestHaplotypeFinder` cycle removal: `parentVertices` is never popped in Java, so every edge into an
  already *visited* vertex is dropped, not only back edges - reproduced (only reached when the final SeqGraph
  has a cycle).
* `AssemblyResultSet.trimTo`: haplotypes are trimmed ignoring the reference flag and collapse by base string;
  the first one wins unless a later one is the reference; the entry coming from the reference is rebuilt as a
  reference haplotype (score, cigar, location and alignment start copied, kmer size 0); sorted by
  `SIZE_AND_BASE_ORDER`. `isVariationPresent` = (any non-reference haplotype in the *untrimmed* set) && (more
  than one trimmed haplotype).
* Read order: `finalizeRegion` and `AssemblyRegion.trim` sort with `ReadCoordinateComparator` (stable sorts in
  Java and here). `AssemblyRegion.removeAll` is `ArrayList.removeAll` with `SAMRecord.equals`: reads equal in
  every field to a removed read go too (`prep::read_equals` compares all fields `Read` carries).
* A failed kmer size because the reference is shorter than the kmer yields a non-null `FAILED` result, which
  stops kmer escalation exactly as in Java.

## Floating point

`KBestHaplotype.computeLogPenaltyScore` uses `Math.log10`. HotSpot's `log10` is correctly rounded on integers
(checked: equal to the correctly rounded value for all tested inputs) while glibc's `log10` is not: 42,772 of
the integers below 3,000,000 differ in the last bit. `javamath::java_log10_int` computes a correctly rounded
`log10(n)` in double-double arithmetic and matches Java bit for bit on all n in 0..3,000,000
(`tests/log10_full.rs`, ignored by default, needs the Java table). With it the haplotype scores are bit-identical
to GATK's. Other crates that call `f64::log10` (e.g. `m2-math::mathutils::error_prob_to_qual`, used here through
`log_likelihood_ratio_constant_error`) inherit glibc's rounding; no difference was observable in assembly.

## Verification

1. **Differential harness on real data** (`tests/java/DumpM2.java`: an `AssemblyRegionWalker` set up like
   Mutect2 that calls the real `Mutect2Engine` pieces through reflection and dumps, per active region: read
   digests after `cleanOverlappingReadPairs`, after `removeUnmarkedDuplicates` and after `finalizeRegion`; padded
   reference loc; every untrimmed haplotype in order with alignment start, location, cigar, score bits, kmer size
   and bases; the variation events; the outcome; genotyping span and padded span; every trimmed haplotype; digest
   of the reads for genotyping. Digests cover name, flags, start, cigar, bases, qualities and BI/BD). The Rust
   binary writes the same format. Result on the four DREAM tumor/normal pairs, chromosome 20:

   | pair | active regions | regions with haplotypes | identical regions |
   |---|---|---|---|
   | 1 | 101 | 90 | 101 |
   | 2 | 131 | 121 | 131 |
   | 3 | 486 | 449 | 486 |
   | 4 | 856 | 746 | 856 |

   1,574 / 1,574 regions byte-identical, both when the regions/reads come from the Java dump and when they come
   from the Rust traversal (`m2-active`), i.e. the whole pipeline up to this point reproduces GATK on these data.
   Kmer sizes seen: 10, 25, 35, 45, 55, 65, 85.
2. **Same harness with non-default assembly arguments** (Java and Rust given the same options), all identical:
   pair 4 with `--kmer-size 7 --kmer-size 13 --max-num-haplotypes-in-population 6 --max-unpruned-variants 3`;
   pair 4 with `--num-matching-bases-in-dangling-end-to-recover 2 --min-dangling-branch-length 1
   --allow-non-unique-kmers-in-ref --pruning-lod-threshold 0.5 --pruning-seeding-lod-threshold 2.0`;
   pair 4 with `--dont-increase-kmer-sizes-for-cycles --kmer-size 15 --adaptive-pruning-initial-error-rate 0.01
   --max-mnp-distance 3 --padding-around-snps 5 --padding-around-indels 30 --padding-around-strs 20`;
   pair 3 with `--kmer-size 5 --kmer-size 8 --kmer-size 31 --max-unpruned-variants 1
   --max-num-haplotypes-in-population 2 --min-dangling-branch-length 0` (2,684 more region comparisons).
3. **Stage-by-stage graph fixtures** (`tests/java/GraphFixture.java`, compiled into GATK's `readthreading`
   package to reach package-private API): synthetic references and reads, kmer 10 and 25,
   `minMatchingBasesToDanglingEndRecovery` -1 and 2; the graph is dumped in JGraphT iteration order after
   construction, pruning, dangling tails, dangling heads, `removePathsNotConnectedToRef`, conversion to a SeqGraph,
   zipping, `simplifyGraph`, final clean-up, followed by the 8 best haplotypes with score bits and their
   `calculateCigar` results (SOFTCLIP and INDEL). `tests/graph_fixtures.rs` runs the 400 stored sub-cases; a
   harsher generated set of 16,000 sub-cases (tandem duplications, copied segments, 5% error reads, low coverage;
   2,704 of them cyclic after pruning, 722 low-complexity) was also compared once: all identical.
4. `tests/region_fixtures.rs`: 11 real regions with the Java dump as expectation (runs in the normal test suite).
5. `tests/units.rs`: hand-derived unit tests (JGraphT semantics, k-best order and scores, dangling-end helpers,
   tandem repeats, trimmer paddings, trimmed haplotype collapsing, read comparator, read stubs,
   `removeUnmarkedDuplicates`, overlapping pair qualities).

Mutation check of what the real-data harness actually exercises (disabling a piece and counting differing
regions, pairs 3+4): dangling tail merging 144, dangling head merging 103 (of which extension of the dangling
path against the reference 100), `MergeDiamonds` 519, `CommonSuffixSplitter` 1, `SharedSequenceMerger` 1,
`MergeTails` 0, k-best cycle removal never reached, `maxUnprunedVariants` cut-off never reached (reached with the
option lowered in 2.).

Not verified against Java output (ported by reading only, covered by hand-derived unit tests at most):
* `removeUnmarkedDuplicates` never removes a read in the DREAM data (INPUT and DEDUP digests are always equal);
* `NoCall::Empty` and `NoCall::NoVariationInHaplotypes` never occur in the DREAM data;
* cycle removal inside the k-best finder (needs a cyclic final SeqGraph; not observed in real data);
* reads with BI/BD tags in the input, unmapped reads placed by their mate, reads without well-defined fragment
  size that carry soft clips through `finalizeRegion` are handled by `m2-core` clipping code and occur in the
  data only as far as the DREAM BAMs contain them.

## Deviations from Java

* Where Java throws (`IllegalStateException` etc.) the port panics, except:
  * `KBestHaplotypeFinder` when no path survives cycle removal: Java throws and aborts the run; the port returns
    no haplotypes for that graph.
  * `getReferencePath` on a cyclic reference walk would never terminate in Java; the port stops after visiting
    more vertices than the graph holds (unreachable: cyclic graphs are rejected before dangling end recovery).
  * `adjustQualsOfOverlappingPairedFragments` on records whose cigar and base array disagree (Java:
    `ArrayIndexOutOfBoundsException`) leaves the pair untouched.
* `m2-active` already applies `cleanOverlappingReadPairs` during traversal (GATK mutates shared read objects);
  `assemble_and_trim` applies it again as `callRegion` does. The operation is idempotent (`min` against
  constants), which is also why GATK itself can apply it once per region to reads spanning several regions.

## Performance

Single thread, release build, 4-core VM, chromosome 20 of the DREAM pairs, read prep + assembly + trimming only
(regions and reads already in memory):

| | regions | Rust | GATK 4.6.1.0 (same steps timed with `System.nanoTime` inside the dumper) |
|---|---|---|---|
| pair 3 | 486 | 0.77-0.89 s | 4.6-4.8 s |
| pair 4 | 856 | 0.98-1.2 s | 6.7-7.4 s |

The Java figure includes JIT warm-up of a single run and benefits from JIT/GC helper threads. Profile of the Rust
side (callgrind, pair 4 subset): Smith-Waterman in `m2-math` about 25% of assembly, `ReadThreadingGraph::build`
about 25%, `finalize_region` about 10% (mostly the per-step read copies of the `m2-core` clipping functions, which
mirror Java's copy-per-clip), the rest spread thinly (pruner, seq graph transforms, trimming each 1-3%). No single
hot spot is left in this crate. Design points: arena graph (no per-vertex allocation, sequences in one byte arena),
kmer lookups through an open-addressing table keyed by slices of the arena with a word-wise multiply-rotate hash
(no `Kmer` objects), non-unique kmer detection with a reusable generation-stamped table, inline adjacency lists of
up to 4 edges, a per-thread workspace for the aligner. A possible further gain is clipping reads in place in
`finalize_region` (needs `m2-core` support).

## Force-calling, mitochondria and pruning options (feat/forcecall)

* `assemble_and_trim_given(.., given_alleles: &[Event])` is `assemble_and_trim_with` plus the given-alleles steps
  of `Mutect2Engine.callRegion`: the given events join `allVariationEvents` before the trimmer runs, and after
  `trimTo` `given::add_given_alleles` (`AssemblyResultSet.addGivenAlleles`) inserts every given event that the
  assembly did not find into the reference haplotype and the best-scoring haplotypes
  (`NUM_HAPLOTYPES_TO_INJECT_FORCE_CALLING_ALLELES_INTO = 5`, order `isReference` then score, reversed), skipping
  base haplotypes that already have an overlapping event. `variationPresent` is then recomputed from the trimmed
  and injected haplotypes (`regenerateVariationEvents`).
  A region without reads still returns `NoCall::Empty`: `originalAssemblyRegion.size()` is the number of reads, so
  GATK makes no calls there even when the region is only active because of `--alleles`.
* `--recover-all-dangling-branches` (`AssemblyParams::recover_all_dangling_branches`, on in mitochondria mode):
  the `giveUpAtBranch == false` variants of `findPathUpwardsToLowestCommonAncestor` /
  `findPathDownwardsToHighestCommonDescendantOfReference` (follow the heaviest edge through forks) and the
  "recovering dangling ends created cycles" rejection of the kmer size.
* `--disable-adaptive-pruning` / `--min-pruning` / `--num-pruning-samples`: `LowWeightChainPruner` and the
  per-sample "pruning multiplicity" of `MultiSampleEdge` (`rt_graph::PruningMultiplicities`: a capacity-N queue
  per edge, flushed after each sample's sequences, the reference being its own sample). `findPath` drops the path
  collected so far at an edge whose pruning multiplicity is below `pruneFactor`. None of this is tracked on the
  default (adaptive) path, where `pruneFactor` is 0.
* `--dont-use-soft-clipped-bases`: `prep::finalize_region_with(.., dont_use_soft_clipped_bases)`.
* `--min-base-quality-score` sets both `min_base_quality_score` (tail clipping uses `mbq - 1`) and
  `min_base_quality_to_use_in_assembly`, like `createReadThreadingAssembler`.

## Linked de Bruijn graph (p3/graph)

`--linked-de-bruijn-graph` (`AssemblyParams::linked_de_bruijn_graph`): `linked.rs` + the `linked` branches of
`rt_graph.rs`.

* `JunctionTreeLinkedDeBruijnGraph` differs from `ReadThreadingGraph` in: no non-unique-kmer handling at all (its
  `kmers` set is never filled, so `isThreadingStart` is `!startThreadingOnlyAtExistingVertex`), `kmerToVertexMap`
  filled with `putIfAbsent`, the reference may revisit vertices (reference source/sink = the ends of the stored
  `referencePath`, `getReferencePath` overridden for the dangling-end code), `isLowQualityGraph` is false and
  there is no cycle check.
* `postProcessForHaplotypeFinding`: a symbolic end vertex `_` is attached to the reference sink (edge of
  multiplicity 1, non-reference), every non-reference sequence is threaded again to build the junction trees
  (`ThreadingTree` / `ThreadingNode`; a tree exists only if its root got a child), then the trees are pruned with
  threshold 1.
* `JunctionTreeKBestHaplotypeFinder.findBestHaplotypes` and `JTBestHaplotype` are ported statement by statement.
  Both queues are `java.util.PriorityQueue`s; `JavaPriorityQueue` reproduces the JDK `siftUp` / `siftDown` so
  that ties pop in the JDK order (the pivotal-edge queue compares a score that is always 0, i.e. it is ordered by
  the heap mechanics alone). `annotatePathBasedOnGraph` is commented out in GATK, so `containsSuspectHaplotypes` is
  never set.
* One thing is not reproducible in GATK itself: `ThreadingNode.childrenNodes` is a `HashMap` keyed by edges with
  identity hash codes, and its iteration order decides between equally supported branches. Here the children are
  kept in insertion order. No difference was seen in any comparison below.
* `assembleGraphsAndExpandKmersGivenHaplotypes`: kmer list = the sorted `--kmer-size` values plus six increments
  of 10 (unless `--dont-increase-kmer-sizes-for-cycles`); the result is the reference haplotype followed by the
  haplotypes of the first graph that yields any.
* `--disable-artificial-haplotype-recovery`: GATK's `setArtificialHaplotypeRecoveryMode` throws
  ("requires '--linked-de-bruijn-graph' to be set") exactly when the linked graph IS selected (`generateSeqGraph`
  is false then), and does nothing otherwise. The binary does the same: error with the linked graph, no effect
  without it.
* `ReadThreadingAssembler` sorts the kmer sizes; `--enable-legacy-graph-cycle-detection` prunes the chains after
  the cycle and low-complexity checks instead of before; `--num-matching-bases-in-dangling-end-to-recover` was
  already a parameter.

Verification (GATK 4.6.1.0, records and `.stats` byte-identical in every run): NA12878 WGS 20:10.0-10.1 Mb (256
records) and 20:10.0-10.6 Mb (501), HCC1143 tumor-normal 20:30-32 Mb (12), DREAM tumor-normal sets 1-4 on
20:1-12 Mb (11, 15, 57, 118), DREAM set 2 tumor-only 20:30-45 Mb (60), NA12878 exome 20:1-20 Mb (1572); with
`--recover-all-dangling-branches`, with `--kmer-size 15 --kmer-size 35 --dont-increase-kmer-sizes-for-cycles`,
with `--allow-non-unique-kmers-in-ref --kmer-size 10`, with `--disable-adaptive-pruning`, with
`--num-matching-bases-in-dangling-end-to-recover 2 --min-dangling-branch-length 2` (each on WGS 0.4 Mb, HCC
1.5 Mb, DREAM 4 and exome 8 Mb); `-ERC GVCF` (HCC tumor-only 1.5 Mb, 23,609 records and WGS 0.4 Mb);
`--bam-output` (WGS 0.1 Mb, 20,002 BAM records identical).

## Pileup detection (p3/graph)

`--pileup-detection` and its arguments (`AssemblyParams::pileup`, `pileup.rs`): `PileupBasedAlleles` and
`AssemblyResultSet.injectPileupEvents`.

* The pileups are `LocusIteratorByState` elements (M/=/X/D, not N, not inside the adaptor) at the loci of the
  region span, taken from the reads after `cleanOverlappingReadPairs` and before `removeUnmarkedDuplicates`. A
  deletion element counts as base `D` with quality 16. SNP: base != ref and quality >
  `--pileup-detection-snp-basequality-filter`; indels only with `--pileup-detection-enable-indel-pileup-calling`.
  An M-I-D element has a null insertion key in Java (it would throw); such elements are skipped.
* Event order: the per-locus `HashMap<Byte|String|Integer, int[]>`s, the `HashMap<Event, Integer>` and the
  `HashSet<Event>` of good events are iterated in Java hash order (`java_hash_order`, `event_hash` =
  `HashCodeBuilder(17, 37)` over start, ref and alt allele).
* `callRegion` order: the good events join `allVariationEvents` before the given alleles; after `trimTo` and
  `addGivenAlleles`, `inject_pileup_events` builds the artificial haplotypes (base haplotypes = the five best,
  kmer filter over the hard-clipped pileup reads with `--artifical-haplotype-filtering-kmer-size`, at most
  `--num-artificial-haplotypes-to-add-per-allele`, SNPs within
  `--pileup-detection-snp-adjacent-to-assembled-indel-range` of an assembled indel skipped).
* Accepted without effect, with the evidence:
  * `--use-pdhmm`, `--use-pdhmm-overlap-optimization`, `--pdhmm-results-file`,
    `--make-determined-haps-from-pd-code`, `--fallback-gga-if-pdhmm-fails`: the fields are read only by
    `PartiallyDeterminedHaplotypeComputationEngine` and `HaplotypeCallerEngine`; `Mutect2Engine` never does.
    `--print-pileupcalling-status` only prints.
  * `--pileup-detection-filter-assembly-alt-bad-read-tolerance` and
    `--pileup-detection-edit-distance-read-badness-for-assembly-filtering-threshold`: they feed
    `removeHaplotypesWithBadAlleles`, which Mutect2 calls right after `trimTo`; the trimmed haplotypes are new
    objects without event maps, so the method removes nothing.
  * `--reference-model-deletion-quality`: `SomaticReferenceConfidenceModel` never reads it.
* `--pileup-detection-bad-read-tolerance` > 0 (p3/engine-b; with `-proper-pair-read-badness`,
  `-chimeric-read-badness`, `-edit-distance-read-badness-threshold`, `-template-mean/std-badness-threshold`,
  which only matter then): `is_bad_pileup_read` gets the `NM` tag and the presence of `SA` of a read through
  `PileupDetectionArgs::read_tags` (the binary reads them from `m2_core::read_tags`). Verified on NA12878 WGS /
  HCC1143 T/N / DREAM 4 T/N / NA12878 exome with three argument sets (tolerance 0.3; 0.1 with edit distance
  0.02; 0.5 without the pair / chimeric rules and with template mean 350, std 50): 12 runs identical (WGS 454 /
  452 / 452 records, exome 270 / 263 / 250; 27-75 lines differ from the run without the heuristics), tolerance 1
  (no effect, 455 / 279), and `--bam-output` with tolerance 0.3 (455 records, 37,219 BAM records identical).
* `--pileup-detection-active-region-phred-threshold` (p3/engine-b): the score it is compared with
  (`AlignmentAndReferenceContext.getActivityScore()`) is `ActivityProfileState.getOriginalActiveProb()`, which
  only `HaplotypeCallerEngine` sets. In Mutect2 it is 0 at every locus, so a threshold above 0 skips every locus
  (also the base before a deletion, whose exception needs a score above the threshold): no pileup event is
  found, while the reads still get their `MZ` tag. A threshold <= 0 changes nothing. Verified: threshold 2 on
  the four data sets (450 / 9 / 118 / 250 records = the runs without pileup detection), -1 (455 / 9 / 118 / 279),
  0.5 with `--bam-output` (36,903 BAM records identical).
* GATK side effect in the bamout: `isActive` tags every read of every pileup with `MZ` (mismatch percentage);
  see the m2-bamout notes.

Verification (records and `.stats` byte-identical): `--pileup-detection` on the nine data sets listed for the
linked graph (262, 515, 11, 11, 15, 57, 118, 58, 1671 records); with indel pileup calling (516 on WGS 0.6 Mb, 11,
11, 15, 58, 118, 58, 1727); together with the linked graph (505, 12, 11, 15, 58, 118, 60, 1799); with all
threshold arguments changed (`-snp-alt-threshold 0.02 -indel-alt-threshold 0.03 -absolute-alt-depth 1
-snp-adjacent-to-assembled-indel-range 0 -snp-basequality-filter 5 --num-artificial-haplotypes-to-add-per-allele 2
--artifical-haplotype-filtering-kmer-size 7`: HCC 9, WGS 521, DREAM 4 122, exome 894); `-ERC GVCF` (HCC
tumor-only, 23,626 records; WGS); with `--alleles` on HCC (9); linked graph + pileup + indels + `-ERC GVCF` +
`--alleles` + `--bam-output` (23,639 records, 38,016 BAM records identical).
With `--alleles very-small-gnomad.vcf` on NA12878 WGS 20:10.0-10.4 Mb, 140 of 45,532 compared lines differ in the
last digit of an AF, with and without pileup detection: that is a difference of force-calling itself in an STR
(20:10037074-10037144), present on main without any argument of this branch.

## Trimming, read error correction, soft clips (p3/graph)

* `--padding-around-indels/-snps/-strs`: parameters of `trimmer::trim`.
* `--enable-legacy-assembly-region-trimming` + `--max-extension-into-assembly-region-padding-legacy`:
  `trimmer::trim_legacy` (`AssemblyRegionTrimmer.trimLegacy`; the variant span is the span of the events that
  overlap the region and may reach beyond it).
* `--error-correction-log-odds`: `error_correct::pileup_correct_reads` (`PileupReadErrorCorrector`), applied to the
  reads of the assembly only.
* `--error-correct-reads`: `NearbyKmerErrorCorrector.correctReads` works from kmer counts that only
  `addReadsToKmers` fills, and nothing in GATK calls that method; the corrector therefore never changes a read.
  What the flag does change is the tail quality of `finalizeRegion`
  (`MIN_TAIL_QUALITY_WITH_ERROR_CORRECTION = 6`). `--kmer-length-for-read-error-correction` (validated > 0 like
  the Java constructor) and `--min-observations-for-kmer-to-be-solid` have no effect.
* `--soft-clip-low-quality-ends`, `--override-fragment-softclip-check`: `prep::finalize_region_full`.
* Accepted without effect: `--alm-path`, `--alm-interval` (the `AlleleLikelihoodWriter` is created by
  `HaplotypeCallerEngine` only), `--capture-assembly-failure-bam` (written only when assembly throws, and GATK then
  aborts), `--trim-to-haplotype`, `--exact-matching` (read by the flow-based likelihood engine only),
  `--debug-assembly` (log messages), `--haplotype-debug-histogram-output` (`printDebugHistograms` is called by
  `HaplotypeCallerEngine` only; GATK's Mutect2 creates no file, checked).

Verification (byte-identical on WGS 0.4 Mb / DREAM 4 12 Mb / exome 8 Mb unless noted; HCC 1.5 Mb in addition where
four numbers are given, order WGS, HCC, DREAM, exome): paddings 30/5/40 (503, 119, 766); legacy trimming (511, 8, 118, 788) and with `-legacy 5 --padding-around-indels 40` (511,
9, 118, 788), `-ERC GVCF` (HCC tumor-only 23,594, WGS 32,556); `--error-correct-reads` with its two arguments
(511, 9, 118, 787); `--error-correction-log-odds -2.0` (505, 9, 118, 798) and `3.0` with the linked graph (502,
12, 114, 820); `--soft-clip-low-quality-ends` (494, 114, 787); `--override-fragment-softclip-check` (511, 118,
792); `--enable-legacy-graph-cycle-detection` (511, 118, 787); `--num-matching-bases-in-dangling-end-to-recover 3`
(513, 119, 791); the no-effect arguments together (511, 9, 118, 787 and 515, 118, 865 with pileup detection).

## Debug outputs (p3/graph)

* `--graph-output` (`dot.rs`, `AssemblyWorkspace::graph_text`): GATK reopens the file for every assembled region,
  so it holds the graphs of the last one; so does the binary (the last region in traversal order, whatever the
  thread count). NOT byte-identical and cannot be: GATK names vertices by JVM identity hash. Known deviations:
  vertex ids are graph indices; an edge label is `multiplicity` (GATK: `multiplicity/pruningMultiplicity` on
  `MultiSampleEdge`s); line order follows this port's storage; the junction-tree statements (blue edges) of a
  linked graph are missing. Compared structurally with GATK (multiset of vertices with label and `+` mark,
  edges with multiplicity and dotted style, reference edges): identical on three last regions of the sequence
  graph (3 to 16 edges) and three of the linked graph (257 to 279 edges), and on the test fixture.
* `--debug-graph-transformations`: only its effect on `--graph-output` (first graph, kmer < 50). The per-step
  `<loc>-sequenceGraph.<k>.<n>.<m>.<name>.dot` files GATK drops into the working directory are NOT written (a
  warning says so).
* `--debug-assembly-variants-out` (`AssemblyWorkspace::debug_events`): see the mutect2-rs notes.

## Flow-mode additions (p3/engine-b)

* `--min-base-quality-score 0` (set by `--flow-mode`): Java's tail-clipping quality is `(byte) (0 - 1) = -1`, below
  every quality, so no tail is clipped: `prep::NO_TAIL_CLIP`.
* Overlapping mates: the BI / BD capping of `FragmentUtils.adjustQualsOfOverlappingPairedFragments` is skipped
  while `m2_core::flow_tags` is on (the two fields then hold `tp` / `t0`).
* `AssemblyParams` carries the collapsing size (`flow_cmd::assembly_params` resolves `-1` from the read groups);
  the assembler itself is unchanged, the collapsing runs on its result (`m2_likelihood::collapse`).
