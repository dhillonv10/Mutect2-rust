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
