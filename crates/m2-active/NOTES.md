# m2-active — notes

Everything from "BAM files on disk" to "a stream of assembly regions with their reads": the Rust equivalent
of GATK 4.6.1.0's `AssemblyRegionWalker` traversal as configured by `Mutect2`.

Depends only on `m2_core::types::*` (re-exported at the crate root) and `rust-htslib`.

## Public API

```rust
// traversal.rs
pub struct AssemblyRegion { pub loc: Loc, pub padded_loc: Loc, pub is_active: bool, pub reads: Vec<Read> }
pub struct Traversal;                       // impl Iterator<Item = Result<AssemblyRegion>>; Send
impl Traversal {
    pub fn new(bams: &[P], reference: Q, intervals: &[Loc], normal_samples: &[String], params: Params) -> Result<Traversal>;
    pub fn header(&self) -> &MergedHeader;  // seq dict, merged read groups, canonical sample list
    pub fn params(&self) -> &Params;
    pub fn is_normal(&self) -> &[bool];     // per sample index
    pub fn set_locus_resources(&mut self, r: Option<Box<dyn LocusResources>>); // germline resource / PoN hook
    pub fn stats(&self) -> TraversalStats;  // callable_sites (.stats "callable"), filter counts, #downsampled, #regions
    pub fn live_reads(&self) -> usize;      // reads currently held (memory diagnostics)
}
pub fn write_igv_header(out) / write_igv_region(out, contig, &loc, is_active)   // --assembly-region-out format

// params.rs
pub struct Params { .. }  // Default = Mutect2 defaults; validate()

// header.rs
pub struct MergedHeader { pub seq_dict: SeqDict, pub read_groups: Vec<ReadGroup>, pub samples: Vec<String>, .. }
impl MergedHeader { pub fn from_headers(..); pub fn sample_index(&self, name) -> Option<u16>; pub fn parse_interval(&self, "20" | "20:a-b" | "20:p" | "20:a+") -> Result<Loc> }

// filters.rs
pub const FILTER_NAMES: [&str; 12]; pub struct FilterCounts { filtered: [u64; 12], processed }  // .summary() = GATK log text
pub fn first_failing_filter(&Read, &RecordExtra, &MergedHeader, &Params) -> Option<usize>;
pub fn cigar_is_valid / cigar_is_good / is_wellformed

// fragments.rs
pub fn clean_overlapping_read_pairs(reads: &mut [Read], pcr_snv_qual: i32, pcr_indel_qual: i32);  // callRegion's first statement
pub fn adjust_quals_of_overlapping_paired_fragments(left, right, half_snv, half_indel: Option<i32>);

// mutect_active.rs
pub trait LocusResources: Send { fn germline_alleles(&mut self, tid, pos) -> Vec<GermlineAllele>; fn in_pon(&mut self, tid, pos) -> bool; }
pub struct MutectActivityEvaluator  // Mutect2Engine.isActive; callable_sites

// others (public, mostly for tests / reuse): activity::BandPassActivityProfile, bam_input::{MergedBamReader,
// record_to_read, coordinate_compare}, downsampler::{MutectDownsampler, reservoir_downsample},
// transformer::palindrome_artifact_clip, reference::Reference, libs::{AlignmentContext, PileupElement},
// local_util::{JavaRandom, JavaPriorityQueue, LlrMath, ReadUtils bits ...}
```

Binary: `m2_regions --reference R.fasta -I tumor.bam [-I normal.bam ...] [--normal SAMPLE ...] [-L 20[:a-b] ...]
--out regions.tsv [--igv out.igv] [--dump-reads reads.txt] [--max-reads-per-alignment-start N] [--stats]`.
`regions.tsv`: contig, start, end, active (0/1), n_reads. `--igv` is byte-identical to GATK's `--assembly-region-out`.

### Semantics the downstream caller must know

* **Sample order** (`MergedHeader::samples`, `Read::sample`): `ReadUtils.getSamplesFromHeader` returns a
  `TreeSet<String>`, `Mutect2Engine.samplesList = new IndexedSampleList(that)`, and the VCF header is built with
  `samplesList.asListOfSamples()`. So the canonical order - LIBS per-sample order, likelihood matrix order and VCF
  sample columns - is the *natural String order of the SM values* (not tumor-first, not command-line order).
  E.g. pair 1: `["synthetic.challenge.set1.normal", "tumor sample"]`. (Rust `String` order = UTF-8 byte order; Java
  uses UTF-16 code unit order - identical except for exotic non-BMP sample names.)
* **Read groups** (`Read::read_group` indexes `MergedHeader::read_groups`): merged like htsjdk
  `SamFileHeaderMerger`: colliding ids with different attributes get `<id>.<base36 counter>`; the merged list is
  sorted by id. Verified against the `@RG` lines of GATK's `--bam-output` for pair 1 (`C09DF.1`, `C09DF.1.1`,
  `C09DF.2`, `C09DF.2.3`, ...). DREAM pairs 1 and 2 have such collisions.
* **`Read::id`** is assigned when a read leaves the downsampler, i.e. monotonically in the order the reads enter
  the locus iterator; unique across the run. Within a region `reads` is sorted by id (= GATK's order).
* **`AssemblyRegion::reads` state.** `Mutect2Engine.callRegion` starts with `cleanOverlappingReadPairs(...)`
  for *every* region (active or not). It lowers base qualities (and BI/BD quals, materialising them as flat Q45
  arrays if absent) **in place on GATKRead objects that are shared** with (a) the following regions
  (`previousRegionReads`) and (b) the locus iterator, so later `isActive` calls see the modified qualities.
  The traversal therefore applies this step itself at the same point in time as GATK (after the *next* region
  has been loaded) and hands out reads in the state they have right after that statement. The step is idempotent
  (`min(q, 20)`), so a downstream port of `callRegion` may run it again or skip it. The rest of `callRegion`
  does not mutate the original read objects (verified: read dumps taken *after* `callRegion` are identical).
  On the four DREAM pairs the region boundaries do not change if the step is omitted, but qualities of reads do.
* `--force-active` only flips `is_active` on the emitted regions (as in `AssemblyRegionWalker`).
* Global RNG: `Params::random_seed` seeds a private `java.util.Random` port. In Mutect2's default path the only
  consumer of `Utils.getRandomGenerator()` during traversal is the `ReservoirDownsampler` inside
  `MutectDownsampler`, so the sequence is self-contained. (If downstream code ever needs draws from the same
  generator - none found in the Mutect2 default path - the interleaving would have to be revisited.)

## What was ported from where

| Rust | Java (GATK 4.6.1.0 / htsjdk 4.1.3) |
|---|---|
| `traversal.rs` `Traversal`, `Shard::load_next_assembly_region`, `fill_next_assembly_region_with_reads` | `AssemblyRegionWalker.traverse/processReadShard/writeAssemblyRegion`, `AssemblyRegionIterator` |
| `traversal.rs` `Pipeline`, `Feed` | `MultiIntervalLocalReadShard.iterator`, `ReadFilteringIterator`, `ReadTransformingIterator`, `PushToPullIterator`/`ReadsDownsamplingIterator`, `ReadCachingIterator`, htsjdk `PeekableIterator` |
| `traversal.rs` `Shard::locus_*` | `IntervalAlignmentContextIterator`, `IntervalLocusIterator` |
| `traversal.rs` `sort_and_merge`, shard building | `IntervalUtils.getIntervalsWithFlanks/groupIntervalsByContig` |
| `libs.rs` | `AlignmentStateMachine`, `ReadStateManager`, `PerSampleReadStateManager`, `SamplePartitioner` (pass-through), `LocusIteratorByState` |
| `activity.rs` | `ActivityProfile`, `BandPassActivityProfile`, `ActivityProfileState` (type NONE only) |
| `mutect_active.rs` | `Mutect2Engine.isActive`, `PileupQualBuffer`, `getCurrentOrFollowingIndelLength`, `indelQual`, `isNextToUsefulSoftClip`, callable counting; `PileupElement` helpers |
| `local_util.rs` `LlrMath` | `Mutect2Engine.logLikelihoodRatio`, `MathUtils.digamma/fastBernoulliEntropy`, `QualityUtils`, `NaturalLogUtils`, commons-math `Gamma.digamma`, `CombinatoricsUtils.binomialCoefficientLog` |
| `local_util.rs` `JavaRandom`, `JavaPriorityQueue` | `java.util.Random`, `java.util.PriorityQueue` |
| `local_util.rs` read helpers | `ReadUtils.getAdaptorBoundary/hasWellDefinedFragmentSize/isBaseInsideAdaptor/getSoftStart/getReadIndexForReferenceCoordinate`, `SAMRecordToGATKReadAdapter` (un)mapped semantics, `BaseUtils` |
| `downsampler.rs` | `MutectDownsampler`, `ReservoirDownsampler` |
| `filters.rs` | `Mutect2Engine.makeStandardMutect2ReadFilters`, `ReadFilterLibrary.*`, `WellformedReadFilter` (8 sub-filters), `MappingQualityReadFilter`, `ReadLengthReadFilter`, `CigarUtils.isGood`, htsjdk `Cigar.isValid`, `CountingReadFilter.getSummaryLine` |
| `transformer.rs` | `PalindromeArtifactClipReadTransformer` (+ the `ClippingOp.applyHardClipBases` / `CigarUtils.clipCigar` case it needs) |
| `fragments.rs` | `AssemblyBasedCallerUtils.cleanOverlappingReadPairs`, `FragmentCollection.create`, `FragmentUtils.adjustQualsOfOverlappingPairedFragments` |
| `bam_input.rs` | `ReadsPathDataSource`, htsjdk `MergingSamRecordIterator`, `ComparableSamRecordIterator`, `SAMRecordCoordinateComparator` |
| `header.rs` | htsjdk `SamFileHeaderMerger.mergeReadGroups/mergeHeaderRecords`, `ReadUtils.getSamplesFromHeader`, `Mutect2Engine.decodeSampleNameIfNecessary/checkSampleInBamHeader` |
| `reference.rs` | `CachingIndexedFastaSequenceFile` normalisation (upper case, IUPAC -> N) |

### Findings while reading the Java (differences from what one might assume)

* **Downsampling**: `Mutect2.createDownsampler()` overrides the walker default; it is
  `new MutectDownsampler(maxReadsPerAlignmentStart=50, maxSuspiciousReadsPerAlignmentStart=0, stride=1)`, not the
  `PositionalDownsampler`. When a start position has more than 50 reads, *only reads with MAPQ > 50* are offered
  to a `ReservoirDownsampler(50)`; all others at that position are dropped.
* **Post-filter transformer is NOT the identity by default**: `--ignore-itr-artifacts` (`dontClipITRArtifacts`)
  defaults to false, so `PalindromeArtifactClipReadTransformer(reference, MIN_PALINDROME_SIZE=5)` runs on every
  read that passes the filters (needs the reference). It hard-clips a leading/trailing S or I element.
  The pre-filter transformer is the identity.
* **Read filters**: `Mutect2.getDefaultReadFilters()` *replaces* the walker defaults; the list is exactly the 12
  filters in `filters::FILTER_NAMES`, in that order. Only `WellformedReadFilter` needs the header (contig
  lengths; read group presence). `NonChimericOriginalAlignmentReadFilter` reads the `OA`/`XM` tags (evaluated
  at load time).
* **Defaults** (`AssemblyRegionArgumentCollection`, not overridden by Mutect2): min/max region size 50/300, padding 100,
  max reads per alignment start 50, active prob threshold 0.002, max prob propagation distance 50. Band-pass
  filter: sigma 17, adaptive size = 50 (kernel 101 wide). M2: initial tumor LOD 2.0 (log10), callable depth 10,
  pcr-snv-qual 40, pcr-indel-qual 40, base qual correction 5, stride 1, MQ filter threshold 20, min read length 30.
* `isActive` callable counting is odd but ported as is: `callable++` if depth >= 10, and *again a separate*
  `callable++` for active sites with depth < 10.
* `isActive` compares `Integer` objects with `==` (small-int cache makes it value equality) and, in the germline
  branch, compares the tumor's alt base with the germline record's **REF** first base (`germlineRef.getBases()[0]`);
  reproduced in the `LocusResources` branch.
* The tumor/normal split is per pileup element by sample; pileup element order is sample order then arrival order.

## Deviations / unported branches

* `skip_empty_loci` (traversal.rs) is a pure performance shortcut with no Java counterpart: runs of loci with an
  empty pileup are appended to the activity profile in one step when provably nothing else can happen. Verified
  to leave all outputs unchanged (all comparisons below were re-run with it).
* `isActive`: forced alleles (`--alleles`), pileup detection, f1r2 collection (`--f1r2-tar-gz`),
  `--mutect3-training-mode`, GVCF/ERC mode (initial LOD = -inf) are not ported. Germline resource and PoN are
  supported only through the `LocusResources` hook (no VCF reader here); that branch is untested against GATK.
* `ActivityProfile` HIGH_QUALITY_SOFT_CLIPS state type is not ported (Mutect2 never produces it).
* LIBS-level downsampling (`LevelingDownsampler`) is not ported (AssemblyRegionIterator passes `DownsamplingMethod.NONE`).
* Sequence dictionaries of all BAMs must be identical (htsjdk can merge differing dictionaries).
* Interval merging: `-L` intervals are sorted and overlapping/abutting ones merged (GATK default
  `--interval-merging-rule ALL`); `--interval-padding`, `-XL`, interval files are the caller's business.
* BAM only (CRAM would need the reference wired into htslib); reference must be an uncompressed FASTA with `.fai`;
  one whole contig (bytes) is held in memory per shard.
* Multi-interval BAM queries are done as sequential htslib fetches with "start <= previous interval end" de-duplication
  instead of htsjdk's single multi-interval query; identical for mapped reads (verified on multi-interval runs).
* Malformed reads that make GATK throw (cigar starting/ending with a deletion in LIBS, read group missing from the
  header) : the former cannot pass `GoodCigarReadFilter`; the latter yields an `Err`.
* The MutectDownsampler "read without assigned position" branch is moot (unmapped reads never pass the filters).
* HashMap iteration order: only `splitReadsBySample(...).values()` in `cleanOverlappingReadPairs`; the result is
  order independent (pairs never span samples; each adjustment is a `min`), we iterate samples in index order.
* `PalindromeArtifactClipReadTransformer`: the general `CigarUtils.clipCigar`/`CigarBuilder` machinery is replaced by
  "turn the leading/trailing S or I element into H", which is what it reduces to for reads that passed
  `GoodCigarReadFilter` (unit-tested only on a synthetic case; exercised implicitly by the end-to-end read dumps).

## Testing

Unit tests (`cargo test -p m2-active`): Java-derived ground truth for `java.util.Random` (50 draws),
`java.util.PriorityQueue` poll order, `MathUtils.digamma` (1..299), `Mutect2Engine.logLikelihoodRatio`
(3000 random cases, all bit-identical), band-pass kernel (bit-identical to `BandPassActivityProfile.getKernel()`),
`CigarUtils.isGood` (19 cigars), RG collision renaming, region tiling, palindrome clip, `Traversal: Send`.
`tests/dream_regions.rs` re-checks regions + callable count for the four DREAM pairs against the GATK outputs in
`/home/user/bench/gatk` (skips if the files are missing).

End-to-end against real GATK 4.6.1.0 (chr20 unless noted):

* **Regions**: `m2_regions --igv` output is byte-identical to GATK's `--assembly-region-out` for all four DREAM
  tumor/normal pairs (210212 / 210246 / 210674 / 211123 regions; 101 / 131 / 486 / 856 active) and for pair 1
  tumor-only (210268 regions, 148 active; GATK reference generated with the jar). `callable` equals the `.stats`
  value in every run (83277, 99850, 385298, 671115; tumor-only 76517). Read filter summaries equal GATK's log.
* **Reads per region**: a small Java tool (`DumpM2Regions extends AssemblyRegionWalker`, same overrides as
  `Mutect2`, delegating to a real `Mutect2Engine`; it runs `callRegion` and then dumps, for the region's original
  read list, name / flags / start / cigar / base quals / BI / BD) was run next to `m2_regions --dump-reads`.
  The dumps are byte-identical (same reads, same order, same qualities) for:
  pairs 1-4 T/N whole chr20 (101933, 159667, 576925, 841327 region-reads);
  pair 1 tumor-only; pair 4 with `--max-reads-per-alignment-start 2` (20395 reads downsampled), pair 3 with 5
  (397 downsampled) - these exercise the RNG path, the default of 50 never triggers on these BAMs;
  multi-interval runs (9 intervals incl. abutting / single-base / overlapping ones on pair 4; tumor-only pair 3 with
  downsampling; pair 2 with `-L 20:1-20000000 -L 21`, i.e. two contigs).
  The Java source of the dump tool is kept in the scratch directory only (not part of the crate).

Unverified: germline-resource / PoN hook; BAMs with `=`/`X`/`N`/`P` cigar operators, BI/BD/OA/XM tags, reads
without RG, unmapped-but-placed mates filtered by anything other than MAPQ; whole-genome runs over many contigs
(only 20 + 21 tested); strides > 1 and `--max-suspicious-reads-per-alignment-start > 0`.

## Performance

Wall time of `m2_regions` (release build, single thread, whole chr20 = 63 Mbp, includes loading the contig and
writing the TSV): pair 1 ~0.5 s (48k reads), pair 2 ~0.6 s (71k), pair 3 ~1.4 s (268k), pair 4 ~2.1 s (343k reads);
GATK needs 15-60 s for the whole Mutect2 run. Memory is bounded: at most ~1200 reads were alive at any time.
Hot spots fixed: per-locus work on empty loci (bulk skip, 63M iterations -> ~0.5M), reference normalisation
(table + line chunks), aux tag lookup (one pass), pileup vector growth, LLR shortcut for loci without alt evidence.
Remaining profile (callgrind, pair 4): ~20% BGZF inflate/crc, ~15% record conversion + allocation,
~25% locus iterator stepping, ~15% `isActive` pileup scan, ~6% activity profile, rest region read cloning and
overlap cleaning.
