# m2-tools: the tools around Mutect2

Ports of the GATK 4.6.1.0 tools that surround `Mutect2` in the somatic workflow. Each is a subcommand of
`mutect2-rs` (`crates/mutect2-rs/src/tools_cmd.rs`) with GATK's argument names; `mutect2-rs <Tool> --help`
lists them.

| subcommand | module | GATK class |
|---|---|---|
| `GetPileupSummaries` | `get_pileup_summaries.rs`, `locus.rs` | `tools.walkers.contamination.GetPileupSummaries` |
| `GatherPileupSummaries` | `pileup_summary.rs` | `GatherPileupSummaries` |
| `CalculateContamination` | `contamination.rs`, `segmenter.rs`, `commons.rs` | `CalculateContamination`, `ContaminationModel`, `ContaminationSegmenter`, `KernelSegmenter`, `PersistenceOptimizer` |
| `CollectF1R2Counts` | `walkers.rs` (+ `m2-active/src/f1r2_standalone.rs`) | `tools.walkers.readorientation.CollectF1R2Counts` |
| `GetNormalArtifactData`, `GatherNormalArtifactData` | `walkers.rs` | `tools.walkers.mutect.GetNormalArtifactData`, `GatherNormalArtifactData` |
| `MergeMutectStats` | `walkers.rs` | `MergeMutectStats` |
| `CreateSomaticPanelOfNormals` | `pon.rs` | `CreateSomaticPanelOfNormals` |
| `IndexFeatureFile` (block-gzipped VCF only) | `vcf_index.rs` | `IndexFeatureFile` / htsjdk `TabixIndexCreator` |
| `ComposeSTRTableFile` | `compose_str_table.rs`, `str_table.rs` | `tools.dragstr.ComposeSTRTableFile`, `STRTableFileBuilder`, `STRTableFile`, `STRDecimationTable`, `DragstrLocus`, `utils.BinaryTableIndex`, `utils.ZipUtils` |
| `CalibrateDragstrModel` | `calibrate_dragstr.rs`, `str_table.rs` (+ `m2-likelihood/src/dragstr.rs` for the parameter file) | `tools.dragstr.CalibrateDragstrModel`, `DragstrLocusCase(s)`, `StratifiedDragstrLocusCases`, `DragstrParametersEstimator`, `DragstrHyperParameters`, `DragstrParams`, `utils.dragstr.DoubleSequence` |

`LearnReadOrientationModel` and `FilterMutectCalls` live in `m2-filter`. One change there: an F1R2 archive collected
with a `--f1r2-max-depth` other than LearnReadOrientationModel's `--max-depth` was rejected; GATK accepts it (missing
bins count as empty, extra bins only enter the example counts), and so does the port now, with identical priors in
both directions.
`vcf_index.rs` also holds the output plumbing used by the caller and FilterMutectCalls
(`crates/mutect2-rs/src/out_cmd.rs`): BGZF output, `.tbi`, `.md5`, `--sites-only-vcf-output`, `assembly=`.

## How the pieces map to GATK

### Locus walker (`locus.rs`)
`LocusWalker` + `LocusIteratorByState` + `ReadStateManager` + `PerSampleReadStateManager`:

* one `AlignmentStateMachine` per read (`State::step_forward_on_genome`); a pileup holds deletions
  (`includeDeletions`), skips `N`, and drops bases inside the adaptor (`ReadUtils.isBaseInsideAdaptor`);
* samples are visited in the iteration order of GATK's `HashSet<String>` of sample names
  (`m2_likelihood::java_hash::java_grouping_by_order`);
* `--max-depth-per-sample N`: a `ReservoirDownsampler` per sample over the reads of one alignment start
  (`java.util.Random(47382911)`, shared by all samples as in GATK), then the `LevelingDownsampler` over the
  alignment-start groups (`Well19937c(47382911)`, `nextPermutation`). Both generators are bit-exact ports.
* reads are fetched for the traversal intervals (intervals closer than 20 kb are fetched together) and
  kept if they overlap an interval; a read with the unmapped flag counts as one base, as in htsjdk. This
  makes the "reads filtered" log counts equal to GATK's.

### GetPileupSummaries
Read filters in GATK's order: `MappingQualityAvailable`, `MappingQualityNotZero`, `Mapped`,
`NotSecondaryAlignment`, `NotDuplicate`, `PassesVendorQualityCheck`, `NonZeroReferenceLengthAlignment`,
`MateOnSameContigOrNoMappedMate`, `GoodCigar`, `Wellformed`, `MappingQuality(--minimum-mapping-quality 50)`.
`-DF` disables one, `--disable-tool-default-read-filters` all (except the engine's `Wellformed`).
Any other read-filter argument (`-RF`, `-XRF`, the arguments of the filters, `-DF` of a filter that is not a
default) sends the reads through the configurable chain of `m2_active::read_filters`
(`ReadFilterChain::resolve_for` with the eleven filters above as the tool defaults), with GATK's validation
messages and per-filter counts. Compared with GATK: 14 runs on HCC1143 and NA12878 (enabled, inverted,
disabled, `--disable-tool-default-read-filters`, interval, JEXL, strand, read-length and mapping-quality
filters): 11 with identical tables and filter summaries, 3 with the same error.
A site is used when its record is the first one overlapping the locus (`FeatureContext.getValues().get(0)`),
is a biallelic SNP, and `min-af <= AF <= max-af`. No base-quality filter (GATK has none here).
`-V` must have an `AF` INFO header line (GATK refuses the file otherwise). `-L` accepts interval strings,
`.list` / `.intervals` / `.interval_list` / `.bed` files and VCFs.

### CalculateContamination
Literal port, including the numerics that decide the output bit for bit:

* `KernelSegmenter` with the Nyström approximation: `java.util.Random(1216)` subsample, kernel matrix, the
  commons-math **3.5** `SingularValueDecomposition` (the version GATK bundles; `commons.rs`), window costs,
  `PersistenceOptimizer`, backward selection of changepoints;
* `ContaminationModel`: `Percentile` (LEGACY), `Mean` (two-pass), `BrentOptimizer` via
  `OptimizationUtils.max`, `DoubleStream.sum` (Kahan), `Collections.max` tie rules, and the iteration order
  of `Collectors.groupingBy` hash maps over contigs.
* `--low-coverage-ratio-threshold` and `--high-coverage-ratio-threshold`: in GATK 4.6.1.0 these fields are
  `private final double x = DEFAULT;`, i.e. compile-time constants. The argument parser sets them by
  reflection but the compiled code keeps using 0.5 and 3.0, so **GATK ignores both arguments**. The port does
  the same (verified: GATK's output with `0.2 / 2.0` equals its default output) and prints a warning;
  `--apply-coverage-ratio-thresholds` (not a GATK argument) makes the values take effect.

### CollectF1R2Counts
Read-filter arguments (here and in GetNormalArtifactData) are those of Mutect2: `ToolReadFilters::extract`
takes them out of the command line; a changed mapping-quality bound stays on the fast filter path, anything
else builds the chain with Mutect2's twelve default filters. 7 runs compared with GATK: 5 identical
(archives, tables), 1 with the same error, 1 where GATK crashes (`--disable-tool-default-read-filters`).

The locus walker above with Mutect2's standard read filters, feeding the existing `F1R2CountsCollector`
port of `m2-active` through `m2_active::f1r2_standalone::StandaloneF1r2` (all samples are collected, as
in the tool). Output: the `.tar.gz` of `<sample>.ref_histogram`, `<sample>.alt_histogram`,
`<sample>.alt_table`.

### GetNormalArtifactData
Same walker and filters. Per locus: counts of non-reference A/C/G/T, "before insertion" and "before deletion
start" per tumor and normal; the first maximum of the normal counts picks the allele; the record is kept
with probability `max(1 - tumorPValue, 0.05)` drawn from `java.util.Random(47382911)`
(`Utils.getRandomGenerator()`), exactly in GATK's order of draws.

`--max-depth-per-sample` (stage 8): in GATK the `ReservoirDownsampler`s of the locus iterator draw from the same
global generator as the tool, so the two sequences of draws are interleaved (`LocusWalker::walk_with_apply`,
which hands the walker's generator to the tool's callback):

* without `-L`/`-XL` the locus iterator is consumed directly: the reads starting at locus k are downsampled,
  then `apply(k)` draws;
* with `-L` or `-XL` GATK wraps the iterator in `IntervalOverlappingIterator`, which fetches the next
  overlapping locus before it hands out the current one: the downsampling draws for locus k+1 come before the
  draw of `apply(k)`.

Compared with GATK: DREAM 1 without intervals at depths 5, 15 and 40 and with `-XL 21`; DREAM 4 `-L` at 20 and
50; HCC1143 `-L` x2 at 30 and `-L -XL -ip` at 100; three runs on the test fixture (161 to 973 rows each). All
tables identical.

### CreateSomaticPanelOfNormals
Reads **one multi-sample VCF** (`-V`, plain or gzip). Germline probability, artifact beta-binomial
(`ARTIFACT_ALPHA 1`, `ARTIFACT_BETA 7`, prior 0.001), `fitBeta` through `OptimizationUtils.max`, `FRACTION`
and `BETA` INFO fields, htsjdk number formatting, header with `##normal_sample` lines and the `##contig`
lines of the input. Like htsjdk, an `AD` with a missing element (`10,.,6`) counts as no `AD`, and a site
with more than two alleles counts every genotype (also no-calls) as a variant genotype.

*(Superseded in stage 11: `-V gendb://...` is read and `GenomicsDBImport` is a subcommand, see `crates/m2-gdb/NOTES.md`.)*
At the time of this stage GenomicsDB workspaces were not read. In the GATK workflow the
workspace can be exported with `gatk SelectVariants -V gendb://ws -O normals.vcf`; GATK's panel from the
workspace and from that export are identical in all three test panels. Merging single-sample VCFs the way
GenomicsDBImport does (spanning-deletion `*` records, `.` in `AD` of other samples' alleles) is not ported.
`-L`, `-XL`, the paddings and both interval rules restrict the traversal to the variants overlapping the
intervals, as for any GATK `VariantWalker`; the dictionary is that of the VCF header, else of `-R`
(4 runs compared with GATK, identical; GATK needs an index for `-V` then, the port does not).

### Output plumbing (`vcf_index.rs`)
* `-O x.vcf.gz` / `.bgz`: BGZF with htsjdk's block size (65498 input bytes) and the EOF marker. The
  compressed bytes differ from GATK's (different deflater); the decompressed content is what is compared.
* `.tbi`: built from the finished file (`TabixIndexCreator` semantics: VCF format, bins of the UCSC scheme,
  adjacent chunks of a bin merged, 16 kb linear index with gaps filled from the left, no unplaced count).
  Run on GATK's own `.vcf.gz` files the port's index is byte-identical (after decompression) to GATK's `.tbi`.
* *(Superseded in stage 8: an uncompressed `.vcf` now gets its Tribble `.idx`, see "Tribble index" below.)* At the
  time of this stage an uncompressed `.vcf` got no `.idx`. GATK reads unindexed VCFs when it traverses
  them whole (`FilterMutectCalls -V`), but needs an index for resources queried by interval
  (`--germline-resource`, `--panel-of-normals`, `-L file.vcf`): use `.vcf.gz` outputs for those, or
  `gatk IndexFeatureFile`.
* `--create-output-variant-md5`, `--create-output-bam-md5`: `<file>.md5` with the 32 hex digits, no newline.
* `--sites-only-vcf-output`: eight columns; all `##` lines are kept, as htsjdk does.
* `##contig=<ID=..,length=..,assembly=..>`: `assembly` is the `AS` tag of the reads' `@SQ` lines. With it,
  the complete headers of Mutect2 and FilterMutectCalls outputs equal GATK's except for the command-line
  lines (`##GATKCommandLine` there, `##Mutect2RsCommandLine` here).

## Verification against GATK 4.6.1.0

"Identical" means byte-identical files unless noted. Data: HCC1143 tumor/normal exome and NA12878 exome
and genome (chr20+21, b37), the four DREAM-derived tumor/normal pairs, sites from the Broad
`small_exac_common_3.vcf` (2232 biallelic SNPs on 20/21) and from `very-small-gnomad.vcf`.

| tool | compared | result |
|---|---|---|
| GetPileupSummaries | 18 runs: 4 BAMs x 2 site sets, AF ranges, `--max-depth-per-sample` 7/20/100, `-L/-XL/-ip`, `-DF`, MQ threshold; 3 contaminated mixes (48-2099 rows) | tables identical; per-filter read counts identical |
| CalculateContamination | 22 real cases (single and `-matched`, 1-3 segments) + 36 synthetic tables of 60-9600 sites on up to 24 contigs with LoH segments and 0-20 % contamination (3-24 segments) | contamination and segmentation tables identical, 58/58 |
| GatherPileupSummaries | 4 parts out of order, one empty | identical |
| CollectF1R2Counts | 5 runs (single sample, two samples, options incl. `--max-depth-per-sample`) | `alt_table`, `ref_histogram` identical; `alt_histogram` identical up to the column order (GATK's is a `HashMap` order of an htsjdk `MetricsFile`; LearnReadOrientationModel does not depend on it) |
| LearnReadOrientationModel | several `-I` with different depths; two-sample input | priors identical |
| GetNormalArtifactData | 3 runs (940-4965 rows), `--error-prob` | identical |
| GatherNormalArtifactData, MergeMutectStats | | identical |
| Mutect2 `--max-mnp-distance 0` | 11 single-sample runs (83-1260 records) | records and stats identical |
| CreateSomaticPanelOfNormals | 3 panels (4, 8 and 3 samples; 6-2620 output records) x 6 option sets (`--min-sample-count` 1/2/3, two germline resources, `--max-germline-probability`, `.vcf.gz`) | whole files identical except the command-line header line |
| output plumbing | sites-only, `.vcf.gz`, md5 for Mutect2 and FilterMutectCalls | whole files identical except command lines; `.tbi` see above |
| whole workflow, HCC1143 T/N | Mutect2 `--f1r2-tar-gz` -> LearnReadOrientationModel -> GetPileupSummaries (T, N) -> CalculateContamination `-matched --tumor-segmentation` -> FilterMutectCalls with all three inputs, all-Rust against all-GATK | every intermediate and the filtered VCF (249 records, 23 PASS) and `filteringStats.tsv` identical |

Contamination realism: NA12878 exome reads mixed with HCC1143-normal reads at 2 / 5 / 10 % of the depth at
the common sites. Both programs give the same numbers: 2.0 %, 3.7 %, 5.9 % (+-0.5 to 1.1). The read share of
the contaminant at the informative (hom-alt) sites, where the two capture kits differ in coverage, is 1.0 /
3.0 / 5.6 %, so the estimates follow the real admixture; chr20+21 alone give only about a dozen such sites.

## Not ported / not verified

* *(Ported in stage 11, `crates/m2-gdb`.)* GenomicsDB input, and GenomicsDBImport-style merging, for the panel of normals.
* `CalculateContamination`: only tables of one sample per file (what GetPileupSummaries writes).
* GetPileupSummaries on several samples in one run agrees with GATK in the case tested (two BAMs); the
  table carries the first sample name of the header as in GATK.
* tar members of `--f1r2-tar-gz` are written in name order; GATK writes them in directory-listing order.
* CRAM input was compared with GATK on the small fixture only (GetPileupSummaries, CollectF1R2Counts; GATK 4.6.1.0
  reads CRAM 3.0, not 3.1).

## Tests

`crates/mutect2-rs/tests/tools.rs` runs the subcommands on the fixtures in `tests/data` (GATK 4.6.1.0
outputs, about 1 MB in total) and asserts byte equality; the BAMs and the reference are the ones of
`crates/mutect2-rs/tests/data`. Unit tests: `vcf_index.rs`.

## Tribble index (`src/tribble_index.rs`, stage 8)

What htsjdk writes next to an uncompressed VCF (`IndexingVariantContextWriter` with
`DynamicIndexCreator(FOR_SEEK_TIME)`), built here from the finished file:

* both candidate indexes are kept in mind and the cheaper one is written: linear (2,000-base bins, score
  `2000 * density * ceil(longest / 2000)`) against the interval tree (75 features per interval, score 75); the
  smaller score wins, a file without features gets the interval tree;
* the linear index is `optimize()`d as in htsjdk (bins doubled while the fullest bin holds at most 100 features,
  up to 1,024,000 bases); the interval tree is written in pre-order of htsjdk's red-black tree, which is
  reproduced with its insertion and rotation rules;
* properties in htsjdk's order: `DICT:<contig>` = length for the sequence dictionary, then
  `FEATURE_LENGTH_MEAN`, `FEATURE_LENGTH_STD_DEV`, `MEAN_FEATURE_VARIANCE`, `FEATURE_COUNT` (Java's
  `Double.toString`);
* the header stores `path.toUri()` of the VCF (percent-encoded as Java does), its size and its modification
  time in milliseconds, all read after the VCF is closed.

Which dictionary: the tool's `getBestAvailableSequenceDictionary()`. For Mutect2 that is
`--sequence-dictionary`, else the reference (while the `##contig` lines of the VCF come from the reads); for the
variant walkers (FilterMutectCalls, FilterAlignmentArtifacts, CreateSomaticPanelOfNormals, the mitochondria
filters) the dictionary of the input VCF, else the reference; without any dictionary no index is written, as in
GATK. `--create-output-variant-index false` switches it off.

`IndexFeatureFile` on an uncompressed VCF: the same dynamic choice without the dictionary properties; a name
ending in `.g.vcf` gets a linear index with 128,000-base bins (`IndexFeatureFile.createAppropriateIndexInMemory`).

How it was compared with GATK 4.6.1.0:

* the index was computed in place for every GATK-written `*.vcf.idx` left by the earlier stages (same path, size
  and time stamp, so the bytes must be equal): 1,790 of 1,831 identical as on-the-fly indexes (1,511 linear, 279
  interval tree, 1.5 million features; 432 of the files had been moved after GATK wrote them, there the path and
  time stamp were not compared), 39 of the other 41 identical as `IndexFeatureFile` indexes, and the last 2 are
  `IndexFeatureFile` indexes of files that were moved (equal apart from the path and time stamp);
* end to end, GATK and the port run with the same arguments, the two indexes compared field by field with the
  file offsets shifted by the difference of the header lengths: Mutect2 (tumor-normal, GVCF, BP_RESOLUTION, no
  records, `-O` without a VCF extension, `--sequence-dictionary`, index off), FilterMutectCalls,
  FilterAlignmentArtifacts, CreateSomaticPanelOfNormals (2), NuMTFilterTool and MTLowHeteroplasmyFilterTool with
  and without `##contig` lines and `-R`: 18 runs, all equivalent;
* `IndexFeatureFile` on 6 files (sparse, dense, `.g.vcf`, no records): identical bytes;
* paths with spaces and `+ % ~ [ ] { } ^ | & = ; , @ $ ! ' ( ) *`, `.` and `..` components and a symlinked
  directory give the same URI as Java. Non-ASCII names could not be compared (GATK refuses them in this locale).

Not the same as GATK: when a tool fails after it opened its output (for example FilterMutectCalls without the
stats file), GATK leaves a header-only VCF with its index behind; the port leaves nothing.

## DRAGstr tools (`compose_str_table.rs`, `calibrate_dragstr.rs`, `str_table.rs`, stage 9)

The two tools that make the file `--dragstr-params-path` reads. Neither uses a random generator: the sites are
sampled with counters and bit masks, the model is fitted by an exhaustive grid search, so the outputs can be
compared with GATK's exactly.

### ComposeSTRTableFile

* At every position the STR is the unit of 1 to `--max-period` bases with the most repeats when extended both
  ways over the contig (ties: the shorter unit); the next position looked at is the one after that STR's end
  (`findBestPeriodRepeatCombination`). Bases compare without case, only A, C, G and T can be in a unit, IUPAC
  codes and N match nothing. The sites of a contig are therefore not strictly sorted by start (an STR can start
  before the previous one), and the files keep GATK's order.
* Sampling: one counter per contig, period and repeat count (capped at `--max-repeats`), starting at the contig
  index (a Java `int`), and the site is kept when the counter's low bits are zero for as many bits as the
  decimation table says (`STRDecimationTable`: `DEFAULT`, `NONE` or a matrix file, parsed with Java's
  `split("\\s+")` rules). The counter value is stored with the site as its mask; CalibrateDragstrModel
  down-samples further with it.
* The zip: `sites.bin` (23 bytes per site, big-endian: contig index, start, period, length, mask), `sites.idx`
  (an entry at the first site of each contig and then every 64 KiB), `summary.txt`, `reference.dict` (`@HD VN:1.6`
  and the `@SQ` lines of the reference's `.dict`), `decimation.txt`, and `sites.txt` with
  `--generate-sites-text-output`. It is written like `java.util.zip.ZipOutputStream` writes streams (deflate,
  data descriptors, Zip64 above 4 GiB), entries in the order GATK's had on ext4.
* **The zip file is not byte-identical to GATK's and cannot be:** the entries carry the time of the run, the
  deflate streams come from another zlib, and `summary.txt` has the command line. Every entry's uncompressed
  content is identical except that one `# commandLine = ` line, which names the program (`mutect2-rs
  ComposeSTRTableFile ...`). GATK lists the entries in directory order (`File.listFiles()`), which depends on
  the file system; the table published by the Broad has another order than GATK gave here.
* The whole contig is read at once (`--reference-sequence-buffer-size` is accepted without effect); memory is
  the length of the longest contig. Without a `.dict` next to the FASTA the tool warns and writes `reference.dict`
  from the FASTA index, where GATK stops. `--sequence-dictionary` is accepted when it lists the contigs of the
  reference (its `@SQ` lines are then the ones written); another dictionary is refused.

### CalibrateDragstrModel

* Reads come straight from the alignment files, not through the engine's read filters: unmapped, secondary and
  failed reads and reads without reference length are dropped, nothing else (`-RF`, `-DF` and the filter
  arguments are accepted and do nothing; two GATK runs with them gave GATK's unfiltered result). The `XQ` tag
  replaces the mapping quality when present (DRAGEN).
* Per site of the table: the reads that span the STR plus `--pileup-padding` on both sides (cut at the contig
  ends) give the depth, the number of insertions and deletions in or next to the repeat, the lowest mapping
  quality and the supplementary count. The reads are buffered as GATK does (read up to the first read that starts
  after the site, forget those that end before it); the buffer is kept sorted by start, so one site costs the
  reads near it and not the whole buffer (the first cut scanned all of it: minutes on an exome).
* **Equivalent-read sets, a GATK quirk that is reproduced.** GATK's buffer keeps, per start and end, a map from
  `EquivalentReadSet.hashCode(read)` to a set of reads, and joins a read to the set of its hash without
  comparing it (`belongs` is never called). The hash is `31 * (Boolean.hashCode(supplementary) + mq) +
  cigar.hashCode()`, and `Boolean.hashCode` is 1231 / 1237, so a supplementary read of mapping quality q + 6 and
  a primary read of quality q with the same CIGAR, start and end are one set, counted with the flag, quality and
  CIGAR of the set's example read. The example is the newest read while the node has one set (the merge function
  copies the new read's map and adds the old count to it) and the first read once it has several. On deep decoy
  contigs this changes supplementary counts (4 of 6,938,356 sites in the hg38 HCC1143 run) and can change the
  lowest mapping quality. The port does the same, set for set. `CigarOperator.hashCode()` is an identity hash
  that changes between JVM runs; fixed 31-bit numbers stand in for it, which is exact for CIGARs with the same
  operators (the operator hashes cancel) and as (un)likely to collide as GATK itself, 1 in 2^31 per pair, for
  CIGARs with different operators.
* Several `-I`: the reads are merged like htsjdk's `MergingSamRecordIterator` (start, strand, name, flags,
  mapping quality, mate, insert size), because the order within one start decides the example of a set.
* Per period and repeat count: down-sample to `--down-sample-size` with the mask bits, then keep the sites with
  `--minimum-depth` and `--sampling-min-mq`. Too few sites in any of the combinations of
  `MINIMUM_CASES_BY_PERIOD_AND_LENGTH`: the default parameters (`DragstrParams.DEFAULT`) are written with
  `estimatedOrDefaults = defaults`, unless `--force-estimation`.
* The estimator is a literal port (`DragstrParametersEstimator`): the grids of `--gp-values`, `--api-values`,
  `--gop-values`, the likelihood summed over the sites in their order, the grouping of neighbouring repeat counts
  until `--min-loci-count`, the monotonicity pass with `--api-mono-threshold`. The likelihood of a site depends
  only on its depth and indel count, so those are computed once per distinct pair and added in site order; the
  result is the same double GATK gets. Java's `Math.log10`, `pow`, `log1p` and `exp` come from `m2_filter::jmath`.
* Sequential run: one interval per contig of the reference (or the `-L` intervals). `--parallel` or `--threads`
  above 1: the intervals are cut into shards of `--shard-size` as GATK does, and the per-shard results are
  concatenated in the order GATK's fork-join reduction produces (`InterleavingListSpliterator`: odd elements
  before even ones, recursively, with the split depth of a pool of `min(threads, shards)`); that order decides
  which sites sum first. Shards also lose the few sites whose start lies before the previous site of another
  shard; the port loses the same ones (1,914,109 of 1,914,236 with 100-base shards, as GATK).
* `--debug-sites-output` writes the fate of every site. In a parallel run GATK writes the `downsampled-out` lines
  from a hash set, in no stable order; the port writes them in table order. The `used` and `skipped` lines are in
  GATK's order.
* A table whose periods exceed `--max-period` is an error (GATK: `ArrayIndexOutOfBoundsException`); inputs of
  more than one sample are refused with GATK's message.
* Not supported: a `--sequence-dictionary` other than the reference's. A STR table at a remote path
  (`gs://` ...) is copied to the temporary directory first (checked with the Broad's public hg38 table).

### Verification against GATK 4.6.1.0

Comparisons leave out the `commandLine` line of `summary.txt` and of the parameter file. Scripts were kept in the
session scratch directory, not in the repository; the commands are of the form shown in
`tests/data/dragstr/gen.sh.txt`.

ComposeSTRTableFile, every entry of the zip identical (12 of 12):

| reference | arguments | sites written |
|---|---|--:|
| b37 chr20+21 | defaults | 220,389 |
| b37 chr20+21 | `--decimation` file (light) | 2,956,311 |
| b37 chr20+21 | `--decimation` file with comments and mixed white space, `--max-period 10 --max-repeats 30` | 102,676 |
| b37 chr20+21 | `--decimation NONE`, two `-L`, `--generate-sites-text-output` | 1,914,236 |
| b37 chr20+21 | `--max-period 3 --max-repeats 5 -L 20` | 105,407 |
| b37 chr20+21 | `--max-period 20 --max-repeats 100 --decimation none -L 21` | 19,071,314 |
| b37 chr20+21 | `--max-period 1 --max-repeats 1`, abutting `-L`, `-imr OVERLAPPING_ONLY` | 2,856 |
| b37 chr20+21 | overlapping `-L`, `-XL`, `-ip 50` | 1,123 |
| hg38 chr20+21 | defaults | 238,240 |
| hg38, all 3,366 contigs (`.fasta.gz`) | `--decimation NONE`, `-L` on chr17, chr6 and an alt contig | 11,358,735 |
| b37 with decoy (`.fasta.gz`) | `--decimation NONE -L 20:1-8000000 -L MT` | 4,365,112 |
| hg38, all 3,366 contigs (`.fasta.gz`) | defaults: the whole genome | 6,938,356 |

The whole-genome table also has the same entries, byte for byte, as the hg38 table the Broad publishes
(`gs://gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.str`, made in 2020).

CalibrateDragstrModel, parameter file identical and `--debug-sites-output` byte-identical (45 of 45 sequential
runs; 220,389 to 11,358,735 sites each): NA12878 WGS, NA12878 exome, HCC1143 tumor and normal, DREAM tumors 1, 3,
4 and normals 2, 4 on b37 chr20+21 with the default, light, heavy and undecimated tables; hg38 HCC1143 tumor and
normal slices, an hg38 NA12878 BAM, a 1000 Genomes exome slice, K-562 and a DRAGEN example BAM on the full
references; with and without `--force-estimation` (35 runs estimate, 10 write the defaults); `-L` / `-XL` / `-ip`; `--down-sample-size 512`; other grids (`--gp-values`,
`--api-values`, `--gop-values`, `--het-to-hom-ratio`, `--min-loci-count`, `--api-mono-threshold`);
`--pileup-padding`, `--sampling-min-mq`, `-md`; `--max-period` / `--max-repeats` with the matching table; CRAM
input; two `-I` (one sample in two files, and one BAM split at random into two, in both orders); reads with `XQ`
tags (added to a DREAM BAM: 21,922 sites change, as in GATK); a BAM with the full hg38 dictionary on a two-contig
reference and table.

Parallel runs (9 of 9): `--threads 2`, `4`, `3 --shard-size 250000`, `--parallel`, `--threads 1 --parallel
--shard-size 5000000`, `--threads 4 --shard-size 300000` with `-L`, `--threads 2 --shard-size 100` (35,000
shards), `--threads 4` on hg38 twice. Parameter files identical; `used` and `skipped` lines of the sites file
identical and in the same order; `downsampled-out` lines identical as a set.

Same error in both programs (3): two inputs of different samples (twice), a table with longer periods than
`--max-period`.

End to end (10 of 10): GATK ComposeSTRTableFile, GATK CalibrateDragstrModel, GATK Mutect2 against the three
`mutect2-rs` subcommands in a row. VCF (all lines but the command-line header) and `.stats` identical: NA12878
WGS (465 and 39 records), NA12878 exome (501 and 257), DREAM pair 4 tumor-normal (179), DREAM tumor 1 (69),
HCC1143 tumor-normal (9), HCC1143 tumor-only with a germline resource (95), hg38 HCC1143 tumor-normal on chr17
(19) and tumor-only on chr6 (455); 8 with estimated parameters, 2 with the defaults the tool falls back to.
The parameters matter: on the WGS interval 248 of the 465 records differ from a run without them.

Wall time on 4 cores (GATK 4.6.1.0 with its JVM start-up of about 2 s):

| | GATK | mutect2-rs |
|---|--:|--:|
| ComposeSTRTableFile, b37 chr20+21 (111 Mb) | 9.9 s | 5.3 s |
| ComposeSTRTableFile, hg38 whole genome (3.2 Gb) | 273 s | 159 s |
| CalibrateDragstrModel, NA12878 WGS chr20+21, default table | 4.0 s | 0.6 s |
| CalibrateDragstrModel, HCC1143 tumor chr20+21, default table | 9.4 s | 2.8 s |
| CalibrateDragstrModel, hg38 HCC1143 tumor slice, whole-genome table | 47 s | 10 s |
| CalibrateDragstrModel `--threads 4`, hg38 HCC1143 normal slice, whole-genome table | 43 s | 5 s |

ComposeSTRTableFile is single-threaded in both programs.

### Not done / not verified

* The zip is not byte-identical (see above); its contents are.
* `--sequence-dictionary` with other contigs than the reference's.
* No whole-genome BAM was calibrated (none is available here): the largest inputs are 20+21 at 30-60x and
  slices of hg38. The default table samples few sites on two chromosomes, so most of those runs needed
  `--force-estimation` or a denser table to reach the estimator, as they do in GATK.
* Remote paths: only the STR table was tried remotely (Rust against Rust with the local copy).

Tests: `crates/mutect2-rs/tests/dragstr.rs` (3 tables, 4 calibrations and the chain into Mutect2 on the mini
reference, against the GATK files of `tests/data/dragstr`, 0.5 MB); unit tests in the three modules.

## Workflow tools (stage 10)

The steps of the Broad `mutect2.wdl` and of the mitochondria WDLs (`scripts/mutect2_wdl`, `scripts/mitochondria_m2_wdl`
of GATK 4.6.1.0) that are not Mutect2 tools. Sources: GATK 4.6.1.0, and Picard 3.3.0 / htsjdk 4.1.3 as bundled in
the GATK jar.

| Tool | File | Java |
|---|---|---|
| `SplitIntervals` | `split_intervals.rs` | `SplitIntervals`, `IntervalUtils.scatter*`, Picard `IntervalListScatterer` and its five modes |
| `MergeVcfs` | `merge_vcfs.rs` | Picard `MergeVcfs`, htsjdk `VCFUtils.smartMergeHeaders`, `MergingIterator`, `VariantContextComparator` |
| `VariantFiltration` | `variant_filtration.rs`, `vjexl.rs`, `vcfrt.rs` (the htsjdk VCF round trip) | `VariantFiltration`, `JexlMissingValueTreatment`, htsjdk `JEXLMap`, `VariantContextUtils` |
| `LeftAlignAndTrimVariants` | `left_align.rs` | `LeftAlignAndTrimVariants`, `GATKVariantContextUtils.splitVariantContextToBiallelics` / `splitSomaticVariantContextToBiallelics`, `AlignmentUtils.leftAlignIndels` |
| `SelectVariants` | `select_variants.rs` | `SelectVariants`, `AlleleSubsettingUtils`, `VariantContextUtils.calculateChromosomeCounts` |
| `LiftoverVcf` | `liftover_vcf.rs` | Picard `LiftoverVcf`, `LiftoverUtils`, htsjdk `LiftOver`, `Chain`, `OverlapDetector` |
| `GatherBamFiles`, `SortSam`, `BuildBamIndex` | `sam_tools.rs` | Picard tools of those names, htsjdk `BamFileIoUtils.gatherWithBlockCopying`, `SAMTextHeaderCodec`, `BAMRecordCodec`, `SAMRecordCoordinateComparator`, `SAMRecordQueryNameComparator`, `BAMIndexer`, `BinningIndexBuilder` |
| `GetSampleName` | `mutect2-rs/src/tools_cmd.rs` | `GetSampleName`, `URLEncoder` |

### How the output is made to match

* **VCF round trip.** GATK and Picard decode a record and write it again. The port keeps the genotype columns
  verbatim when htsjdk would (genotypes untouched and the header's sample names sorted), and re-encodes them
  otherwise: FORMAT keys sorted with GT first, trailing missing values trimmed, GQ capped at 99. Alleles are
  upper-cased, QUAL is `%.2f` without a trailing `.00`, filters and INFO keys are sorted. Header lines are written
  in htsjdk's order (`merged_sorted_header`).
* **Picard header order.** `MergeVcfs` and `LiftoverVcf` build the header through `VCFUtils.smartMergeHeaders` and a
  `HashSet`; lines with the same key that are not INFO/FILTER/FORMAT/contig lines (`##source`,
  `##GATKCommandLine`) collapse to one, the first in sorted order.
* **Complete headers.** Picard's writers refuse a key that has no header line (`IllegalStateException: Key X found
  in VariantContext field INFO ... but this key isn't defined in the VCFHeader`); the port stops with the same
  message. GATK's writers do not, and neither does the port for the GATK tools.
* **JEXL.** `vjexl.rs` is an interpreter for the part of JEXL 2 that filter expressions use (list in
  `VariantFiltration --help`). Comparisons follow JEXL's coercions (a string that parses as a number compares as
  a number, integer against floating point, lists compared element-wise where JEXL does). A missing value or a
  failing coercion is "missing" in `VariantFiltration` (`--missing-values-evaluate-as-failing` decides) and a
  user error in `SelectVariants` (`Invalid JEXL expression detected for select-N`), as in GATK.
  Not supported, each refused with an error that names it: `=~` and `!~`, the ternary operator, `empty()` and
  `size()`, bitwise operators, `ALLELES`, the `h` / `b` (BigInteger / BigDecimal) literal suffixes, methods not
  in the list. GATK evaluates `DP > 400h`; the port refuses it.
* **`SelectVariants -select-random-fraction`** uses GATK's seeded generator (`m2-math` `JavaRandom`), so the same
  records are chosen. `--remove-fraction-genotypes` draws from an unseeded generator in GATK and is not ported.
* **`LiftoverVcf`.** One chain has to cover `LIFTOVER_MIN_MATCH` of the reference span, two chains that do make
  the record `NoTarget`. Lifted records that had no filter are written `PASS` (Picard sets an empty filter set);
  a rejected record keeps its filters and gets the reason added. `##reference=file:` carries the path as given,
  made absolute and not normalised. The reference bases are compared in their original case in the left-align
  step, as Picard does. The output is sorted stably by (index of the contig in the target dictionary, position).
  `WRITE_ORIGINAL_ALLELES=true` without `WRITE_ORIGINAL_POSITION=true` fails in Picard (no header line for
  `OriginalAlleles`); the port fails the same way.
* **BAM tools.** A record is copied byte for byte except for what `BAMRecordCodec.encode` recomputes (the bin).
  The header text goes through a port of `SAMTextHeaderCodec` (`@HD` first with `VN` first and the sort order
  set, then `@SQ`, `@RG`, `@PG`, `@CO`; invalid lines dropped as htsjdk drops them under LENIENT). Sorting is
  stable with htsjdk's comparators. `GatherBamFiles` copies BGZF blocks: the first file without its terminator,
  of every other file the rest of the block that holds its first record recompressed and the following blocks
  as they are. The `.bai` writer follows `BAMIndexer` (chunks joined when they touch or lie in the same block,
  the linear index, the metadata pseudo-bin 37450, the count of reads without coordinates). `BuildBamIndex`
  writes `x.bai` into the working directory when no `OUTPUT` is given and demands `SO:coordinate`, as Picard.

### Verification against GATK 4.6.1.0 / Picard 3.3.0

Each run executes the tool from the GATK jar and `mutect2-rs` with the same arguments and compares every output
file: VCFs line by line without the `##...CommandLine` lines, Tribble indexes without the path and time stamp
of the indexed file (and only when the two VCFs have the same size), interval lists and tables byte for byte,
BAMs as the whole uncompressed stream (header text, dictionary, every byte of every record). "Both stop" means
both programs refuse the input with the same cause. The runs were made when each tool was finished; the
fixtures and the workflow runs below were repeated on the final build.

| Tool | Runs | Identical | Both stop | Inputs |
|---|--:|--:|--:|---|
| `SplitIntervals` | 44 | 41 | 3 | all five modes with scatter counts 1, 2, 3, 5 and 12, with and without `-L`, interval lists and the other options of the tool; every file of the output directory compared byte for byte. 17 earlier runs whose outputs were not kept were identical or both-stop as well |
| `MergeVcfs` | 10 | 10 | 0 | scattered Mutect2 shards (the WDL command, plain and `.vcf.gz`), synthetic multi-sample inputs, inputs with different header lines; 4,453 records |
| `VariantFiltration` | 143 | 129 | 14 | the mitochondria WDL command; masks (BED, VCF, extension, `--filter-not-in-mask`), clusters, allele-specific filters, genotype filters, `--set-filtered-genotype-to-no-call`, `--invalidate-previous-filters`, 87 runs over JEXL expressions; chrM and HCC1143 Mutect2 calls and synthetic multi-sample VCFs |
| `LeftAlignAndTrimVariants` | 48 | 44 | 4 | the WDL command; with and without splitting, trimming, `--keep-original-ac`, `--max-indel-length`, `--max-leading-bases`; Mutect2 and germline-style multi-allelic records, synthetic indels in repeats; 16,295 records |
| `SelectVariants` | 73 | 65 | 8 | the three WDL commands (87,992 gnomAD records through `-L`, 2,254 through `-select`), 12 option sets on 2 Mutect2 VCFs, 11 on 3 multi-sample VCFs |
| `LiftoverVcf` | 22 | 19 | 3 | the WDL command (shifted chrM back), two synthetic builds with reverse-strand chains, swapped REF/ALT, straddling indels, missing contigs, every option; 87,992 gnomAD records through a chain (29,819 lifted, 58,173 rejected). Lifted file, reject file and index compared |
| `GatherBamFiles` | 6 | 6 | 0 | 2-4 Mutect2 bamouts, a list file, `CREATE_INDEX`, two copies of a 3.5 MB BAM |
| `SortSam` | 23 | 20 | 3 | coordinate and queryname order, `CREATE_INDEX`, `CREATE_MD5_FILE`; gathered bamouts, chrM BAMs, DREAM BAMs, a 135 MB exome BAM with unmapped reads (1,604,108 records, both orders) |
| `BuildBamIndex` | 9 | 6 | 3 | the same BAMs; index bytes identical to Picard's. Unsorted and queryname-sorted input refused by both |
| `GetSampleName` | 5 | 5 | 0 | one and two BAMs, `-encode` with a sample name that contains a space |

One more `VariantFiltration` run is not in the table: the expression `DP > 400h`, which GATK evaluates and the port
refuses (see JEXL above). The index a sorting tool writes with `CREATE_INDEX=true` was checked in 8 runs by letting
Picard `BuildBamIndex` index the BAM the port wrote: the bytes are the port's index.

**Whole workflows** (`benchmarks/workflows/`): `mutect2_wdl.sh` and `mito_wdl.sh` run the commands of the WDL
tasks in order with one engine, `compare.py` compares every file of the two runs. Ten configurations, 440 files:
340 identical, 20 F1R2 archives equal up to histogram column order, 80 indexes not comparable as bytes in that
run, 0 different. Details and limits (small slices; the whole-genome chrM input is simulated) are in
`benchmarks/workflows/README.md`.

Two things outside this crate changed on the way: `FilterAlignmentArtifacts`, `NuMTFilterTool` and
`MTLowHeteroplasmyFilterTool` now honor `--add-output-vcf-command-line false` (they ignored it), and
`GetSampleName` was added. GATK's two mitochondria tools never write a command-line header line; the port writes
its `##Mutect2RsCommandLine` line by default and none with that argument, which gives GATK's bytes.

### Not ported / not verified (stage 10)

* **SAM tools read and write BAM only.** SAM and CRAM input or output is refused. Records are not validated:
  `VALIDATION_STRINGENCY` is accepted without effect, so where Picard with its default `STRICT` stops at an
  invalid record the port continues as with `LENIENT` (the WDL passes `LENIENT`). `SortSam` sorts in memory
  (about 2.5 times the uncompressed BAM); `SORT_ORDER=duplicate` is not ported. The compressed bytes of an output
  BAM differ from Picard's (another deflate implementation), so `CREATE_MD5_FILE` gives another digest.
* `MergeSamFiles` is not ported: neither WDL calls it (the bamout merge is `GatherBamFiles`, `SortSam`,
  `BuildBamIndex`).
* `SelectVariants`: `--concordance`, `--discordance`, `--mendelian-violation` and `-ped`,
  `--remove-fraction-genotypes`, `--fully-decode`, GenomicsDB input.
* `LeftAlignAndTrimVariants --split-multi-allelics` on records with PLs and a ploidy above 2, or with the `SAC`
  annotation.
* `VariantFiltration` and `SelectVariants`: the JEXL constructs listed above.
* `GatherVcfs` is not ported (the WDLs use `MergeVcfs`).
* The mask of `VariantFiltration` is read without an index; GATK demands one.
* Steps of the mitochondria WDL that are not ported: `PrintReads` (SubsetBamToChrM), `RevertSam`, `SamToFastq`,
  `bwa mem`, `MergeBamAlignment`, `MarkDuplicates`, `CollectWgsMetrics`, `CollectHsMetrics`, haplochecker.
  Of `mutect2.wdl`: Funcotator and its helper tasks. Of `mutect2_pon.wdl`: `GenomicsDBImport`.
* Not verified: `MergeVcfs` and `LiftoverVcf` on BCF; `SplitIntervals` on a reference without a `.dict`
  (GATK reads the `.fai` then).

### Tests (stage 10)

`crates/mutect2-rs/tests/workflow.rs` (8 tests) runs every tool of this stage on the fixtures in
`crates/m2-tools/tests/data/workflow/` (inputs and the outputs of GATK 4.6.1.0 / Picard 3.3.0, about 1 MB) and
asserts equality as in the comparisons above. Unit tests: `vjexl.rs`, `vcfrt.rs`, `liftover_vcf.rs`, `sam_tools.rs`,
`split_intervals.rs`, `merge_vcfs.rs`.
