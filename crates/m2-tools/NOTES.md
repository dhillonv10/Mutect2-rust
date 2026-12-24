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

GenomicsDB workspaces are not read (`-V gendb://...` gives an error that says so). In the GATK workflow the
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
* An uncompressed `.vcf` gets **no Tribble `.idx`** (not ported). GATK reads unindexed VCFs when it traverses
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

* GenomicsDB input, and GenomicsDBImport-style merging, for the panel of normals.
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
