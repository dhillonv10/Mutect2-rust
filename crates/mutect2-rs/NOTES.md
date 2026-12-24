# mutect2-rs (binary) — notes

## Command line (`src/cli.rs`)

All arguments are declared in one table (`SECTIONS`) with GATK's long name, short names, kind and help text;
`--help` is generated from it. Rules:

* `--name value` and `--name=value`; boolean flags take an optional `true` / `false`.
* A list argument given on the command line replaces its default (`--kmer-size 15` means `[15]`), like Barclay.
* `--mitochondria-mode` applies `M2ArgumentCollection.getMitochondriaModeNameValuePairs()` only to arguments that
  were not given explicitly (`ModeArgumentUtils.setArgValues`): `--af-of-alleles-not-in-resource 4e-3`,
  `--tumor-lod-to-emit 0`, `--initial-tumor-lod 0`, `--recover-all-dangling-branches`,
  `--pruning-lod-threshold ln(1e-4)`, `--annotation OriginalAlignment`.
* `-ERC`, `-LODB`, `--bam-output`, `--bam-writer-type`, `-OBI`, `--bamout-java-version` fill `ext::ExtArgs`;
  `--f1r2-tar-gz` (must end in `.tar.gz`) and `--f1r2-median-mq/-min-bq/-max-depth` fill `ActiveParams::f1r2`.
  `--minimum-allele-fraction` is one value (`GenotypingParams::min_af`) used by the genotyper and by the
  reference-confidence model. A leading `Mutect2` token is skipped; `FilterMutectCalls` and
  `LearnReadOrientationModel` as first token are dispatched to `filter_cmd` before this parser runs.
* `GATK_UNSUPPORTED` (arguments of `gatk Mutect2 --help` rejected with "not supported") is empty since
  p3/engine-b: every argument is ported or accepted without effect. Anything else is "unknown argument". A handful of arguments that cannot change the output (`--verbosity`,
  `--tmp-dir`, `--native-pair-hmm-threads`, index/MD5 creation, ...) are accepted and ignored (`NO_EFFECT`).
  A unit test checks that every table entry has a handler; the full GATK argument list was checked against the
  three tables when this was written.
* Values that exist in several parameter structs are set together (`--max-mnp-distance`, `--pcr-snv-qual`,
  `--pcr-indel-qual`, `--phred-scaled-global-read-mismapping-rate`, `--genotype-germline-sites`,
  `--min-base-quality-score`).
* Read filters: `--read-filter`, `--inverted-read-filter`, `--disable-read-filter`,
  `--disable-tool-default-read-filters` and every filter argument are collected in `ReadFilterArgs` and resolved
  by `m2_active::read_filters::ReadFilterChain::resolve` (see `m2-active/NOTES.md`); the default set stays on the
  fast path (`ActiveParams::read_filter_chain == None`).
* Annotations: `-A`, `-G`, `-AX`, `--disable-tool-default-annotations`, `--enable-all-annotations` and the
  annotation arguments are resolved by `m2_genotype::ann_config::AnnotationConfig::resolve` (see
  `m2-genotype/NOTES.md`); the default set (and default + OriginalAlignment) stays on the default path
  (`GenotypingParams::annotations == None`).
* Engine arguments: `--arguments_file` (whitespace-separated tokens, `#` comment lines; expanded before parsing,
  no nesting), `--version`, `--sequence-dictionary` (see below), `--disable-sequence-dictionary-validation`,
  `--interval-set-rule`, `--interval-merging-rule`. `--max-variants-per-shard` and
  `--add-output-vcf-command-line` are acted on by `out_cmd.rs`.
* Accepted without effect (`NO_EFFECT`), with the Java evidence: `--tumor-sample` (`M2ArgumentCollection.tumorSample`
  has no reader; GATK accepts any name, verified), `--lenient` (only relaxes htsjdk's header checks of the output
  writer), `--gatk-config-file` (JVM / engine system properties), `--read-index` (indices are found next to the
  inputs), `--read-validation-stringency` (htsjdk SAM record validation; the port has none to relax),
  `--verbosity`, `--QUIET` (alias of `--quiet`), `--tmp-dir`, `--seconds-between-progress-updates`,
  `--use-jdk-deflater/-inflater`, `--gcs-*`, `--cloud-*`, `--disable-bam-index-caching`, `--showHidden`,
  `--native-pair-hmm-threads`, `--smith-waterman` (all implementations give the same alignments),
  `--add-output-sam-program-record`.
* `GATK_UNSUPPORTED` (rejected with "not supported") is empty since p3/engine-b: flow-based mode, DRAGstr, the
  Mutect3 dataset, `--dirichlet-*` / `--pseudo-count-weight-decay-rate` and the two pileup-detection values that
  were rejected before are ported (last section).
  All 255 names of `gatk Mutect2 --help --showHidden true` are in one of the three tables (checked by script).

## Intervals (`src/intervals.rs`)

Port of `IntervalArgumentCollection.parseIntervals` / `IntervalUtils.loadIntervals`:

* One `-L` / `-XL` argument is a literal (`chr`, `chr:pos`, `chr:start-end`, `chr:start+`, `unmapped`), a feature
  file (`.vcf[.gz]`: start..END / start+len(REF)-1 of each record; `.bed[.gz]`; `.interval_list`), or a GATK
  interval file (`.list`, `.intervals`). Any other existing file and the legacy `a;b` syntax are GATK's errors.
* Per argument: parse, pad (`--interval-padding`; padded lists are sorted and merged with rule ALL, like
  `getIntervalsWithFlanks`), then combine with the previous arguments by `--interval-set-rule` (UNION appends;
  INTERSECTION is the literal two-pointer walk of `mergeListsBySetOperator` over the lists as given; an empty
  result is GATK's "empty intersection" error). Then sort and merge by `--interval-merging-rule`
  (OVERLAPPING_ONLY keeps abutting intervals apart; `ActiveParams::keep_abutting_intervals` stops the traversal
  from merging them again, so each one is its own shard as in GATK). `-XL` is always a union.
* `-L unmapped`: Mutect2 traverses no locus for it. Alone it gives a header-only VCF and `callable 0.0`
  (`ActiveParams::traverse_nothing`); next to other intervals it is ignored. `-XL unmapped` is GATK's error.
* With the default rules, no `-XL` and no padding the parsed `-L` list is passed to the traversal unchanged.
* `--sequence-dictionary`: GATK parses the intervals against the master dictionary (error
  `Badly formed genome unclippedLoc` for an interval outside it), then validates it against the reads (errors: no
  common contig, common contig with another length; skipped by `--disable-sequence-dictionary-validation`). The
  `##contig` lines stay those of the reads (verified). DEVIATION: without `--sequence-dictionary` GATK parses
  intervals against the reference dictionary, the port against the reads' dictionary; the two only differ for a
  contig that is in the BAM header and not in the reference, which GATK rejects and the port fails on later.

## Output sharding and command-line header (`src/out_cmd.rs`)

`--max-variants-per-shard N` (N > 0) is `ShardingVCFWriter`: the output becomes `<base>.shard_NNNNN.vcf.gz`
(block-gzipped, `.tbi` / `.md5` as configured, every shard with the full header, at most N records; `<base>` is
`-O` without `.vcf` / `.vcf.gz` / `.bcf`); no unsharded file remains; the `.stats` name is unchanged. It was
listed as "no effect" before. `--add-output-vcf-command-line false` drops the command-line header line and, as in
GATK, the `##source` line. Both apply to Mutect2 (VCF and GVCF) and FilterMutectCalls and were compared with GATK.

## Engine arguments of FilterMutectCalls / LearnReadOrientationModel (`src/filter_cmd.rs`)

`engine_args` expands `--arguments_file`, answers `--version` and drops the arguments that cannot change these
tools' output (tables `ENGINE_NO_EFFECT`, `WALKER_NO_EFFECT`: logging, temp dir, cloud / htsjdk options, `-I`,
`--read-index`, the whole read-filter plugin - FilterMutectCalls reads no reads; read filter names are still
validated). FilterMutectCalls takes `-L`, `-XL`, paddings and both interval rules: as a `VariantWalker` GATK then
visits only the records overlapping the intervals in both passes, so the records are restricted before
filtering (the learned threshold and the filtering stats change accordingly). The dictionary is the reference's
(`.fai`) when `-R` is given, else the `##contig` lines of the input. `--variant-output-filtering`
(STARTS_IN / ENDS_IN / OVERLAPS / CONTAINED / ANYWHERE) is `IntervalFilteringVcfWriter`: both passes still see
every overlapping record, only the written records are restricted (the output file is rewritten after filtering). GATK needs `-R` and an index for `-L`; the port does not.
The reference is validated against the contig lines of the VCF header as in `GATKTool.validateSequenceDictionaries` (no common contig, or a common contig with another length, is an error; `--disable-sequence-dictionary-validation` turns it off). The other VCF tools (FilterAlignmentArtifacts, the mitochondria filters, CreateSomaticPanelOfNormals) do not make this check.

## Force-calling

`--alleles` records are loaded with `m2_genotype::VcfSites` (plain or gzip VCF, no index needed). Per region the
given events are those of the records overlapping the padded span; see the m2-assembly and m2-genotype notes. The
locus traversal stays parallel with `--alleles` (see m2-active notes).

## One setup, two pipelines

`main.rs::prepare(args, erc, log)` opens the inputs and builds everything both pipelines need from `cli::Args`:
intervals (`-L`/`-XL`/padding), the traversal with the active-region parameters and read filters, the genotyping
context (germline resource, panel of normals, `OriginalAlignment`), the `--alleles` sites, assembly and likelihood
parameters and the extra VCF header lines. The default pipeline (`run`, results collected then written) and the
`-ERC` / `--bam-output` pipeline (`ext::run`, streaming writer) differ only in what they do per region; both call
`assemble_and_trim_given` and `call_mutations_full`. In reference-confidence mode `prepare` applies what
`M2ArgumentCollection.getInitialLogOdds/getEmissionLogOdds` do (both -inf, whatever `--initial-tumor-lod` /
`--tumor-lod-to-emit` say, also in mitochondria mode) and requires a single sample.

## Tests

`tests/features.rs` runs the binary on a ~0.7 MB fixture (`tests/data`) and compares records and `.stats` with
files written by GATK 4.6.1.0 for the same arguments: force-calling (tumor-normal and tumor-only with
`--force-call-filtered-alleles`), mitochondria mode on reads with `OA`/`XM` tags (non-zero `OCM`), and four
combinations of non-default assembly / likelihood / region / genotyping arguments.

## Combined-feature verification (merged binary vs GATK 4.6.1.0)

Records, `.stats`, decoded bamout records + header and F1R2 archive members identical for every run (the only
header difference is the known `##contig` attributes): `--mitochondria-mode -ERC GVCF` (DREAM tumor 1 20:1-6M 442
records, NA12878 WGS 20:9999000-10230000 24260, HCC1143 20:31.0-31.4M 7896, OA-tagged reads 4704) and
`-ERC BP_RESOLUTION` (8503, also `--assembly-region-out`); `--alleles -ERC GVCF` (475; HCC with
`--force-call-filtered-alleles` 7325); `--alleles --bam-output` (116 records / 3333 BAM records; HCC 501 / 13344);
`--mitochondria-mode --bam-output` (68 / 2258; WGS 638 / 53879); CRAM 3.0 `--bam-output` (22 / 1563) and CRAM
`-ERC GVCF` (1643); `--f1r2-tar-gz` with `--alleles` (116) and with `-ERC GVCF` (444); `-XL`, two `--kmer-size`,
`--tumor-lod-to-emit` with GVCF (369) and with bamout (21 / 1479); six assembly/likelihood flags with GVCF + bamout
(11793 / 23119); CRAM + mitochondria + `--alleles` + GVCF + bamout + F1R2 + germline resource in one run
(482 / 2130). Full chains Mutect2 `--f1r2-tar-gz` -> LearnReadOrientationModel -> FilterMutectCalls
`-ob-priors`: DREAM pair 4 (525 records, 494 PASS) and HCC1143 T/N chr20+21 (249, 27 PASS), priors, filtered VCF
and filteringStats identical; mitochondria chain (Mutect2 and FilterMutectCalls `--mitochondria-mode`): NA12878
1453 records, HCC 1745.

Bamout of CRAM input: htslib regenerates the MD/NM tags samtools drops when writing CRAM, htsjdk does not; the
aux reader therefore runs with `CRAM_OPT_DECODE_MD` off (and gets the reference passed explicitly).

## Advanced assembly / likelihood arguments and debug outputs (p3/graph)

* The arguments are in one marked block (`[graph]`) of `SECTIONS` and of `Args::apply`; what each does and how it
  was verified is in the m2-assembly, m2-likelihood and m2-bamout notes.
* `src/side.rs` writes the debug outputs in region order whatever the number of threads: the workers hand over
  the text of each region with its sequence number (`side::region`, one line in each pipeline; `side::none` for
  regions that never reach a worker), a `BTreeMap` holds what arrives early.
  * `--pair-hmm-results-file`: header without line terminator, then one line per read and haplotype. Byte-identical
    to GATK (18.9 MB on WGS 30 kb, DREAM 4 tumor-only 4 x 0.5 Mb with `-ERC GVCF`), 1 and 4 threads.
  * `--debug-assembly-variants-out`: GATK keeps the events in a `PriorityQueue` it never polls; once the queue
    holds 300 records, the first 200 of its backing array are written again before every further insertion, and
    at shutdown the whole array is written. The file is therefore unsorted and full of repeats; it is reproduced
    as is (same queue mechanics, `JavaPriorityQueue`). Byte-identical on the same runs. GATK's `.idx` next to it
    is not written.
  * `--graph-output`: see m2-assembly notes (structure identical, text not).
* `side::init` also keeps the traversal intervals for the `MZ` tag of the bamout.
* Tests: `tests/graph_features.rs` on `tests/data/graph` (8 kb of the public NA12878 WGS BAM, 2.2 MB with the
  GATK outputs; commands in `gen.sh.txt`): 9 tests, each run with 1 and 4 threads.

## Flow mode, DRAGstr, Mutect3 dataset (p3/engine-b)

* `--flow-mode STANDARD | ADVANCED` applies `M2ArgumentCollection.FlowMode`'s name-value pairs to the arguments
  that were NOT given on the command line (`ModeArgumentUtils.setArgValues`), after `--mitochondria-mode`.
  STANDARD: `--min-base-quality-score 0`, `--flow-filter-alleles`, `--flow-filter-alleles-sor-threshold 3`,
  `--flow-assembly-collapse-hmer-size -1`, `--override-fragment-softclip-check`,
  `--flow-likelihood-parallel-threads 2`, `--flow-likelihood-optimized-comp`,
  `--likelihood-calculation-engine FlowBased`; ADVANCED adds `--pruning-lod-threshold 3.0`,
  `--enable-dynamic-read-disqualification-for-genotyping`, `--dynamic-read-disqualification-threshold 10`,
  `--minimum-mapping-quality 1`.
* `src/flow_cmd.rs` (three lines in `main.rs`, a few in `ext.rs`): turns the flow tags on, builds the read-group
  table and the two parameter structs, and runs what `Mutect2Engine.callRegion` does between the likelihoods and
  `callMutations` in flow mode: uncollapse the haplotypes, `changeAlleles`, `filterAlleles`. For the bamout it
  returns the uncollapsed haplotypes and their indices.
* `src/m3_cmd.rs`: the `--mutect3-*` arguments, the ordered sink of the dataset (`region` / `none` next to the
  calls of `side.rs`), `contigs.table` (best available dictionary) and `read-groups.table` (Java `HashMap<String,
  Integer>` order), and the life cycle of `m2_core::read_tags`.
* Verified against GATK 4.6.1.0 (records and `.stats` byte-identical, 1 and 4 threads): `--flow-mode STANDARD`
  and `ADVANCED` on four Ultima BAMs (75 / 75 records on the jukebox BAM), with `-ERC GVCF` (10,655 / 1,879
  records), with explicit overrides, with flow annotations, and the flow steps on Illumina data
  (`--flow-filter-alleles`, collapsing: 16 runs on NA12878 WGS / HCC1143 T/N / DREAM 4 T/N / NA12878 exome).
  Details and counts are in the m2-likelihood, m2-genotype, m2-assembly and m2-bamout notes.
* Tests: `tests/engine_b.rs` (7 tests, 1 and 4 threads) on `tests/data/engb` (1.7 MB: an Ultima fixture cut from
  GATK's `add_flow_snvq_input.bam`, a DRAGstr parameter file, the GATK outputs; commands in `gen.sh.txt`).

## DRAGstr tools (p4/dragstr, stage 9)

* `src/tools_cmd.rs`: the `ComposeSTRTableFile` and `CalibrateDragstrModel` subcommands with GATK's argument
  names (`-str` / `--str-table-path`, `--decimation`, `--max-period`, `--max-repeats`,
  `--generate-sites-text-output`, `--parallel`, `--threads`, `--shard-size`, `--down-sample-size`,
  `--force-estimation`, `--debug-sites-output`, the `--gp-values` / `--api-values` / `--gop-values` grids,
  `--het-to-hom-ratio`, `--min-loci-count`, `--api-mono-threshold`, `-md`, `--pileup-padding`,
  `--sampling-min-mq`) and the interval arguments. The code is in `m2-tools` (`compose_str_table.rs`,
  `calibrate_dragstr.rs`, `str_table.rs`); what was compared with GATK is in `crates/m2-tools/NOTES.md`.
* Engine arguments: the ones without effect are dropped as for the other tools (`tool_args.rs`); the read-filter
  arguments are accepted by CalibrateDragstrModel and do nothing, as in GATK, where the tool reads the
  alignments itself. `--sequence-dictionary` is accepted when it lists the contigs of the reference.
* The `commandLine` lines these tools write (`summary.txt` in the table, the header of the parameter file) say
  `mutect2-rs <Tool> <arguments as typed>`; GATK writes its own command line there. Nothing reads them.
* Tests: `tests/dragstr.rs` (2 tests) on `crates/m2-tools/tests/data/dragstr`.
