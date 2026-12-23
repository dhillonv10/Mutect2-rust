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
* Every other argument of `gatk Mutect2 --help` is in `GATK_UNSUPPORTED` and is rejected with "not supported";
  anything else is "unknown argument". A handful of arguments that cannot change the output (`--verbosity`,
  `--tmp-dir`, `--native-pair-hmm-threads`, index/MD5 creation, ...) are accepted and ignored (`NO_EFFECT`).
  A unit test checks that every table entry has a handler; the full GATK argument list was checked against the
  three tables when this was written.
* Values that exist in several parameter structs are set together (`--max-mnp-distance`, `--pcr-snv-qual`,
  `--pcr-indel-qual`, `--phred-scaled-global-read-mismapping-rate`, `--genotype-germline-sites`,
  `--min-base-quality-score`).
* `--disable-read-filter` accepts 8 of the 12 default read filters (`DISABLEABLE_READ_FILTERS`); the other four
  (mapped, non-zero reference length, good CIGAR, well-formed) protect the engine and stay on. `--read-filter`
  (adding filters) is not supported.
* `--annotation` accepts `OriginalAlignment` and the names of the default annotations; `--annotation-group`
  only `StandardMutectAnnotation`. Other annotations and `--annotations-to-exclude` are not supported.

## Intervals (`src/intervals.rs`)

`-L` / `-XL` take literal intervals or `.list` / `.intervals` / `.interval_list` / `.bed` files, with
`--interval-padding` and `--interval-exclusion-padding` (default `--interval-set-rule UNION`,
`--interval-merging-rule ALL`; other rules are rejected). Without `-XL` and padding the `-L` list is passed to the
traversal unchanged, as before.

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
