# m2-funco: Funcotator

Port of GATK 4.6.1.0 `Funcotator` (`org.broadinstitute.hellbender.tools.funcotator`), run as
`mutect2-rs Funcotator`. Pure Rust; the only dependencies beyond the workspace crates are `rust-htslib` (tabix
queries of bgzipped VCF data sources, already used elsewhere) and `libc` (the local time of the MAF header).

## What is ported

| Java | here |
|---|---|
| `Funcotator`, `FuncotatorEngine`, `FuncotationMap` | `engine.rs`, the argument parser in `crates/mutect2-rs/src/wdl_cmd.rs` |
| `DataSourceUtils` (directory layout, config files, `MANIFEST.txt` version check, factory order) | `datasources.rs`, `props.rs` (Java `Properties` syntax) |
| `GencodeGtfCodec` and the GTF feature classes | `gtf.rs` |
| `GencodeFuncotationFactory`, `FuncotatorUtils`, `ProteinChangeInfo`, `SequenceComparison`, `TranscriptSelectionMode` | `gencode.rs`, `aa.rs`, `fasta.rs`, `variant.rs` |
| `GencodeFuncotation`, `TableFuncotation` | `funcotation.rs` |
| `SimpleKeyXsvFuncotationFactory`, `LocatableXsvFuncotationFactory` | `xsv.rs` |
| `VcfFuncotationFactory` | `vcfds.rs` |
| `CosmicFuncotationFactory` | `cosmic.rs`, with `sqlite.rs`: a read-only reader of the SQLite file format (schema table, rowid tables, index lookup on the first column, overflow pages) |
| `VcfOutputRenderer` | `vcf_out.rs` |
| `MafOutputRenderer`, `MafOutputRendererConstants`, `CustomMafFuncotationCreator`, `SamplePairExtractor` | `maf_out.rs`, `maf_tables.rs` (generated from the Java constants) |

Arguments: `--ref-version`, `--data-sources-path` (repeatable), `--output-file-format VCF|MAF`,
`--transcript-selection-mode CANONICAL|BEST_EFFECT|ALL`, `--transcript-list` (ids or a file),
`--annotation-default`, `--annotation-override`, `--exclude-field`, `--remove-filtered-variants`,
`--five-prime-flank-size`, `--three-prime-flank-size`, `--splice-site-window-size`, `--prefer-mane-transcripts`,
`--custom-variant-classification-order`, `--reannotate-vcf`, `--force-b37-to-hg19-reference-contig-conversion`,
`-L`/`-XL` and the other walker arguments, `--disable-sequence-dictionary-validation`.
`--lookahead-cache-bp` is accepted without effect.

`IndexFeatureFile -I <locatable xsv>.config` writes the Tribble index GATK needs for a locatable XSV table
(GATK's own `IndexFeatureFile` cannot index these). The port itself needs no `.idx` for GTF, plain VCF or XSV
data sources and no `.dict` next to the transcript FASTA (GATK needs both); it needs the `.fai` of the FASTAs
and the `.tbi` of bgzipped VCF data sources.

## Verification (against GATK 4.6.1.0)

A battery of 52 configurations, each run as VCF and as MAF by both programs with the same arguments; every file
is compared byte for byte, the VCFs without their `##...CommandLine` lines, the MAFs without the command-line
line and with the date of the `Funcotator` header line masked:

- GATK's Funcotator test inputs on GATK's test data sources (`src/test/resources/large/funcotator`): PIK3CA
  SNPs (15 records) and indels (57), the hg38 trio (100), spanning deletions (10), MUC16 MNPs (2,057), ClinVar,
  FILTER, ExAC, the Mutect2 custom-MAF-field sets, a HaplotypeCaller set; in `CANONICAL`, `BEST_EFFECT` and
  `ALL`; hg19 (GENCODE v19) and hg38 (v28, v43 with MANE); with the complete `funcotator_dataSources` test
  directory (GENCODE, 10 simple XSV tables, a locatable XSV table, a tabix-indexed dbSNP VCF, the COSMIC SQLite
  database).
- Real call sets with `--force-b37-to-hg19-reference-contig-conversion` on GENCODE v19 chr20+21 (extracted from
  the GENCODE release), the XSV sources and a gnomAD VCF source: DREAM pairs 1-4 (77, 90, 339, 525 records),
  HCC1143 (249), NA12878 WGS (472) and exome (9,086), a filtered call set with `--remove-filtered-variants`.
- The arguments of `funcotator.wdl` with `-L`; flank sizes and the splice-site window; re-annotation of an
  annotated VCF with the same and with other data sources; a custom classification order (35 of the 2,057 MUC16
  records change); `MANIFEST.txt` versions (7 manifests: the same four accepted, the same message for the three refused).
- COSMIC: the SQLite reader returns the rows SQLite returns for every gene of two fixture databases and of a
  400,000-row database (387,496 rows, index and table b-trees of several levels, overflow pages, deleted rows);
  the factory against GATK with a database of PIK3CA records in the test fixture (genome-position and
  protein-position matches, malformed positions).
- Errors compared with GATK's message: already annotated input, incompatible dictionaries, a malformed
  classification-order file, a COSMIC genome position beyond the `int` range. Written after GATK's messages but
  compared by eye only: malformed annotation arguments, invalid config files, duplicate data source names, no
  data source for the reference version.

Result: 98 of the 104 runs identical (49 VCF, 49 MAF); in 5 both programs stop with the same error (annotated
input without `--reannotate-vcf`, incompatible dictionaries, GATK's malformed `triple_allele.vcf` as VCF); 1
differs (the same file as MAF, below). Also identical: the NA12878 exome on the complete GENCODE v19 GTF (1.2 GB,
ordered with GATK's `fixGencodeOrdering.py`), VCF and MAF, and the `Funcotator` step of
`benchmarks/workflows/mutect2_wdl.sh` on DREAM pair 4. Tests: `crates/mutect2-rs/tests/funcotator.rs` (fixture
`tests/data/funcotator`, 0.7 MB, expected files written by GATK), `tests/sqlite.rs` here.

Wall time, one thread each, same machine (GATK's includes about 2 s of JVM start); the battery took GATK 439 s
and the port 82 s in total:

| input | records | GATK | port |
|---|--:|--:|--:|
| PIK3CA SNPs / indels, hg19 | 15 / 57 | 2.2 s / 2.1 s | 0.01 s |
| hg38 trio | 100 | 2.5 s | 0.03 s |
| MUC16 MNPs (a 43 kb coding sequence translated per variant) | 2,057 | 6.5 s | 1.8 s |
| MUC16 MNPs, full test data source directory with COSMIC | 2,057 | 22.1 s | 4.2 s |
| DREAM pair 4, GENCODE chr20+21 | 525 | 9.2 s | 2.0 s |
| NA12878 exome, GENCODE chr20+21 | 9,086 | 16.6 s | 5.3 s |
| NA12878 exome, complete GENCODE v19 | 9,086 | 14.8 s (2.0 GB) | 6.2 s (1.5 GB) |

## Differences from GATK

- **Genotype indices beyond the alleles** (`GT` 2/3 on a record with one ALT; GATK's `triple_allele.vcf` test
  file): the VCF reader of this workspace rejects the record. GATK decodes genotypes lazily, so its MAF output
  succeeds when no tumor/normal pair is found in the header; its VCF output fails too.
- The date of the MAF header line is written like GATK's (`yyyymmdd'T'hhmmss` read as year, *minute*, day,
  12-hour hour, minute, second), in local time; it differs from run to run by nature.
- GATK's log lines (one warning per variant without dbSNP annotations in MAF mode, protein-sequence warnings)
  are not printed.
- A COSMIC gene name with a double quote in it is an SQL error in GATK and here; a gene named like a column of
  the table is compared as that column, as SQLite does for double-quoted names. Only UTF-8 databases and rowid
  tables are read.

## Not ported

- `--output-file-format SEG` and `FuncotateSegments` (segment annotation), and with them
  `--min-num-bases-for-segment-funcotation`.
- Data sources in a `.tar.gz` (`--data-sources-path x.tar.gz`: unpack it first) and on `gs://`; data source
  files with a remote path in their config file (the gnomAD sources of the Broad bundles point to `gs://`
  VCFs).
- Ensembl GTFs (`EnsemblGtfCodec`, non-human annotation); only GENCODE GTFs are read.
- Regular-expression delimiters of simple XSV tables other than a literal string.
- The helper tools `FuncotatorDataSourceDownloader`, `FilterFuncotations`, `FuncotateSegments`.

## Unverified

- The full Broad data source bundles (several GB, COSMIC database included) were not downloaded: the test data
  source directory of GATK has the same layout and source types in small. hg38 was compared on the PIK3CA
  region only (GENCODE v28 and v43).
- Mitochondrial contigs (`chrM` codon table and the `MT` contig of the MAF), unusual transcript types and
  genomes other than human.
- The GTF is read into memory whole (1.5 GB peak for the complete GENCODE v19; GATK 2.0 GB). An unsorted GTF is
  accepted (GATK cannot index one).
