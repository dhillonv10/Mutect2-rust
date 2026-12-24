# m2-bamout: `--bam-output`

Port of `HaplotypeBAMWriter` / `HaplotypeBAMDestination` / `SAMFileDestination` as GATK 4.6.1.0 Mutect2 drives them,
plus the htsjdk pieces that decide what the file looks like (`SamFileHeaderMerger`, `SAMRecord` attribute order,
`SAMRecordCoordinateComparator`, `Iso8601Date`).

| Java | here |
|---|---|
| `HaplotypeBAMWriter.writeReadsAlignedToHaplotypes`, `writeHaplotype`, writer types | `records.rs`: `region_records`, `haplotype_record` |
| `AssemblyBasedCallerUtils.annotateReadLikelihoodsWithRegions` (AR), `annotateReadLikelihoodsWithSupportedAlleles` (XA), callable region (CR), `HC` | `ReadAnnotation` (filled by `mutect2-rs/src/ext.rs` from `m2_genotype::CallExtras`) |
| `new HashSet<>(calledHaplotypes)` iteration order | `java_hash_set_order` |
| header: `@RG ArtificialHaplotypeRG`, `@PG HaplotypeBAMWriter`, merged @RG/@PG of several inputs | `header.rs`: `build_header`, `merge_header_records`, `translate_ids` |
| coordinate-sorted output + `.bai` | `writer.rs`: `BamoutWriter` (stable sort, bounded buffer, `bam::index::build`) |

Flags: `-bamout/--bam-output FILE`, `--bam-writer-type CALLED_HAPLOTYPES|ALL_POSSIBLE_HAPLOTYPES|NO_HAPLOTYPES|CALLED_HAPLOTYPES_NO_READS`,
`-OBI/--create-output-bam-index`, `--bamout-java-version`.

## Facts that had to be matched

* Read records are the realigned likelihood evidence of all samples with their original tags (re-fetched per region
  from the input BAMs by `AuxSource`, matched on name / flags / mapq / mate fields / read group / nearest start),
  plus `HC:i:<Haplotype.hashCode()>` for informative reads, `AR`, `CR`, `XA` (appended to an existing bwa `XA`
  with `", "`), `BI`/`BD` from the current base indel qualities.
* htsjdk keeps attributes ordered by the tag as a little-endian short (second character first), e.g. `XA HC MD PG RG
  NM MQ OQ UQ AR CR AS`.
* Haplotype records: flag 16, MAPQ 60, name `HC_<running number>_<index in region>`, base qualities all 33
  (`B` in SAM text), tags `HC`, `RG:ArtificialHaplotypeRG`, `CR`. The running number is global, so regions are numbered in
  traversal order by the sink thread (deterministic for any `--threads`).
* `CALLED_HAPLOTYPES*` write nothing for regions without calls.
* Header: `@HD VN:1.6 SO:coordinate`, `DT` rewritten through `Iso8601Date` (UTC, `+0000`), several inputs merged like
  `SamFileHeaderMerger` (colliding ids get `.<n>` suffixes and the reads' `RG`/`PG` tags are translated), no `@CO`.
* **JDK dependence.** The order of the haplotype records of a region is the iteration order of a `HashSet` copy.
  `HashSet(Collection)` sizes its table differently before and after JDK 19, which changes the order exactly when a
  region has 12, 24, 48, ... called haplotypes. The default follows JDK >= 19 (verified against GATK on OpenJDK 21:
  without it 11-109 records per run were in a different order, with it none); `--bamout-java-version 17` selects
  the older sizing, which is derived from the JDK source and was **not** run against a real JDK 17.

## Verification against GATK 4.6.1.0 (OpenJDK 21)

Compared: the complete header text and every record decoded with pysam (`to_string()`: all fields and all tags,
in file order). Result: identical for every run, with 1, 2 and 4 threads (BAM and BAI bytes are also identical
between thread counts); the VCF written alongside stays identical to GATK's.

| run | records |
|---|---|
| DREAM T/N pairs 1-4, chr20 | 6,128 / 9,562 / 49,988 / 56,494 |
| HCC1143 T/N exome, chr20 + 21 (colliding @PG ids, 276 header lines) | 89,698 |
| HCC1143 tumor-only, 20:30000000-45000000 | 85,167 |
| DREAM tumor 4 tumor-only | 50,542 |
| NA12878 WGS 20:9999000-10230000 | 39,221 |
| DREAM tumor 1 tumor-only: `ALL_POSSIBLE_HAPLOTYPES` / `NO_HAPLOTYPES` / `CALLED_HAPLOTYPES_NO_READS` | 5,717 / 5,305 / 394 |
| DREAM tumor 1 `-ERC GVCF` + bamout, chr20 / 20:500000-6000000 | 8,259 / 666 |

Total 407,141 records, 0 differing, 0 header differences. The data cover `BI`/`BD` tags, pre-existing `XA`, reads
without `HC`, multi-entry `XA`.

Tests: `header.rs` / `records.rs` unit tests (date normalisation, two-input header merge, attribute order,
`HashSet` order against a fixture produced by a real JDK 21, `tests/data/java_hashset_order.txt`), and
`crates/mutect2-rs/tests/erc_bamout_e2e.rs`, which compares complete BAMs with GATK's on a 7 kb data set.

## Not ported / not verified

* Byte identity of the BAM file itself is not a goal (BGZF blocks, integer widths of tags and the BAI differ from
  htsjdk's); the decoded content is what was compared.
* `--create-output-bam-md5` is not implemented.
* A read whose Smith-Waterman realignment against its best haplotype fails gets no `HC` in GATK; here `HC` is
  written iff the read is informative. No such read occurred in 407,141 records.
* `HashMap` bins that treeify (>= 8 colliding haplotypes in one bucket of a table with >= 64 buckets) are not
  modelled; `Iso8601Date` normalisation assumes dates that parse in the JVM default pattern.
* CRAM inputs were compared after the merge (see mutect2-rs notes); inputs with identical reads duplicated under one read group
  were not exercised.

## `MZ` with `--pileup-detection` (p3/graph)

With `--pileup-detection`, `Mutect2Engine.isActive` calls `PileupBasedAlleles.addMismatchPercentageToRead` for
every read of every pileup, and the attribute stays on the read: every bamout read that covers a locus of the
traversal intervals with an M/=/X/D base carries `MZ:i:(int)(1000.0 * (NM - inserted and deleted bases) / aligned
bases)`. `AuxSource::mismatch_tag` (set by the binary) adds it when the original record is fetched; a read
without `NM` gets `SequenceUtil.calculateSamNmTag` from the reference (`AuxSource::contig_reference`).
Verified: 38,016 + 1,831 + 182 records identical to GATK, including two reads that end before the first interval
and have no `MZ` (test `pileup_detection_with_indels_and_bamout`). Not verified: reads without an `NM` tag (no
such input was run), and a read all of whose loci are force-called `--alleles` sites (GATK returns from `isActive`
before the tagging there; ignored here).

## Flow mode (p3/engine-b)

* With a flow-based engine the reads are written with their (clipped) `tp` and `t0` tags, not BI / BD.
* The `HC` tag is the hash of the best haplotype BEFORE uncollapsing (`realignReadsToTheirBestHaplotype` runs on
  the collapsed likelihoods), the haplotype records and the supported-allele annotation use the uncollapsed
  haplotypes; a collapsed haplotype record has `XC:Z:1`.
* Verified (VCF and every BAM record identical): `--flow-mode ADVANCED` on two Ultima BAMs (2,731 and 2,097
  records), `STANDARD` with `ALL_POSSIBLE_HAPLOTYPES` and `--flow-use-t0-tag` (1,101), FlowBasedHMM with collapse
  size 4 (4,375), `STANDARD` with `-ERC GVCF` (174), and allele filtering + collapsing on Illumina data (NA12878
  WGS 19,742 records, DREAM 4 T/N 8,594).

## Stage 8 additions (for FilterAlignmentArtifacts `--bam-output`)

* `header::build_header_with_program(.., tool: Option<&ToolProgramRecord>)`: the `@PG` record GATK adds for the
  running tool (`GATKTool.getHeaderForSAMWriter`, `--add-output-sam-program-record`), placed after the input
  programs and before `@PG ID:HaplotypeBAMWriter`; the id gets `.1`, `.2`, ... if it is taken.
* `records::region_records_with(.., annotate_regions: bool)`: `false` leaves out the `AR`/`CR` tags, which only
  Mutect2 / HaplotypeCaller set on the reads.
