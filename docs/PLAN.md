# Plan: porting what remains

Goal: everything around GATK 4.6.1.0 Mutect2 that is not yet ported, each piece verified against real GATK,
then a realism campaign. Work is done **one stage at a time, one agent at a time**. A stage ends with: merged
into `main`, 15-configuration regression byte-identical, `cargo test --release --workspace` passing, README
updated, pushed. Nothing is started in parallel with a running stage.

## Status

| # | Stage | Branch | State |
|---|---|---|---|
| 1 | Companion tools | `p3/tools` | done, merged |
| 2 | Engine surface: all read filters, annotations, remaining arguments | `p3/cli` | done, merged |
| 3 | Caller engine A: linked de Bruijn graph, pileup detection, small and hidden assembly/likelihood arguments | `p3/graph` | done, merged |
| 4 | FilterAlignmentArtifacts and mitochondria tools; first run on real chrM data | `p3/faa` | done, merged |
| 5 | Realism campaign (no new features; find and fix bugs) | `p3/realism` | done, merged (see docs/realism.md) |
| 6 | Caller engine B: flow-based mode, DRAGstr arguments, Mutect3 dataset output | `p3/engine-b` | done, merged |
| 7 | Final pass: full re-verification on the merged build, README, benchmarks of new tools | `p3/final` | done |
| 8 | Leftovers: FilterAlignmentArtifacts `--bam-output`/read filters/multiple `-V`, `GetNormalArtifactData --max-depth-per-sample`, Tribble `.idx`, `kr`/`ti` flow tags, `--kmer-size 0`, `--pair-hmm-implementation ORIGINAL`, streaming resources without `-L`, cloud paths | `p4/leftovers` | done, merged |
| 9 | DRAGstr tools: `ComposeSTRTableFile`, `CalibrateDragstrModel` | `p4/dragstr` | done |
| 10 | Workflow tools used by the Broad Mutect2 and mitochondria WDLs: `SplitIntervals`, `GetSampleName`, `MergeVcfs`, `GatherBamFiles`/`SortSam`/`BuildBamIndex` (bamout merge), `LiftoverVcf`, `VariantFiltration`, `LeftAlignAndTrimVariants`, `SelectVariants` | `p4/wdl` | done |
| 11 | GenomicsDB: `GenomicsDBImport` and `gendb://` input to `CreateSomaticPanelOfNormals` | `p4/gdb` | done, merged |
| 12 | Funcotator (optional annotation step of the Mutect2 WDL) | `p4/funco` | done, merged |
| 13 | Final pass 2: re-verification, README, benchmarks | `p4/final` | done |

All 13 stages are done. Stages 8-13 port what the stage 7 README listed as not ported. Out of scope: the Mutect3
(Permutect) model itself, which is a separate PyTorch project, not part of GATK.

## Stages

1. **Companion tools.** `GetPileupSummaries`, `CalculateContamination`, `GatherPileupSummaries`,
   `MergeMutectStats`, `CollectF1R2Counts`, `CreateSomaticPanelOfNormals` (VCF input; GenomicsDB added in stage 11),
   tabix index / MD5 outputs, `##contig assembly=` header attribute, `--sites-only-vcf-output`.
   Done when the all-Rust chain (call, learn priors, pileup summaries, contamination, filter) equals the all-GATK
   chain on the HCC1143 pair.
2. **Engine surface.** `--read-filter` with every GATK read filter, `--disable-read-filter` for all defaults,
   every annotation / annotation group / exclusion, interval set and merging rules, `--tumor-sample`,
   `--sequence-dictionary`, differing dictionaries, `--arguments_file`, hidden arguments. Done when the
   unsupported list in `crates/mutect2-rs/src/cli.rs` holds only names owned by stages 3 and 6.
3. **Caller engine A.** `--linked-de-bruijn-graph`, `--pileup-detection` and its arguments, `--graph-output`,
   `--debug-assembly`, `--pair-hmm-results-file`, `--soft-clip-low-quality-ends`,
   `--enable-dynamic-read-disqualification-for-genotyping`, `--native-pair-hmm-use-double-precision`, and the
   hidden/advanced arguments stage 2 found still rejected (`--padding-around-indels/snps/strs`, read error
   correction, dangling-end and artificial-haplotype arguments, legacy trimming and the rest of the list in
   `cli.rs`).
4. **FilterAlignmentArtifacts and mitochondria tools.** Needs BWA-MEM: if its licence is GPL it must not be
   copied into this Apache-2.0 repository (optional feature or external `bwa`). `NuMTFilterTool`,
   `MTLowHeteroplasmyFilterTool`, and the whole mitochondria chain on the real chrM test data in the GATK
   repository.
5. **Realism campaign.** GATK's own integration-test inputs, other references and contig naming, very deep
   data, malformed inputs, fuzz comparison of random regions and argument combinations, thread-count
   independence, memory with a large germline resource, AVX2 PairHMM flavour if GATK can be made to run it,
   scattered whole-workflow run. Output: `docs/realism.md`. Placed after stage 4 so it also covers stages 1-4.
6. **Caller engine B.** Flow-based mode and its ~25 arguments, DRAGstr parameters, Mutect3 dataset output,
   the `--dirichlet-*` / `--pseudo-count-weight-decay-rate` / `--flow-order-for-annotations` annotation arguments.
   Lowest user value and least test data; last so it can be dropped without affecting the rest.
7. **Final pass.** Re-run every comparison script on the merged build, update README and figures.
   Done: the scripts of all stages and the realism drivers were run again on the final build (counts in the
   README, "Re-verification of the final build", and in docs/realism.md); no regression was found. Four things
   were added on the way: FilterMutectCalls checks the reference against the VCF dictionary as GATK does, an output failure with `--bam-output` / `-ERC` no longer hangs the run, inputs
   with different sequence dictionaries are merged as htsjdk does (they were refused before), and the
   locus-walker tools take the read-filter arguments (`CreateSomaticPanelOfNormals` takes `-L`). Benchmarks of
   the modes and companion tools: `benchmarks/run_tool_benchmarks.py`, `benchmarks/results/tools_*.tsv`.

8. **Leftovers.** Everything small in the stage 7 "Not ported" list and the open differences of
   docs/realism.md that can be closed: FilterAlignmentArtifacts `--bam-output`, read-filter arguments and
   multiple `-V`; `GetNormalArtifactData --max-depth-per-sample` (GATK's shared random generator);
   Tribble `.idx` for uncompressed VCF output; `kr`/`ti` flow tags; `--kmer-size 0`;
   `--pair-hmm-implementation ORIGINAL`; resources streamed instead of loaded whole when no `-L` is given;
   `gs://`/`s3://`/`http(s)://` inputs through htslib where GATK supports them.
9. **DRAGstr tools.** `ComposeSTRTableFile` and `CalibrateDragstrModel`, verified by producing parameter files
   identical to GATK's and then calling with them. Done: 12 STR tables (the contents of the zip; the zip bytes
   carry time stamps), 54 calibrations (9 parallel) and 10 chains into Mutect2 identical to GATK 4.6.1.0 on b37
   and hg38; details in `crates/m2-tools/NOTES.md`. Neither tool uses a random generator. Left out: a
   `--sequence-dictionary` that differs from the reference's.
10. **Workflow tools.** The non-Mutect2 steps of the Broad `mutect2.wdl` and mitochondria WDL, each with at least
    the arguments those WDLs use plus their common options, verified against GATK/Picard as bundled in
    GATK 4.6.1.0. Done when both WDLs can be run end to end with `mutect2-rs` only and match GATK.
    Done: ten tools (`SplitIntervals`, `GetSampleName`, `VariantFiltration`, `LeftAlignAndTrimVariants`,
    `SelectVariants`, Picard `MergeVcfs`, `LiftoverVcf`, `GatherBamFiles`, `SortSam`, `BuildBamIndex`); 384 tool
    runs against the GATK jar (345 identical, 38 refused by both, 1 JEXL literal the port refuses); drivers for
    both workflows in `benchmarks/workflows/` (10 configurations, 440 files, none different). The bamout merge of
    the WDL is `GatherBamFiles` + `SortSam` + `BuildBamIndex`, not `MergeSamFiles`, which is not ported. Left
    out: SAM/CRAM in the BAM tools, record validation, `SortSam` on disk, parts of JEXL and of `SelectVariants`
    (list in `crates/m2-tools/NOTES.md`), and the alignment half of the mitochondria workflow (`RevertSam`,
    `bwa`, `MergeBamAlignment`, `MarkDuplicates`, coverage metrics, haplochecker): the driver starts from aligned
    BAMs, and its whole-genome chrM input is simulated.
11. **GenomicsDB.** `GenomicsDBImport` and reading `gendb://` workspaces in `CreateSomaticPanelOfNormals`.
    GenomicsDB is MIT-licensed C++; FFI behind a cargo feature or a reader of the on-disk format, whichever
    can be verified. Done when the PoN built through GenomicsDB equals GATK's.
    Done as a pure-Rust reader and writer of the on-disk format (crate `m2-gdb`, no native library, no cargo
    feature): `GenomicsDBImport` for new workspaces from single-sample VCFs, `gendb://` in
    `CreateSomaticPanelOfNormals`, and the plain `SelectVariants -V gendb://` export. Five workspaces written by
    GATK and by the port hold the same cells and attribute values, with byte-identical `callset.json` and
    `vidmap.json`; the panels and exports GATK and the port make from either side's workspaces are identical.
    The workspace files themselves are not byte-identical (compressed bytes, fragment names, command-line
    header line). Left out: workspace updates, `--merge-contigs-into-num-partitions`, `--header`, cloud
    workspaces, FILTER values, HaplotypeCaller GVCF workspaces (`PL`, allele-specific raw annotations),
    `gendb://` with `-L`, `--call-genotypes`, `gendb://` in other tools (`crates/m2-gdb/NOTES.md`).
12. **Funcotator.** Largest item: data sources, GENCODE parsing, VCF and MAF output. Ported last so the rest
    does not wait on it; done when Funcotator output on the public data sources equals GATK's.
    DONE (`crates/m2-funco`): VCF and MAF output; GENCODE, simple and locatable XSV, VCF and COSMIC (SQLite, own
    reader) data sources; transcript selection modes and lists, annotation defaults/overrides, excluded fields,
    flank sizes, MANE preference, custom classification order, re-annotation, b37 to hg19 conversion. 52
    configurations x 2 formats against GATK: 98 identical, 5 same error, 1 different (a malformed test VCF that
    only GATK's lazy genotype parsing accepts in MAF mode). Data: GATK's Funcotator test data sources, GENCODE
    v19 (chr20+21 and complete) with the DREAM, HCC1143 and NA12878 call sets. Left out: segments (`SEG`,
    `FuncotateSegments`), `.tar.gz` and `gs://` data sources, Ensembl GTFs; the full Broad bundles were not
    downloaded (`crates/m2-funco/NOTES.md`).
13. **Final pass 2.** Done. Re-verification on the merged build: the stage 7 set of scripts (1,487
    comparisons; every output line as in stage 7 except `--kmer-size 0`, identical since stage 8) and one batch
    per tool of stages 8-12 (690 comparisons, whole workflows with Funcotator included); no regression. Tool
    benchmarks extended to the DRAGstr, workflow, GenomicsDB and Funcotator tools; README, crate table and
    licence notes brought up to date.

## Open items carried forward

- FIXED in stage 5: `--alleles` on NA12878 WGS 20:10036000-10039000 with `very-small-gnomad.vcf`: last digit of AF differs from GATK in an STR (16 lines). Present on `main` before stage 3. Fix in stage 5.
- DONE in stage 6: pileup-detection bad-read tolerance and phred threshold.
- Mutect3 dataset downsampling cannot match GATK (unseeded RNG in GATK). CalibrateDragstrModel / ComposeSTRTableFile: DONE in stage 9.
- `--graph-output` is structurally equal to GATK, not byte-identical (GATK names vertices by JVM identity hash).

- DONE in stage 8: FilterAlignmentArtifacts `--bam-output`, read-filter arguments and multiple `-V`. 2 of 14,594 records differ where GATK itself is order-dependent.
- DONE in stage 7: inputs whose BAMs have different sequence dictionaries (merged like `SamFileHeaderMerger`); `-RF` / `-XRF` / `-DF` in GetPileupSummaries, CollectF1R2Counts, GetNormalArtifactData; `-L` in CreateSomaticPanelOfNormals.
- DONE in stage 8: Tribble `.idx` for uncompressed VCF output, `GetNormalArtifactData --max-depth-per-sample`, the `kr` / `ti` flow tag formats, `--kmer-size 0`, `--pair-hmm-implementation ORIGINAL` / `EXACT`, resources read on demand (tabix and Tribble index), remote inputs (`gs://`, `http(s)://`, `s3://`).
- Left by stage 8: remote outputs, requester-pays buckets, `hdfs://`; a large resource without any index and the resource of `CreateSomaticPanelOfNormals` are still read into memory. Remaining differences in what is accepted: docs/realism.md, "Open differences".
- Left by stage 10: the alignment half of the mitochondria WDL and `PrintReads`; `MergeSamFiles`, `GatherVcfs`; SAM/CRAM and record validation in `GatherBamFiles`/`SortSam`/`BuildBamIndex`; the index Mutect2 `--bam-output` writes is still htslib's (valid, but not htsjdk's chunk boundaries; `BuildBamIndex` on the bamout gives Picard's bytes).
- Left by stage 11: GenomicsDB outside the Mutect2 panel-of-normals path (list in `crates/m2-gdb/NOTES.md`).
- Left by stage 12: Funcotator segment annotation, packed and remote data sources, Ensembl GTFs (list in `crates/m2-funco/NOTES.md`).
- BWA is vendored from lh3/bwa branch `Apache2` (commit cb950614, Apache-2.0, the code GATK's JNI builds), behind cargo feature `bwa`.

## Rules for every stage

- One agent. Brief = the stage text above plus `PORTING.md` (phase 2 addendum).
- Commit and push the stage branch at every working milestone, so an interruption loses little.
- Merge into `main` as soon as the stage passes; the next stage starts from the new `main`.
- Stages run back to back, never in parallel; the next one starts as soon as the previous is merged and pushed.

## Rebuilding the test environment

The session container is temporary. The repository holds the code, fixtures and scripts; the large inputs do not
live in it and must be fetched again in a fresh container:

- GATK 4.6.1.0 release zip: `https://github.com/broadinstitute/gatk/releases/download/4.6.1.0/gatk-4.6.1.0.zip`
- GATK and htsjdk sources at the matching tags (for reading the Java and for test resources)
- DREAM BAMs, NA12878 BAMs, references, small gnomAD: `src/test/resources/large/` of the GATK repository via
  `https://media.githubusercontent.com/media/broadinstitute/gatk/4.6.1.0/src/test/resources/large/...`
  (for example `mutect/dream_synthetic_bams/tumor_1.bam`)
- HCC1143 pair: `https://storage.googleapis.com/gatk-best-practices/somatic-b37/HCC1143.bam` and
  `HCC1143_normal.bam` (with `.bai`), sliced to contigs 20 and 21
- Comparison scripts: `benchmarks/validation/` (paths inside them assume `/home/user/data`, `/home/user/bench`,
  `/home/user/ref`)
