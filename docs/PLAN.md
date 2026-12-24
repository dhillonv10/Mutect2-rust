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

All seven stages are done. Update this table if a stage is added.

## Stages

1. **Companion tools.** `GetPileupSummaries`, `CalculateContamination`, `GatherPileupSummaries`,
   `MergeMutectStats`, `CollectF1R2Counts`, `CreateSomaticPanelOfNormals` (VCF input; GenomicsDB out of scope),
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

## Open items carried forward

- FIXED in stage 5: `--alleles` on NA12878 WGS 20:10036000-10039000 with `very-small-gnomad.vcf`: last digit of AF differs from GATK in an STR (16 lines). Present on `main` before stage 3. Fix in stage 5.
- DONE in stage 6: pileup-detection bad-read tolerance and phred threshold.
- Mutect3 dataset downsampling cannot match GATK (unseeded RNG in GATK). CalibrateDragstrModel / ComposeSTRTableFile not ported.
- `--graph-output` is structurally equal to GATK, not byte-identical (GATK names vertices by JVM identity hash).

- FilterAlignmentArtifacts: `--bam-output`, read-filter arguments and multiple `-V` not ported; 2 of 14,594 records differ where GATK itself is order-dependent.
- DONE in stage 7: inputs whose BAMs have different sequence dictionaries (merged like `SamFileHeaderMerger`); `-RF` / `-XRF` / `-DF` in GetPileupSummaries, CollectF1R2Counts, GetNormalArtifactData; `-L` in CreateSomaticPanelOfNormals.
- Still not ported: GenomicsDB input, Tribble `.idx` for uncompressed VCF output, `GetNormalArtifactData --max-depth-per-sample`, the `kr` / `ti` flow tag formats. Remaining differences in what is accepted: docs/realism.md, "Open differences".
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
