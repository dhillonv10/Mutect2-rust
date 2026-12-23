# m2-refconf: reference-confidence (GVCF / BP_RESOLUTION) output

Port of what GATK 4.6.1.0 Mutect2 does for `--emit-ref-confidence GVCF|BP_RESOLUTION`:

| Java | here |
|---|---|
| `SomaticReferenceConfidenceModel` (`calcGenotypeLikelihoodsOfRefVsAny`, `doIndelRefConfCalc` = no-op, hom-ref call with `TLOD`) | `model.rs`: `SomaticReferenceConfidenceModel`, `RefSite` |
| `Mutect2Engine.logLikelihoodRatio(nRef, altQuals, 1, afPrior)` with the Beta prior of `--minimum-allele-fraction` | `SomaticReferenceConfidenceModel::log_likelihood_ratio` |
| `Mutect2Engine.referenceModelForNoVariation` (finalize with `MIN_TAIL_QUALITY = 9`, soft clips not used) | `finalize_region_for_ref_model`, `reference_model_for_no_variation` |
| `ReferenceConfidenceModel.calculateRefConfidence` + the two flanks of `callRegion` | `calculate_ref_confidence`, `region_with_calls` |
| `AssemblyBasedCallerUtils.getPileupsOverReference` / `LocusIteratorByState` | `sites_over_span` (deletions count as alt with quality 16, bases inside the adaptor are dropped, base quality <= 6 skipped) |
| `SomaticGVCFWriter`, `SomaticGVCFBlockCombiner`, `GVCFBlockCombiner`, `TLODBlock`, `GVCFBlock` | `gvcf.rs`: `GvcfBlockCombiner`, `parse_partitions`, `erc_header_lines` |
| `AlleleLikelihoods.addNonReferenceAllele` / `updateNonRefAlleleLikelihoods` | `m2_likelihood::AlleleLikelihoods::add_non_reference_allele` |
| `<NON_REF>` in `SomaticGenotypingEngine.callMutations`, emission / initial LOD = -inf | `m2_genotype::call_mutations_ext` with `GenotypingParams::emit_ref_conf` |

The pipeline that drives it is `crates/mutect2-rs/src/ext.rs` (its own streaming pipeline: workers produce per-region
items, one sink thread reorders them by region index and feeds the block combiner, so memory stays bounded and the
output does not depend on `--threads`). Regions without any read are short-circuited as one `EmptyRun`.

## Semantics worth knowing

* Emission and initial tumor LOD thresholds are -infinity in ERC mode, and inactive regions keep their reads
  (`inactive_region_reads`), so every position of the intervals gets a record (BP_RESOLUTION) or belongs to a
  block / variant record (GVCF).
* More than one sample (tumor + normal, or two tumors) is a GATK error
  (`readLikelihoods must contain exactly one sample but it contained 2`); this port reports the same message up front.
* GVCF blocks: `floor(TLOD * 10^p)` (p = 1 for the default bands) decides the band; block record =
  `GT:DP:MIN_DP:TLOD 0/0:<median DP>:<min DP>:<min TLOD>` with `END=`. A variant record ends the block and hom-ref
  sites up to the variant's end are dropped. `-LODB` values replace the default bands.
* BP_RESOLUTION: `GT:AD:DP:TLOD 0/0:ref,nonref:dp:tlod`, INFO `.`.
* Header additions: `##ALT=<ID=NON_REF>`, `##FORMAT=<ID=TLOD>` and for GVCF `##INFO=<ID=END>`, `##FORMAT=<ID=MIN_DP>`,
  one `##GVCFBlock<lo>-<hi>=` line per band.

## Verification against GATK 4.6.1.0 (tumor-only, real runs)

Records and `.stats` byte-identical in every run below, with 1, 3 and 4 threads; header identical except for the
command line and the `assembly=` attribute of `##contig` lines (same as the default path).

| data | interval | mode | records |
|---|---|---|---|
| DREAM tumor 1 | 20 (whole) | GVCF | 7,476 |
| DREAM tumor 1 | three 2.5-3 kb windows | BP_RESOLUTION | 8,503 |
| DREAM tumor 1 | 20:500000-3000000 | GVCF, `--min-AF 0.01` | 256 |
| DREAM tumor 1 | 20:500000-6000000 | GVCF + `--bam-output` | 444 |
| DREAM tumor 2 | 20:10000000-10800000 + 20:40000000-40300000 | GVCF | 107 |
| DREAM tumor 3 | 20:30000000-31000000 | GVCF | 516 |
| DREAM tumor 4 | 20:1-1500000 | GVCF | 1,643 |
| DREAM tumor 4 | 20:1-1500000 | GVCF, `-LODB -3.0 -LODB -1.25 -LODB 0.3` | 931 |
| DREAM tumor 4 | 20:1300000-1400000 | BP_RESOLUTION | 100,001 |
| HCC1143 exome | 20:31000000-31400000 | GVCF | 6,994 |
| HCC1143 exome | 20:31000000-31400000 | GVCF + `--germline-resource` | 6,994 |
| HCC1143 exome | 20:31020000-31030000 | BP_RESOLUTION | 10,001 |
| NA12878 WGS | 20:9999000-10230000 | GVCF | 29,787 |
| NA12878 WGS | 20:10050000-10100000 | BP_RESOLUTION | 50,001 |

Total 223,654 records, 0 differing. Also `--min-AF 0.05` without ERC (tumor 1, 20:500000-6000000, 9 records) is identical.

Tests: `tests/java_fixtures.rs` (1,500 likelihood ratios with and without the AF prior, bit-exact vs
`Mutect2Engine.logLikelihoodRatio`; generator `tests/data/java/LlrGen.java`), unit tests of the block combiner,
`m2-likelihood/tests/non_ref_allele_java.rs` (400 matrices vs `addNonReferenceAllele`, incl. NaN and -inf), and the
end-to-end fixture `crates/mutect2-rs/tests/erc_bamout_e2e.rs` (7 kb mini reference; GVCF, BP_RESOLUTION, error case).

## Not ported / not verified

* Mitochondria-style defaults together with ERC (`--mitochondria-mode -ERC GVCF`, the documented use of the somatic
  GVCF) could not be run: the mitochondria switches are not part of this branch. Nothing in this crate depends on
  them, but the combination has to be checked once both are merged.
* `ext.rs` is a separate pipeline: options added to the default pipeline elsewhere (force-calling, CRAM, F1R2, ...)
  are not automatically honoured together with `-ERC` / `--bam-output`.
* Only single-contig runs (chromosome 20) were compared; `-ERC` with `--panel-of-normals` and with downsampling
  kicking in were not run against GATK.
* `--gvcf-lod-band` precision other than one decimal relies on the port of `GVCFBlockCombiner.parsePartitions`
  (checked with one two-decimal run above); `Double.toString` vs Rust formatting of unusual band values in the
  `##GVCFBlock` header lines is not covered.
* GATK's `.idx` / `.tbi` output index is not written (same as the default path).
