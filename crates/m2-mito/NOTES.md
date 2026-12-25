# m2-mito

Ports of GATK 4.6.1.0 `NuMTFilterTool` and `MTLowHeteroplasmyFilterTool`
(`tools/walkers/mutect/filtering`), with `AlleleFilterUtils.getMergedASFilterString` / `addAlleleFilters` and
`Mutect2AlleleFilter.getDataByAllele`.

## Public API

```rust
pub fn run_numt_filter(input: &VcfFile, median_autosomal_coverage: f64, max_numt_autosomal_copies: f64,
                       extra_header_lines: &[String], out_vcf: &Path) -> Res<MitoSummary>;
pub fn run_low_heteroplasmy_filter(input: &VcfFile, max_allowed_low_hets: i64, extra_header_lines: &[String],
                                   out_vcf: &Path) -> Res<MitoSummary>;
pub fn get_max_alt_depth_cutoff(max_numt_autosomal_copies: f64, median_autosomal_coverage: f64) -> i32;
pub fn add_filter(current: &str, name: &str) -> String;   // FILTER column after VariantContextBuilder.filter
```

* NuMT: cutoff = 99th percentile of Poisson(coverage x copies / 2); an alt allele whose largest AD over the samples
  is below it is flagged in `AS_FilterStatus`; the site gets `possible_numt` when no allele is unflagged (which
  includes records without alt alleles, as in GATK).
* Low heteroplasmy: counts unfiltered sites with any AF below 0.1; if more than `--max-allowed-low-hets`, alleles
  whose largest AF is below 0.1 are flagged and sites with no unflagged allele get `mt_many_low_hets`.

## Deviations and GATK behaviours kept

* `--low-het-threshold` has no effect in GATK 4.6.1.0 (the field is `final` with a constant initializer, so the
  compiler inlines 0.1). Checked: GATK's output with `--low-het-threshold 0.5` equals the default's. The port
  accepts and ignores the argument.
* Where GATK throws (a genotype without AF in the low-heteroplasmy tool; `AS_FilterStatus` with a number of
  entries different from the number of alt alleles when an allele is flagged) the port returns an error.
* The Poisson quantile is computed by summing the probability mass; commons-math uses the regularized gamma
  function. The 11 cases of GATK's unit test and all runs below agree; a difference is conceivable only when the
  cumulative probability hits 0.99 to within rounding.
* `-R` is accepted and not read; no `-L`.
* Not in this crate: the other steps of the mitochondria WDL that are generic GATK/Picard tools; they were ported in
  stage 10 and live in `m2-tools` (`VariantFiltration`
  with the blacklist mask, `LeftAlignAndTrimVariants --split-multi-allelics`, `SelectVariants`, liftover, merge).

## How it was tested

* 42 tool runs against GATK (7 option sets x 6 VCFs: GATK's two mito test VCFs, a 34-record chrM force-calling
  output, and three nuclear FilterMutectCalls outputs of 525, 1,256 and 1,698 records with multi-allelic sites
  and two samples): all outputs identical; up to 1,698 records changed in a run.
* 5 chains Mutect2 `--mitochondria-mode` (WDL arguments) -> FilterMutectCalls `--mitochondria-mode` -> NuMT ->
  low-het on real chrM reads, all-Rust against all-GATK, every intermediate VCF and the stats file identical:
  GATK test BAMs `mito/NA12878.bam` (8 records; twice, the second with `--tumor-lod-to-emit 0 --callable-depth 5`),
  `large/mutect/mito/mito.bam` on its shifted reference (11 records; 34 with `--alleles`), and
  `large/mutect/highDPMTsnippet.bam` (4 records). These inputs are small; no whole-chrM high-depth sample was
  available. The low-heteroplasmy filter did not trigger in any chain (it does in the tool runs).
* `crates/mutect2-rs/tests/faa_mito.rs`: 6 tool cases and one chain with checked-in fixtures; unit tests for the
  cutoff and the FILTER column.
