# Porting guide (read fully before writing code)

Goal: a faithful Rust port of GATK **Mutect2** (GATK 4.6.1.0, default short-read/Illumina code path,
tumor-only and tumor-normal). "Faithful" means: given the same BAMs the Rust tool should emit the same
variant sites, alleles and (to float precision) the same TLOD / AD / annotations as GATK. The final tool is
validated by diffing its VCF against real GATK output, so behavioural equivalence matters more than
idiomatic beauty. After equivalence, speed.

## Sources of truth
* GATK 4.6.1.0 source: `/home/user/ref/gatk-src/src/main/java/org/broadinstitute/hellbender/...`
* htsjdk 4.1.3 source (SAMRecord, Cigar, VariantContext, VCF encoding ...): `/home/user/ref/htsjdk-src/src/main/java/htsjdk/...`
* Runnable GATK jar: `/home/user/ref/gatk-4.6.1.0/gatk-package-4.6.1.0-local.jar` (Java 21 installed).
  You can and SHOULD get ground truth for unit tests by executing the real Java code, e.g.
  `jshell --class-path <jar>` fed a script on stdin (or a tiny `java -cp <jar> Foo.java` single-file program).
  Record the Java-produced expected values in Rust unit tests.
* Test data: `/home/user/data/` (DREAM tumor_N.bam / normal_N.bam on b37 chr20, reference
  `human_g1k_v37.20.21.fasta`). Real GATK Mutect2 outputs for these (VCF, `--assembly-region-out` IGV file,
  `--bam-output`) are in `/home/user/bench/gatk/tn_{1..4}.*` (see `/home/user/bench/run_gatk.sh` for the command).

## Rules
* Port the **default Mutect2 code path only**. Skip: flow-based reads, DRAGEN modes, pileup-detection,
  linked de Bruijn graph / junction trees, haplotype collapsing, Spark, GVCF/reference-confidence mode, mitochondria mode,
  allele filtering (`--enable-allele-filtering`? check: only port if on by default), read error correction, PDHMM. Where a
  skipped option exists, hard-code the default behaviour and leave a short comment naming the Java option.
  ALWAYS check the actual default value in the Java argument collections (M2ArgumentCollection overrides several
  HaplotypeCaller defaults) rather than assuming.
* Keep the same constants, the same floating-point formulae (same order of operations where practical), the same
  tie-breaking, and the same iteration order as Java. Where Java iterates a `HashSet`/`HashMap` and the result depends on
  the order, pick a deterministic order, and document it in your notes file.
* Coordinates: 1-based closed intervals as in GATK (`m2_core::Loc`, `Read::start`). Base types in
  `crates/m2-core/src/types.rs` are FROZEN - do not edit that file. If you need extra per-read state, wrap or keep
  side tables.
* Name functions after the Java methods they port (snake_case) and mention the Java class in a doc comment so
  behaviour can be cross-checked later.
* Work ONLY inside the crate(s) assigned to you. Do not edit other crates, the workspace `Cargo.toml` (new crates
  under `crates/` are picked up automatically) or this file. Build/test only your crate: `cargo build -p <crate>`,
  `cargo test -p <crate>` (other crates may be mid-edit by other people and may not compile; if a dependency crate
  is temporarily broken wait a minute and retry). Do not run `git commit`/`git add`.
* No `unsafe` unless it buys measurable speed in a hot loop. No panics on ordinary data; `debug_assert!` for
  invariants. Avoid needless allocation in hot paths, but correctness first.
* Write unit tests (ground truth from the Java implementation wherever feasible). All tests in your crate must pass
  and `cargo build -p <crate>` must be warning-light before you finish.
* At the end write `crates/<your-crate>/NOTES.md`: public API summary (signatures + one line each), what was ported
  from which Java class, every known deviation / unported branch, and how it was tested. Your final message should be a
  brief summary of the same (API, deviations, test status) - be honest about anything unverified.
