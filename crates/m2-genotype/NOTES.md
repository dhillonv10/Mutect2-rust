# m2-genotype — notes

Last stage of the Mutect2 port (GATK 4.6.1.0, default path, tumor-only and tumor-normal, any number of tumor /
normal samples): from read-haplotype likelihoods to annotated VCF records, plus the VCF and `.stats` writers.
Depends on `m2-core`, `m2-math`, `m2-likelihood`, `m2-active` (header type + `LocusResources` trait only) and
`rust-htslib` (already in the workspace via m2-active; used only to read gzip/bgzip resource VCFs).
No global state; `GenotypingContext` is `Send + Sync`, one `call_mutations` call per region on any thread.

## Public API

```rust
// engine.rs
pub fn call_mutations(
    likelihoods: AlleleLikelihoods<Read, Haplotype>, // natural log, as returned by m2_likelihood::compute_read_likelihoods
    padded_reference_loc: Loc,                       // assemblyResult.getPaddedReferenceLoc()
    full_reference_with_padding: &[u8],              // reference bases over padded_reference_loc
    genotyping_span: Loc,                            // regionForGenotyping.getSpan()
    reference_context_window: Loc,                   // padded span of the ORIGINAL assembly region (see below)
    contig_reference: &[u8],                         // whole contig, index = pos - 1
    ctx: &GenotypingContext,
) -> Vec<VariantRecord>;                             // Java order (ascending event start)
pub fn call_mutations_with_haplotypes(lk, &RegionInput, &ctx) -> CalledHaplotypes { calls, called_haplotypes: BTreeSet<usize> }
pub struct RegionInput<'a> { padded_reference_loc, full_reference_with_padding, genotyping_span, reference_context_window, contig_reference }
pub fn get_germline_alt_allele_frequencies(all_alleles, germline_vcs, default_af) -> Vec<f64>;

// params.rs
pub struct GenotypingParams { emission_log10_odds 3.0, normal_log10_odds 2.2, af_of_alleles_not_in_germline_resource -1
    (=> 5e-8 tumor-only / 1e-6 with normal), max_mnp_distance 1, informative_read_overlap_margin 2,
    phred_scaled_global_read_mismapping_rate 45, genotype_germline_sites false, min_af 0.0 }   // Default = Mutect2 defaults
pub struct GenotypingContext { seq_dict, samples (sorted = sample index order), is_normal, params, germline_resource, panel_of_normals }
    ::new(seq_dict, samples, &normal_samples, params) / ::from_header(&MergedHeader, &normal_samples, params)
    .with_germline_resource(Arc<dyn GermlineResource>) / .with_panel_of_normals(Arc<dyn PanelOfNormals>)
pub trait GermlineResource { fn variants_starting_at(&self, tid, pos) -> Vec<GermlineVariant>; }   // records STARTING at pos
pub trait PanelOfNormals  { fn has_site(&self, tid, pos) -> bool; }
pub struct GermlineVariant { ref_allele, alt_alleles, af: Vec<Option<f64>> }

// record.rs
pub struct VariantRecord { tid, start, end, alleles: Vec<VAllele> (ref first), info: BTreeMap<String, Value>, genotypes: Vec<Genotype> }
pub struct Genotype { alleles: Vec<usize>, phased, ad: Option<Vec<i32>>, dp: Option<i32>, attributes: BTreeMap<String, Value> }
pub enum Value { Flag, Int, Ints, Double, Doubles, Str, Missing }
pub struct VAllele { bases, is_ref }   // allele.rs; `*` = VAllele::span_del()

// vcf.rs
pub struct VcfWriter<W: Write>; ::new(out, &ctx, contig_assemblies: Option<&[Option<String>]>, extra_header_lines) (writes the header),
    .write_record(&rec), .write_records(iter), .finish()
pub fn header_lines(..) -> Vec<String>; pub fn format_record(&rec, contig_name) -> String; pub fn format_value(&Value) -> String;
pub fn write_stats(path, callable_sites: u64) / format_stats(callable_sites)      // "<out>.vcf.stats", GATK format

// resources.rs
pub struct VcfSites; ::open(path, &seq_dict) (plain / gzip / bgzip VCF, sites + AF only; in memory, or read on demand
    through the tabix index for a large or remote file, see "Resources read on demand"), ::open_within, ::open_on_demand,
    ::from_reader; .records_overlapping(tid, start, end) -> RecordSet, .next_covered_locus, .describe();
    implements GermlineResource and PanelOfNormals
pub struct ActiveRegionResources { germline_resource: Option<Arc<VcfSites>>, panel_of_normals: Option<Arc<VcfSites>> }
    implements m2_active::LocusResources (records OVERLAPPING a locus, as Mutect2Engine.isActive queries them)

// other public modules: vcutils (merge / allele mapper / trimAlleles / tandem repeats / alleleIndices),
// phasing (phase_calls, construct_haplotype_mapping, construct_phase_set_mapping), annotations (annotate_context,
// get_base_quality, get_read_position, get_position), javafmt (format_vcf_double, format_fixed, format_sci)
```

Example / driver: `cargo run --release -p m2-genotype --example dump_to_vcf -- --dump D --reference R.fasta --out o.vcf
[--normal S]... [--recompute] [--germline-resource V] [--panel-of-normals V] [--callable N] [--assembly GRCh37] ...`.

### What the integrator must supply

* `reference_context_window`: NOT in the original brief but required. `TandemRepeat` (STR/RU/RPA) reads
  `ref.getBases()` of the `ReferenceContext` passed to `callRegion`, whose window is
  `assemblyRegion.getPaddedSpan()` of the *original* (untrimmed) region = `m2_active::AssemblyRegion::padded_loc`.
  The repeat count is cut off at the end of that window, so it must be passed as is.
* Sample order = `MergedHeader::samples` (sorted); `ctx.is_normal[s]` by sample index; `Read::sample` consistent.
* `##contig` lines: GATK writes `assembly=<AS of the BAM @SQ line>`; `MergedHeader` does not expose it, so pass
  `contig_assemblies` to `VcfWriter::new` (e.g. `Some("GRCh37")` per contig for the test data) to get identical lines.
* The `##GATKCommandLine` line is not written (pass one through `extra_header_lines` if wanted;
  `FilterMutectCalls` does not need it).
* Germline resource / PoN: build one `Arc<VcfSites>`, give it to the context, and (for identical regions) wrap the
  same `Arc`s in `ActiveRegionResources` for `Traversal::set_locus_resources`.
* `.stats`: `write_stats("<out>.vcf.stats", traversal.stats().callable_sites)`.

## What was ported from where

| Rust | Java |
|---|---|
| `engine.rs` `call_mutations_with_haplotypes` | `SomaticGenotypingEngine.callMutations` (normalizeLikelihoods by mismapping rate, groupEvidence, per event-start loop, emission / normal LOD thresholds, potentialSomaticEventsInRegion, ECNT / ECNTH, order of calls) |
| `somatic_log_odds`, `diploid_alt_log_odds`, `combined_matrix`, `without_row`, AF in the genotype closure | `somaticLogOdds`, `diploidAltLogOdds`, `combinedLikelihoodMatrix`, `getAsRealMatrix`, `SubsettedLikelihoodMatrix`, `PerAlleleCollection`, `addGenotypes`, `makePriorPseudocounts` |
| `get_germline_alt_allele_frequencies`, POPAF | `getGermlineAltAlleleFrequencies`, `getNegativeLogPopulationAFAnnotation`, `Mutect2Engine.getAttributeAsDoubleList` |
| `vcutils.rs` | `AssemblyBasedCallerUtils.getVariantsFromActiveHaplotypes / makeMergedVariantContext / createAlleleMapper`, `GATKVariantContextUtils.simpleMerge (as used) / createAlleleMapping / trimAlleles / alleleIndices / determineReferenceAllele / getNumTandemRepeatUnits / findRepeatedSubstring / findNumberOfRepetitions` |
| `phasing.rs` | `AssemblyBasedCallerUtils.phaseCalls / constructHaplotypeMapping / constructPhaseSetMapping / constructPhaseGroups / phaseVC / createUniqueID`, `PhaseGroup` |
| `annotations.rs` | `VariantAnnotatorEngine.annotateContext` with `DepthPerAlleleBySample` (AD), `DepthPerSampleHC` (DP), `StrandBiasBySample` + `StrandBiasTest.getContingencyTable` (SB), `FragmentDepthPerAlleleBySample` (FAD), `OrientationBiasReadCounts` (F1R2/F2R1), `Coverage` (INFO DP), `PerAlleleAnnotation` + `BaseQuality` (MBQ) / `FragmentLength` (MFRL) / `MappingQuality` (MMQ) / `ReadPosition` + `ReadPosRankSumTest.getReadPosition` (MPOS), `AS_StrandBiasMutectAnnotation` + `StrandBiasUtils` (AS_SB_TABLE), `TandemRepeat` (STR/RU/RPA) |
| `vcf.rs`, `javafmt.rs` | htsjdk `VCFEncoder.write / formatVCFField / formatVCFDouble / appendGenotypeData`, `VariantContext.calcVCFGenotypeKeys`, `VCFHeader` sorted metadata, `Mutect2Engine.writeHeader`, `MutectStats`, `java.util.Formatter` `%.2f/%.3f/%.3e` |

Findings worth knowing:

* `includeSpanningEvents` is `false` and `emitSpanningDels` is `true`: a `*` allele takes part in the likelihood
  marginalization and in the TLOD computation of the other alleles, but it is never in `mergedVC`, so it is never
  emitted. Mutect2 output has no `*` alleles.
* The AD written is the informative-read count of `DepthPerAlleleBySample`; the effective counts computed by
  `addGenotypes` are always overwritten (not computed here). Tumor GT lists every emitted allele (`0/1/2`), normal `0/0`.
* INFO DP = number of reads (all samples) overlapping the site +- 2 bp; FORMAT DP = sum of AD.
* Annotation likelihoods contain only the *emitted* alleles (the trimmed->untrimmed marginalization drops the rest).
* `BestAllele.isInformative()` uses the log10 threshold 0.2 on natural-log values, tie-breaking uses 0.2*ln10 (kept, lives in m2-likelihood).
* `java.util.Formatter` rounds the shortest round-trip decimal digits half-up (`1.005` -> `1.01`), not the binary value.
* ECNTH is `.` (Java null) if no alt allele of a call is an assembled event (did not occur in any test run).

## HashMap / HashSet iteration order

* `groupEvidence` fragment order: reproduced by m2-likelihood (`group_reads_into_fragments`).
* `trimmedToUntrimmedAlleleMap` and the allele subset maps inside the AD/DP annotations are `HashMap<Allele, ..>`,
  so Java's allele order in those likelihood collections is arbitrary. Here the order is the record's allele order.
  This cannot change results: counts are keyed by allele, and a non-reference allele can only win a tie-break by
  order when likelihoods are exactly equal, in which case the read is uninformative and not counted.
* `calledHaplotypes`, `haplotypesByEvent`, `potentialSomaticEventsInRegion`, the phasing maps: only set semantics /
  lists in haplotype order are used; implemented with index sets.

## Deviations / unported branches

* Not ported: `variantOverlapAnnotator` (dbSNP ids), annotation expressions. (Force calling, GVCF, bamout read
  annotation, `--independent-mates`, mitochondria mode, the annotation plugin, allele filtering and the Mutect3
  dataset came in later stages, see the sections below.)
* `simpleMerge` is reduced to what event-derived contexts need (longest reference, padded alts in first-seen order).
* Java exceptions not reproduced as panics: `getGermlineAltAlleleFrequencies` when an emitted alt equals the
  germline record's reference after re-padding (Java: index -1 exception; here the allele keeps the default AF);
  `constructPhaseGroups` "fewer than 2 members" (debug assertion only; cannot happen by construction).
  `alleleIndices` panics for equally long but different reference alleles like Java.
* Number formatting: digits come from Rust's shortest round-trip formatting, Java's from `FloatingDecimal` (the
  pre-JDK-19 algorithm, which in rare cases emits one digit more than the shortest). A difference would need such a
  value to sit exactly on a rounding tie; none in 500,000 Java-generated test values nor in any record compared.
* Floating point: `exp`/`ln`/`log10` are Rust libm vs. the JVM intrinsics (can differ by 1 ulp). Output is rounded
  to 3-4 significant digits and every record compared was identical, but a 1-ulp difference landing on a rounding
  tie or on a threshold (TLOD > 3.0, NLOD > 2.2, the 0.2 informative threshold) is theoretically possible.
* `VcfSites` is a whole-file in-memory loader (fine for the PoN and small resources; a full gnomAD needs an
  indexed reader behind the same traits). It keeps only REF/ALT/AF (+ END for spans). `ActiveRegionResources`
  (the isActive side) is implemented from the Java reading but NOT verified against GATK here (the dumps fix the
  regions); the genotyping side of both resources is verified.
* Records whose contig is missing from the dictionary are skipped by `VcfSites`; no sequence-dictionary validation.

## Testing

`cargo test -p m2-genotype` (14 tests) and `cargo test --release -p m2-genotype -- --ignored` (full dumps).

Ground truth: the m2-likelihood dump hook extended by a `G` line (genotyping span + reference-context window),
see `tests/data/java/README.txt`. GATK was run with the hook; the Rust driver (`examples/dump_to_vcf.rs`) feeds the
dumped inputs of `callMutations` to `call_mutations` and the record lines are compared with `diff`.
The hooked runs' VCFs are identical to `/home/user/bench/gatk/tn_{1..4}.vcf`.

| run (chr20) | regions | records | differing records |
|---|---|---|---|
| pair 1 / 2 / 3 / 4 tumor-normal | 90 / 121 / 449 / 746 | 77 / 90 / 339 / 525 | 0 / 0 / 0 / 0 |
| pair 1 / 2 / 3 / 4 tumor-only | 142 / 206 / 764 / 1178 | 156 / 237 / 846 / 1256 | 0 / 0 / 0 / 0 |
| pair 4 T/N + `--germline-resource very-small-gnomad.vcf` | 746 | 525 | 0 |
| pair 3 tumor-only + germline resource (17 records with resource AFs) | 763 | 845 | 0 |
| tumors 3+4, normals 3+4 (2 tumor + 2 normal samples) | 1195 | 863 | 0 |
| pair 2 T/N, `--tumor-lod-to-emit 1 --normal-lod 1 --max-mnp-distance 3 --minimum-allele-fraction 0.01 --af-of-alleles-not-in-resource 1e-4 --phred-scaled-global-read-mismapping-rate 30` | 121 | 96 | 0 |
| pair 3 T/N, `--genotype-germline-sites --max-mnp-distance 0` + germline resource | 764 | 860 | 0 |
| pair 4 T/N, `--panel-of-normals --genotype-pon-sites` (355 PON records) | 746 | 525 | 0 |
| pair 4 tumor-only, PoN + germline resource (130 PON records) | 578 | 547 | 0 |
| pair 1 tumor-only, `--tumor-lod-to-emit 0 --minimum-allele-fraction 0.05` | 142 | 183 | 0 |

* Same result (0 differences, all 8 default runs) when the likelihoods are recomputed with
  `m2_likelihood::compute_read_likelihoods` from the dumped haplotypes and reads (`--recompute`) instead of
  feeding the dumped matrices.
* Headers: identical to GATK's except for the missing `##GATKCommandLine` line (checked for pair 1 T/N, both germline-resource runs and the six non-default runs).
* `.stats`: byte-identical. `FilterMutectCalls` (real GATK) accepts the Rust VCF + stats for pair 1 T/N and pair 3
  tumor-only, and its filtered VCF records and `filteringStats.tsv` are identical to those from GATK's own VCF.
* Covered across the runs: 4,896 records in the ten default-argument runs (35 multi-allelic, 304 phased incl. 56
  `1|0`, 338 STR, 15 MNPs, 728 insertions, 841 deletions).
* Checked-in integration fixtures (`tests/dump_e2e.rs`, 3.3 MB): subsets of pair 3 T/N, pair 1 tumor-only with low
  emission LOD / min AF, the 2+2 sample run, and pair 3 tumor-only with a germline-resource excerpt; plus a
  synthetic PoN test. Whole file (header + records) is compared.
* Java-derived unit fixtures (`tests/java_fixtures.rs`, `tests/data/genogen.txt`): `formatVCFDouble` (2,528 values
  incl. ties and specials; 500,000 in a larger run), `trimAlleles` (1,200), `getNumTandemRepeatUnits` (800),
  `getGermlineAltAlleleFrequencies` (600), `constructPhaseSetMapping` (800), merged VC + allele mapper incl. `*`
  (250 haplotype sets, 1,482 sites). The same tests pass on a 200x larger generated fixture (`M2_GENOGEN`).

Not verified against GATK: `ActiveRegionResources`; bgzip (BGZF) resource files (plain gzip was tested);
resources with symbolic / `*` alleles or malformed AF; ECNTH = `.`; contigs other than 20; `--informative-read-overlap-margin`
other than 2 (the argument is not exposed by the GATK command line); sample names beyond ASCII ordering.

## Performance

Genotyping + annotation + formatting of all called regions of a pair takes 0.2-0.4 s single-threaded (e.g. pair 4
T/N: 746 regions, 525 records, 0.37 s), i.e. negligible next to assembly and PairHMM. Evidence and haplotypes are
handled as light index handles during the per-site marginalizations (no read cloning per site).

## Reference-confidence and `--bam-output` hooks

* `GenotypingParams::emit_ref_conf` (default false): emission LOD becomes -infinity, `<NON_REF>` is appended to the
  merged alleles and to the allele likelihoods (`add_non_reference_allele`) exactly where `callMutations` does it.
  With the flag off the code path is unchanged (the 15 default-argument validation runs stay byte-identical).
* `call_mutations_ext(.., Option<&mut CallExtras>)` is `call_mutations_with_haplotypes` plus optional side output for
  the bamout writer: called haplotypes in insertion order and, per read, the supported allele per call (`XA`).
* `GenotypingParams::min_af` is now reachable from the command line (`--minimum-allele-fraction`); verified against
  GATK with 0.05 (no ERC) and 0.01 (GVCF).
* Verification of both features: `crates/m2-refconf/NOTES.md`, `crates/m2-bamout/NOTES.md`.

## Force-calling, `--independent-mates`, `OriginalAlignment` (feat/forcecall)

* `resources::VcfSites` keeps FILTER (`Site::filtered`) and offers `records_overlapping` / `next_covered_locus`;
  `ActiveRegionResources { given_alleles, force_call_filtered }` implements the force-active hook of `m2-active`.
* `given_alleles::given_alleles_for_region` = `featureContext.getValues(MTAC.alleles)` for the padded span of the
  region, minus filtered records unless `--force-call-filtered-alleles`, through
  `GATKVariantContextUtils.splitVariantContextToEvents` (one minimal-representation `Event` per alt allele).
  Symbolic / spanning-deletion alleles are dropped (GATK skips them in `addGivenAlleles`); a record whose REF
  does not start an event GATK can build is ignored. Monomorphic records only force activity.
* `call_mutations_given(.., given_alleles)`: `forcedAlleles = allelesConsistentWithGivenAlleles(givenAlleles,
  mergedVC)` bypass the emission LOD and the normal LOD tests; `potentialSomaticEventsInRegion` (ECNT) is
  unchanged by forcing.
* `GenotypingParams::independent_mates`: every read is its own fragment
  (`AlleleLikelihoods::group_reads_independently`). Java iterates a `HashMap<GATKRead, ..>` here, whose order
  comes from `SAMRecord.hashCode()` and cannot be reproduced; reads are taken in read order. All GATK comparisons
  run so far are nevertheless byte-identical (the order only affects floating point summation order).
* `GenotypingParams::original_alignment_annotation`: INFO `OCM` (`annotations::original_alignment`), the number
  of informative reads of all samples supporting the alt allele with the highest TLOD whose `OA` tag names
  another contig.

## Annotation plugin (`src/ann_config.rs`, `ann_ext.rs`, `ann_stats.rs`, `ann_header.rs`)

`-A`, `-G`, `-AX`, `--disable-tool-default-annotations`, `--enable-all-annotations` with all 55 annotation classes
and 12 groups of GATK 4.6.1.0.

* `AnnotationConfig::resolve` is `GATKAnnotationPluginDescriptor` (errors and warnings included). The default set,
  and the default set plus OriginalAlignment, stay on the old path (`GenotypingParams::annotations == None`); the
  default header is the old static table. Any other set uses `ann_ext::annotate_context_ext`, and the header is
  `ann_header::BASE_HEADER_LINES` plus the lines of the enabled annotations (`ann_header.rs` was generated from
  GATK runs of each annotation alone).
* Ground truth was GATK's output, including what an annotation silently does not do under Mutect2. Header only, no
  record output: AS_InbreedingCoeff, AS_QualByDepth, QualByDepth, InbreedingCoeff, ExcessHet, PossibleDeNovo,
  TransmittedSingleton, RawGtCount, AlleleFraction, CycleSkipStatus (needs `--flow-order-for-annotations`).
  GenotypeSummaries only emits `NCC=0`.
* Engine order: genotype annotations first, INFO annotations see the annotated genotypes. Consequences ported:
  FisherStrand / StrandOddsRatio sum the per-sample `SB` tables (`MIN_COUNT` 2 / 0); AS_FisherStrand and
  AS_StrandOddsRatio emit only when StrandBiasBySample is off; without DepthPerAlleleBySample the `AD` is the
  rounded effective count that `SomaticGenotypingEngine.addGenotypes` sets.
* Allele order of the likelihoods is the iteration order of a Java `HashMap<Allele, ..>`
  (`ann_stats::java_hashmap_order`); it shows in `BQHIST` and `DD` / `DF`.
* Rank sum tests (`MannWhitneyU`, exact permutation for small samples), Fisher's exact test (commons-math
  hypergeometric), SOR, RMS mapping quality and the number formats (`%.3f`, `%.2f`, `DecimalFormat #.##`) are in
  `ann_stats.rs` / `ann_ext.rs`; `cmath.rs` / `fastmath.rs` are copies of the m2-filter ports (no crate dependency).
* AllelePseudoDepth with the default `--dirichlet-keep-prior-in-count false` is history dependent in GATK: the
  cached prior array of an allele count is zeroed the first time a sample without reads is annotated with it.
  Both outcomes are computed and the right one is picked when records are written in order (`resolve_apd`), so
  the output is identical at any thread count. `--dirichlet-*` and `--pseudo-count-weight-decay-rate` themselves
  remain unsupported (defaults only).
* Flow annotations (GcContent, HmerIndelLength, HmerIndelNuc, HmerMotifs, IndelClassify, IndelLength, VariantType)
  use `FlowAnnotatorBase`'s default flow order `TGCA`.
* Pedigree annotations: `--pedigree` / `--founder-id` are validated (GATK's error without a pedigree annotation);
  the pedigree is not read, because none of the pedigree annotations emits anything on Mutect2 output.

## Allele filtering, AllelePseudoDepth arguments, CycleSkipStatus, Mutect3 dataset (p3/engine-b)

* `allele_filter.rs`: `AlleleFilteringMutect` / `AlleleFiltering` (`--flow-filter-alleles`,
  `-qual-threshold`, `-sor-threshold`, `--flow-filter-lone-alleles`; the binary calls it between the likelihoods
  and `callMutations`, like `Mutect2Engine.callRegion`). Java iterates a `HashSet<Haplotype>` copy, a two-key
  `HashMap<Allele, ...>` (alt allele and its `InverseAllele`) and the `HashMap` of `removeAllelesToSubset`; the
  three orders are reproduced from the hash codes (`Haplotype.hashCode = Arrays.hashCode(bases)`, htsjdk
  `SimpleAllele.hashCode = 31 * Arrays.hashCode(bases) + Boolean.hashCode(isRef)`). `equalUpToHmerChange`
  compares boxed `Integer`s by identity in Java, which is false above 127; kept.
  `--flow-filter-alleles-debug-graphs` only warns (GATK writes `.dot` files of the allele graph).
* `ann_ext.rs`: `--dirichlet-prior-pseudo-count`, `--dirichlet-keep-prior-in-count`,
  `--pseudo-count-weight-decay-rate` (`AllelePseudoDepth`: DD / DF), `--flow-order-for-annotations` (repeatable,
  `[read group:]order`) for `CycleSkipStatus` (`X_CSS`) and the other `FlowAnnotatorBase` annotations.
  Verified: 3 argument sets each x NA12878 WGS (450 records) / HCC1143 T/N (9) / DREAM 4 T/N (118), identical.
* `mutect3.rs`: `Mutect3DatasetEngine.addData` and `FeaturizedReadSets` (`--mutect3-dataset` and its six
  arguments). One hook in `call_mutations_full` after the annotations collects a `Datum` per call in a
  thread-local list (`take_pending`): reference bases, POPAF / TLOD / NALOD, summed ADs, truth flags
  (`--mutect3-training-truth`: unfiltered records starting at the merged variant, alleles re-padded to the longest
  reference), the `AssemblyComplexity` triple (`ann_ext::assembly_complexity`, shared with the annotation) and the
  featurized tumor reads (read group index, MQ, base quality, strand, position, fragment ends or `si` / `rq` in
  ULTIMA mode, Smith-Waterman against the best haplotype, mismatch / indel counts in four distance ranges).
  `Writer` does what depends on the calls before: the training labels (the `unmatchedArtifactAltCounts` queues per
  SNV / insertion / deletion), the final downsampling of alt reads and the text. The binary feeds it in region
  order, so the file does not depend on `--threads`.
  * Not reproducible: GATK downsamples with `Collections.shuffle(list)`, i.e. an unseeded `java.util.Random`;
    two GATK runs differ. Here the kept reads are a fixed function of contig, position and allele (SplitMix64
    Fisher-Yates). Reads are only dropped when an allele has more than `--mutect3-ref-downsample` (10) /
    `--mutect3-alt-downsample` (20) reads, and in training mode for `VARIANT` data, which are cut to the alt count
    of an earlier artifact.
  * GATK's normal read vectors are computed and never written; not computed here.
  * ILLUMINA mode calls `read.getMateStart()`, which throws for an unpaired read; here the region fails with the
    same message ("Cannot get mate information for an unpaired read"). A symbolic alt (`<NON_REF>` with `-ERC`)
    prints as the empty string (`Allele.getBaseString()`). The contig index is the index in the best available
    dictionary (the reference's, or `--sequence-dictionary`), not in the reads' header.
  * Verified against GATK 4.6.1.0 (VCF records, `.stats`, dataset, `contigs.table`, `read-groups.table`
    byte-identical; limits of 100,000 where the choice of reads would otherwise be random): NA12878 WGS
    20:10.0-10.2 Mb (484 data, 33,080 lines; also with `--bam-output`, with `--mutect3-training-truth` and with
    `-ERC GVCF`: 1,178 data), NA12878 exome (250), HCC1143 T/N with `-RF PairedReadFilter` (10; training mode with
    ratio 3 and a germline resource: 8), DREAM 4 T/N (118; training 113, with and without a germline resource),
    DREAM 1 T/N (11; training: empty file in both), ULTIMA mode on two Ultima BAMs with the default engine and
    `--flow-mode STANDARD / ADVANCED` (13 / 15 / 96 / 75 data; ADVANCED + training 39). With the default limits or
    downsampled training data (6 runs) every datum has the same header, counts and tail lines as GATK's, and the
    reads are a subset of the undownsampled run's reads for that site and allele (`cmpds.py`-style check; 431 of
    484 data differ in the reads chosen on WGS). 1 and 4 threads give the same file.
  * `--mutect3-training-mode` also makes every site that passes the tumor log odds active
    (`m2-active`, `Params::mutect3_training_mode`): the `--assembly-region-out` file of a DREAM 4 T/N run is
    byte-identical to GATK's (40,374 lines; 26,726 lines differ from the run without the flag).

## Resources read on demand (stage 8, `src/resources.rs`)

`VcfSites` holds a resource in one of three ways that answer every query identically:

* all records in memory (a small or unindexed file without intervals);
* the records near the traversal intervals (`open_within`, small or unindexed file);
* nothing up front (`Lazy`): a block-gzipped file of `LAZY_MIN_BYTES` (32 MB) or more with a `.tbi`, and every
  remote file with a `.tbi`, is read in chunks of `CHUNK_BP` (262,144) bases through the index when a query needs
  them. A chunk holds every record OVERLAPPING its range (so a record spanning a boundary is in both chunks) sorted
  by start with file order among equal starts, which is the order of the in-memory table. A cache keeps
  4 chunks per core (at least 32) and drops the least recently used one. Readers come from a pool (one per
  thread that loads at the same moment).

Why each query is unchanged: `starting_at(pos)` and `overlapping(pos)` look only at the chunk of `pos`, which
contains all records touching `pos`. `records_overlapping(start, end)` walks the chunks of the range and takes
from every chunk after the first only the records that begin inside it. `next_covered_locus` searches the chunk of
`pos` and then streams the rest of the contig straight from the file up to the first accepted record;
`ActiveRegionResources` remembers the last answer, which also answers every later question up to that locus.
The active-region side keeps its current chunk per traversal (`Cursor`), so a walk along a contig takes the
cache lock once per chunk.

`M2_RESOURCE_LAZY_MIN_BYTES`, `M2_RESOURCE_CHUNK_BP` and `M2_RESOURCE_CACHE_CHUNKS` override the three numbers
(tests force tiny chunks and a cache of 1-3 chunks). None changes the output.

Checked against GATK 4.6.1.0 (`tests/resource_windows.rs` for the queries; the realism cases
`resource_on_demand*` through the binary):

* b37, 9 configurations (germline, PoN, `--alleles` with and without `--force-call-filtered-alleles`,
  `--genotype-germline-sites --genotype-pon-sites`, with and without `-L`, tumor-only and tumor-normal), each in
  three modes (in memory / on demand / on demand with chunks of 777-3001 bases and 1-2 chunks kept): 27 runs
  identical to GATK.
* hg38 with the full gnomAD (3.2 GB) and the 1000 Genomes panel, the 8 configurations of
  `benchmarks/realism/c3.sh`: 24 runs identical. Reading on demand was also faster than loading the records near
  the intervals (0.8 s instead of 4.0 s for 1.2 Mb), which is why it no longer depends on `-L`.
* genome-wide: `-L chr1 ... -L chrY -L chrM` (3.1 Gb) on a 33 MB tumor-normal extract: identical (6 records and
  the stats file); GATK 501 s, the port 7.8 s, peak 2.1 GB. Without any `-L` GATK runs out of heap in the decoy
  contigs (6 GB and 11 GB heaps tried); the records it wrote before are the port's.

Not done: a large resource without a `.tbi` (plain text with a Tribble `.idx`, as in the b37 best-practices
bucket, or gzip without index) is still loaded whole; `CreateSomaticPanelOfNormals --germline-resource` keeps
24 bytes per record of its resource.
