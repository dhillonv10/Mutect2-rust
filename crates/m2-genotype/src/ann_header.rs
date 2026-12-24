//! `##INFO` / `##FORMAT` header lines of each annotation (generated from GATK 4.6.1.0 runs with
//! `--disable-tool-default-annotations -A <annotation>`), and the lines Mutect2 always writes.

/// Indexed by `Ann as usize`.
pub const ANNOTATION_HEADER_LINES: [&[&str]; 55] = [
    // AS_BaseQualityRankSumTest
    &[r##"##INFO=<ID=AS_BaseQRankSum,Number=A,Type=Float,Description="allele specific Z-score from Wilcoxon rank sum test of each Alt Vs. Ref base qualities">"##],
    // AS_FisherStrand
    &[r##"##INFO=<ID=AS_FS,Number=A,Type=Float,Description="allele specific phred-scaled p-value using Fisher's exact test to detect strand bias of each alt allele">"##],
    // AS_InbreedingCoeff
    &[r##"##INFO=<ID=AS_InbreedingCoeff,Number=A,Type=Float,Description="Allele-specific inbreeding coefficient as estimated from the genotype likelihoods per-sample when compared against the Hardy-Weinberg expectation">"##],
    // AS_MappingQualityRankSumTest
    &[r##"##INFO=<ID=AS_MQRankSum,Number=A,Type=Float,Description="Allele-specific Mapping Quality Rank Sum">"##],
    // AS_QualByDepth
    &[r##"##INFO=<ID=AS_QD,Number=A,Type=Float,Description="Allele-specific Variant Confidence/Quality by Depth">"##],
    // AS_RMSMappingQuality
    &[r##"##INFO=<ID=AS_MQ,Number=A,Type=Float,Description="Allele-specific RMS Mapping Quality">"##],
    // AS_ReadPosRankSumTest
    &[r##"##INFO=<ID=AS_ReadPosRankSum,Number=A,Type=Float,Description="allele specific Z-score from Wilcoxon rank sum test of each Alt vs. Ref read position bias">"##],
    // AS_StrandBiasMutectAnnotation
    &[r##"##INFO=<ID=AS_SB_TABLE,Number=1,Type=String,Description="Allele-specific forward/reverse read counts for strand bias tests. Includes the reference and alleles separated by |.">"##],
    // AS_StrandOddsRatio
    &[r##"##INFO=<ID=AS_SOR,Number=A,Type=Float,Description="Allele specific strand Odds Ratio of 2x|Alts| contingency table to detect allele specific strand bias">"##],
    // AlleleFraction
    &[],
    // AllelePseudoDepth
    &[r##"##FORMAT=<ID=DD,Number=R,Type=Float,Description="Allele depth based on Dirichlet posterior pseudo-counts">"##, r##"##FORMAT=<ID=DF,Number=R,Type=Float,Description="Allele Fraction based on Dirichlet posterior pseudo-counts">"##],
    // AssemblyComplexity
    &[r##"##INFO=<ID=HAPCOMP,Number=A,Type=Integer,Description="Edit distances of each alt allele's most common supporting haplotype from closest germline haplotype, excluding differences at the site in question.">"##, r##"##INFO=<ID=HAPDOM,Number=A,Type=Float,Description="For each alt allele, fraction of read support that best fits the most-supported haplotype containing the allele">"##, r##"##INFO=<ID=HEC,Number=.,Type=Integer,Description="Counts of support for haplotype groups excluding difference at the site in question.">"##],
    // BaseQuality
    &[r##"##INFO=<ID=MBQ,Number=R,Type=Integer,Description="median base quality by allele">"##],
    // BaseQualityHistogram
    &[r##"##INFO=<ID=BQHIST,Number=A,Type=Integer,Description="Base quality counts for each allele represented sparsely as alternating entries of qualities and counts for each allele.For example [10,1,0,20,0,1] means one ref base with quality 10 and one alt base with quality 20.">"##],
    // BaseQualityRankSumTest
    &[r##"##INFO=<ID=BaseQRankSum,Number=1,Type=Float,Description="Z-score from Wilcoxon rank sum test of Alt Vs. Ref base qualities">"##],
    // ChromosomeCounts
    &[r##"##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count in genotypes, for each ALT allele, in the same order as listed">"##, r##"##INFO=<ID=AF,Number=A,Type=Float,Description="Allele Frequency, for each ALT allele, in the same order as listed">"##, r##"##INFO=<ID=AN,Number=1,Type=Integer,Description="Total number of alleles in called genotypes">"##],
    // ClippingRankSumTest
    &[r##"##INFO=<ID=ClippingRankSum,Number=1,Type=Float,Description="Z-score From Wilcoxon rank sum test of Alt vs. Ref number of hard clipped bases">"##],
    // CountNs
    &[],
    // Coverage
    &[r##"##INFO=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth; some reads may have been filtered">"##],
    // CycleSkipStatus
    &[r##"##INFO=<ID=X_CSS,Number=A,Type=String,Description="Flow: cycle skip status: cycle-skip, possible-cycle-skip, non-skip">"##],
    // DepthPerAlleleBySample
    &[],
    // DepthPerSampleHC
    &[],
    // ExcessHet
    &[r##"##INFO=<ID=ExcessHet,Number=1,Type=Float,Description="Phred-scaled p-value for exact test of excess heterozygosity">"##],
    // FisherStrand
    &[r##"##INFO=<ID=FS,Number=1,Type=Float,Description="Phred-scaled p-value using Fisher's exact test to detect strand bias">"##],
    // FragmentDepthPerAlleleBySample
    &[r##"##FORMAT=<ID=FAD,Number=R,Type=Integer,Description="Count of fragments supporting each allele.">"##],
    // FragmentLength
    &[r##"##INFO=<ID=MFRL,Number=R,Type=Integer,Description="median fragment length by allele">"##],
    // GcContent
    &[r##"##INFO=<ID=X_GCC,Number=1,Type=Float,Description="Flow: percentage of G or C in the window around hmer">"##],
    // GenotypeSummaries
    &[r##"##INFO=<ID=GQ_MEAN,Number=1,Type=Float,Description="Mean of all GQ values">"##, r##"##INFO=<ID=GQ_STDDEV,Number=1,Type=Float,Description="Standard deviation of all GQ values">"##, r##"##INFO=<ID=NCC,Number=1,Type=Integer,Description="Number of no-called samples">"##],
    // HaplotypeFilteringAnnotation
    &[r##"##INFO=<ID=ASSEMBLED_HAPS,Number=1,Type=Integer,Description="Haplotypes detected by the assembly region before haplotype filtering is applied">"##, r##"##INFO=<ID=FILTERED_HAPS,Number=1,Type=Integer,Description="Haplotypes filtered out by the haplotype filtering code">"##],
    // HmerIndelLength
    &[r##"##INFO=<ID=X_HIL,Number=A,Type=Integer,Description="Flow: length of the hmer indel, if so">"##],
    // HmerIndelNuc
    &[r##"##INFO=<ID=X_HIN,Number=A,Type=String,Description="Flow: nucleotide of the hmer indel, if so">"##],
    // HmerMotifs
    &[r##"##INFO=<ID=X_LM,Number=A,Type=String,Description="Flow: motif to the left of the indel">"##, r##"##INFO=<ID=X_RM,Number=A,Type=String,Description="Flow: motif to the right of the indel">"##],
    // InbreedingCoeff
    &[r##"##INFO=<ID=InbreedingCoeff,Number=1,Type=Float,Description="Inbreeding coefficient as estimated from the genotype likelihoods per-sample when compared against the Hardy-Weinberg expectation">"##],
    // IndelClassify
    &[r##"##INFO=<ID=X_IC,Number=A,Type=String,Description="Flow: indel class: ins, del, NA">"##],
    // IndelLength
    &[r##"##INFO=<ID=X_IL,Number=A,Type=Integer,Description="Flow: length of indel">"##],
    // LikelihoodRankSumTest
    &[r##"##INFO=<ID=LikelihoodRankSum,Number=1,Type=Float,Description="Z-score from Wilcoxon rank sum test of Alt Vs. Ref haplotype likelihoods">"##],
    // MappingQuality
    &[r##"##INFO=<ID=MMQ,Number=R,Type=Integer,Description="median mapping quality by allele">"##],
    // MappingQualityRankSumTest
    &[r##"##INFO=<ID=MQRankSum,Number=1,Type=Float,Description="Z-score From Wilcoxon rank sum test of Alt vs. Ref read mapping qualities">"##],
    // MappingQualityZero
    &[r##"##INFO=<ID=MQ0,Number=1,Type=Integer,Description="Total Mapping Quality Zero Reads">"##],
    // OrientationBiasReadCounts
    &[r##"##FORMAT=<ID=F1R2,Number=R,Type=Integer,Description="Count of reads in F1R2 pair orientation supporting each allele">"##, r##"##FORMAT=<ID=F2R1,Number=R,Type=Integer,Description="Count of reads in F2R1 pair orientation supporting each allele">"##],
    // OriginalAlignment
    &[],
    // PossibleDeNovo
    &[r##"##INFO=<ID=hiConfDeNovo,Number=1,Type=String,Description="High confidence possible de novo mutation (GQ >= 20 for all trio members)=[comma-delimited list of child samples]">"##, r##"##INFO=<ID=loConfDeNovo,Number=1,Type=String,Description="Low confidence possible de novo mutation (GQ >= 10 for child, GQ > 0 for parents)=[comma-delimited list of child samples]">"##],
    // QualByDepth
    &[r##"##INFO=<ID=QD,Number=1,Type=Float,Description="Variant Confidence/Quality by Depth">"##],
    // RMSMappingQuality
    &[r##"##INFO=<ID=MQ,Number=1,Type=Float,Description="RMS Mapping Quality">"##],
    // RawGtCount
    &[r##"##INFO=<ID=RAW_GT_COUNT,Number=3,Type=Integer,Description="Counts of genotypes w.r.t. the reference allele in the following order: 0/0, 0/*, */*, i.e. all alts lumped together; for use in calculating excess heterozygosity">"##],
    // ReadPosRankSumTest
    &[r##"##INFO=<ID=ReadPosRankSum,Number=1,Type=Float,Description="Z-score from Wilcoxon rank sum test of Alt vs. Ref read position bias">"##],
    // ReadPosition
    &[r##"##INFO=<ID=MPOS,Number=A,Type=Integer,Description="median distance from end of read">"##],
    // ReferenceBases
    &[r##"##INFO=<ID=REF_BASES,Number=1,Type=String,Description="local reference bases.">"##],
    // SampleList
    &[r##"##INFO=<ID=Samples,Number=.,Type=String,Description="List of polymorphic samples">"##],
    // StrandBiasBySample
    &[r##"##FORMAT=<ID=SB,Number=4,Type=Integer,Description="Per-sample component statistics which comprise the Fisher's Exact Test to detect strand bias.">"##],
    // StrandOddsRatio
    &[r##"##INFO=<ID=SOR,Number=1,Type=Float,Description="Symmetric Odds Ratio of 2x2 contingency table to detect strand bias">"##],
    // TandemRepeat
    &[r##"##INFO=<ID=RPA,Number=R,Type=Integer,Description="Number of times tandem repeat unit is repeated, for each allele (including reference)">"##, r##"##INFO=<ID=RU,Number=1,Type=String,Description="Tandem repeat unit (bases)">"##, r##"##INFO=<ID=STR,Number=0,Type=Flag,Description="Variant is a short tandem repeat">"##],
    // TransmittedSingleton
    &[r##"##INFO=<ID=nonTransmittedSingleton,Number=1,Type=String,Description="Possible non transmitted singleton (site with AC=1 in just one parent). Parent ID is listed.">"##, r##"##INFO=<ID=transmittedSingleton,Number=1,Type=String,Description="Possible transmitted singleton (site with AC=2 from parent and child). Parent ID is listed.">"##],
    // UniqueAltReadCount
    &[],
    // VariantType
    &[r##"##INFO=<ID=VARIANT_TYPE,Number=1,Type=String,Description="Flow: type of variant: SNP/NON-H-INDEL/H-INDEL">"##],
];

/// The lines every Mutect2 VCF has whatever the annotations (`Mutect2Engine.writeHeader`).
pub const BASE_HEADER_LINES: &[&str] = &[
    r##"##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for the ref and alt alleles in the order listed">"##,
    r##"##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele fractions of alternate alleles in the tumor">"##,
    r##"##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth (reads with MQ=255 or with bad mates are filtered)">"##,
    r##"##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">"##,
    r##"##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">"##,
    r##"##FORMAT=<ID=PGT,Number=1,Type=String,Description="Physical phasing haplotype information, describing how the alternate alleles are phased in relation to one another; will always be heterozygous and is not intended to describe called alleles">"##,
    r##"##FORMAT=<ID=PID,Number=1,Type=String,Description="Physical phasing ID information, where each unique ID within a given sample (but not across samples) connects records within a phasing group">"##,
    r##"##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Normalized, Phred-scaled likelihoods for genotypes as defined in the VCF specification">"##,
    r##"##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phasing set (typically the position of the first variant in the set)">"##,
    r##"##INFO=<ID=AS_UNIQ_ALT_READ_COUNT,Number=A,Type=Integer,Description="Number of reads with unique start and mate end positions for each alt at a variant site">"##,
    r##"##INFO=<ID=CONTQ,Number=1,Type=Float,Description="Phred-scaled qualities that alt allele are not due to contamination">"##,
    r##"##INFO=<ID=ECNT,Number=1,Type=Integer,Description="Number of potential somatic events in the assembly region">"##,
    r##"##INFO=<ID=ECNTH,Number=A,Type=Integer,Description="Number of somatic events in best supporting haplotype for each alt allele">"##,
    r##"##INFO=<ID=GERMQ,Number=1,Type=Integer,Description="Phred-scaled quality that alt alleles are not germline variants">"##,
    r##"##INFO=<ID=NALOD,Number=A,Type=Float,Description="Log 10 odds of artifact in normal with same allele fraction as tumor">"##,
    r##"##INFO=<ID=NCount,Number=1,Type=Integer,Description="Count of N bases in the pileup">"##,
    r##"##INFO=<ID=NLOD,Number=A,Type=Float,Description="Normal log 10 likelihood ratio of diploid het or hom alt genotypes">"##,
    r##"##INFO=<ID=OCM,Number=1,Type=Integer,Description="Number of alt reads whose original alignment doesn't match the current contig.">"##,
    r##"##INFO=<ID=PON,Number=0,Type=Flag,Description="site found in panel of normals">"##,
    r##"##INFO=<ID=POPAF,Number=A,Type=Float,Description="negative log 10 population allele frequencies of alt alleles">"##,
    r##"##INFO=<ID=ROQ,Number=1,Type=Float,Description="Phred-scaled qualities that alt allele are not due to read orientation artifact">"##,
    r##"##INFO=<ID=SEQQ,Number=1,Type=Integer,Description="Phred-scaled quality that alt alleles are not sequencing errors">"##,
    r##"##INFO=<ID=STRANDQ,Number=1,Type=Integer,Description="Phred-scaled quality of strand bias artifact">"##,
    r##"##INFO=<ID=STRQ,Number=1,Type=Integer,Description="Phred-scaled quality that alt alleles in STRs are not polymerase slippage errors">"##,
    r##"##INFO=<ID=TLOD,Number=A,Type=Float,Description="Log 10 likelihood ratio score of variant existing versus not existing">"##,
    r##"##MutectVersion=2.2"##,
    r##"##filtering_status=Warning: unfiltered Mutect 2 calls.  Please run FilterMutectCalls to remove false positives."##,
    r##"##source=Mutect2"##,
];
