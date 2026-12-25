#!/bin/bash
# The variant-calling half of scripts/mitochondria_m2_wdl (AlignAndCall.wdl and the last task of
# MitochondriaPipeline.wdl, GATK 4.6.1.0), task by task, with one engine.
#   mito_wdl.sh gatk|rust OUT_DIR
# Inputs are the two alignments the WDL makes before calling: the reads aligned to chrM and to chrM shifted by 8000
# bases. Tasks: M2 as CallMt, M2 as CallShiftedMt, LiftoverAndCombineVcfs (LiftoverVcf, MergeVcfs), MergeStats,
# Filter as InitialFilter (FilterMutectCalls --mitochondria-mode, VariantFiltration with the blacklist),
# SplitMultiAllelicsAndRemoveNonPassSites (LeftAlignAndTrimVariants, SelectVariants), Filter as FilterContamination,
# SplitMultiAllelicSites. Then the two tasks the later versions of the WDL add: FilterNuMTs (NuMTFilterTool) and
# FilterLowHetSites (MTLowHeteroplasmyFilterTool).
# Not run (not ported, see README "Not ported"): SubsetBamToChrM (PrintReads), RevertSam, the alignment pipeline
# (SamToFastq, bwa, MergeBamAlignment, MarkDuplicates, SortSam), CollectWgsMetrics, CollectHsMetrics and
# GetContamination (haplochecker): the contamination it would estimate is the CONTAMINATION variable here.
set -eu
. "$(dirname "${BASH_SOURCE[0]}")/lib.sh"
MT=${MT:-/home/user/data/extra/mito-refs}
REF=${REF:-$MT/Homo_sapiens_assembly38.chrM.fasta}
SHIFTED_REF=${SHIFTED_REF:-$MT/Homo_sapiens_assembly38.chrM.shifted_by_8000_bases.fasta}
CHAIN=${CHAIN:-$MT/ShiftBack.chain}
BLACKLIST=${BLACKLIST:-$MT/blacklist_sites.hg38.chrM.bed}
BAM=${BAM:?the reads aligned to chrM}
SHIFTED_BAM=${SHIFTED_BAM:?the reads aligned to the shifted chrM}
CONTAMINATION=${CONTAMINATION:-0.0}
VAF_FILTER_THRESHOLD=${VAF_FILTER_THRESHOLD:-0.01}
AUTOSOMAL_COVERAGE=${AUTOSOMAL_COVERAGE:-30}
start "$1" "$2"

m2() { # label reference bam region output
  step $1 Mutect2 -R $2 -I $3 --read-filter MateOnSameContigOrNoMappedMateReadFilter --read-filter MateUnmappedAndUnmappedReadFilter \
    -O $5 --bam-output ${5%.vcf}.bamout.bam -L $4 --annotation StrandBiasBySample --mitochondria-mode \
    --max-reads-per-alignment-start 75 --max-mnp-distance 0
}
# task M2 as CallMt, M2 as CallShiftedMt
m2 CallMt $REF $BAM chrM:576-16024 raw.vcf
m2 CallShiftedMt $SHIFTED_REF $SHIFTED_BAM chrM:8025-9144 shifted.raw.vcf

# task LiftoverAndCombineVcfs (Picard syntax, as in the WDL)
step LiftoverVcf LiftoverVcf I=shifted.raw.vcf O=sample.shifted_back.vcf R=$REF CHAIN=$CHAIN REJECT=sample.rejected.vcf
step MergeVcfs MergeVcfs I=sample.shifted_back.vcf I=raw.vcf O=sample.merged.vcf
# task MergeStats
step MergeMutectStats MergeMutectStats --stats shifted.raw.vcf.stats --stats raw.vcf.stats -O raw.combined.stats

filter() { # label vaf-threshold contamination output-directory
  mkdir $4
  step $1.FilterMutectCalls FilterMutectCalls -V $FILTER_INPUT -R $REF -O $4/filtered.vcf --stats raw.combined.stats \
    --max-alt-allele-count 4 --mitochondria-mode --min-allele-fraction $2 --contamination-estimate $3
  step $1.VariantFiltration VariantFiltration -V $4/filtered.vcf -O $4/sample.vcf --apply-allele-specific-filters \
    --mask $BLACKLIST --mask-name "blacklisted_site"
}
# the WDL takes the blacklist with its index (GATK needs it; the port reads the mask without one)
cp $BLACKLIST blacklist.bed; BLACKLIST=blacklist.bed
step IndexFeatureFile IndexFeatureFile -I blacklist.bed
# task Filter as InitialFilter
FILTER_INPUT=sample.merged.vcf
filter InitialFilter 0 0.0 initial

# task SplitMultiAllelicsAndRemoveNonPassSites (the input of haplochecker)
step LeftAlignAndTrimVariants LeftAlignAndTrimVariants -R $REF -V initial/sample.vcf -O split.vcf --split-multi-allelics --dont-trim-alleles --keep-original-ac
step SelectVariants SelectVariants -V split.vcf -O splitAndPassOnly.vcf --exclude-filtered

# task Filter as FilterContamination
FILTER_INPUT=initial/sample.vcf
filter FilterContamination $VAF_FILTER_THRESHOLD $CONTAMINATION contamination

# task SplitMultiAllelicSites (MitochondriaPipeline.wdl)
step SplitMultiAllelicSites LeftAlignAndTrimVariants -R $REF -V contamination/sample.vcf -O sample.final.split.vcf --split-multi-allelics --dont-trim-alleles --keep-original-ac

# tasks FilterNuMTs and FilterLowHetSites of the later WDL versions
step NuMTFilterTool NuMTFilterTool -R $REF -V sample.final.split.vcf -O sample.numt.vcf --autosomal-coverage $AUTOSOMAL_COVERAGE
step MTLowHeteroplasmyFilterTool MTLowHeteroplasmyFilterTool -R $REF -V sample.numt.vcf -O sample.final.vcf --max-allowed-low-hets 3
echo "done: $OUT"
