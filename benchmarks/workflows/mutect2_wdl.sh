#!/bin/bash
# The commands of scripts/mutect2_wdl/mutect2.wdl (GATK 4.6.1.0), task by task, with one engine.
#   mutect2_wdl.sh gatk|rust OUT_DIR
# Tasks: SplitIntervals, M2 per shard (GetSampleName, Mutect2 with --bam-output and --f1r2-tar-gz, GetPileupSummaries
# for tumor and normal), MergeVCFs, MergeBamOuts (GatherBamFiles, SortSam, BuildBamIndex), MergeStats,
# MergePileupSummaries x2, LearnReadOrientationModel, CalculateContamination, Filter, FilterAlignmentArtifacts.
# Optional: Funcotator on the final VCF, with the arguments of scripts/funcotator_wdl/funcotator.wdl, when FUNCO_DS
# names a data sources directory (FUNCO_REF_VERSION, FUNCO_FORMAT=VCF|MAF, FUNCO_EXTRA_ARGS).
# Not run: the Mutect3 dataset options (Concatenate), which are not part of the default workflow.
set -eu
. "$(dirname "${BASH_SOURCE[0]}")/lib.sh"
D=${DATA:-/home/user/data}
REF=${REF:-$D/human_g1k_v37.20.21.fasta}
REF_DICT=${REF_DICT:-$D/human_g1k_v37.20.21.dict}
TUMOR=${TUMOR:-$D/tumor_4.bam}
# normal_reads is optional in the WDL: NORMAL= runs tumor-only
NORMAL=${NORMAL-$D/normal_4.bam}
GNOMAD=${GNOMAD:-$D/very-small-gnomad.vcf}
PON=${PON:-/home/user/bench/tools/pon_dream.gatk.r0.vcf}
# variants_for_contamination is optional in the WDL: CONTAM_VARIANTS= skips the pileup and contamination tasks
CONTAM_VARIANTS=${CONTAM_VARIANTS-$D/very-small-gnomad.vcf}
BWA_IMAGE=${BWA_IMAGE:-/home/user/bench/tools/bwa_image.gatk.r0.img}
INTERVALS=${INTERVALS:--L 20:10000000-11000000}
SCATTER=${SCATTER:-4}
FUNCO_DS=${FUNCO_DS:-}
FUNCO_REF_VERSION=${FUNCO_REF_VERSION:-hg19}
FUNCO_FORMAT=${FUNCO_FORMAT:-MAF}
start "$1" "$2"

# task SplitIntervals
mkdir interval-files
step SplitIntervals SplitIntervals -R $REF $INTERVALS -scatter $SCATTER -O interval-files
shards=$(ls interval-files/*.interval_list)

# task M2 (scattered)
i=0; vcfs=(); stats=(); bams=(); f1r2=(); tpile=(); npile=()
for iv in $shards; do
  s=shard$i; mkdir $s
  normal_sample_line=
  if [ -n "$NORMAL" ]; then
    step $s.GetSampleName GetSampleName -R $REF -I $NORMAL -O $s/normal_names.txt -encode
    normal_sample_line=$(awk '{ print "-normal", $0 }' $s/normal_names.txt | tr '\n' ' ')
  fi
  step $s.Mutect2 Mutect2 -R $REF -I $TUMOR ${NORMAL:+-I $NORMAL} $normal_sample_line --germline-resource $GNOMAD -pon $PON -L $iv \
    -O $s/output.vcf --bam-output $s/bamout.bam --f1r2-tar-gz $s/f1r2.tar.gz ${M2_EXTRA_ARGS:-}
  if [ -n "$CONTAM_VARIANTS" ]; then
    step $s.GetPileupSummaries.tumor GetPileupSummaries -R $REF -I $TUMOR --interval-set-rule INTERSECTION -L $iv \
      -V $CONTAM_VARIANTS -L $CONTAM_VARIANTS -O $s/tumor-pileups.table
    if [ -n "$NORMAL" ]; then
      step $s.GetPileupSummaries.normal GetPileupSummaries -R $REF -I $NORMAL --interval-set-rule INTERSECTION -L $iv \
        -V $CONTAM_VARIANTS -L $CONTAM_VARIANTS -O $s/normal-pileups.table
    fi
  fi
  vcfs+=(-I $s/output.vcf); stats+=(-stats $s/output.vcf.stats); bams+=(-I $s/bamout.bam); f1r2+=(-I $s/f1r2.tar.gz)
  tpile+=(-I $s/tumor-pileups.table); npile+=(-I $s/normal-pileups.table)
  i=$((i+1))
done

# task MergeVCFs
step MergeVcfs MergeVcfs "${vcfs[@]}" -O unfiltered.vcf
# task MergeBamOuts
step GatherBamFiles GatherBamFiles "${bams[@]}" -O unsorted.out.bam -R $REF
step SortSam SortSam -I unsorted.out.bam -O bamout.bam --SORT_ORDER coordinate -VALIDATION_STRINGENCY LENIENT
step BuildBamIndex BuildBamIndex -I bamout.bam -VALIDATION_STRINGENCY LENIENT
# task MergeStats
step MergeMutectStats MergeMutectStats "${stats[@]}" -O merged.stats
contamination=()
if [ -n "$CONTAM_VARIANTS" ]; then
  # task MergePileupSummaries (tumor, normal)
  step GatherPileupSummaries.tumor GatherPileupSummaries --sequence-dictionary $REF_DICT "${tpile[@]}" -O tumor-pileups.tsv
  matched=()
  if [ -n "$NORMAL" ]; then
    step GatherPileupSummaries.normal GatherPileupSummaries --sequence-dictionary $REF_DICT "${npile[@]}" -O normal-pileups.tsv
    matched=(-matched normal-pileups.tsv)
  fi
  # task CalculateContamination
  step CalculateContamination CalculateContamination -I tumor-pileups.tsv -O contamination.table --tumor-segmentation segments.table "${matched[@]}"
  contamination=(--contamination-table contamination.table --tumor-segmentation segments.table)
fi
# task LearnReadOrientationModel
step LearnReadOrientationModel LearnReadOrientationModel "${f1r2[@]}" -O artifact-priors.tar.gz
# task Filter
step FilterMutectCalls FilterMutectCalls -V unfiltered.vcf -R $REF -O filtered.vcf "${contamination[@]}" \
  --ob-priors artifact-priors.tar.gz -stats merged.stats --filtering-stats filtering.stats
# task FilterAlignmentArtifacts (its output is also called filtered.vcf in the WDL, in another task directory)
mkdir realignment
step FilterAlignmentArtifacts FilterAlignmentArtifacts -R $REF -V filtered.vcf -I $TUMOR --bwa-mem-index-image $BWA_IMAGE -O realignment/filtered.vcf
# task Funcotate of funcotator.wdl (optional)
if [ -n "$FUNCO_DS" ]; then
  funco_out=funcotated.$(echo $FUNCO_FORMAT | tr A-Z a-z)
  step Funcotator Funcotator --data-sources-path $FUNCO_DS --ref-version $FUNCO_REF_VERSION --output-file-format $FUNCO_FORMAT \
    -R $REF -V realignment/filtered.vcf -O $funco_out \
    --annotation-default normal_barcode:Unknown --annotation-default tumor_barcode:Unknown \
    --annotation-default Center:Unknown --annotation-default source:Unknown \
    --transcript-selection-mode CANONICAL ${FUNCO_EXTRA_ARGS:-}
fi
echo "done: $OUT"
