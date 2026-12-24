#!/bin/bash
# usage: filter_eval.sh <unfiltered.vcf> <i> <label>  -> runs GATK FilterMutectCalls and evaluates against DREAM truth i
V=$1; i=$2; L=$3; D=/home/user/data; S=/home/user/mutect2-rs/scripts
java -Xmx4g -jar /home/user/ref/gatk-4.6.1.0/gatk-package-4.6.1.0-local.jar FilterMutectCalls -R $D/human_g1k_v37.20.21.fasta -V $V -O ${V%.vcf}.filtered.vcf > ${V%.vcf}.filter.log 2>&1 || { echo "FilterMutectCalls FAILED for $V"; tail -5 ${V%.vcf}.filter.log; exit 1; }
python3 $S/eval_truth.py $D/dream/vcfs/sample_$i.vcf $V --mask $D/dream/masks/mask$i.list --label ${L}_unfiltered
python3 $S/eval_truth.py $D/dream/vcfs/sample_$i.vcf ${V%.vcf}.filtered.vcf --mask $D/dream/masks/mask$i.list --pass-only --label ${L}_filtered
