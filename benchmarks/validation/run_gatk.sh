#!/bin/bash
# usage: run_gatk.sh <i>  -> runs GATK Mutect2 tumor-normal on DREAM sample i
i=$1; D=/home/user/data; O=/home/user/bench/gatk
N=$(python3 -c "import pysam;print(pysam.AlignmentFile('$D/normal_$i.bam').header['RG'][0]['SM'])")
python3 /home/user/bench/timeit.py gatk_tn_$i java -Xmx8g -jar /home/user/ref/gatk-4.6.1.0/gatk-package-4.6.1.0-local.jar Mutect2 -R $D/human_g1k_v37.20.21.fasta -I $D/tumor_$i.bam -I $D/normal_$i.bam -normal "$N" -L 20 -O $O/tn_$i.vcf --assembly-region-out $O/tn_$i.regions.igv --bam-output $O/tn_$i.bamout.bam > $O/tn_$i.log 2>&1
