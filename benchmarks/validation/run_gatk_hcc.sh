#!/bin/bash
# GATK Mutect2 on HCC1143 tumor/normal exome, chr20+21 (b37). usage: run_gatk_hcc.sh [label] [extra args]
L=${1:-hcc}; shift; D=/home/user/data; O=/home/user/bench/gatk_hcc
python3 /home/user/bench/timeit.py gatk_$L java -Xmx10g -jar /home/user/ref/gatk-4.6.1.0/gatk-package-4.6.1.0-local.jar Mutect2 -R $D/human_g1k_v37.20.21.fasta -I $D/hcc/HCC1143.20_21.bam -I $D/hcc/HCC1143_normal.20_21.bam -normal HCC1143_BL -L 20 -L 21 -O $O/$L.vcf "$@" > $O/$L.log 2>&1
