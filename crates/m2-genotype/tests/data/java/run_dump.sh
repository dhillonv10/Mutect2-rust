#!/bin/bash
# usage: run_dump.sh <i> <tag> <tn|to> [extra Mutect2 args...]
i=$1; tag=$2; mode=$3; shift 3
D=/home/user/data; W=/tmp/claude-0/s/172531291293/scratchpad/genotype
JAR=/home/user/ref/gatk-4.6.1.0/gatk-package-4.6.1.0-local.jar
export M2DUMP_FILE=$W/dump_${i}_$tag.txt
if [ "$mode" = tn ]; then
N=$(python3 -c "import pysam;print(pysam.AlignmentFile('$D/normal_$i.bam').header['RG'][0]['SM'])")
java -Xmx3g -cp $W/classes:$JAR org.broadinstitute.hellbender.Main Mutect2 -R $D/human_g1k_v37.20.21.fasta -I $D/tumor_$i.bam -I $D/normal_$i.bam -normal "$N" -L 20 -O $W/out_${i}_$tag.vcf "$@" > $W/log_${i}_$tag.txt 2>&1
else
java -Xmx3g -cp $W/classes:$JAR org.broadinstitute.hellbender.Main Mutect2 -R $D/human_g1k_v37.20.21.fasta -I $D/tumor_$i.bam -L 20 -O $W/out_${i}_$tag.vcf "$@" > $W/log_${i}_$tag.txt 2>&1
fi
