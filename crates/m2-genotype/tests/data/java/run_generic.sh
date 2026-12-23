#!/bin/bash
# usage: run_generic.sh <tag> <Mutect2 args...>
tag=$1; shift
D=/home/user/data; W=/tmp/claude-0/s/172531291293/scratchpad/genotype
JAR=/home/user/ref/gatk-4.6.1.0/gatk-package-4.6.1.0-local.jar
export M2DUMP_FILE=$W/dump_$tag.txt
java -Xmx3g -cp $W/classes:$JAR org.broadinstitute.hellbender.Main Mutect2 -R $D/human_g1k_v37.20.21.fasta -L 20 -O $W/out_$tag.vcf "$@" > $W/log_$tag.txt 2>&1
