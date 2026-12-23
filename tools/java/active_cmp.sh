#!/bin/bash
# usage: cmp.sh <pair> <tag> <normal:yes|no> args...
S=/tmp/claude-0/s/172531291293/scratchpad/active; D=/home/user/data; JAR=/home/user/ref/gatk-4.6.1.0/gatk-package-4.6.1.0-local.jar
i=$1; tag=$2; nrm=$3; shift 3
IN=(-I $D/tumor_$i.bam)
if [ $nrm = yes ]; then N=$(python3 -c "import pysam;print(pysam.AlignmentFile('$D/normal_$i.bam').header['RG'][0]['SM'])"); IN+=(-I $D/normal_$i.bam -normal "$N"); fi
java -Xmx6g -cp $S/classes:$JAR org.broadinstitute.hellbender.tools.walkers.mutect.DumpM2Regions -R $D/human_g1k_v37.20.21.fasta "${IN[@]}" --dump $S/j_$tag.txt "$@" > $S/j_$tag.log 2>&1; grep -c "RESULT SUCCESS" $S/j_$tag.log
/home/user/mutect2-rs/target/release/m2_regions --reference $D/human_g1k_v37.20.21.fasta "${IN[@]}" --out $S/r_$tag.tsv --dump-reads $S/r_$tag.txt --stats "$@" > $S/r_$tag.log 2>&1; grep regions $S/r_$tag.log
cmp $S/j_$tag.txt $S/r_$tag.txt && echo "READS_IDENTICAL $tag $(grep -c '^R	' $S/j_$tag.txt) regions $(grep -vc '^R	' $S/j_$tag.txt) read-lines"
echo "java $(tail -1 $S/j_$tag.txt.stats)"; grep "filtered" $S/j_$tag.log | sed 's/^.*DumpM2Regions - //' > $S/g_$tag.txt; grep filtered $S/r_$tag.log | diff - $S/g_$tag.txt > /dev/null && echo FILTERS_SAME
