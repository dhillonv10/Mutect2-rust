#!/bin/bash
# Regenerates the end-to-end fixtures from a real GATK 4.6.1.0 Mutect2 run.
#
# One-time setup (W = work dir):
#   cp $GATK_SRC/src/main/java/org/broadinstitute/hellbender/tools/walkers/mutect/Mutect2Engine.java $W/javasrc/
#   (cd $W/javasrc && patch < Mutect2Engine.patch) ; cp M2Dump.java $W/javasrc/
#   javac -nowarn -cp $JAR -d $W/classes $W/javasrc/*.java
# The patched Mutect2Engine (3 added lines around the likelihood section of callRegion) shadows the class in the
# jar because $W/classes precedes it on the class path. M2Dump writes, per called region, the inputs of
# computeReadLikelihoods and the state of the AlleleLikelihoods right after changeEvidence().
#
# usage: run_dump.sh <i> <tag> [extra Mutect2 args...]
#   run_dump.sh 1 gkl                                              (default FASTEST_AVAILABLE = native GKL)
#   run_dump.sh 1 logless --pair-hmm-implementation LOGLESS_CACHING
# env: M2DUMP_EVERY=n keeps every n-th region, M2DUMP_MAXREADS=n skips regions with more reads.
i=$1; tag=$2; shift 2
D=${DATA:-/home/user/data}; W=${W:-/tmp/claude-0/s/172531291293/scratchpad/likelihood}
JAR=${JAR:-/home/user/ref/gatk-4.6.1.0/gatk-package-4.6.1.0-local.jar}
N=$(python3 -c "import pysam;print(pysam.AlignmentFile('$D/normal_$i.bam').header['RG'][0]['SM'])")
export M2DUMP_FILE=${M2DUMP_FILE:-$W/dump_${i}_$tag.txt}
java -Xmx8g -cp $W/classes:$JAR org.broadinstitute.hellbender.Main Mutect2 -R $D/human_g1k_v37.20.21.fasta -I $D/tumor_$i.bam -I $D/normal_$i.bam -normal "$N" -L 20 -O $W/out_${i}_$tag.vcf "$@" > $W/log_${i}_$tag.txt 2>&1
