#!/bin/bash
# validate.sh <label> <args common to GATK Mutect2 and mutect2-rs...>
# Runs real GATK and mutect2-rs with the same arguments and reports whether the records and .stats are byte-identical.
L=$1; shift; O=/home/user/bench/val; R=/home/user/data/human_g1k_v37.20.21.fasta
if [ ! -s $O/$L.gatk.vcf ]; then python3 /home/user/bench/timeit.py gatk_$L java -Xmx8g -jar /home/user/ref/gatk-4.6.1.0/gatk-package-4.6.1.0-local.jar Mutect2 -R $R -O $O/$L.gatk.vcf $(echo "$@" | sed "s/--threads [0-9]*//") > $O/$L.gatk.log 2>&1; grep TIMING $O/$L.gatk.log; fi
python3 /home/user/bench/timeit.py rust_$L ${M2RS:-/home/user/mutect2-rs/target/release/mutect2-rs} -R $R -O $O/$L.rust$M2TAG.vcf --quiet "$@" 2>&1 | grep -v "^\[W::"
n=$(grep -vc '^#' $O/$L.gatk.vcf)
if diff <(grep -v '^##' $O/$L.gatk.vcf) <(grep -v '^##' $O/$L.rust$M2TAG.vcf) > $O/$L$M2TAG.diff; then r="IDENTICAL"; else r="DIFFERS($(grep -c '^[<>]' $O/$L$M2TAG.diff) lines)"; fi
cmp -s $O/$L.gatk.vcf.stats $O/$L.rust$M2TAG.vcf.stats && s=same || s=DIFF
echo "VALIDATE $L records=$n result=$r stats=$s"
