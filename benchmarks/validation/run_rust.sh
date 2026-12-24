#!/bin/bash
# usage: run_rust.sh <i> [extra args] -> mutect2-rs tumor-normal on DREAM pair i, then diff vs GATK
i=$1; shift; D=/home/user/data; O=/home/user/bench/rust
N=$(python3 -c "import pysam;print(pysam.AlignmentFile('$D/normal_$i.bam').header['RG'][0]['SM'])")
python3 /home/user/bench/timeit.py rust_tn_$i /home/user/mutect2-rs/target/release/mutect2-rs -R $D/human_g1k_v37.20.21.fasta -I $D/tumor_$i.bam -I $D/normal_$i.bam -normal "$N" -L 20 -O $O/tn_$i.vcf --quiet "$@" 2>&1 | grep -v "^\[W::"
if diff <(grep -v '^##' /home/user/bench/gatk/tn_$i.vcf) <(grep -v '^##' $O/tn_$i.vcf) > $O/tn_$i.diff; then echo "pair $i: records BYTE-IDENTICAL to GATK ($(grep -vc '^#' $O/tn_$i.vcf) records)"; else echo "pair $i: DIFFERS"; python3 /home/user/mutect2-rs/scripts/compare_vcf.py /home/user/bench/gatk/tn_$i.vcf $O/tn_$i.vcf --quiet | tail -1; fi
cmp -s /home/user/bench/gatk/tn_$i.vcf.stats $O/tn_$i.vcf.stats && echo "pair $i: stats identical"
