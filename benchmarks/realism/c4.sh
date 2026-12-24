#!/bin/bash
# AVX2-flavour check: GATK with the GKL PairHMM patched to take its AVX (non-512) kernel vs stock GATK (AVX-512) outputs
cd $(dirname $0); D=/home/user/data; J=/home/user/ref/gatk-4.6.1.0/gatk-package-4.6.1.0-local.jar; R=$D/human_g1k_v37.20.21.fasta; V=/home/user/bench/val
N1=synthetic.challenge.set1.normal; N2=synthetic.challenge.set2.normal; N3=G15512.prenormal.sorted; N4=synthetic.challenge.set4.normal
v() { L=$1; shift; java -Xmx8g -cp gklavx:$J org.broadinstitute.hellbender.Main Mutect2 -R $R -O avx/$L.vcf "$@" > avx/$L.log 2>&1
  n=$(diff <(grep -v '^##' $V/$L.gatk.vcf) <(grep -v '^##' avx/$L.vcf) | grep -c '^<'); cmp -s $V/$L.gatk.vcf.stats avx/$L.vcf.stats && s=same || s=DIFF
  echo "AVX $L records=$(grep -vc '^#' avx/$L.vcf) differing_lines=$n stats=$s"; }
for i in 1 2 3 4; do eval n=\$N$i; v tn_$i -I $D/tumor_$i.bam -I $D/normal_$i.bam -normal $n -L 20; done
v hcc_tn -I $D/hcc/HCC1143.20_21.bam -I $D/hcc/HCC1143_normal.20_21.bam -normal HCC1143_BL -L 20 -L 21
v to_1 -I $D/tumor_1.bam -L 20
v to_4 -I $D/tumor_4.bam -L 20
v wgs_na12878 -I $D/CEUTrio.HiSeq.WGS.b37.NA12878.20.21.bam -L 20:9999000-10230000
v wex_na12878 -I $D/NexPond-377866.NA12878.WEX.20.21.with.unmapped.bam -L 20 -L 21
v tn4_germline -I $D/tumor_4.bam -I $D/normal_4.bam -normal $N4 -L 20 --germline-resource $D/very-small-gnomad.vcf
v to3_germline_pon -I $D/tumor_3.bam -L 20 --germline-resource $D/very-small-gnomad.vcf --panel-of-normals $D/very-small-gnomad.vcf
v multi_3_4 -I $D/tumor_3.bam -I $D/tumor_4.bam -I $D/normal_3.bam -I $D/normal_4.bam -normal $N3 -normal $N4 -L 20
v tn2_intervals -I $D/tumor_2.bam -I $D/normal_2.bam -normal $N2 -L 20:1-10000000 -L 20:10000001-20000000 -L 20:25000000-25000500 -L 20:30000000-63025520
v hcc_tumor_only -I $D/hcc/HCC1143.20_21.bam -L 20:30000000-45000000
v hcc_germline -I $D/hcc/HCC1143.20_21.bam -I $D/hcc/HCC1143_normal.20_21.bam -normal HCC1143_BL -L 21 --germline-resource $D/very-small-gnomad.vcf
