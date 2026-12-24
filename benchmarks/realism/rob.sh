#!/bin/bash
# Robustness: malformed / unusual inputs, GATK vs mutect2-rs (error parity, no panic, no hang)
cd $(dirname $0); C="./m2cmp.py --tsv rob.tsv --timeout 300"; P=$PWD/rob; D=/home/user/data; R=$D/human_g1k_v37.20.21.fasta; S=/home/user/wt/realism/crates/mutect2-rs/tests/data
L="-L 20:10000000-10030000"
$C rb_base Mutect2 -R $R -I $P/base.bam $L
for b in trunc trunc_noeof corrupt noindex truncidx garbageidx empty zero text norg nosm readsnorg; do $C rb_bam_$b Mutect2 -R $R -I $P/$b.bam $L; done
for b in noindex unsorted qname empty norg base; do $C rb_bam_${b}_noL Mutect2 -R $R -I $P/$b.bam; done
$C rb_sam Mutect2 -R $R -I $P/base.sam
$C rb_missing_bam Mutect2 -R $R -I $P/doesnotexist.bam $L
$C rb_dup_input Mutect2 -R $R -I $P/base.bam -I $P/base.bam $L
for v in trunc garbage empty headeronly unsorted badpos fewcols; do $C rb_germ_$v Mutect2 -R $R -I $P/base.bam $L --germline-resource $P/$v.vcf; $C rb_pon_$v Mutect2 -R $R -I $P/base.bam $L -pon $P/$v.vcf;  $C rb_alleles_$v Mutect2 -R $R -I $P/base.bam $L --alleles $P/$v.vcf; done
for v in plaingz truncgz; do $C rb_germ_$v Mutect2 -R $R -I $P/base.bam $L --germline-resource $P/$v.vcf.gz; done
$C rb_germ_missing Mutect2 -R $R -I $P/base.bam $L --germline-resource $P/nope.vcf
for r in truncref nofai badfai nodict; do $C rb_ref_$r Mutect2 -R $P/$r.fasta -I $S/tumor.bam; done
$C rb_ref_mismatch Mutect2 -R $P/mini.fasta -I $P/base.bam
$C rb_ref_wrong_hg38 Mutect2 -R /home/user/data/extra/gatk-lfs/Homo_sapiens_assembly38.20.21.fasta -I $P/base.bam
$C rb_iv_oob Mutect2 -R $R -I $P/base.bam -L 20:63025000-63026000
$C rb_iv_oob2 Mutect2 -R $R -I $P/base.bam -L 20:70000000-70001000
$C rb_iv_unknown Mutect2 -R $R -I $P/base.bam -L chr20:1-100
$C rb_iv_rev Mutect2 -R $R -I $P/base.bam -L 20:10005000-10000000
$C rb_iv_zero Mutect2 -R $R -I $P/base.bam -L 20:0-100
$C rb_iv_plus Mutect2 -R $R -I $P/base.bam -L 20:10000000+
$C rb_iv_commas Mutect2 -R $R -I $P/base.bam -L 20:10,000,000-10,005,000
$C rb_iv_emptyfile Mutect2 -R $R -I $P/base.bam -L $P/iv_empty.list
$C rb_iv_bed Mutect2 -R $R -I $P/base.bam -L $P/iv.bed
$C rb_iv_badlist Mutect2 -R $R -I $P/base.bam -L $P/iv_bad.list
$C rb_iv_intervallist Mutect2 -R $R -I $P/base.bam -L $P/iv.interval_list
$C rb_iv_xl_all Mutect2 -R $R -I $P/base.bam -L 20:10000000-10005000 -XL 20
$C rb_iv_vcf Mutect2 -R $R -I $P/base.bam -L $D/very-small-gnomad.vcf -XL 20:1-10000000 -XL 20:10003000-63025520 -XL 21
$C rb_normal_missing Mutect2 -R $R -I $P/base.bam $L -normal NOPE
$C rb_normal_only Mutect2 -R $R -I $P/base.bam $L -normal NA12878
$C rb_out_nodir Mutect2 -R $R -I $P/base.bam $L --tmp-dir /nonexistent/dir
$C rb_neg_arg Mutect2 -R $R -I $P/base.bam $L --max-reads-per-alignment-start -5
$C rb_bad_num Mutect2 -R $R -I $P/base.bam $L --tumor-lod-to-emit abc
$C rb_bad_enum Mutect2 -R $R -I $P/base.bam $L --pcr-indel-model FOO
$C rb_unknown_arg Mutect2 -R $R -I $P/base.bam $L --no-such-argument 3
$C rb_dup_arg Mutect2 -R $R -I $P/base.bam $L --tumor-lod-to-emit 3 --tumor-lod-to-emit 4
$C rb_kmer_big Mutect2 -R $R -I $P/base.bam $L --kmer-size 200
$C rb_kmer_zero Mutect2 -R $R -I $P/base.bam $L --kmer-size 0
$C rb_region_sizes Mutect2 -R $R -I $P/base.bam $L --min-assembly-region-size 500 --max-assembly-region-size 100
$C rb_af_gt1 Mutect2 -R $R -I $P/base.bam $L --af-of-alleles-not-in-resource 1.5
$C rb_mbq_big Mutect2 -R $R -I $P/base.bam $L --min-base-quality-score 100
# FilterMutectCalls / LearnReadOrientationModel
V=out/rb_base.gatk.vcf
head -c 30000 $V > $P/f_trunc.vcf; cp $V.stats $P/f_trunc.vcf.stats; cp $V $P/f_nostats.vcf; cp $V $P/f_badstats.vcf; echo "garbage" > $P/f_badstats.vcf.stats
grep -v "^##" $V > $P/f_noheader.vcf; cp $V.stats $P/f_noheader.vcf.stats; grep "^#" $V > $P/f_norecords.vcf; cp $V.stats $P/f_norecords.vcf.stats
echo -e "sample\tcontamination\terror\nNA12878\tabc\t0.1" > $P/badcontam.table; echo -e "sample\tcontamination\terror\nOTHER\t0.02\t0.001" > $P/othercontam.table; echo "junk" > $P/junk.tar.gz
for v in f_trunc f_nostats f_badstats f_noheader f_norecords; do $C rb_filt_$v FilterMutectCalls -R $R -V $P/$v.vcf; done
$C rb_filt_badcontam FilterMutectCalls -R $R -V $V --contamination-table $P/badcontam.table
$C rb_filt_othercontam FilterMutectCalls -R $R -V $V --contamination-table $P/othercontam.table
$C rb_filt_junkpriors FilterMutectCalls -R $R -V $V -ob-priors $P/junk.tar.gz
$C rb_filt_missingV FilterMutectCalls -R $R -V $P/nope.vcf
$C rb_filt_bad_strategy FilterMutectCalls -R $R -V $V --threshold-strategy NOPE
$C rb_filt_twice FilterMutectCalls -R $R -V out/gt_to_filt.gatk.vcf --stats out/gt_to.gatk.vcf.stats
$C --ext .tar.gz rb_lrom_junk LearnReadOrientationModel -I $P/junk.tar.gz
$C --ext .tar.gz rb_lrom_missing LearnReadOrientationModel -I $P/nope.tar.gz
