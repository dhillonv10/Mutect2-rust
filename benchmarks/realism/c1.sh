#!/bin/bash
# Campaign 1: GATK's own integration-test scenarios
cd $(dirname $0); C=./m2cmp.py
T=/home/user/ref/gatk-src/src/test/resources/org/broadinstitute/hellbender/tools; D=/home/user/data; R=$D/human_g1k_v37.20.21.fasta; X=$D/extra/gatk-lfs; G=$D/very-small-gnomad.vcf
N1=synthetic.challenge.set1.normal; N2=synthetic.challenge.set2.normal; N3=G15512.prenormal.sorted; N4=synthetic.challenge.set4.normal
WGS=$D/CEUTrio.HiSeq.WGS.b37.NA12878.20.21.bam; MR=$T/mutect/mito/Homo_sapiens_assembly38.mt_only.fasta
$C gt_diffalts Mutect2 -R $R -I $T/mutect/different-alts-tumor.bam -I $T/mutect/different-alts-normal.bam -normal BIZARRO -L 20:10020000-10021200 --normal-lod 0.0
for d in 0 1 2 3 5; do $C gt_mnp_$d Mutect2 -R $R -I $T/mnp.bam -L 20:10019000-10022000 -emit-lod 15 -mnp-dist $d; done
for k in 1 20; do $C gt_force_k$k Mutect2 -R $R -I $WGS -L 20:9998500-10010000 --alleles $T/mutect/gga_mode.vcf --kmer-size $k --dont-increase-kmer-sizes-for-cycles true; done
for l in 4567628 20870771; do $C gt_hapfilt_$l Mutect2 -R $R -I $D/tumor_2.bam -I $D/normal_2.bam -normal $N2 --germline-resource $G -L 20:$((l-500))-$((l+500)) --genotype-germline-sites
  $C gt_hapfilt_${l}_filter FilterMutectCalls -R $R -V out/gt_hapfilt_$l.gatk.vcf; done
$C gt_softclip_a Mutect2 -R $R -I $WGS --germline-resource $G -L 20:10050000-10075000
$C gt_softclip_b Mutect2 -R $R -I $WGS --germline-resource $G -L 20:10050000-10075000 --dont-use-soft-clipped-bases
$C gt_force_zero Mutect2 -R $R -I $D/tumor_3.bam -L 20:1119000-1120000 --alleles $T/mutect/gga_mode_2.vcf
$C gt_missing_af Mutect2 -R $R -I $D/tumor_4.bam --germline-resource $T/mutect/gnomad-without-af.vcf -L 20:1119000-1120000 -L 20:10837425-10837426
$C gt_unpars Mutect2 -R $R -I $D/tumor_4.bam --germline-resource $T/mutect/unparsimonious_germline.vcf -L 20:1365255-1367255 -L 20:1400389-1402389 -L 20:2288449-2290449 --af-of-alleles-not-in-resource 9.78e-7 --genotype-germline-sites
$C gt_zero_ref Mutect2 -R $R -I $T/mutect/na12878-chr20-consumes-zero-reference-bases.bam -L 20
$C gt_unpaired Mutect2 -R $R -I $T/unpaired.bam -L 20
$C gt_repeated Mutect2 -R $R -I $T/mutect/repeated_reads.bam -L 20:10018000-10020000
$C gt_supp Mutect2 -R $R -I $T/mutect/only_supplementary_reads.bam -L 20:10018000-10020000
$C gt_mito Mutect2 -R $MR -I $T/mutect/mito/NA12878.bam -L chrM:1-1000 --mitochondria-mode true
$C gt_mito_all Mutect2 -R $MR -I $T/mutect/mito/NA12878.bam -L chrM --mitochondria-mode true
$C gt_mito_all_filter FilterMutectCalls -R $MR -V out/gt_mito_all.gatk.vcf --mitochondria-mode
$C gt_mito_pileup Mutect2 -R $MR -I $T/mutect/mito/NA12878.bam -L chrM:1-1000 --mitochondria-mode true --pileup-detection true --pileup-detection-enable-indel-pileup-calling true --kmer-size 1 --dont-increase-kmer-sizes-for-cycles true
$C gt_difficult_force Mutect2 -R $X/mutect/mito/mito_shifted_8000.fasta -I $X/mutect/mito/mito.bam -L chrM:8023-9140 --alleles $X/mutect/mito/alleles.vcf --mitochondria-mode --max-reads-per-alignment-start 75
$C gt_mito_gvcf_01 Mutect2 -R $MR -I $T/mutect/mito/NA12878.bam -L chrM:1-1000 -ERC GVCF --minimum-allele-fraction 0.01 --gvcf-lod-band -2.0 --gvcf-lod-band 0.0
$C gt_mito_gvcf_00 Mutect2 -R $MR -I $T/mutect/mito/NA12878.bam -L chrM:1-1000 -ERC GVCF --minimum-allele-fraction 0.00 --gvcf-lod-band -2.0 --gvcf-lod-band 0.0
$C gt_highdp Mutect2 -R $MR -I $X/mutect/highDPMTsnippet.bam -L chrM:1-1018 -ip 300
$C gt_highdp_mito Mutect2 -R $MR -I $X/mutect/highDPMTsnippet.bam -L chrM --mitochondria-mode
$C gt_bamout Mutect2 -R $R -I $D/tumor_1.bam -L 20:10000000-13000000 -bamout {OUT}.bamout.bam; ./side.sh gt_bamout bam .bamout.bam
$C gt_sw Mutect2 -R $R -I $WGS -L 20:10000000-10100000 -pairHMM AVX_LOGLESS_CACHING --smith-waterman-dangling-end-match-value 1 --smith-waterman-dangling-end-mismatch-penalty -2 --smith-waterman-dangling-end-gap-open-penalty -3 --smith-waterman-dangling-end-gap-extend-penalty -4 --smith-waterman-haplotype-to-reference-match-value 5 --smith-waterman-haplotype-to-reference-mismatch-penalty -6 --smith-waterman-haplotype-to-reference-gap-open-penalty -7 --smith-waterman-haplotype-to-reference-gap-extend-penalty -8 --smith-waterman-read-to-haplotype-match-value 9 --smith-waterman-read-to-haplotype-mismatch-penalty -10 --smith-waterman-read-to-haplotype-gap-open-penalty -11 --smith-waterman-read-to-haplotype-gap-extend-penalty -12 --add-output-vcf-command-line false
# DREAM chain exactly as testDreamTumorNormal (minus the Mutect3 dataset arguments, reported separately)
dream() { l=$1; shift; $C gt_dream_$l Mutect2 -R $R "$@" --germline-resource $G -L 20 --f1r2-tar-gz {OUT}.f1r2.tar.gz; ./side.sh gt_dream_$l tar .f1r2.tar.gz
  $C --ext .tar.gz gt_dream_${l}_lrom LearnReadOrientationModel -I out/gt_dream_$l.gatk.f1r2.tar.gz
  $C gt_dream_${l}_filt_ob FilterMutectCalls -R $R -V out/gt_dream_$l.gatk.vcf --orientation-bias-artifact-priors out/gt_dream_${l}_lrom.gatk.tar.gz
  $C gt_dream_${l}_filt FilterMutectCalls -R $R -V out/gt_dream_$l.gatk.vcf; }
dream 1 -I $D/tumor_1.bam -I $D/normal_1.bam -normal $N1 -XL $T/mutect/dream/masks/mask1.list
dream 2 -I $D/tumor_2.bam -I $D/normal_2.bam -normal $N2 -XL $T/mutect/dream/masks/mask2.list
dream 2to -I $D/tumor_2.bam -XL $T/mutect/dream/masks/mask2.list
dream 3 -I $D/tumor_3.bam -I $D/normal_3.bam -normal $N3 -XL $T/mutect/dream/masks/mask3.list
dream 4 -I $D/tumor_4.bam -I $D/normal_4.bam -normal $N4 -XL $T/mutect/dream/masks/mask4.list
dream 4to -I $D/tumor_4.bam -XL $T/mutect/dream/masks/mask4.list
$C gt_dream_2to_ec Mutect2 -R $R -I $D/tumor_2.bam -XL $T/mutect/dream/masks/mask2.list --germline-resource $G -L 20 --error-correction-log-odds 3.0
$C gt_dream_m3 Mutect2 -R $R -I $D/tumor_1.bam -I $D/normal_1.bam -normal $N1 -L 20 --mutect3-dataset {OUT}.m3.txt --mutect3-training-mode
$C gt_two_12 Mutect2 -R $R -I $D/tumor_1.bam -I $D/tumor_2.bam -I $D/normal_1.bam -normal $N1 --germline-resource $G -L 20 -XL $T/mutect/dream/masks/mask1.list
$C gt_two_12_filt FilterMutectCalls -R $R -V out/gt_two_12.gatk.vcf
$C gt_two_34 Mutect2 -R $R -I $D/tumor_3.bam -I $D/tumor_4.bam -I $D/normal_3.bam -normal $N3 --germline-resource $G -L 20 -XL $T/mutect/dream/masks/mask3.list
$C gt_two_34_filt FilterMutectCalls -R $R -V out/gt_two_34.gatk.vcf
$C gt_pon1 Mutect2 -R $R -I $D/tumor_1.bam -I $D/normal_1.bam -normal $N1 -L 20
java -jar /home/user/ref/gatk-4.6.1.0/gatk-package-4.6.1.0-local.jar IndexFeatureFile -I out/gt_pon1.gatk.vcf > /dev/null 2>&1
$C gt_pon2 Mutect2 -R $R -I $D/tumor_1.bam -I $D/normal_1.bam -normal $N1 -L 20 --panel-of-normals out/gt_pon1.gatk.vcf
$C gt_pon2_filt FilterMutectCalls -R $R -V out/gt_pon2.gatk.vcf
$C gt_tn Mutect2 -R $R -I $X/mutect/dream_synthetic_bams/tumor.bam -I $X/mutect/dream_synthetic_bams/normal.bam -I $D/normal_2.bam -normal synthetic.challenge.set1.normal -normal $N2 -L 20:10000000-10100000
$C gt_tn_filt FilterMutectCalls -R $R -V out/gt_tn.gatk.vcf
$C gt_to Mutect2 -R $R -I $WGS --germline-resource $G -L 20:10000000-10010000
$C gt_to_filt FilterMutectCalls -R $R -V out/gt_to.gatk.vcf
# FilterMutectCalls-only scenarios
$C gt_f_nn FilterMutectCalls -R $R -V $T/mutect/filtering/NA12878.vcf --tumor-segmentation $T/mutect/filtering/segments.table --contamination-table $T/mutect/filtering/contamination.table
$C gt_f_cfdna FilterMutectCalls -R $R -V $T/mutect/cfdna/cfdna-unfiltered.vcf
$C gt_f_mito FilterMutectCalls -R $MR -V $T/mutect/mito/unfiltered-with-assb.vcf --mitochondria-mode true --disable-sequence-dictionary-validation true --min-allele-fraction 0.5 --min-reads-per-strand 1 --unique-alt-read-count 2
$C gt_f_microbial FilterMutectCalls -R $MR -V $T/mutect/mito/unfiltered-with-assb.vcf --microbial-mode true --disable-sequence-dictionary-validation true --min-allele-fraction 0.5 --min-reads-per-strand 1 --unique-alt-read-count 2
$C gt_f_mito_gvcf FilterMutectCalls -R $MR -V $T/mitochondria/NA12878.MT.g.vcf --mitochondria-mode true --disable-sequence-dictionary-validation true --min-allele-fraction 0.0009 --min-reads-per-strand 1 --unique-alt-read-count 2
$C gt_f_mito_gvcf_L FilterMutectCalls -R $MR -V $T/mitochondria/NA12878.MT.g.vcf --mitochondria-mode true --disable-sequence-dictionary-validation true --min-allele-fraction 0.0009 --min-reads-per-strand 1 --unique-alt-read-count 2 -L MT:1 -L MT:37 -L MT:40 -L MT:152 -L MT:157
$C gt_f_microbial_gvcf FilterMutectCalls -R $MR -V $T/mitochondria/NA12878.MT.g.vcf --microbial-mode true --disable-sequence-dictionary-validation true --min-allele-fraction 0.0009 --min-reads-per-strand 1 --unique-alt-read-count 2
# the hapmap read-orientation chain and testContaminationFilter (10 Mb of WGS)
$C gt_hapmap Mutect2 -R $R -I $T/read_orientation_filter/hapmap-20-plex-chr-20-21-read-orientation.bam -L $T/read_orientation_filter/hapmap-20-plex-chr-20-21-read-orientation.interval_list --f1r2-tar-gz {OUT}.f1r2.tar.gz -bamout {OUT}.bamout.bam; ./side.sh gt_hapmap tar .f1r2.tar.gz; ./side.sh gt_hapmap bam .bamout.bam
$C --ext .tar.gz gt_hapmap_lrom LearnReadOrientationModel -I out/gt_hapmap.gatk.f1r2.tar.gz
$C gt_hapmap_filt FilterMutectCalls -R $R -V out/gt_hapmap.gatk.vcf --orientation-bias-artifact-priors out/gt_hapmap_lrom.gatk.tar.gz
$C gt_contam Mutect2 -R $R -I $WGS --germline-resource $G -L 20:10000000-20010000
for p in no five-pct ten-pct; do $C gt_contam_$p FilterMutectCalls -R $R -V out/gt_contam.gatk.vcf --contamination-table $T/mutect/$p-contamination.table; done
