#!/bin/bash
# Campaign 2: real hg38 data (HCC1143 exome pair from the GATK best-practices bucket, sliced), best-practices resources
cd $(dirname $0); C="./m2cmp.py --tsv hg38.tsv --timeout 7200"
X=/home/user/data/extra/gatk-best-practices-hg38; R=/home/user/data/extra/gatk-lfs/Homo_sapiens_assembly38.fasta.gz
TN="-R $R -I $X/hcc1143_T.slice.bam -I $X/hcc1143_N.slice.bam -normal HCC1143_normal"; G="--germline-resource $X/af-only-gnomad.hg38.vcf.gz -pon $X/1000g_pon.hg38.vcf.gz"
$C h38_tp53 Mutect2 $TN $G -L chr17:7000000-8200000 --f1r2-tar-gz {OUT}.f1r2.tar.gz; ./side.sh h38_tp53 tar .f1r2.tar.gz
$C --ext .tar.gz h38_tp53_lrom LearnReadOrientationModel -I out/h38_tp53.gatk.f1r2.tar.gz
$C h38_tp53_filt FilterMutectCalls -R $R -V out/h38_tp53.gatk.vcf --orientation-bias-artifact-priors out/h38_tp53_lrom.gatk.tar.gz
$C h38_chrM_mito Mutect2 -R $R -I $X/hcc1143_T.slice.bam -L chrM --mitochondria-mode
$C h38_chrM_mito_filt FilterMutectCalls -R $R -V out/h38_chrM_mito.gatk.vcf --mitochondria-mode
$C h38_chrM_tn Mutect2 $TN $G -L chrM
$C h38_alt Mutect2 $TN $G -L chr6_GL000251v2_alt -L chr14_KI270846v1_alt -L chr19_KI270938v1_alt -L chr17_KI270857v1_alt
$C h38_hla_ebv_decoy Mutect2 $TN -L HLA-A*01:01:01:01 -L HLA-B*07:02:01 -L HLA-DRB1*15:01:01:01 -L chrEBV -L chrUn_JTFH01000001v1_decoy -L chrUn_KI270742v1 -L chr1_KI270706v1_random
$C h38_mhc Mutect2 $TN $G -L chr6:29500000-33500000
$C h38_chr1 Mutect2 $TN $G -L chr1:1-6000000
$C h38_xy Mutect2 $TN $G -L chrX:1-4000000 -L chrY:2700000-7000000
$C h38_chr19_to Mutect2 -R $R -I $X/hcc1143_T.slice.bam $G -L chr19:1-4000000
$C h38_chr17_full Mutect2 $TN $G -L chr17:1-12000000
$C h38_chr17_full_filt FilterMutectCalls -R $R -V out/h38_chr17_full.gatk.vcf
