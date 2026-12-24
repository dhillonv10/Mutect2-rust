#!/bin/bash
# Campaign: companion tools, GATK vs mutect2-rs
cd $(dirname $0); C="./m2cmp.py --tsv comp.tsv --timeout 3600"; D=/home/user/data; R=$D/human_g1k_v37.20.21.fasta; G=$D/very-small-gnomad.vcf
X=$D/extra/gatk-best-practices-hg38; R38=$D/extra/gatk-lfs/Homo_sapiens_assembly38.fasta.gz; O=$PWD/out
T=$D/hcc/HCC1143.20_21.bam; N=$D/hcc/HCC1143_normal.20_21.bam
$C --ext .table cp_gps_t GetPileupSummaries -R $R -I $T -V $G -L $G
$C --ext .table cp_gps_n GetPileupSummaries -R $R -I $N -V $G -L $G
$C --ext .table cp_gps_t_args GetPileupSummaries -R $R -I $T -V $G -L 20 --minimum-population-allele-frequency 0.001 --maximum-population-allele-frequency 0.5 -XL 20:1-5000000 --interval-padding 10
$C --ext .table cp_gps_t_21 GetPileupSummaries -R $R -I $T -V $G -L 21
$C --ext .table cp_gps_dream GetPileupSummaries -R $R -I $D/tumor_4.bam -V $G -L $G
$C --ext .table cp_gps_wgs GetPileupSummaries -R $R -I $D/CEUTrio.HiSeq.WGS.b37.NA12878.20.21.bam -V $G -L $G -DF NotDuplicateReadFilter --read-filter PairedReadFilter
$C --ext .table cp_gps_h38_t GetPileupSummaries -R $R38 -I $X/hcc1143_T.slice.bam -V $X/small_exac_common_3.hg38.vcf.gz -L $X/small_exac_common_3.hg38.vcf.gz
$C --ext .table cp_gps_h38_n GetPileupSummaries -R $R38 -I $X/hcc1143_N.slice.bam -V $X/small_exac_common_3.hg38.vcf.gz -L $X/small_exac_common_3.hg38.vcf.gz
$C --ext .table cp_gather GatherPileupSummaries --sequence-dictionary $D/human_g1k_v37.20.21.dict -I $O/cp_gps_t_21.gatk.table -I $O/cp_gps_t_args.gatk.table
$C --ext .table cp_cc_t CalculateContamination -I $O/cp_gps_t.gatk.table --tumor-segmentation {OUT}.seg
$C --ext .table cp_cc_tn CalculateContamination -I $O/cp_gps_t.gatk.table -matched $O/cp_gps_n.gatk.table --tumor-segmentation {OUT}.seg
$C --ext .table cp_cc_n CalculateContamination -I $O/cp_gps_n.gatk.table
$C --ext .table cp_cc_dream CalculateContamination -I $O/cp_gps_dream.gatk.table --tumor-segmentation {OUT}.seg
$C --ext .table cp_cc_wgs CalculateContamination -I $O/cp_gps_wgs.gatk.table --low-coverage-ratio-threshold 0.3 --high-coverage-ratio-threshold 4
$C --ext .table cp_cc_h38 CalculateContamination -I $O/cp_gps_h38_t.gatk.table -matched $O/cp_gps_h38_n.gatk.table --tumor-segmentation {OUT}.seg
for l in cp_cc_t cp_cc_tn cp_cc_dream cp_cc_h38; do cmp -s out/$l.gatk.seg out/$l.rust.seg && echo "SIDE $l seg IDENTICAL" || echo "SIDE $l seg DIFFERS"; done
$C --ext .tar.gz cp_f1r2 CollectF1R2Counts -R $R -I $T -L 20:30000000-36000000
$C --ext .tar.gz cp_f1r2_args CollectF1R2Counts -R $R -I $D/tumor_3.bam -L 20 --f1r2-median-mq 30 --f1r2-min-bq 25 --f1r2-max-depth 100
$C --ext .tar.gz cp_f1r2_h38 CollectF1R2Counts -R $R38 -I $X/hcc1143_T.slice.bam -L chr17:7000000-8200000 -L chrM
$C --ext .tar.gz cp_lrom2 LearnReadOrientationModel -I $O/cp_f1r2.gatk.tar.gz -I $O/cp_f1r2_args.gatk.tar.gz --num-em-iterations 10 --convergence-threshold 1e-3 --max-depth 150
$C --ext .tsv cp_gnad GetNormalArtifactData -R $R -I $T -I $N -normal HCC1143_BL -L 20:30000000-34000000
$C --ext .tsv cp_gnad2 GetNormalArtifactData -R $R -I $D/tumor_4.bam -I $D/normal_4.bam -normal synthetic.challenge.set4.normal -L 20 --error-prob 0.01
$C --ext .tsv cp_gathernad GatherNormalArtifactData -I $O/cp_gnad.gatk.tsv -I $O/cp_gnad2.gatk.tsv
# scatter stats
$C cp_sc1 Mutect2 -R $R -I $T -I $N -normal HCC1143_BL -L 20:30000000-33000000 --germline-resource $G
$C cp_sc2 Mutect2 -R $R -I $T -I $N -normal HCC1143_BL -L 20:33000001-36000000 --germline-resource $G
$C --ext .stats cp_mms MergeMutectStats -stats $O/cp_sc1.gatk.vcf.stats -stats $O/cp_sc2.gatk.vcf.stats
# panel of normals
for i in 1 2 3 4; do $C cp_pn$i Mutect2 -R $R -I $D/normal_$i.bam --max-mnp-distance 0 -L 20:1-30000000; done
$C cp_pn_multi Mutect2 -R $R -I $D/normal_1.bam -I $D/normal_2.bam -I $D/normal_3.bam -I $D/normal_4.bam --max-mnp-distance 0 -L 20:1-30000000
$C cp_pon CreateSomaticPanelOfNormals -R $R -V $O/cp_pn_multi.gatk.vcf --min-sample-count 1
$C cp_pon2 CreateSomaticPanelOfNormals -R $R -V $O/cp_pn_multi.gatk.vcf --germline-resource $G --max-germline-probability 0.3
# filter with everything
$C cp_filt_all FilterMutectCalls -R $R -V $O/cp_sc1.gatk.vcf --contamination-table $O/cp_cc_tn.gatk.table --tumor-segmentation $O/cp_cc_tn.gatk.seg --filtering-stats {OUT}.fstats
$C cp_filt_args FilterMutectCalls -R $R -V $O/cp_sc1.gatk.vcf --threshold-strategy FALSE_DISCOVERY_RATE --false-discovery-rate 0.1 --max-events-in-region 5 --min-median-base-quality 30 --unique-alt-read-count 2 --min-allele-fraction 0.05 --max-alt-allele-count 2 --min-reads-per-strand 1 --normal-p-value-threshold 0.01 --min-slippage-length 6 --pcr-slippage-rate 0.2 --distance-on-haplotype 50 --long-indel-length 3
$C cp_filt_args2 FilterMutectCalls -R $R -V $O/cp_sc1.gatk.vcf --threshold-strategy CONSTANT --initial-threshold 0.3 --f-score-beta 2 --max-median-fragment-length-difference 100 --min-median-mapping-quality 40 --min-median-read-position 5 --max-n-ratio 0.1 --log-snv-prior -5 --log-indel-prior -6 --log-artifact-prior -3 --contamination-estimate 0.05 -L 20:30500000-32000000
