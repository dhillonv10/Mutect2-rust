#!/bin/bash
cd $(dirname $0); C="./m2cmp.py --tsv comp.tsv --timeout 3600"; D=/home/user/data; R=$D/human_g1k_v37.20.21.fasta; G=$D/very-small-gnomad.vcf; O=$PWD/out
T=$D/hcc/HCC1143.20_21.bam; N=$D/hcc/HCC1143_normal.20_21.bam
$C --ext .table cp_gps_t_args GetPileupSummaries -R $R -I $T -V $G -L 20 --minimum-population-allele-frequency 0.001 --maximum-population-allele-frequency 0.5 -XL 20:1-5000000 --interval-padding 10
$C --ext .table cp_gps_two GetPileupSummaries -R $R -I $T -I $N -V $G -L $G
$C --ext .table cp_gps_flag GetPileupSummaries -R $R -I $T -V $G -L $G --disable-bam-index-caching true --QUIET false --verbosity ERROR --interval-merging-rule OVERLAPPING_ONLY --interval-set-rule UNION
$C --ext .table cp_gps_mmq GetPileupSummaries -R $R -I $T -V $G -L $G --minimum-mapping-quality 30
$C --ext .table cp_gps_df GetPileupSummaries -R $R -I $T -V $G -L $G -DF NotDuplicateReadFilter
$C --ext .table cp_gps_rf GetPileupSummaries -R $R -I $T -V $G -L $G -RF PairedReadFilter
$C --ext .table cp_gather GatherPileupSummaries --sequence-dictionary $D/human_g1k_v37.20.21.dict -I $O/cp_gps_t_21.gatk.table -I $O/cp_gps_t_args.gatk.table
$C --ext .tar.gz cp_f1r2_args CollectF1R2Counts -R $R -I $D/tumor_3.bam -L 20 --f1r2-median-mq 30 --f1r2-min-bq 25 --f1r2-max-depth 100
$C --ext .tar.gz cp_f1r2_df CollectF1R2Counts -R $R -I $D/tumor_3.bam -L 20:1-20000000 -DF NotDuplicateReadFilter --minimum-mapping-quality 10
$C --ext .tar.gz cp_lrom2 LearnReadOrientationModel -I $O/cp_f1r2.gatk.tar.gz -I $O/cp_f1r2_args.gatk.tar.gz --num-em-iterations 10 --convergence-threshold 1e-3 --max-depth 150
$C cp_filt_args2 FilterMutectCalls -R $R -V $O/cp_sc1.gatk.vcf --threshold-strategy CONSTANT --initial-threshold 0.3 --f-score-beta 2 --max-median-fragment-length-difference 100 --min-median-mapping-quality 40 --min-median-read-position 5 --max-n-ratio 0.1 --log-snv-prior -5 --log-indel-prior -6 --log-artifact-prior -3 --contamination-estimate 0.05 -L 20:30500000-32000000
$C cp_filt_dash FilterMutectCalls --R $R --V $O/cp_sc1.gatk.vcf -max-events-in-region 5 --max-events-in-region 6
$C cp_filt_dash2 FilterMutectCalls --R $R -variant $O/cp_sc1.gatk.vcf -max-events-in-region 5 --verbosity INFO -stats $O/cp_sc1.gatk.vcf.stats
$C --ext .table cp_cc_dash CalculateContamination --I $O/cp_gps_t.gatk.table -matched-normal $O/cp_gps_n.gatk.table --verbosity INFO
$C --ext .table cp_cc_dup CalculateContamination -I $O/cp_gps_t.gatk.table -I $O/cp_gps_n.gatk.table
$C --ext .stats cp_mms_one MergeMutectStats --stats $O/cp_sc1.gatk.vcf.stats
$C --ext .tsv cp_gnad_rf GetNormalArtifactData -R $R -I $T -I $N -normal HCC1143_BL -L 20:30000000-31000000 -DF NotDuplicateReadFilter
