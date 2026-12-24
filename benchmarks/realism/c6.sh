#!/bin/bash
# read-filter arguments in the locus-walker tools, -L in CreateSomaticPanelOfNormals
cd $(dirname $0); H=$PWD
D=/home/user/data; R=$D/human_g1k_v37.20.21.fasta; G=$D/very-small-gnomad.vcf
T=$D/hcc/HCC1143.20_21.bam; N=$D/hcc/HCC1143_normal.20_21.bam; O=$H/out
C="./m2cmp.py --timeout 3600 --tsv comp.tsv"
$C --ext .table cp_gps_wgs GetPileupSummaries -R $R -I $D/CEUTrio.HiSeq.WGS.b37.NA12878.20.21.bam -V $G -L $G -DF NotDuplicateReadFilter --read-filter PairedReadFilter
$C --ext .table cp_gps_rf GetPileupSummaries -R $R -I $T -V $G -L $G -RF PairedReadFilter
$C --ext .tar.gz cp_f1r2_df CollectF1R2Counts -R $R -I $D/tumor_3.bam -L 20:1-20000000 -DF NotDuplicateReadFilter --minimum-mapping-quality 10
$C --ext .tsv cp_gnad_rf GetNormalArtifactData -R $R -I $T -I $N -normal HCC1143_BL -L 20:30000000-31000000 -DF NotDuplicateReadFilter
$C --ext .table rf_gps_xrf GetPileupSummaries -R $R -I $T -V $G -L $G -XRF FirstOfPairReadFilter -RF OverclippedReadFilter --filter-too-short 60
$C --ext .table rf_gps_dtd GetPileupSummaries -R $R -I $T -V $G -L $G --disable-tool-default-read-filters -RF MappingQualityReadFilter --minimum-mapping-quality 30 -RF NotDuplicateReadFilter
$C --ext .table rf_gps_dfnon GetPileupSummaries -R $R -I $T -V $G -L $G -DF PairedReadFilter
$C --ext .table rf_gps_len GetPileupSummaries -R $R -I $T -V $G -L $G --min-read-length 80
$C --ext .table rf_gps_len2 GetPileupSummaries -R $R -I $T -V $G -L $G -RF ReadLengthReadFilter --min-read-length 101 --max-read-length 101
$C --ext .table rf_gps_keep GetPileupSummaries -R $R -I $T -V $G -L $G -RF IntervalOverlapReadFilter --keep-intervals 20:30000000-40000000
$C --ext .table rf_gps_jexl GetPileupSummaries -R $R -I $T -V $G -L $G -RF JexlExpressionReadTagValueFilter --read-filter-expression "NM <= 2"
$C --ext .table rf_gps_strand GetPileupSummaries -R $R -I $T -V $G -L $G -RF ReadStrandFilter --keep-reverse-strand-only
$C --ext .table rf_gps_mq GetPileupSummaries -R $R -I $T -V $G -L $G --minimum-mapping-quality 30 --maximum-mapping-quality 59
$C --ext .table rf_gps_dfdef GetPileupSummaries -R $R -I $T -V $G -L $G -DF MappingQualityReadFilter -DF NotDuplicateReadFilter
$C --ext .table rf_gps_bad GetPileupSummaries -R $R -I $T -V $G -L $G -RF NoSuchReadFilter
$C --ext .table rf_gps_dup GetPileupSummaries -R $R -I $T -V $G -L $G -RF PairedReadFilter -RF PairedReadFilter
$C --ext .tar.gz rf_f1r2_rf CollectF1R2Counts -R $R -I $D/tumor_3.bam -L 20:1-20000000 -RF MateDifferentStrandReadFilter -XRF SecondOfPairReadFilter
$C --ext .tar.gz rf_f1r2_len CollectF1R2Counts -R $R -I $D/tumor_3.bam -L 20:1-20000000 --min-read-length 101 --maximum-mapping-quality 60
$C --ext .tar.gz rf_f1r2_dtd CollectF1R2Counts -R $R -I $D/tumor_3.bam -L 20:1-5000000 --disable-tool-default-read-filters
$C --ext .tsv rf_gnad_rf GetNormalArtifactData -R $R -I $T -I $N -normal HCC1143_BL -L 20:30000000-31000000 -RF FragmentLengthReadFilter --max-fragment-length 400 -DF MappingQualityReadFilter
$C --ext .tsv rf_gnad_sample GetNormalArtifactData -R $R -I $T -I $N -normal HCC1143_BL -L 20:30000000-30500000 -RF ReadNameReadFilter
$C cp_pon3 CreateSomaticPanelOfNormals -R $R -V $O/cp_pn_multi.gatk.vcf --min-sample-count 1 -L 20:10000000-20000000
$C rf_pon_xl CreateSomaticPanelOfNormals -R $R -V $O/cp_pn_multi.gatk.vcf --min-sample-count 1 -L 20 -XL 20:5000000-25000000 -ip 100
$C rf_pon_isr CreateSomaticPanelOfNormals -V $O/cp_pn_multi.gatk.vcf --min-sample-count 1 -L 20:1-20000000 -L 20:10000000-30000000 -isr INTERSECTION
$C rf_pon_none CreateSomaticPanelOfNormals -V $O/cp_pn_multi.gatk.vcf --min-sample-count 1 -L 21
