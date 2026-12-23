Ground truth written by GATK 4.6.1.0 (gatk-package-4.6.1.0-local.jar Mutect2) on the fixtures one directory up.
M = this directory's parent, N = synthetic.challenge.set4.normal. alleles.vcf was indexed with IndexFeatureFile first.

mini_tn.*            -R M/mini.fa -I M/tumor.bam -I M/normal.bam -normal N --f1r2-tar-gz X.tar.gz --assembly-region-out mini_tn.igv
                     (the three <sample>.* files are the members of X.tar.gz; mini_tn.vcf.stats is the .stats file)
mini_to_opts.*       -R M/mini.fa -I M/tumor.bam --f1r2-tar-gz X.tar.gz --f1r2-median-mq 40 --f1r2-min-bq 25 --f1r2-max-depth 30
mini_alleles.*       -R M/mini.fa -I M/tumor.bam -I M/normal.bam -normal N --alleles alleles.vcf --assembly-region-out ...
mini_alleles_fcf.*   the same with --force-call-filtered-alleles
mini_alleles_to_L.*  -R M/mini.fa -I M/tumor.bam --alleles alleles.vcf -L mini:1-2000 -L mini:2900-3100 -L mini:4990-5002 -L mini:8000-12000 --assembly-region-out ...
mini_somerg.*        -R M/mini.fa -I M/some_reads_without_rg.bam --assembly-region-out ...   (log: 67 read(s) filtered by: WellformedReadFilter)
mini_forceactive.*   -R M/mini.fa -I M/tumor.bam -I M/normal.bam -normal N --force-active --assembly-region-out ...

Also run, not stored: the mini_tn command with -R M/mini.fa.gz -I M/tumor.cram gives the same VCF records, regions and F1R2 members;
-I M/no_rg.bam fails in GATK with "IllegalArgumentException: samples cannot be empty"; -normal nosuchsample fails with
"Bad input: Sample nosuchsample is not in BAM header: [...]"; -I M/unsorted.bam is processed by GATK without complaint (2 records).
The column order of the *.alt_histogram files differs between GATK runs (HashMap keyed by enum identity hashes).
