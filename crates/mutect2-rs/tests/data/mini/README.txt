Self-contained end-to-end fixture for tests/erc_bamout_e2e.rs.

ref.fasta        7 kb of the b37 chromosome 20 (20:574001-581000), kept under the contig name "20"
tumor.bam        reads of the public DREAM synthetic challenge set 1 tumor that lie (with their mates) inside
normal.bam       that window, coordinates shifted by -574000 (same for the matched normal)
gatk.*.vcf       output of the real GATK 4.6.1.0 Mutect2 on these files (header lines with the command line removed):
  gatk.gvcf.*    -I tumor.bam -ERC GVCF --bam-output gatk.gvcf.bamout.bam --bam-writer-type ALL_POSSIBLE_HAPLOTYPES
  gatk.bp.*      -I tumor.bam -ERC BP_RESOLUTION -L 20:2000-5000
  gatk.tn.*      -I tumor.bam -I normal.bam -normal synthetic.challenge.set1.normal --bam-output gatk.tn.bamout.bam
