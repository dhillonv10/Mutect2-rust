#!/bin/bash
# Every workflow configuration with both engines, and the comparison of all their files.
#   run_all.sh WORK_DIR        (the mitochondria runs need MITO_BAM, MITO_SHIFTED_BAM, SIM_BAM, SIM_SHIFTED_BAM)
set -u
H=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); W=$1; mkdir -p "$W"; D=${DATA:-/home/user/data}
both() { # name driver
  local n=$1; shift
  "$@" rust "$W/$n.rust" > /dev/null && "$@" gatk "$W/$n.gatk" > /dev/null
  "$H/compare.py" "$W/$n.gatk" "$W/$n.rust" > "$W/$n.cmp"
  echo "$n: $(grep -c '^IDENTICAL' "$W/$n.cmp") identical, $(grep -c '^EQUIVALENT' "$W/$n.cmp") equivalent, $(grep -c '^SKIPPED' "$W/$n.cmp") skipped, $(grep -c '^DIFFERENT\|^MISSING' "$W/$n.cmp") different; $(grep '^| total' "$W/$n.cmp")"
  grep '^DIFFERENT\|^MISSING' "$W/$n.cmp" || true
}
# mutect2.wdl: tumor-normal with contamination (DREAM pair 4), tumor-only with contamination (NA12878 WGS),
# tumor-normal exome without contamination tables (HCC1143); each scattered 4 ways, with bamout, F1R2 and realignment
both m2_dream4 "$H/mutect2_wdl.sh"
NO_COMMAND_LINE=1 both m2_dream4_nocl "$H/mutect2_wdl.sh"
TUMOR=$D/CEUTrio.HiSeq.WGS.b37.NA12878.20.21.bam NORMAL= INTERVALS="-L 20:10000000-10240000" both m2_na12878 "$H/mutect2_wdl.sh"
NO_COMMAND_LINE=1 TUMOR=$D/CEUTrio.HiSeq.WGS.b37.NA12878.20.21.bam NORMAL= INTERVALS="-L 20:10000000-10240000" both m2_na12878_nocl "$H/mutect2_wdl.sh"
# (the header of this call set lists every b37 contig, the chr20+21 reference does not: Funcotator, when FUNCO_DS is set, would refuse it)
FUNCO_EXTRA_ARGS="${FUNCO_EXTRA_ARGS:-} --disable-sequence-dictionary-validation" \
TUMOR=$D/hcc/HCC1143.20_21.bam NORMAL=$D/hcc/HCC1143_normal.20_21.bam CONTAM_VARIANTS= INTERVALS="-L 20:1000000-16000000 -L 21:30000000-45000000" both m2_hcc1143 "$H/mutect2_wdl.sh"
# mitochondria WDL: real chrM reads (GATK test BAM, small) and simulated reads over the whole genome (make_mito_sim.py)
BAM=$MITO_BAM SHIFTED_BAM=$MITO_SHIFTED_BAM both mito_na12878 "$H/mito_wdl.sh"
BAM=$MITO_BAM SHIFTED_BAM=$MITO_SHIFTED_BAM NO_COMMAND_LINE=1 both mito_na12878_nocl "$H/mito_wdl.sh"
BAM=$SIM_BAM SHIFTED_BAM=$SIM_SHIFTED_BAM both mito_sim "$H/mito_wdl.sh"
BAM=$SIM_BAM SHIFTED_BAM=$SIM_SHIFTED_BAM NO_COMMAND_LINE=1 both mito_sim_nocl "$H/mito_wdl.sh"
BAM=$SIM_BAM SHIFTED_BAM=$SIM_SHIFTED_BAM CONTAMINATION=0.03 VAF_FILTER_THRESHOLD=0.05 both mito_sim_contaminated "$H/mito_wdl.sh"
exit 0
