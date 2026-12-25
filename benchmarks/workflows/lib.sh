# Shared by the workflow drivers. MODE=gatk runs every step with the GATK 4.6.1.0 jar (GATK and its bundled
# Picard), MODE=rust runs the same arguments with mutect2-rs. Each step is timed into $OUT/timings.tsv.
GATK_JAR=${GATK_JAR:-/home/user/ref/gatk-4.6.1.0/gatk-package-4.6.1.0-local.jar}
M2RS=${M2RS:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/target/release/mutect2-rs}
JAVA_MEM=${JAVA_MEM:-8g}

# step LABEL TOOL args...
step() {
  local label=$1 tool=$2; shift; shift
  # NO_COMMAND_LINE=1: no ##...CommandLine line in the VCFs the GATK tools write (the Picard tools write none), so
  # that the two runs write VCFs of the same size and their Tribble indexes can be compared byte for byte
  if [ "${NO_COMMAND_LINE:-0}" = 1 ]; then
    case "$tool" in Mutect2|FilterMutectCalls|FilterAlignmentArtifacts|VariantFiltration|LeftAlignAndTrimVariants|SelectVariants|NuMTFilterTool|MTLowHeteroplasmyFilterTool|Funcotator)
      set -- "$@" --add-output-vcf-command-line false;; esac
  fi
  local t0=$(date +%s.%N) rc=0
  if [ "$MODE" = gatk ]; then
    java -Xmx$JAVA_MEM -jar "$GATK_JAR" "$tool" "$@" > "$OUT/logs/$label.log" 2>&1 || rc=$?
  else
    "$M2RS" "$tool" "$@" > "$OUT/logs/$label.log" 2>&1 || rc=$?
  fi
  local t1=$(date +%s.%N)
  printf '%s\t%s\t%.2f\t%s\n' "$label" "$tool" "$(echo "$t1 - $t0" | bc)" "$rc" >> "$OUT/timings.tsv"
  if [ $rc -ne 0 ]; then echo "step $label ($tool) failed with $rc: see $OUT/logs/$label.log" >&2; exit $rc; fi
}

start() {
  MODE=$1; OUT=$2
  case "$MODE" in gatk|rust) ;; *) echo "mode must be gatk or rust" >&2; exit 2;; esac
  rm -rf "$OUT"; mkdir -p "$OUT/logs"
  # the same relative paths in both runs: the steps run inside the output directory
  OUT=$(cd "$OUT" && pwd); cd "$OUT"
  printf 'step\ttool\twall_s\trc\n' > timings.tsv
}
