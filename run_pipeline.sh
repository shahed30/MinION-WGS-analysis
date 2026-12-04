#!/bin/bash
#SBATCH --job-name=flu_pipeline
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=16
#SBATCH --time=12:00:00
#SBATCH --output=flu_pipeline_%j.out
#SBATCH --error=flu_pipeline_%j.err
# =============================================================================
#  run_pipeline.sh - drive the whole analysis, or any subset of steps
#
#  Usage:
#    bash run_pipeline.sh                  # every automatic step, in order
#    bash run_pipeline.sh 06 08 09         # only those steps
#    bash run_pipeline.sh --from 06        # step 06 to the end
#    bash run_pipeline.sh --list           # show the steps and stop
#    sbatch run_pipeline.sh                # same, as a Slurm job
#
#  Steps 05 (choose a reference) and 11 (choose context sequences) need a
#  decision from you first - see docs/WORKFLOW.md. They are skipped by a plain
#  run unless their input is already in place.
# =============================================================================
set -eo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "$HERE/config.sh"
STEP_NAME="run_pipeline"
mkdir -p "$RESULTS_DIR"
source "$HERE/lib/common.sh"

ALL_STEPS=(01 02 03 04 05 06 08 09 10 12)   # 00 setup and 11 phylogeny are run by hand
declare -A STEP_SCRIPT=(
  [00]="00_setup_env.sh"        [00b]="00b_export_env.sh"
  [01]="01_concatenate.sh"      [02]="02_qc.sh"
  [02c]="02c_triage_unknown.sh" [03]="03_flye.sh"
  [04]="04_irma.sh"             [05b]="05b_blast_helper.sh"
  [05]="05_reference.sh"
  [06]="06_mapping_consensus.sh" [08]="08_annotation.sh"
  [09]="09_genoflu.sh"          [10]="10_ha_cleavage.sh"
  [11]="11_phylogeny.sh"        [12]="12_report.sh"
)
declare -A STEP_DESC=(
  [00]="install / check dependencies"      [00b]="export conda environments (for archiving)"
  [01]="concatenate raw FASTQ"             [02]="read QC (seqkit, NanoPlot, figures)"
  [02c]="triage an unknown agent (optional)" [03]="de novo assembly (Flye)"
  [04]="IRMA assembly"                     [05b]="BLAST helper for step 05 (optional)"
  [05]="prepare reference (needs your BLAST choice)"
  [06]="mapping + consensus"               [08]="ORF check + annotation"
  [09]="GenoFLU genotype"                  [10]="HA cleavage site"
  [11]="phylogeny (needs your context sequences)" [12]="final report"
)

if [ "${1:-}" = "--list" ]; then
  printf '%-5s %-28s %s\n' STEP SCRIPT DESCRIPTION
  for s in 00 00b 01 02 02c 03 04 05b 05 06 08 09 10 11 12; do
    printf '%-5s %-28s %s\n' "$s" "${STEP_SCRIPT[$s]}" "${STEP_DESC[$s]}"
  done
  exit 0
fi

STEPS=()
if [ "${1:-}" = "--from" ]; then
  start="$2"; keep=0
  for s in "${ALL_STEPS[@]}"; do
    [ "$s" = "$start" ] && keep=1
    [ "$keep" -eq 1 ] && STEPS+=("$s")
  done
elif [ $# -gt 0 ]; then
  STEPS=("$@")
else
  STEPS=("${ALL_STEPS[@]}")
fi

START_TS=$(date +%s)
log "##############################################################"
log "PIPELINE START  sample=${SAMPLE}  steps: ${STEPS[*]}"
log "results: ${RESULTS_DIR}"
log "##############################################################"

STATUS_FILE="${RESULTS_DIR}/${D_LOGS}/step_status.tsv"
printf 'step\tscript\tstatus\tseconds\tfinished\n' > "$STATUS_FILE"
FAILED=0

for s in "${STEPS[@]}"; do
  script="${STEP_SCRIPT[$s]:-}"
  [ -n "$script" ] || { warn "unknown step '$s' - skipping"; continue; }

  # steps that need a manual decision first
  if [ "$s" = "05" ] && [ ! -s "$REF_FASTA" ]; then
    warn "step 05 skipped: no reference at $REF_FASTA (do the manual BLAST first)"
    printf '%s\t%s\tSKIPPED\t0\t%s\n' "$s" "$script" "$(date '+%F %T')" >> "$STATUS_FILE"
    continue
  fi

  log "--------------------------------------------------------------"
  log ">>> STEP $s : ${STEP_DESC[$s]}"
  t0=$(date +%s)
  if bash "${HERE}/scripts/${script}"; then
    printf '%s\t%s\tOK\t%s\t%s\n' "$s" "$script" "$(( $(date +%s) - t0 ))" "$(date '+%F %T')" >> "$STATUS_FILE"
    log "<<< STEP $s OK ($(( $(date +%s) - t0 ))s)"
  else
    rc=$?
    printf '%s\t%s\tFAILED(rc=%s)\t%s\t%s\n' "$s" "$script" "$rc" "$(( $(date +%s) - t0 ))" "$(date '+%F %T')" >> "$STATUS_FILE"
    warn "<<< STEP $s FAILED (exit $rc). See ${RESULTS_DIR}/${D_LOGS}/${script%.sh}.log"
    FAILED=1
    # Steps after a failed prerequisite cannot work; stop rather than cascade.
    case "$s" in
      01|05|06) die "step $s is a prerequisite for everything after it - stopping" ;;
    esac
  fi
done

log "##############################################################"
log "PIPELINE FINISHED in $(( $(date +%s) - START_TS ))s"
log "step status: $STATUS_FILE"
show_table "$STATUS_FILE"
ERRS=$(grep -c '\[ERROR\]' "$ERR_FILE" 2>/dev/null) || ERRS=0
WARNS=$(grep -c '\[WARN\]' "$ERR_FILE" 2>/dev/null) || WARNS=0
log "errors: ${ERRS}   warnings: ${WARNS}   (full list: ${ERR_FILE})"
log "##############################################################"
exit $FAILED
