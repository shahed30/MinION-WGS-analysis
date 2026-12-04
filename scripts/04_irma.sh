#!/bin/bash
#SBATCH --job-name=flu_04_irma
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=16
#SBATCH --time=06:00:00
# -----------------------------------------------------------------------------
# Step 04 - IRMA assembly (influenza-aware, iteratively refines its own reference)
# Input : 01_raw/<SAMPLE>.fastq.gz
# Output: 04_irma/
# -----------------------------------------------------------------------------
set -eo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$HERE/config.sh"
STEP_NAME="04_irma"
source "$HERE/lib/common.sh"
start_step
activate_env "$ENV_MAIN"

READS="${RESULTS_DIR}/${D_RAW}/${SAMPLE}.fastq.gz"
OUT="${RESULTS_DIR}/${D_IRMA}"
IRMA_OUT="${OUT}/irma_${SAMPLE}"
mkdir -p "$OUT"

need_file "$READS"
need_tool IRMA python
record_version IRMA IRMA

if [ -d "$IRMA_OUT" ]; then
  log "removing previous IRMA output so the run starts clean: $IRMA_OUT"
  rm -rf "$IRMA_OUT"
fi
run IRMA "$IRMA_MODULE" "$READS" "$IRMA_OUT"

compgen -G "${IRMA_OUT}/*.fasta" > /dev/null \
  || die "IRMA produced no segment FASTA - check ${STEP_LOG}"

# One FASTA holding every IRMA segment, for the manual BLAST in step 05
cat "${IRMA_OUT}"/*.fasta > "${OUT}/${SAMPLE}_irma_segments.fasta"
log "IRMA segments: $(grep -c '^>' "${OUT}/${SAMPLE}_irma_segments.fasta")"

# Amended consensus (IRMA's final, padded sequences) if present
if compgen -G "${IRMA_OUT}/amended_consensus/*.fa" > /dev/null; then
  cat "${IRMA_OUT}"/amended_consensus/*.fa > "${OUT}/${SAMPLE}_irma_amended.fasta"
  log "amended consensus segments: $(grep -c '^>' "${OUT}/${SAMPLE}_irma_amended.fasta")"
fi

run python "$HERE/scripts/04b_irma_summary.py" \
     --irma-dir "$IRMA_OUT" --outdir "$OUT" --sample "$SAMPLE"

checksum "${OUT}/${SAMPLE}_irma_segments.fasta"
log "NEXT (manual): BLAST ${OUT}/${SAMPLE}_irma_segments.fasta at NCBI,"
log "               then run scripts/05_reference.sh - see docs/WORKFLOW.md"
finish_step
