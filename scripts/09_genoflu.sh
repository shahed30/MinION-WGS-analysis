#!/bin/bash
# -----------------------------------------------------------------------------
# Step 09 - whole-genome genotype assignment with GenoFLU
#   GenoFLU BLASTs each segment against a curated database of H5 clade 2.3.4.4b
#   references. All 8 segments must match above the threshold for a genotype to
#   be assigned; an unmatched segment is itself a result worth following up.
# Input : 07_consensus/consensus_<SAMPLE>_renamed.fasta
# Output: 09_genotype/
# -----------------------------------------------------------------------------
set -eo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$HERE/config.sh"
STEP_NAME="09_genoflu"
source "$HERE/lib/common.sh"
start_step
activate_env "$ENV_GENOFLU"

CONS="${RESULTS_DIR}/${D_CONS}/consensus_${SAMPLE}_renamed.fasta"
OUT="${RESULTS_DIR}/${D_GENO}"
mkdir -p "$OUT"
need_file "$CONS"
need_tool genoflu.py
record_version genoflu genoflu.py --version

# GenoFLU names its output after the input file, so give it the sample name.
cp -f "$CONS" "${OUT}/${SAMPLE}.fasta"
cd "$OUT"
run genoflu.py -f "${SAMPLE}.fasta" --pident_threshold "$GENOFLU_PIDENT"

LATEST=$(ls -t "${OUT}"/*_stats.tsv 2>/dev/null | head -1)
[ -n "$LATEST" ] || die "GenoFLU wrote no *_stats.tsv - see ${STEP_LOG}"
cp -f "$LATEST" "${OUT}/genoflu_result.tsv"
log "GenoFLU result:"; cat "${OUT}/genoflu_result.tsv"

GENOTYPE=$(awk -F'\t' 'NR==2{print $4}' "${OUT}/genoflu_result.tsv")
log "genotype: ${GENOTYPE}"
case "$GENOTYPE" in
  *"Not assigned"*)
    warn "no genotype assigned. The per-segment columns of genoflu_result.tsv show"
    warn "which segment fell below ${GENOTYPE_PIDENT:-$GENOFLU_PIDENT}% and what its closest match was."
    warn "Before concluding anything, re-run on the full-length IRMA consensus and"
    warn "BLAST that segment on its own at NCBI." ;;
esac

run python "$HERE/scripts/09b_genoflu_plot.py" \
     --result "${OUT}/genoflu_result.tsv" --outdir "$OUT" \
     --sample "$SAMPLE" --threshold "$GENOFLU_PIDENT"

checksum "${OUT}/genoflu_result.tsv"
finish_step
