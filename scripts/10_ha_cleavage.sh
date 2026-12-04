#!/bin/bash
# -----------------------------------------------------------------------------
# Step 10 - HA cleavage site
# Input : 08_annotation/consensus_proteins.faa
# Output: 10_ha_cleavage/
# -----------------------------------------------------------------------------
set -eo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$HERE/config.sh"
STEP_NAME="10_ha_cleavage"
source "$HERE/lib/common.sh"
start_step
activate_env "$ENV_MAIN"

PROT="${RESULTS_DIR}/${D_ANNOT}/consensus_proteins.faa"
CONS="${RESULTS_DIR}/${D_CONS}/consensus_${SAMPLE}_renamed.fasta"
OUT="${RESULTS_DIR}/${D_HA}"
mkdir -p "$OUT"

# Fall back to the HA nucleotide sequence if step 08 produced no proteins
if [ -s "$PROT" ]; then
  run python "$HERE/scripts/10_ha_cleavage.py" --proteins "$PROT" \
       --outdir "$OUT" --sample "$SAMPLE"
else
  need_file "$CONS"
  need_tool seqkit
  warn "no protein FASTA from step 08 - translating HA from the consensus instead"
  seqkit grep -nrp '^HA' "$CONS" > "${OUT}/HA.fasta"
  run python "$HERE/scripts/10_ha_cleavage.py" --ha-nt "${OUT}/HA.fasta" \
       --outdir "$OUT" --sample "$SAMPLE"
fi

run python "$HERE/scripts/10b_ha_cleavage_plot.py" \
     --table "${OUT}/ha_cleavage.tsv" --outdir "$OUT" --sample "$SAMPLE"

checksum "${OUT}/ha_cleavage.tsv"
finish_step
