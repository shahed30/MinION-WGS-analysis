#!/bin/bash
# -----------------------------------------------------------------------------
# Step 00b - capture the conda environments so this analysis can be rebuilt later
# Run once before an analysis you intend to archive or publish.
# Output: 00_logs/env_flu.yml, env_flu_explicit.txt, env_genoflu.yml
# -----------------------------------------------------------------------------
set -eo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$HERE/config.sh"
STEP_NAME="00b_export_env"
mkdir -p "$RESULTS_DIR"
source "$HERE/lib/common.sh"
start_step

OUT="${RESULTS_DIR}/${D_LOGS}"
module purge 2>/dev/null || true
module load "$CONDA_MODULE" 2>/dev/null || warn "could not module load $CONDA_MODULE"
set +u; eval "$(conda shell.bash hook)"; set -u

# human-readable: rebuild with  conda env create -f env_flu.yml -n flu_env
run_out "${OUT}/env_flu.yml" conda env export -p "$ENV_MAIN"
# exact: rebuild byte-for-byte with  conda create -n flu_env --file env_flu_explicit.txt
run_out "${OUT}/env_flu_explicit.txt" conda list -p "$ENV_MAIN" --explicit

if [ -d "$ENV_GENOFLU" ]; then
  run_out "${OUT}/env_genoflu.yml" conda env export -p "$ENV_GENOFLU"
else
  warn "GenoFLU environment not found at $ENV_GENOFLU - not exported"
fi

log "to rebuild on another machine:"
log "  conda env create -f ${OUT}/env_flu.yml -n flu_env"
checksum "${OUT}/env_flu.yml" "${OUT}/env_flu_explicit.txt"
finish_step
