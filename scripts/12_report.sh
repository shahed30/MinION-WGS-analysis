#!/bin/bash
# -----------------------------------------------------------------------------
# Step 12 - build the final HTML + Markdown report from everything produced
# Output: 12_report/
# -----------------------------------------------------------------------------
set -eo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$HERE/config.sh"
STEP_NAME="12_report"
source "$HERE/lib/common.sh"
start_step
activate_env "$ENV_MAIN"

run python "$HERE/scripts/12_report.py" \
     --results "$RESULTS_DIR" --sample "$SAMPLE" --run-label "$RUN_LABEL"

# A copy of the exact configuration this run used, so the report is self-contained
cp -f "$HERE/config.sh" "${RESULTS_DIR}/${D_REPORT}/config_used.sh"
cp -f "${RESULTS_DIR}/${D_LOGS}/versions.tsv" "${RESULTS_DIR}/${D_REPORT}/" 2>/dev/null || true

log "open: ${RESULTS_DIR}/${D_REPORT}/${SAMPLE}_report.html"
finish_step
