#!/bin/bash
#SBATCH --job-name=flu_11_phylo
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=8
#SBATCH --time=06:00:00
# -----------------------------------------------------------------------------
# Step 11 - phylogenetics for one segment: MAFFT -> trimAl -> IQ-TREE
#
# You supply the context sequences yourself (see docs/WORKFLOW.md step 11):
#   put them in 11_phylogeny/context_<SEGMENT>.fasta
# This script adds your consensus segment, aligns, trims and builds the tree.
#
# Usage: bash scripts/11_phylogeny.sh [SEGMENT]      (default: $PHYLO_SEGMENT)
# Output: 11_phylogeny/
# -----------------------------------------------------------------------------
set -eo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$HERE/config.sh"
STEP_NAME="11_phylogeny"
source "$HERE/lib/common.sh"
start_step
activate_env "$ENV_MAIN"

SEG="${1:-$PHYLO_SEGMENT}"
T=${SLURM_CPUS_PER_TASK:-$THREADS}
CONS="${RESULTS_DIR}/${D_CONS}/consensus_${SAMPLE}_renamed.fasta"
OUT="${RESULTS_DIR}/${D_PHYLO}"
mkdir -p "$OUT"
CONTEXT="${OUT}/context_${SEG}.fasta"

need_file "$CONS"
need_tool mafft trimal iqtree2 seqkit
record_version mafft mafft --version
record_version trimal trimal --version
record_version iqtree2 iqtree2 --version

if [ ! -s "$CONTEXT" ]; then
  die "no context sequences for ${SEG}.
  Download reference / background ${SEG} sequences (NCBI Influenza Virus
  Database or GISAID) and save them as:
    $CONTEXT
  Then run this script again. docs/WORKFLOW.md step 11 explains how to choose them."
fi
log "context sequences: $(grep -c '^>' "$CONTEXT")"

# our segment, renamed so it stands out in the tree
log "extracting ${SEG} from the consensus"
seqkit grep -nrp "^${SEG}\$" "$CONS" \
  | sed "s/^>.*/>${SAMPLE}_${SEG}_QUERY/" > "${OUT}/query_${SEG}.fasta"
need_file "${OUT}/query_${SEG}.fasta"

cat "${OUT}/query_${SEG}.fasta" "$CONTEXT" > "${OUT}/${SEG}_all.fasta"
log "sequences to align: $(grep -c '^>' "${OUT}/${SEG}_all.fasta")"

# --- align ------------------------------------------------------------------
run_out "${OUT}/${SEG}_aligned.fasta" mafft --auto --thread "$T" --reorder "${OUT}/${SEG}_all.fasta"

# --- trim -------------------------------------------------------------------
# -automated1 is the heuristic intended for maximum-likelihood trees
run trimal -in "${OUT}/${SEG}_aligned.fasta" \
           -out "${OUT}/${SEG}_trimmed.fasta" \
           -automated1 -htmlout "${OUT}/${SEG}_trimming.html"
run_out "${OUT}/${SEG}_alignment_stats.tsv" seqkit stats -a -T \
     "${OUT}/${SEG}_aligned.fasta" "${OUT}/${SEG}_trimmed.fasta"
cat "${OUT}/${SEG}_alignment_stats.tsv"

# --- model selection + tree -------------------------------------------------
# -m MFP runs ModelFinder first, then builds the tree under the chosen model.
# --seed makes the search reproducible.
run iqtree2 -s "${OUT}/${SEG}_trimmed.fasta" \
     -m MFP \
     -B "$IQTREE_BOOTSTRAP" -alrt "$IQTREE_ALRT" \
     -T "$T" --seed "$SEED" \
     --prefix "${OUT}/${SEG}_tree" -redo

log "best-fit model: $(grep -m1 'Best-fit model' "${OUT}/${SEG}_tree.log" || echo 'see .iqtree file')"
log "tree file: ${OUT}/${SEG}_tree.treefile"
log "open the treefile in FigTree or iTOL; ${SAMPLE}_${SEG}_QUERY is this sample"

run python "$HERE/scripts/11b_tree_plot.py" \
     --treefile "${OUT}/${SEG}_tree.treefile" \
     --iqtree-log "${OUT}/${SEG}_tree.log" \
     --outdir "$OUT" --sample "${SAMPLE}_${SEG}"

checksum "${OUT}/${SEG}_tree.treefile"
finish_step
