#!/bin/bash
# -----------------------------------------------------------------------------
# Step 08 - ORF validation and annotation transfer
#   Every product must be full length, free of internal stops and terminated.
#   A failure here is the signature of an uncorrected ONT indel (a homopolymer
#   frameshift), and the consensus must not be reported until it passes.
# Input : 07_consensus/consensus_<SAMPLE>_renamed.fasta, 05_references/refs.gb
# Output: 08_annotation/
# -----------------------------------------------------------------------------
set -eo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$HERE/config.sh"
STEP_NAME="08_annotation"
source "$HERE/lib/common.sh"
start_step
activate_env "$ENV_MAIN"

CONS="${RESULTS_DIR}/${D_CONS}/consensus_${SAMPLE}_renamed.fasta"
GB="${RESULTS_DIR}/${D_REF}/refs.gb"
OUT="${RESULTS_DIR}/${D_ANNOT}"
mkdir -p "$OUT"

need_file "$CONS" "$GB"
need_tool python
python -c "import Bio" 2>/dev/null || die "biopython not installed in $ENV_MAIN"
record_version biopython python -c "import Bio;print(Bio.__version__)"

# The script exits 1 when any product fails, and then writes no GFF3/FAA.
set +e
python "$HERE/scripts/08b_orf_check_annotate.py" \
  --consensus "$CONS" \
  --genbank  "$GB" \
  --out      "${OUT}/orf_check.tsv" \
  --gff      "${OUT}/consensus_annotation.gff3" \
  --faa      "${OUT}/consensus_proteins.faa" \
  --sample   "$SAMPLE"
RC=$?
set -e

log "ORF check table:"; show_table "${OUT}/orf_check.tsv"

if [ $RC -ne 0 ]; then
  die "ORF check FAILED - see ${OUT}/orf_check.tsv.
  A failing product usually means a 1-base indel in a homopolymer. Inspect that
  position in 06_mapping/${SAMPLE}.bam, compare with the IRMA consensus, and
  only then re-run. No annotation files were written."
fi

run python "$HERE/scripts/08c_orf_plot.py" \
     --orf "${OUT}/orf_check.tsv" --outdir "$OUT" --sample "$SAMPLE"

log "all products passed; annotation written"
checksum "${OUT}/orf_check.tsv" "${OUT}/consensus_annotation.gff3" "${OUT}/consensus_proteins.faa"
finish_step
