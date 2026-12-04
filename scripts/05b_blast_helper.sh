#!/bin/bash
#SBATCH --job-name=flu_05b_blast
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1
#SBATCH --time=06:00:00
# -----------------------------------------------------------------------------
# Step 05b - OPTIONAL helper for the manual BLAST in step 05
#
# Runs the IRMA segments against NCBI core_nt and keeps the top N hits per
# segment. You still CHOOSE the reference yourself - this only gathers the
# evidence so you are not pasting eight sequences into a web form.
#
# Usage: bash scripts/05b_blast_helper.sh [QUERY_FASTA] [TOP_N]
# Output: 05_references/blast_all_hits.tsv, blast_top<N>_hits.tsv
# -----------------------------------------------------------------------------
set -eo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$HERE/config.sh"
STEP_NAME="05b_blast_helper"
source "$HERE/lib/common.sh"
start_step
activate_env "$ENV_MAIN"

QUERY="${1:-${RESULTS_DIR}/${D_IRMA}/${SAMPLE}_irma_segments.fasta}"
TOPN="${2:-2}"
OUT="${RESULTS_DIR}/${D_REF}"
mkdir -p "$OUT"

need_file "$QUERY"
need_tool blastn
record_version blastn blastn -version

log "query: $QUERY ($(grep -c '^>' "$QUERY") sequences)"
log "remote BLAST against core_nt - NCBI queues this, so it can take 10-60 min"

# -max_target_seqs 2 would NOT give the two best hits: BLAST applies the cap
# during the search, before ranking. Keep more, then sort by bitscore.
run_out "${OUT}/blast_all_hits.tsv" blastn \
  -task megablast \
  -query "$QUERY" \
  -db core_nt -remote \
  -entrez_query "Influenza A virus[Organism]" \
  -max_target_seqs 20 -max_hsps 1 -evalue 1e-10 \
  -outfmt "6 qseqid qlen sseqid pident length mismatch evalue bitscore stitle"

HITS=$(wc -l < "${OUT}/blast_all_hits.tsv")
[ "$HITS" -gt 0 ] || die "BLAST returned no hits - check network access from this node,
  or paste ${QUERY} into https://blast.ncbi.nlm.nih.gov instead"
log "hits returned: $HITS"

# top N per query, by bitscore (column 8)
( printf 'query\tqlen\tsubject\tpident\taln_len\tmismatch\tevalue\tbitscore\ttitle\n'
  sort -t$'\t' -k1,1 -k8,8gr "${OUT}/blast_all_hits.tsv" | awk -F'\t' -v n="$TOPN" 'c[$1]++ < n'
) > "${OUT}/blast_top${TOPN}_hits.tsv"

log "top ${TOPN} hits per segment:"
show_table "${OUT}/blast_top${TOPN}_hits.tsv"

log "NEXT: choose ONE isolate whose segments match best overall - prefer a single"
log "complete genome over the best segment from eight different isolates."
log "Save its 8 segments at: $REF_FASTA"
log "Put its 8 accessions in REF_ACCESSIONS in config.sh, then run scripts/05_reference.sh"

checksum "${OUT}/blast_top${TOPN}_hits.tsv"
finish_step
