#!/bin/bash
# -----------------------------------------------------------------------------
# Step 05 - prepare the reference set
#
# The BLAST search itself is MANUAL and deliberately so: you look at the IRMA
# segments at NCBI, choose the best-matching genome, and put its 8 accessions in
# config.sh (REF_ACCESSIONS) and its FASTA at REF_FASTA. See docs/WORKFLOW.md.
#
# This script then: validates that reference, fetches the matching annotated
# GenBank records, and records exactly which accessions were used, so the run
# can be reproduced later even if you pick a different reference next time.
#
# Output: 05_references/
# -----------------------------------------------------------------------------
set -eo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$HERE/config.sh"
STEP_NAME="05_reference"
source "$HERE/lib/common.sh"
start_step
activate_env "$ENV_MAIN"

OUT="${RESULTS_DIR}/${D_REF}"
mkdir -p "$OUT"

[ -s "$REF_FASTA" ] || die "reference FASTA not found: $REF_FASTA
  Do the manual BLAST first (docs/WORKFLOW.md step 05), save the 8 chosen
  reference segments there, and set REF_FASTA / REF_ACCESSIONS in config.sh."

cp -f "$REF_FASTA" "${OUT}/reference_segments.fasta"
NSEG=$(grep -c '^>' "${OUT}/reference_segments.fasta")
log "reference segments: $NSEG"
[ "$NSEG" -eq 8 ] || warn "expected 8 reference segments, found $NSEG"

# The contig names samtools will use: the first word of each header.
grep '^>' "${OUT}/reference_segments.fasta" | sed 's/^>//' | awk '{print $1}' \
  > "${OUT}/reference_contig_names.txt"
log "contig names (used by step 06):"; cat "${OUT}/reference_contig_names.txt"

GB="${OUT}/refs.gb"
if [ -s "$GB" ]; then
  log "GenBank file already present: $GB"
else
  log "fetching annotated GenBank records for: $REF_ACCESSIONS"
  curl -s --retry 3 --retry-delay 5 \
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${REF_ACCESSIONS}&rettype=gbwithparts&retmode=text" \
    > "$GB" || die "could not reach NCBI - download the GenBank records by hand into $GB"
fi
NLOCUS=$(grep -c '^LOCUS' "$GB" || true)
log "GenBank records: $NLOCUS"
[ "$NLOCUS" -eq 8 ] || die "expected 8 GenBank records, found $NLOCUS - check REF_ACCESSIONS in config.sh"
grep '/segment=' "$GB" | tr -d ' ' | sort | uniq -c | tee "${OUT}/genbank_segments.txt"

printf 'field\tvalue\n' > "${OUT}/reference_provenance.tsv"
{
  printf 'reference_fasta\t%s\n' "$REF_FASTA"
  printf 'reference_fasta_md5\t%s\n' "$(md5sum "${OUT}/reference_segments.fasta" | cut -d' ' -f1)"
  printf 'accessions\t%s\n' "$REF_ACCESSIONS"
  printf 'genbank_md5\t%s\n' "$(md5sum "$GB" | cut -d' ' -f1)"
  printf 'fetched\t%s\n' "$(date '+%F %T')"
} >> "${OUT}/reference_provenance.tsv"
log "provenance: ${OUT}/reference_provenance.tsv"

# figure, when the BLAST helper (05b) has produced a hit table
if [ -s "${OUT}/blast_all_hits.tsv" ]; then
  run python "$HERE/scripts/05c_reference_plot.py" \
       --hits "${OUT}/blast_all_hits.tsv" --outdir "$OUT" --sample "$SAMPLE"
else
  log "no BLAST hit table (run scripts/05b_blast_helper.sh) - skipping the identity figure"
fi

checksum "${OUT}/reference_segments.fasta" "$GB"
finish_step
