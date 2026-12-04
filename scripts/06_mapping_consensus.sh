#!/bin/bash
#SBATCH --job-name=flu_06_map
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=8
#SBATCH --time=02:00:00
# -----------------------------------------------------------------------------
# Step 06 - reference-based mapping and consensus
#   competitive mapping -> extract sample reads -> coverage QC -> consensus
# Input : 01_raw/<SAMPLE>.fastq.gz, 05_references/reference_segments.fasta
# Output: 06_mapping/ (BAMs + coverage tables), 07_consensus/ (the consensus)
# -----------------------------------------------------------------------------
set -eo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$HERE/config.sh"
STEP_NAME="06_mapping_consensus"
source "$HERE/lib/common.sh"
start_step
activate_env "$ENV_MAIN"

T=${SLURM_CPUS_PER_TASK:-$THREADS}
READS="${RESULTS_DIR}/${D_RAW}/${SAMPLE}.fastq.gz"
REF="${RESULTS_DIR}/${D_REF}/reference_segments.fasta"
NAMES="${RESULTS_DIR}/${D_REF}/reference_contig_names.txt"
MAP="${RESULTS_DIR}/${D_MAP}"
CONS="${RESULTS_DIR}/${D_CONS}"
mkdir -p "$MAP" "$CONS"

need_file "$READS" "$REF" "$NAMES"
need_tool minimap2 samtools python
record_version minimap2 minimap2 --version
record_version samtools samtools --version

# samtools consensus needs 1.16+
SV=$(samtools --version | head -1 | awk '{print $2}')
awk -v v="$SV" 'BEGIN{split(v,a,".");exit !(a[1]>1||(a[1]==1&&a[2]>=16))}' \
  || die "samtools $SV is too old - 'samtools consensus' needs 1.16 or newer"

# --- competitive mapping ----------------------------------------------------
log "mapping reads against the reference (preset ${MINIMAP_PRESET})"
log "RUN: minimap2 -ax $MINIMAP_PRESET -t $T --secondary=no | samtools sort"
minimap2 -ax "$MINIMAP_PRESET" -t "$T" --secondary=no "$REF" "$READS" \
  | samtools sort -@ 4 -o "${MAP}/competitive.sorted.bam" -
run samtools index "${MAP}/competitive.sorted.bam"
run_out "${MAP}/idxstats_competitive.tsv" samtools idxstats "${MAP}/competitive.sorted.bam"

# --- keep only reads on the reference segments ------------------------------
# Regions are given in the order the reference lists them, so the output is
# re-sorted: a BAM whose records are out of header order breaks every later step.
SEGMENTS=$(tr '\n' ' ' < "$NAMES")
log "extracting reads on: $SEGMENTS"
log "RUN: samtools view (selected segments) | samtools sort"
samtools view -b "${MAP}/competitive.sorted.bam" $SEGMENTS \
  | samtools sort -@ 4 -o "${MAP}/${SAMPLE}.bam" -
run samtools index "${MAP}/${SAMPLE}.bam"

run_out "${MAP}/coverage.tsv" samtools coverage "${MAP}/${SAMPLE}.bam"
run_out "${MAP}/depth_per_base.tsv" samtools depth -a -J "${MAP}/${SAMPLE}.bam"
run_out "${MAP}/flagstat.txt" samtools flagstat "${MAP}/${SAMPLE}.bam"
log "coverage:"; show_table "${MAP}/coverage.tsv"

# --- consensus --------------------------------------------------------------
FINAL="${CONS}/consensus_${SAMPLE}_final.fasta"
run samtools consensus -a --mode simple \
     -c "$CONS_MIN_FRAC" -d "$CONS_MIN_DEPTH" \
     --min-MQ "$CONS_MIN_MQ" --min-BQ "$CONS_MIN_BQ" \
     -f fasta -o "$FINAL" "${MAP}/${SAMPLE}.bam"
need_file "$FINAL"

# Short segment names (PB2 ... NS) - required by steps 08 and 09
RENAMED="${CONS}/consensus_${SAMPLE}_renamed.fasta"
sed -E -e 's/^>NS1?_.*/>NS/' -e 's/^>M1?P?_.*/>MP/' -e 's/^>([A-Za-z0-9]+)_.*/>\1/' \
  "$FINAL" > "$RENAMED"
log "renamed headers: $(grep '^>' "$RENAMED" | tr -d '>' | tr '\n' ' ')"

# --- consensus QC -----------------------------------------------------------
AMB=$(grep -v '^>' "$FINAL" | tr -cd 'NRYKMSWBDHVnrykmswbdhv' | wc -c)
log "ambiguous bases in the consensus: $AMB"
awk '/^>/{if(n)print n"\t"l; n=substr($1,2); l=0; next}{l+=length($0)}END{print n"\t"l}' \
  "$FINAL" | sed '1i segment\tlength' > "${CONS}/consensus_lengths.tsv"
printf 'metric\tvalue\n' > "${CONS}/consensus_qc.tsv"
{
  printf 'segments\t%s\n' "$(grep -c '^>' "$FINAL")"
  printf 'ambiguous_bases\t%s\n' "$AMB"
  printf 'total_length\t%s\n' "$(grep -v '^>' "$FINAL" | tr -d '\n' | wc -c)"
  printf 'min_depth_setting\t%s\n' "$CONS_MIN_DEPTH"
  printf 'min_mq_setting\t%s\n' "$CONS_MIN_MQ"
  printf 'min_bq_setting\t%s\n' "$CONS_MIN_BQ"
} >> "${CONS}/consensus_qc.tsv"
[ "$AMB" -gt 0 ] && warn "$AMB ambiguous bases in the consensus - check low-depth positions"

run python "$HERE/scripts/07b_consensus_summary.py" \
     --coverage "${MAP}/coverage.tsv" --consensus "$FINAL" \
     --idxstats "${MAP}/idxstats_competitive.tsv" \
     --outdir "$CONS" --sample "$SAMPLE" --min-depth "$CONS_MIN_DEPTH"

run python "$HERE/scripts/06b_coverage_plots.py" \
     --coverage "${MAP}/coverage.tsv" --depth "${MAP}/depth_per_base.tsv" \
     --idxstats "${MAP}/idxstats_competitive.tsv" \
     --outdir "$MAP" --sample "$SAMPLE" --min-depth "$CONS_MIN_DEPTH"

checksum "$FINAL" "$RENAMED" "${MAP}/coverage.tsv"
finish_step
