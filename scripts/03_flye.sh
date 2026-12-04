#!/bin/bash
#SBATCH --job-name=flu_03_flye
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=16
#SBATCH --time=04:00:00
# -----------------------------------------------------------------------------
# Step 03 - de novo assembly with Flye (reference-free cross-check)
# Input : 01_raw/<SAMPLE>.fastq.gz
# Output: 03_assembly_flye/
# Note  : very deep amplicon coverage confuses Flye, so reads are length-filtered
#         and subsampled with a FIXED SEED first (reproducible).
# -----------------------------------------------------------------------------
set -eo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$HERE/config.sh"
STEP_NAME="03_flye"
source "$HERE/lib/common.sh"
start_step
activate_env "$ENV_MAIN"

T=${SLURM_CPUS_PER_TASK:-$THREADS}
READS="${RESULTS_DIR}/${D_RAW}/${SAMPLE}.fastq.gz"
OUT="${RESULTS_DIR}/${D_FLYE}"
ASM="${OUT}/flye_out"
mkdir -p "$OUT"

need_file "$READS"
need_tool flye seqkit python
record_version flye flye --version
record_version seqkit seqkit version

log "length filter >= ${FLYE_MINLEN} bp, then keep ${FLYE_FRACTION} of reads (seed ${SEED})"
log "RUN: seqkit seq -m $FLYE_MINLEN | seqkit sample -p $FLYE_FRACTION -s $SEED"
seqkit seq -m "$FLYE_MINLEN" "$READS" \
  | seqkit sample -p "$FLYE_FRACTION" -s "$SEED" -o "${OUT}/reads_subsampled.fastq.gz"
run_out "${OUT}/reads_subsampled_stats.tsv" seqkit stats -a -T "${OUT}/reads_subsampled.fastq.gz"
cat "${OUT}/reads_subsampled_stats.tsv"

rm -rf "$ASM"
run flye $FLYE_MODE "${OUT}/reads_subsampled.fastq.gz" $FLYE_META \
     --threads "$T" --out-dir "$ASM"

need_file "${ASM}/assembly.fasta"
cp "${ASM}/assembly_info.txt" "${OUT}/assembly_info.txt"
run_out "${OUT}/assembly_stats.tsv" seqkit stats -a -T "${ASM}/assembly.fasta"
run_out "${OUT}/contig_lengths.tsv" seqkit fx2tab -n -l "${ASM}/assembly.fasta"
log "contigs assembled: $(grep -c '^>' "${ASM}/assembly.fasta")"

# Which segment is each contig? Needs the reference, so only if step 05 has run.
if [ -s "$REF_FASTA" ]; then
  need_tool minimap2
  run minimap2 -cx asm20 "$REF_FASTA" "${ASM}/assembly.fasta" > "${OUT}/contigs_vs_ref.paf"
  awk 'BEGIN{OFS="\t"; print "contig","contig_len","q_start","q_end","segment","seg_len","pct_identity"}
       {printf "%s\t%s\t%s\t%s\t%s\t%s\t%.1f\n",$1,$2,$3,$4,$6,$7,100*$10/$11}' \
       "${OUT}/contigs_vs_ref.paf" > "${OUT}/contig_assignments.tsv"
  log "contig-to-segment assignments:"; cat "${OUT}/contig_assignments.tsv"
else
  warn "reference not found ($REF_FASTA) - skipping contig-to-segment assignment"
fi

run python "$HERE/scripts/03b_flye_plot.py" --outdir "$OUT" --sample "$SAMPLE"
checksum "${ASM}/assembly.fasta" "${OUT}/contig_lengths.tsv"
finish_step
