#!/bin/bash
#SBATCH --job-name=flu_02_qc
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=8
#SBATCH --time=01:00:00
# -----------------------------------------------------------------------------
# Step 02 - read QC: seqkit statistics, NanoPlot report, length/quality figures
# Input : 01_raw/<SAMPLE>.fastq.gz
# Output: 02_qc/
# -----------------------------------------------------------------------------
set -eo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$HERE/config.sh"
STEP_NAME="02_qc"
source "$HERE/lib/common.sh"
start_step
activate_env "$ENV_MAIN"

T=${SLURM_CPUS_PER_TASK:-$THREADS}
READS="${RESULTS_DIR}/${D_RAW}/${SAMPLE}.fastq.gz"
OUT="${RESULTS_DIR}/${D_QC}"
mkdir -p "$OUT/nanoplot_raw"

need_file "$READS"
need_tool seqkit NanoPlot python
record_version seqkit seqkit version
record_version NanoPlot NanoPlot --version

run_out "${OUT}/seqkit_stats.tsv" seqkit stats -a -T "$READS"
log "seqkit stats:"; show_table "${OUT}/seqkit_stats.tsv"

run NanoPlot --fastq "$READS" --outdir "${OUT}/nanoplot_raw" --threads "$T" \
     --N50 --loglength --prefix "${SAMPLE}_" --title "${SAMPLE} raw reads"

# per-read length and mean quality table -> feeds the figures
run python "$HERE/scripts/02b_qc_plots.py" \
     --fastq "$READS" --outdir "$OUT" --sample "$SAMPLE" --min-len "$QC_MIN_LEN"

checksum "${OUT}/seqkit_stats.tsv" "${OUT}/read_length_quality.tsv"
finish_step
