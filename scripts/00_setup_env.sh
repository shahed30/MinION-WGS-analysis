#!/bin/bash
#SBATCH --job-name=flu_00_setup
#SBATCH --output=/dev/null
# -----------------------------------------------------------------------------
# Step 00 - install dependencies and write a dependency report (TSV)
# Run once per machine. Safe to re-run: conda skips what is already installed.
#   bash scripts/00_setup_env.sh            # check only
#   bash scripts/00_setup_env.sh --install  # install anything missing
# -----------------------------------------------------------------------------
set -eo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$HERE/config.sh"
STEP_NAME="00_setup_env"
mkdir -p "$RESULTS_DIR"
source "$HERE/lib/common.sh"
start_step

DO_INSTALL=0
[ "${1:-}" = "--install" ] && DO_INSTALL=1

# tool <TAB> conda package <TAB> what it is used for <TAB> pipeline step
read -r -d '' DEPS <<'TSV' || true
seqkit	seqkit	FASTA/FASTQ statistics, filtering, subsampling	02,03,10
NanoPlot	nanoplot	ONT read-quality plots and summary	02
flye	flye	de novo long-read assembly	03
IRMA	irma	iterative refinement meta-assembler for influenza	04
minimap2	minimap2	long-read alignment to the reference	06
samtools	samtools	BAM sorting/indexing, coverage, consensus	06
blastn	blast	BLAST searches against NCBI or a local database	05,09
python	python	runs the pipeline's own analysis scripts	02,03,04,06,08,12
mafft	mafft	multiple sequence alignment	11
trimal	trimal	alignment trimming	11
iqtree2	iqtree	maximum-likelihood phylogenetics	11
TSV

activate_env "$ENV_MAIN"

REPORT="${RESULTS_DIR}/${D_LOGS}/dependencies.tsv"
printf 'tool\tconda_package\tpurpose\tused_in_steps\tstatus\tversion\tpath\n' > "$REPORT"

MISSING=()
while IFS=$'\t' read -r tool pkg purpose steps; do
  [ -z "$tool" ] && continue
  if command -v "$tool" >/dev/null 2>&1; then
    ver="$("$tool" --version 2>&1 | head -1 | tr -d '\r' | cut -c1-80)"
    [ -z "$ver" ] && ver="installed"
    printf '%s\t%s\t%s\t%s\tOK\t%s\t%s\n' "$tool" "$pkg" "$purpose" "$steps" "$ver" "$(command -v "$tool")" >> "$REPORT"
    log "OK      $tool  ($ver)"
  else
    printf '%s\t%s\t%s\t%s\tMISSING\t-\t-\n' "$tool" "$pkg" "$purpose" "$steps" >> "$REPORT"
    warn "MISSING $tool  (conda package: $pkg)"
    MISSING+=("$pkg")
  fi
done <<< "$DEPS"

# Python libraries used by the pipeline's own scripts
for mod in Bio pandas matplotlib; do
  if python -c "import $mod" 2>/dev/null; then
    ver="$(python -c "import $mod; print(getattr($mod,'__version__','installed'))" 2>/dev/null)"
    printf 'python:%s\t%s\tpipeline python scripts\t02,03,04,06,08,12\tOK\t%s\t-\n' "$mod" "$mod" "$ver" >> "$REPORT"
    log "OK      python:$mod ($ver)"
  else
    case "$mod" in
      Bio) pkg=biopython ;;
      *)   pkg="$mod" ;;
    esac
    printf 'python:%s\t%s\tpipeline python scripts\t02,03,04,06,08,12\tMISSING\t-\t-\n' "$mod" "$pkg" >> "$REPORT"
    warn "MISSING python:$mod  (conda package: $pkg)"
    MISSING+=("$pkg")
  fi
done

if [ ${#MISSING[@]} -gt 0 ]; then
  UNIQ=$(printf '%s\n' "${MISSING[@]}" | sort -u | tr '\n' ' ')
  log "install command:  conda install -y -c conda-forge -c bioconda $UNIQ"
  if [ "$DO_INSTALL" -eq 1 ]; then
    run conda install -y -c conda-forge -c bioconda $UNIQ
    log "re-run this script without --install to confirm everything is present"
  else
    warn "${#MISSING[@]} dependencies missing - re-run with --install to install them"
  fi
else
  log "all dependencies present"
fi

# GenoFLU lives in its own environment so it cannot disturb the main one
if [ ! -d "$ENV_GENOFLU" ]; then
  warn "GenoFLU environment not found at $ENV_GENOFLU"
  log "create it with:  conda create -y -n genoflu -c conda-forge -c bioconda genoflu"
  [ "$DO_INSTALL" -eq 1 ] && run conda create -y -p "$ENV_GENOFLU" -c conda-forge -c bioconda genoflu
else
  log "GenoFLU environment found: $ENV_GENOFLU"
fi

log "dependency report: $REPORT"
finish_step
