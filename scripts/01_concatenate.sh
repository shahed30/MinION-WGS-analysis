#!/bin/bash
# -----------------------------------------------------------------------------
# Step 01 - concatenate the per-barcode FASTQ files into one file
# Input : $RAW_DIR/*.fastq.gz   (the 19 files from the run)
# Output: 01_raw/<SAMPLE>.fastq.gz  + a manifest of what went into it
# -----------------------------------------------------------------------------
set -eo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$HERE/config.sh"
STEP_NAME="01_concatenate"
source "$HERE/lib/common.sh"
start_step

OUT="${RESULTS_DIR}/${D_RAW}"
mkdir -p "$OUT"
MERGED="${OUT}/${SAMPLE}.fastq.gz"

[ -d "$RAW_DIR" ] || die "raw directory not found: $RAW_DIR"

# Sort the file list so the merged file is byte-identical on every run.
mapfile -t FILES < <(find "$RAW_DIR" -maxdepth 1 -name '*.fastq.gz' | sort)
[ ${#FILES[@]} -gt 0 ] || die "no *.fastq.gz files in $RAW_DIR"
log "found ${#FILES[@]} input FASTQ files"

MANIFEST="${OUT}/input_manifest.tsv"
printf 'file\tbytes\tmd5\n' > "$MANIFEST"
for f in "${FILES[@]}"; do
  printf '%s\t%s\t%s\n' "$(basename "$f")" "$(stat -c%s "$f")" "$(md5sum "$f" | cut -d' ' -f1)" >> "$MANIFEST"
done
log "input manifest: $MANIFEST"

if [ -s "$MERGED" ]; then
  log "merged file already exists, leaving it alone: $MERGED"
else
  log "concatenating into $MERGED"
  cat "${FILES[@]}" > "$MERGED"
fi

# gzip members concatenated this way are valid; confirm the file is readable
gzip -t "$MERGED" || die "merged FASTQ is not a valid gzip file"
READS=$(( $(zcat "$MERGED" | wc -l) / 4 ))
log "merged reads: $READS"
printf 'metric\tvalue\n#_input_files\t%s\nmerged_reads\t%s\nmerged_bytes\t%s\n' \
  "${#FILES[@]}" "$READS" "$(stat -c%s "$MERGED")" > "${OUT}/concat_summary.tsv"

checksum "$MERGED"
finish_step
