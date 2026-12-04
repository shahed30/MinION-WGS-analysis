#!/bin/bash
#SBATCH --job-name=flu_02c_triage
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task=1
#SBATCH --time=06:00:00
# -----------------------------------------------------------------------------
# Step 02c - OPTIONAL triage of an unknown agent
#
# Before assuming the sample is what you think it is, ask what is actually in it.
# Picks reads spread across EVERY read-length mode (not 15 random reads, which
# would nearly all come from the most abundant product) and BLASTs them.
#
# Run this when: the sample is new or unidentified, step 02 shows a read-length
# peak you cannot account for, or step 06 reports a large unmapped fraction.
# Skip it when the agent is already established, as for barcode22.
#
# Usage: bash scripts/02c_triage_unknown.sh
# Output: 02_qc/triage/
# -----------------------------------------------------------------------------
set -eo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$HERE/config.sh"
STEP_NAME="02c_triage_unknown"
source "$HERE/lib/common.sh"
start_step
activate_env "$ENV_MAIN"

READS="${RESULTS_DIR}/${D_RAW}/${SAMPLE}.fastq.gz"
OUT="${RESULTS_DIR}/${D_QC}/triage"
NREADS=15          # total reads to BLAST
BIN=100            # length-histogram bin width (bp)
MINFRAC=0.01       # a bin must hold >= 1% of reads to count as a mode
WINDOW=50          # pick reads within +/- this many bp of each mode
mkdir -p "$OUT"

need_file "$READS"
need_tool blastn python
record_version blastn blastn -version

# --- pick reads spread across the read-length modes -------------------------
python3 -I - "$READS" "$OUT" "$NREADS" "$BIN" "$MINFRAC" "$WINDOW" "$SEED" <<'PY'
import gzip, sys, random
from collections import Counter

reads, out, n, binw, minfrac, win, seed = (
    sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]),
    float(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7]))
op = gzip.open if reads.endswith(".gz") else open

def fastq(path):
    with op(path, "rt") as f:
        while True:
            h = f.readline()
            if not h:
                break
            s = f.readline().strip(); f.readline(); f.readline()
            yield h[1:].split()[0], s

# pass 1: length histogram
hist, total = Counter(), 0
for _, s in fastq(reads):
    hist[len(s) // binw] += 1; total += 1
with open(f"{out}/read_length_hist.tsv", "w") as o:
    o.write("bin_start\tbin_end\tcount\n")
    for b in sorted(hist):
        o.write(f"{b*binw}\t{b*binw+binw-1}\t{hist[b]}\n")

# smooth, then call local maxima as modes
bins = range(min(hist), max(hist) + 1)
sm = {b: (hist.get(b-1, 0) + hist.get(b, 0) + hist.get(b+1, 0)) / 3 for b in bins}
peaks = [b for b in bins
         if sm[b] >= sm.get(b-1, 0) and sm[b] > sm.get(b+1, 0)
         and hist.get(b, 0) >= minfrac * total] or [max(hist, key=hist.get)]
centers = [b * binw + binw // 2 for b in peaks]
share = [n // len(centers) + (1 if i < n % len(centers) else 0) for i in range(len(centers))]

# pass 2: reservoir-sample reads near each mode
random.seed(seed)
pools = [[] for _ in centers]; seen = [0] * len(centers)
for rid, s in fastq(reads):
    L = len(s)
    for i, c in enumerate(centers):
        if abs(L - c) <= win and share[i] > 0:
            seen[i] += 1
            if len(pools[i]) < share[i]:
                pools[i].append((rid, s))
            else:
                j = random.randrange(seen[i])
                if j < share[i]:
                    pools[i][j] = (rid, s)
            break

with open(f"{out}/modes.tsv", "w") as o:
    o.write("mode\tcenter_bp\treads_in_bin\tpct_of_reads\treads_picked\n")
    for i, (b, c) in enumerate(zip(peaks, centers), 1):
        o.write(f"{i}\t{c}\t{hist[b]}\t{100*hist[b]/total:.1f}\t{len(pools[i-1])}\n")
with open(f"{out}/triage_reads.fasta", "w") as o:
    for i, (pool, c) in enumerate(zip(pools, centers), 1):
        for rid, s in pool:
            o.write(f">{rid}|mode{i}_{c}bp|len{len(s)}\n{s}\n")
print(f"total reads: {total}; modes at {centers} bp; picked {sum(len(p) for p in pools)}")
PY

show_table "${OUT}/modes.tsv"

# --- BLAST the picked reads -------------------------------------------------
run_out "${OUT}/triage_hits.tsv" blastn \
  -task megablast \
  -query "${OUT}/triage_reads.fasta" \
  -db core_nt -remote \
  -max_target_seqs 5 -max_hsps 1 -evalue 1e-10 \
  -outfmt "6 qseqid qlen sseqid pident length evalue bitscore stitle"

# best hit per read
( printf 'read\tread_len\tsubject\tpident\taln_len\tevalue\tbitscore\ttitle\n'
  sort -t$'\t' -k1,1 -k7,7gr "${OUT}/triage_hits.tsv" | awk -F'\t' '!seen[$1]++'
) > "${OUT}/triage_top1.tsv"
show_table "${OUT}/triage_top1.tsv"

# reads with no hit at all - possible host, contamination, or something new
grep '^>' "${OUT}/triage_reads.fasta" | sed 's/^>//' | sort > "${OUT}/.all"
cut -f1 "${OUT}/triage_hits.tsv" | sort -u > "${OUT}/.hit"
comm -23 "${OUT}/.all" "${OUT}/.hit" > "${OUT}/no_hit_reads.txt"
rm -f "${OUT}/.all" "${OUT}/.hit"
NOHIT=$(wc -l < "${OUT}/no_hit_reads.txt")
log "reads with no BLAST hit: $NOHIT"
[ "$NOHIT" -gt 0 ] && warn "$NOHIT read(s) matched nothing - inspect ${OUT}/no_hit_reads.txt"

checksum "${OUT}/triage_top1.tsv"
finish_step
