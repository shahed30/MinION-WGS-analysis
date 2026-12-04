"""Step 10b - figure of the HA cleavage site.

Draws the HA1/HA2 junction residue by residue, with basic residues (K, R)
marked, because it is the run of basic residues immediately before HA2 that
carries the pathotype signal.

  fig_ha_cleavage.png
"""
import argparse, csv, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import plotstyle as ps
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", required=True, help="ha_cleavage.tsv from step 10")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--sample", default="sample")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    ps.apply_style()

    kv = {}
    with open(a.table) as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if len(row) >= 2:
                kv[row[0]] = row[1]

    context = kv.get("context_HA1_HA2_junction", "")
    motif = kv.get("cleavage_motif", "")
    if "|" not in context:
        sys.exit("no HA1/HA2 junction in " + a.table)
    ha1, ha2 = [p.strip() for p in context.split("|", 1)]
    basic = int(kv.get("basic_residues_in_motif", 0) or 0)
    indicator = kv.get("sequence_indicator", "")

    seq = ha1 + ha2
    split_at = len(ha1)
    motif_start = len(ha1) - len(motif) if motif and ha1.endswith(motif) else None

    n = len(seq)
    cell = 0.52
    fig, ax = plt.subplots(figsize=(min(11, 0.42 * n + 2.2), 2.5))

    for i, aa in enumerate(seq):
        in_motif = motif_start is not None and motif_start <= i < split_at
        is_basic = aa in "KR"
        if in_motif and is_basic:
            fc, tc, fw = ps.STATUS["critical"], "white", "bold"
        elif in_motif:
            fc, tc, fw = "#f2d5c4", ps.INK, "normal"
        elif i >= split_at:
            fc, tc, fw = "#cfe8e0", ps.INK, "normal"
        else:
            fc, tc, fw = "#e8e8e8", ps.INK, "normal"
        ax.add_patch(Rectangle((i * cell, 0), cell * 0.92, 0.62,
                               facecolor=fc, edgecolor=ps.INK, linewidth=0.5))
        ax.text(i * cell + cell * 0.46, 0.31, aa, ha="center", va="center",
                fontsize=9.5, color=tc, fontweight=fw, family="monospace")

    # junction marker
    xj = split_at * cell - cell * 0.04
    ax.plot([xj, xj], [-0.08, 0.78], color=ps.INK, linewidth=1.4)
    ax.text(xj, 0.86, "cleavage site", ha="center", va="bottom",
            fontsize=8.5, color=ps.INK, fontweight="bold")

    ax.text(split_at * cell / 2, -0.20, "HA1 (C-terminus)", ha="center",
            va="top", fontsize=8.5, color=ps.MUTED)
    ax.text(xj + (n - split_at) * cell / 2, -0.20, "HA2 (N-terminus)",
            ha="center", va="top", fontsize=8.5, color=ps.MUTED)

    if motif:
        ax.text(0, 1.14, f"Motif  {motif}   ·   {basic} basic residues (K/R)   ·   {indicator}",
                fontsize=9, color=ps.INK, transform=ax.transData)

    ax.set_xlim(-0.3, n * cell + 0.3)
    ax.set_ylim(-0.45, 1.35)
    ax.axis("off")
    ax.set_title(f"{a.sample} — HA cleavage site", loc="left", pad=16)
    ps.save(fig, os.path.join(a.outdir, "fig_ha_cleavage.png"))
    print(f"motif {motif}, {basic} basic residues")


if __name__ == "__main__":
    main()
