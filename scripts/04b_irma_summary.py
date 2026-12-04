#!/usr/bin/env python3
"""Step 04b - summarise an IRMA run: per-segment length, depth and ambiguity.

Reads the IRMA output directory and writes:
  irma_segment_summary.tsv   one row per segment
  fig_irma_segments.png      segment length and mean depth, with N count marked

Ambiguous bases matter: a consensus with zero N/R/Y/... is fully resolved, and
any segment with ambiguities is the one to look at before reporting.
"""
import argparse, glob, os, re, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import plotstyle as ps
import matplotlib.pyplot as plt

AMBIG = set("NRYKMSWBDHVnrykmswbdhv")


def read_fasta(path):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line)
    if name:
        yield name, "".join(seq)


def mean_depth(irma_dir, seg):
    """Mean coverage from IRMA's per-segment coverage table, if present."""
    for pat in (f"tables/{seg}-coverage.txt", f"tables/{seg}-coverage.a2m.txt"):
        for f in glob.glob(os.path.join(irma_dir, pat)):
            depths = []
            with open(f) as fh:
                header = fh.readline().rstrip("\n").split("\t")
                try:
                    col = next(i for i, h in enumerate(header)
                               if h.strip().lower() in ("coverage depth", "coverage_depth", "depth"))
                except StopIteration:
                    continue
                for line in fh:
                    parts = line.rstrip("\n").split("\t")
                    if len(parts) > col:
                        try:
                            depths.append(float(parts[col]))
                        except ValueError:
                            pass
            if depths:
                return round(sum(depths) / len(depths), 1)
    return ""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--irma-dir", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--sample", default="sample")
    a = ap.parse_args()
    ps.apply_style()
    os.makedirs(a.outdir, exist_ok=True)

    fastas = sorted(glob.glob(os.path.join(a.irma_dir, "*.fasta")))
    if not fastas:
        sys.exit(f"no segment FASTA files in {a.irma_dir}")

    rows = []
    for f in fastas:
        seg_file = os.path.basename(f).replace(".fasta", "")
        for name, seq in read_fasta(f):
            n_amb = sum(1 for c in seq if c in AMBIG)
            rows.append({
                "segment": ps.short_seg(seg_file.split("_")[-1] if "_" in seg_file else seg_file),
                "irma_name": name, "file": os.path.basename(f),
                "length": len(seq), "ambiguous_bases": n_amb,
                "pct_ambiguous": round(100 * n_amb / len(seq), 3) if seq else 0,
                "mean_depth": mean_depth(a.irma_dir, seg_file),
            })
    rows.sort(key=lambda r: ps.seg_key(r["segment"]))

    out_tsv = os.path.join(a.outdir, "irma_segment_summary.tsv")
    cols = ["segment", "irma_name", "file", "length", "mean_depth",
            "ambiguous_bases", "pct_ambiguous"]
    with open(out_tsv, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
        total_amb = sum(r["ambiguous_bases"] for r in rows)
        fh.write(f"#segments\t{len(rows)}\n#total_ambiguous_bases\t{total_amb}\n")
    print(f"table written: {out_tsv}")
    print(f"{len(rows)} segments, {sum(r['ambiguous_bases'] for r in rows)} ambiguous bases in total")

    labels = [r["segment"] for r in rows]
    x = range(len(rows))
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 6.5), sharex=True)

    bars = ax1.bar(x, [r["length"] for r in rows], color=ps.SERIES[0], width=0.62)
    for b, r in zip(bars, rows):
        ax1.annotate(f"{r['length']:,}", (b.get_x() + b.get_width() / 2, b.get_height()),
                     xytext=(0, 3), textcoords="offset points",
                     ha="center", fontsize=8, color=ps.INK)
        if r["ambiguous_bases"]:
            b.set_color(ps.STATUS["warning"])
            ax1.annotate(f"{r['ambiguous_bases']} amb.",
                         (b.get_x() + b.get_width() / 2, b.get_height() / 2),
                         ha="center", fontsize=8, color="white", fontweight="bold")
    ax1.set_ylabel("Segment length (nt)")
    ax1.set_title(f"{a.sample} — IRMA segments"
                  + ("  ·  no ambiguous bases" if not any(r["ambiguous_bases"] for r in rows) else ""))

    depths = [r["mean_depth"] if r["mean_depth"] != "" else 0 for r in rows]
    if any(depths):
        b2 = ax2.bar(x, depths, color=ps.SERIES[2], width=0.62)
        for b, d in zip(b2, depths):
            ax2.annotate(f"{d:,.0f}", (b.get_x() + b.get_width() / 2, b.get_height()),
                         xytext=(0, 3), textcoords="offset points",
                         ha="center", fontsize=8, color=ps.INK)
        ax2.set_yscale("log")
        ax2.set_ylabel("Mean depth (x, log scale)")
    else:
        ax2.text(0.5, 0.5, "no IRMA coverage tables found", ha="center",
                 va="center", transform=ax2.transAxes, color=ps.MUTED)
        ax2.set_yticks([])
    ax2.set_xticks(list(x)); ax2.set_xticklabels(labels)
    ax2.set_xlabel("Segment")
    ps.save(fig, os.path.join(a.outdir, "fig_irma_segments.png"))


if __name__ == "__main__":
    main()
