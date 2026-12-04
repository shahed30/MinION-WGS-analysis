#!/usr/bin/env python3
"""Step 06b - coverage figures from the reference-based mapping.

  fig_depth_per_segment.png  mean depth per segment (log scale)
  fig_depth_profile.png      depth along each segment, with the calling threshold
  fig_mapped_reads.png       reads mapped per segment
  coverage_summary.tsv       the table all three were drawn from
"""
import argparse, csv, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import plotstyle as ps
import matplotlib.pyplot as plt
import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--coverage", required=True, help="samtools coverage TSV")
    ap.add_argument("--depth", help="samtools depth -a TSV")
    ap.add_argument("--idxstats", help="samtools idxstats TSV")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--sample", default="sample")
    ap.add_argument("--min-depth", type=int, default=20)
    a = ap.parse_args()
    ps.apply_style()

    with open(a.coverage) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    rows = [r for r in rows if r.get("#rname")]
    if not rows:
        sys.exit("no rows in " + a.coverage)
    for r in rows:
        r["short"] = ps.short_seg(r["#rname"])
    rows.sort(key=lambda r: ps.seg_key(r["short"]))

    labels = [r["short"] for r in rows]
    depth = [float(r["meandepth"]) for r in rows]
    cov = [float(r["coverage"]) for r in rows]
    reads = [int(r["numreads"]) for r in rows]
    length = [int(r["endpos"]) for r in rows]

    out_tsv = os.path.join(a.outdir, "coverage_summary.tsv")
    with open(out_tsv, "w") as fh:
        fh.write("segment\tcontig\tlength\treads\tcoverage_pct\tmean_depth\tmean_mapq\tmean_baseq\n")
        for r in rows:
            fh.write(f"{r['short']}\t{r['#rname']}\t{r['endpos']}\t{r['numreads']}\t"
                     f"{r['coverage']}\t{r['meandepth']}\t{r['meanmapq']}\t{r['meanbaseq']}\n")
        fh.write(f"#total_reads_mapped\t{sum(reads)}\n")
        fh.write(f"#segments_fully_covered\t{sum(1 for c in cov if c >= 99.99)}/{len(cov)}\n")
    print(f"table written: {out_tsv}")
    print(f"{sum(reads):,} reads mapped; "
          f"{sum(1 for c in cov if c >= 99.99)}/{len(cov)} segments at 100% breadth")

    # --- mean depth per segment ---------------------------------------------
    fig, ax = plt.subplots(figsize=(8, 4.5))
    colours = [ps.SERIES[0] if d >= a.min_depth else ps.STATUS["critical"] for d in depth]
    bars = ax.bar(range(len(rows)), depth, color=colours, width=0.62)
    for b, d, c in zip(bars, depth, cov):
        ax.annotate(f"{d:,.0f}x", (b.get_x() + b.get_width() / 2, b.get_height()),
                    xytext=(0, 3), textcoords="offset points",
                    ha="center", fontsize=8, color=ps.INK)
        if c < 99.99:
            ax.annotate(f"{c:.1f}% breadth", (b.get_x() + b.get_width() / 2, b.get_height() / 2),
                        ha="center", fontsize=8, color="white", fontweight="bold")
    ax.axhline(a.min_depth, color=ps.STATUS["warning"], linestyle="--", linewidth=1.8)
    ax.annotate(f"consensus threshold {a.min_depth}x", (len(rows) - 0.5, a.min_depth),
                xytext=(0, 4), textcoords="offset points", ha="right",
                fontsize=8, color=ps.STATUS["warning"], fontweight="bold")
    ax.set_yscale("log"); ax.set_xticks(range(len(rows))); ax.set_xticklabels(labels)
    ax.set_xlabel("Segment"); ax.set_ylabel("Mean depth (x, log scale)")
    ax.set_title(f"{a.sample} — mean depth per segment")
    ps.save(fig, os.path.join(a.outdir, "fig_depth_per_segment.png"))

    # --- reads mapped per segment -------------------------------------------
    fig, ax = plt.subplots(figsize=(8, 4))
    bars = ax.bar(range(len(rows)), reads, color=ps.SERIES[2], width=0.62)
    for b, n in zip(bars, reads):
        ax.annotate(f"{n:,}", (b.get_x() + b.get_width() / 2, b.get_height()),
                    xytext=(0, 3), textcoords="offset points",
                    ha="center", fontsize=8, color=ps.INK)
    ax.set_xticks(range(len(rows))); ax.set_xticklabels(labels)
    ax.set_xlabel("Segment"); ax.set_ylabel("Reads mapped")
    ax.set_title(f"{a.sample} — reads mapped per segment ({sum(reads):,} total)")
    ps.save(fig, os.path.join(a.outdir, "fig_mapped_reads.png"))

    # --- depth along each segment -------------------------------------------
    if a.depth and os.path.exists(a.depth):
        prof = {}
        with open(a.depth) as fh:
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) >= 3:
                    prof.setdefault(p[0], []).append(int(p[2]))
        if prof:
            order = sorted(prof, key=lambda k: ps.seg_key(ps.short_seg(k)))
            n = len(order)
            fig, axes = plt.subplots(n, 1, figsize=(8, 1.25 * n + 1.2), sharex=False)
            axes = np.atleast_1d(axes)
            for ax_, name in zip(axes, order):
                d = np.array(prof[name])
                col = ps.SERIES[0]
                ax_.fill_between(np.arange(1, len(d) + 1), d, color=col, alpha=0.85, linewidth=0)
                ax_.axhline(a.min_depth, color=ps.STATUS["warning"], linestyle="--", linewidth=1.2)
                below = int((d < a.min_depth).sum())
                ax_.set_yscale("log")
                ax_.set_ylabel(ps.short_seg(name), rotation=0, ha="right", va="center",
                               fontweight="bold", fontsize=10)
                ax_.set_yticks([])
                note = f"{len(d):,} nt · median {int(np.median(d)):,}x"
                if below:
                    note += f" · {below} nt below {a.min_depth}x"
                ax_.annotate(note, xy=(0.995, 0.82), xycoords="axes fraction",
                             ha="right", fontsize=8,
                             color=ps.STATUS["critical"] if below else ps.MUTED)
            axes[0].set_title(f"{a.sample} — depth along each segment (log scale)")
            axes[-1].set_xlabel("Position (nt)")
            ps.save(fig, os.path.join(a.outdir, "fig_depth_profile.png"))

    # --- off-target check ----------------------------------------------------
    if a.idxstats and os.path.exists(a.idxstats):
        tot = unmapped = 0
        with open(a.idxstats) as fh:
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) >= 4:
                    if p[0] == "*":
                        unmapped += int(p[3])
                    else:
                        tot += int(p[2])
        with open(out_tsv, "a") as fh:
            fh.write(f"#reads_mapped_competitive\t{tot}\n#reads_unmapped\t{unmapped}\n")
            if tot + unmapped:
                fh.write(f"#pct_mapped\t{100 * tot / (tot + unmapped):.2f}\n")
        print(f"competitive mapping: {tot:,} mapped, {unmapped:,} unmapped")


if __name__ == "__main__":
    main()
