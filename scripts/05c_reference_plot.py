#!/usr/bin/env python3
"""Step 05c - figure of how closely the chosen reference matches each segment.

Reads the BLAST hit table from 05b and plots the best hit's percent identity per
segment, so a segment that is unusually divergent from the chosen reference is
visible before the reference is committed to.

  reference_identity.tsv     best hit per segment
  fig_reference_identity.png percent identity per segment
"""
import argparse, csv, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import plotstyle as ps
import matplotlib.pyplot as plt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hits", required=True, help="blast_all_hits.tsv from step 05b")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--sample", default="sample")
    ap.add_argument("--flag-below", type=float, default=97.0,
                    help="mark a segment whose best hit falls below this identity")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    ps.apply_style()

    best = {}
    with open(a.hits) as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if len(row) < 8:
                continue
            q, pid, bits, subj = row[0], float(row[3]), float(row[7]), row[2]
            title = row[8] if len(row) > 8 else ""
            seg = ps.short_seg(q)
            if seg not in best or bits > best[seg]["bits"]:
                best[seg] = dict(seg=seg, query=q, subject=subj, pid=pid,
                                 bits=bits, title=title[:70])
    if not best:
        sys.exit("no usable rows in " + a.hits)

    rows = sorted(best.values(), key=lambda r: ps.seg_key(r["seg"]))
    out_tsv = os.path.join(a.outdir, "reference_identity.tsv")
    with open(out_tsv, "w") as fh:
        fh.write("segment\tquery\tbest_subject\tpct_identity\tbitscore\ttitle\n")
        for r in rows:
            fh.write(f"{r['seg']}\t{r['query']}\t{r['subject']}\t{r['pid']}\t"
                     f"{r['bits']}\t{r['title']}\n")
        fh.write(f"#segments\t{len(rows)}\n")
        fh.write(f"#min_identity\t{min(r['pid'] for r in rows):.2f}\n")
        fh.write(f"#mean_identity\t{sum(r['pid'] for r in rows)/len(rows):.2f}\n")
    print(f"table written: {out_tsv}")

    labels = [r["seg"] for r in rows]
    pid = [r["pid"] for r in rows]
    cols = [ps.STATUS["critical"] if p < a.flag_below else ps.SERIES[0] for p in pid]

    fig, ax = plt.subplots(figsize=(6.5, 3.4))
    bars = ax.bar(range(len(rows)), pid, color=cols, **ps.bar_style())
    for b, p in zip(bars, pid):
        ax.annotate(f"{p:.1f}", (b.get_x() + b.get_width()/2, b.get_height()),
                    xytext=(0, 2.5), textcoords="offset points",
                    ha="center", fontsize=8, color=ps.INK)
    ax.axhline(a.flag_below, color=ps.STATUS["warning"], linestyle="--", linewidth=1)
    ax.annotate(f"{a.flag_below:g}%", (len(rows) - 0.42, a.flag_below),
                xytext=(0, 2.5), textcoords="offset points", ha="right",
                fontsize=8, color=ps.STATUS["warning"])
    lo = min(pid)
    ax.set_ylim(min(90, lo - 2), 101)
    ax.set_xticks(range(len(rows))); ax.set_xticklabels(labels)
    ax.set_xlabel("Segment"); ax.set_ylabel("Identity to best hit (%)")
    ax.set_title(f"{a.sample} — identity of each segment to its closest database match")
    ps.save(fig, os.path.join(a.outdir, "fig_reference_identity.png"))


if __name__ == "__main__":
    main()
