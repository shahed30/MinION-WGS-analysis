#!/usr/bin/env python3
"""Step 08c - figure of the ORF validation result.

Plots observed against expected protein length for all products, so a truncation
caused by a frameshift is visible rather than buried in a table.

  fig_orf_check.png
"""
import argparse, csv, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import plotstyle as ps
import matplotlib.pyplot as plt
import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--orf", required=True, help="orf_check.tsv")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--sample", default="sample")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    ps.apply_style()

    rows = []
    with open(a.orf) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if not r.get("segment") or r["segment"].startswith("#"):
                continue
            try:
                obs = int(r["aa_len"])
            except (ValueError, TypeError):
                obs = 0
            rows.append(dict(seg=r["segment"], product=r["product"], obs=obs,
                             exp=int(r["aa_len_expected"]), result=r["result"],
                             note=r.get("note", "")))
    if not rows:
        sys.exit("no product rows in " + a.orf)
    rows.sort(key=lambda r: (ps.seg_key(r["seg"]), -r["exp"]))

    labels = [f"{r['product']}" for r in rows]
    obs = [r["obs"] for r in rows]
    exp = [r["exp"] for r in rows]
    ok = [r["result"] == "PASS" for r in rows]
    n_fail = sum(1 for o in ok if not o)
    y = np.arange(len(rows))

    fig, ax = plt.subplots(figsize=(6.8, 0.33 * len(rows) + 1.9))
    # expected length as an open marker, observed as a filled bar: a short bar
    # against a marker further right is a truncation
    ax.barh(y, obs, color=[ps.SERIES[1] if k else ps.STATUS["critical"] for k in ok],
            height=0.6, edgecolor=ps.INK, linewidth=0.6, zorder=2,
            label="Observed length")
    ax.scatter(exp, y, facecolors="none", edgecolors=ps.INK, s=28,
               linewidths=0.9, zorder=3, label="Expected length")
    for yi, o, e, k in zip(y, obs, exp, ok):
        ax.annotate(f"{o}", (max(o, e), yi), xytext=(6, 0),
                    textcoords="offset points", va="center",
                    fontsize=8, color=ps.INK if k else ps.STATUS["critical"],
                    fontweight="normal" if k else "bold")
    ax.set_yticks(y); ax.set_yticklabels(labels)
    ax.invert_yaxis()
    ax.set_xlim(0, max(max(obs), max(exp)) * 1.16)
    ax.set_xlabel("Protein length (amino acids)")
    verdict = "all products intact" if n_fail == 0 else f"{n_fail} product(s) FAILED"
    ax.set_title(f"{a.sample} — ORF validation: {len(rows)} products, {verdict}")
    ax.legend(loc="lower right")
    ps.save(fig, os.path.join(a.outdir, "fig_orf_check.png"))
    print(f"{len(rows)} products plotted, {n_fail} failures")


if __name__ == "__main__":
    main()
