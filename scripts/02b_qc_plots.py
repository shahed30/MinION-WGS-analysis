#!/usr/bin/env python3
"""Step 02b - read-length and read-quality figures from the merged FASTQ.

Writes, next to each figure, the table it was drawn from:
  read_length_quality.tsv   one row per read (length, mean Phred)
  qc_summary.tsv            headline numbers (N50, median Q, yield, ...)
  fig_read_length_hist.png  read-length distribution, log x
  fig_read_quality_hist.png mean per-read quality distribution
  fig_length_vs_quality.png length against quality, hexbin
"""
import argparse, gzip, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import plotstyle as ps
import matplotlib.pyplot as plt
import numpy as np


def read_fastq(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        while True:
            h = f.readline()
            if not h:
                break
            seq = f.readline().rstrip("\n")
            f.readline()
            qual = f.readline().rstrip("\n")
            yield len(seq), qual


def mean_q(qual):
    """Mean error-probability converted back to Phred - the correct way to
    average quality scores (a plain mean of Phred values overstates quality)."""
    if not qual:
        return 0.0
    # cast to float before any arithmetic: uint8 wraps around on subtraction
    # and negation, which silently produces nonsense Phred scores
    phred = np.frombuffer(qual.encode("ascii", "replace"), dtype=np.uint8).astype(np.float64) - 33.0
    p = np.power(10.0, -phred / 10.0)
    return float(-10.0 * np.log10(max(p.mean(), 1e-10)))


def n50(lengths):
    s = np.sort(np.asarray(lengths))[::-1]
    half = s.sum() / 2
    return int(s[np.cumsum(s) >= half][0]) if len(s) else 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fastq", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--sample", default="sample")
    ap.add_argument("--min-len", type=int, default=200)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    ps.apply_style()

    lens, quals = [], []
    tsv = os.path.join(a.outdir, "read_length_quality.tsv")
    with open(tsv, "w") as fh:
        fh.write("length\tmean_q\n")
        for L, q in read_fastq(a.fastq):
            mq = mean_q(q)
            lens.append(L); quals.append(mq)
            fh.write(f"{L}\t{mq:.2f}\n")
    L = np.array(lens); Q = np.array(quals)
    if L.size == 0:
        sys.exit("no reads found in " + a.fastq)

    rows = [("reads", L.size), ("total_bases", int(L.sum())),
            ("mean_length", round(float(L.mean()), 1)),
            ("median_length", int(np.median(L))),
            ("n50", n50(L)), ("max_length", int(L.max())), ("min_length", int(L.min())),
            ("mean_q", round(float(Q.mean()), 2)), ("median_q", round(float(np.median(Q)), 2)),
            ("reads_q_ge_10", int((Q >= 10).sum())), ("reads_q_ge_15", int((Q >= 15).sum())),
            ("reads_q_ge_20", int((Q >= 20).sum())),
            (f"reads_shorter_than_{a.min_len}", int((L < a.min_len).sum()))]
    with open(os.path.join(a.outdir, "qc_summary.tsv"), "w") as fh:
        fh.write("metric\tvalue\n")
        for k, v in rows:
            fh.write(f"{k}\t{v}\n")
    print("\n".join(f"{k}\t{v}" for k, v in rows))

    # --- read-length distribution -------------------------------------------
    fig, ax = plt.subplots(figsize=(7.5, 4))
    ax.hist(L, bins=np.logspace(np.log10(max(L.min(), 1)), np.log10(L.max()), 90),
            color=ps.SERIES[0], edgecolor="white", linewidth=0.3)
    ax.set_xscale("log")
    ax.set_xlabel("Read length (bp, log scale)"); ax.set_ylabel("Reads")
    ax.set_title(f"{a.sample} — read-length distribution")
    ax.axvline(n50(L), color=ps.SERIES[1], linestyle="--", linewidth=2)
    ax.annotate(f"N50 = {n50(L):,} bp", xy=(n50(L), ax.get_ylim()[1] * 0.92),
                xytext=(6, 0), textcoords="offset points",
                color=ps.SERIES[1], fontweight="bold", fontsize=9)
    ps.save(fig, os.path.join(a.outdir, "fig_read_length_hist.png"))

    # --- read-quality distribution ------------------------------------------
    fig, ax = plt.subplots(figsize=(7.5, 4))
    ax.hist(Q, bins=60, color=ps.SERIES[2], edgecolor="white", linewidth=0.3)
    ax.set_xlabel("Mean read quality (Phred)"); ax.set_ylabel("Reads")
    ax.set_title(f"{a.sample} — read-quality distribution")
    med = float(np.median(Q))
    ax.axvline(med, color=ps.SERIES[1], linestyle="--", linewidth=2)
    ax.annotate(f"median Q = {med:.1f}", xy=(med, ax.get_ylim()[1] * 0.92),
                xytext=(6, 0), textcoords="offset points",
                color=ps.SERIES[1], fontweight="bold", fontsize=9)
    ps.save(fig, os.path.join(a.outdir, "fig_read_quality_hist.png"))

    # --- length vs quality ---------------------------------------------------
    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    hb = ax.hexbin(L, Q, gridsize=60, xscale="log", mincnt=1, cmap="Blues", linewidths=0)
    fig.colorbar(hb, ax=ax, label="Reads")
    ax.set_xlabel("Read length (bp, log scale)"); ax.set_ylabel("Mean read quality (Phred)")
    ax.set_title(f"{a.sample} — length against quality")
    ps.save(fig, os.path.join(a.outdir, "fig_length_vs_quality.png"))


if __name__ == "__main__":
    main()
