#!/usr/bin/env python3
"""Step 09b - figure of the GenoFLU per-segment match.

A genotype is assigned only when every segment clears the identity threshold, so
the useful picture is each segment's identity against that threshold: a single
segment falling short is what blocks assignment, and the figure names it.

  genoflu_segments.tsv     one row per segment
  fig_genoflu_identity.png identity per segment against the threshold
"""
import argparse, csv, os, re, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import plotstyle as ps
import matplotlib.pyplot as plt


def parse(path):
    """GenoFLU writes one data row with parallel comma-separated lists."""
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        return None, []
    r = rows[0]
    genotype = next((v for k, v in r.items() if k.strip().lower() == "genotype"), "")

    def split(key_sub):
        v = next((v for k, v in r.items()
                  if key_sub in k.lower() and v), "")
        return [p.strip() for p in v.split(",")] if v else []

    titles = split("sample title list")       # lineage:accession:SEGMENT
    pids = split("percent match list")        # 98.78%
    mism = split("mismatch list")
    out = []
    for i, t in enumerate(titles):
        parts = t.split(":")
        if len(parts) < 3:
            continue
        lineage, acc, seg = parts[0], parts[1], parts[2]
        pid = None
        if i < len(pids):
            m = re.search(r"([\d.]+)", pids[i])
            pid = float(m.group(1)) if m else None
        mm = None
        if i < len(mism):
            m = re.search(r"(\d+)", mism[i])
            mm = int(m.group(1)) if m else None
        out.append(dict(seg=ps.short_seg(seg), lineage=lineage, acc=acc,
                        pid=pid, mism=mm))
    out.sort(key=lambda r_: ps.seg_key(r_["seg"]))
    return genotype, out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--result", required=True, help="genoflu_result.tsv")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--sample", default="sample")
    ap.add_argument("--threshold", type=float, default=98.0)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    ps.apply_style()

    genotype, rows = parse(a.result)
    rows = [r for r in rows if r["pid"] is not None]
    if not rows:
        sys.exit("could not parse per-segment matches from " + a.result)

    out_tsv = os.path.join(a.outdir, "genoflu_segments.tsv")
    with open(out_tsv, "w") as fh:
        fh.write("segment\tlineage\treference\tpct_identity\tmismatches\tclears_threshold\n")
        for r in rows:
            fh.write(f"{r['seg']}\t{r['lineage']}\t{r['acc']}\t{r['pid']}\t"
                     f"{r['mism'] if r['mism'] is not None else ''}\t"
                     f"{'yes' if r['pid'] >= a.threshold else 'no'}\n")
        below = [r["seg"] for r in rows if r["pid"] < a.threshold]
        fh.write(f"#genotype\t{genotype}\n")
        fh.write(f"#threshold\t{a.threshold}\n")
        fh.write(f"#segments_clearing\t{len(rows)-len(below)}/{len(rows)}\n")
        fh.write(f"#segments_below\t{','.join(below) if below else 'none'}\n")
    print(f"table written: {out_tsv}")

    labels = [r["seg"] for r in rows]
    pid = [r["pid"] for r in rows]
    below = [r["pid"] < a.threshold for r in rows]
    cols = [ps.STATUS["critical"] if b else ps.SERIES[0] for b in below]

    fig, ax = plt.subplots(figsize=(6.8, 3.6))
    bars = ax.bar(range(len(rows)), pid, color=cols, **ps.bar_style())
    for b, r, lo in zip(bars, rows, below):
        ax.annotate(f"{r['pid']:.2f}", (b.get_x() + b.get_width()/2, b.get_height()),
                    xytext=(0, 2.5), textcoords="offset points", ha="center",
                    fontsize=8, color=ps.STATUS["critical"] if lo else ps.INK,
                    fontweight="bold" if lo else "normal")
        ax.annotate(r["lineage"], (b.get_x() + b.get_width()/2, min(pid) - 1.2),
                    ha="center", va="top", fontsize=7.5, color=ps.MUTED, rotation=90)
    ax.axhline(a.threshold, color=ps.STATUS["warning"], linestyle="--", linewidth=1)
    ax.annotate(f"threshold {a.threshold:g}%", (len(rows) - 0.42, a.threshold),
                xytext=(0, 3), textcoords="offset points", ha="right",
                fontsize=8, color=ps.STATUS["warning"])
    lo_v = min(pid)
    ax.set_ylim(lo_v - 6, 100.8)
    ax.set_xticks(range(len(rows))); ax.set_xticklabels(labels)
    ax.set_xlabel("Segment (closest lineage shown in grey)")
    ax.set_ylabel("Identity to closest reference (%)")
    n_bad = sum(below)
    head = genotype if genotype and "Not assigned" not in genotype else "genotype not assigned"
    if n_bad:
        head += f" — {', '.join(r['seg'] for r, b in zip(rows, below) if b)} below threshold"
    ax.set_title(f"{a.sample} — {head}")
    ps.save(fig, os.path.join(a.outdir, "fig_genoflu_identity.png"))


if __name__ == "__main__":
    main()
