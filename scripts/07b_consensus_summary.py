#!/usr/bin/env python3
"""Step 07b - one summary table and one figure per final consensus segment.

Combines what the mapping and the consensus each know into a single per-segment
view: consensus length, reads mapped, coverage breadth, mean depth, mapping
quality, base quality and ambiguous bases.

  consensus_summary.tsv        one row per segment, plus run totals
  fig_consensus_summary.png    four panels: reads, depth, breadth, quality
"""
import argparse, csv, os, sys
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--coverage", required=True, help="samtools coverage TSV")
    ap.add_argument("--consensus", help="final consensus FASTA")
    ap.add_argument("--idxstats", help="samtools idxstats TSV (gives the unmapped count,"
                                       " so the overall mapped percentage can be reported)")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--sample", default="sample")
    ap.add_argument("--min-depth", type=int, default=20)
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    ps.apply_style()

    with open(a.coverage) as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r.get("#rname")]
    if not rows:
        sys.exit("no rows in " + a.coverage)

    # ambiguous bases and consensus length, per segment, from the FASTA itself
    cons = {}
    if a.consensus and os.path.exists(a.consensus):
        for name, seq in read_fasta(a.consensus):
            cons[name] = (len(seq), sum(1 for c in seq if c in AMBIG))

    for r in rows:
        r["short"] = ps.short_seg(r["#rname"])
        clen, namb = cons.get(r["#rname"], ("", ""))
        r["clen"], r["namb"] = clen, namb
    rows.sort(key=lambda r: ps.seg_key(r["short"]))

    labels = [r["short"] for r in rows]
    reads = [int(r["numreads"]) for r in rows]
    mapped_total = sum(reads)

    # Total reads offered to the aligner = mapped + unmapped, from idxstats.
    # Without it only the per-segment share can be reported, not the overall rate.
    all_reads = None
    if a.idxstats and os.path.exists(a.idxstats):
        tot = unm = 0
        with open(a.idxstats) as fh:
            for line in fh:
                p_ = line.rstrip("\n").split("\t")
                if len(p_) >= 4:
                    if p_[0] == "*":
                        unm += int(p_[3])
                    else:
                        tot += int(p_[2])
        if tot + unm:
            all_reads = tot + unm

    # share of mapped reads, and share of all reads where it is known
    pct_mapped = [100 * n / mapped_total if mapped_total else 0 for n in reads]
    pct_all = [100 * n / all_reads if all_reads else "" for n in reads]
    depth = [float(r["meandepth"]) for r in rows]
    breadth = [float(r["coverage"]) for r in rows]
    mapq = [float(r["meanmapq"]) for r in rows]
    baseq = [float(r["meanbaseq"]) for r in rows]
    reflen = [int(r["endpos"]) for r in rows]

    # ---- table ---------------------------------------------------------------
    out_tsv = os.path.join(a.outdir, "consensus_summary.tsv")
    cols = ["segment", "contig", "ref_length", "consensus_length", "reads_mapped",
            "pct_of_mapped_reads", "pct_of_all_reads",
            "coverage_pct", "mean_depth", "mean_mapq", "mean_baseq", "ambiguous_bases"]
    with open(out_tsv, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r, pm, pa in zip(rows, pct_mapped, pct_all):
            fh.write("\t".join(str(x) for x in [
                r["short"], r["#rname"], r["endpos"], r["clen"], r["numreads"],
                f"{pm:.2f}", (f"{pa:.2f}" if pa != "" else ""),
                r["coverage"], r["meandepth"], r["meanmapq"], r["meanbaseq"], r["namb"]]) + "\n")
        namb_tot = sum(r["namb"] for r in rows if isinstance(r["namb"], int))
        fh.write(f"#segments\t{len(rows)}\n")
        fh.write(f"#total_reads_mapped\t{mapped_total}\n")
        if all_reads:
            fh.write(f"#total_reads_sequenced\t{all_reads}\n")
            fh.write(f"#reads_unmapped\t{all_reads - mapped_total}\n")
            fh.write(f"#pct_reads_mapped\t{100 * mapped_total / all_reads:.2f}\n")
        fh.write(f"#total_consensus_length\t{sum(r['clen'] for r in rows if r['clen'] != '')}\n")
        fh.write(f"#segments_at_100pct_breadth\t{sum(1 for b in breadth if b >= 99.99)}/{len(rows)}\n")
        fh.write(f"#lowest_mean_depth\t{min(depth):.1f}\n")
        fh.write(f"#total_ambiguous_bases\t{namb_tot}\n")
    print(f"table written: {out_tsv}")
    rate = f" ({100 * mapped_total / all_reads:.1f}% of {all_reads:,} sequenced)" if all_reads else ""
    print(f"{len(rows)} segments · {mapped_total:,} reads mapped{rate} · "
          f"{sum(1 for b in breadth if b >= 99.99)}/{len(rows)} at 100% breadth · "
          f"lowest mean depth {min(depth):,.0f}x")

    # ---- figure: four panels, same segment order throughout -------------------
    x = range(len(rows))
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5))
    (ax1, ax2), (ax3, ax4) = axes
    head = f"{a.sample} — final consensus, per segment"
    if all_reads:
        head += (f"   ·   {mapped_total:,} of {all_reads:,} reads mapped "
                 f"({100 * mapped_total / all_reads:.1f}%)")
    fig.suptitle(head, x=0.012, ha="left", fontsize=12, fontweight="bold")

    # reads mapped
    b1 = ax1.bar(x, reads, color=ps.SERIES[0], width=0.62)
    for b, n, pm in zip(b1, reads, pct_mapped):
        ax1.annotate(f"{n/1000:.0f}k", (b.get_x() + b.get_width()/2, b.get_height()),
                     xytext=(0, 12), textcoords="offset points",
                     ha="center", fontsize=8, color=ps.INK)
        ax1.annotate(f"{pm:.1f}%", (b.get_x() + b.get_width()/2, b.get_height()),
                     xytext=(0, 2), textcoords="offset points",
                     ha="center", fontsize=8, color=ps.MUTED)
    ax1.set_title("Reads mapped (share of mapped reads below each count)", fontsize=10)
    ax1.set_ylabel("Reads")
    ax1.set_ylim(0, max(reads) * 1.26)

    # mean depth, log
    cols_d = [ps.SERIES[1] if d >= a.min_depth else ps.STATUS["critical"] for d in depth]
    b2 = ax2.bar(x, depth, color=cols_d, width=0.62)
    for b, d in zip(b2, depth):
        ax2.annotate(f"{d:,.0f}", (b.get_x() + b.get_width()/2, b.get_height()),
                     xytext=(0, 3), textcoords="offset points",
                     ha="center", fontsize=8, color=ps.INK)
    ax2.axhline(a.min_depth, color=ps.STATUS["warning"], linestyle="--", linewidth=1.6)
    ax2.annotate(f"calling threshold {a.min_depth}x", (len(rows) - 0.4, a.min_depth),
                 xytext=(0, 4), textcoords="offset points", ha="right",
                 fontsize=8, color=ps.STATUS["warning"], fontweight="bold")
    ax2.set_yscale("log")
    ax2.set_title("Mean depth", fontsize=10)
    ax2.set_ylabel("Depth (x, log scale)")

    # consensus length, with breadth shown as the bar's fill
    # (eight bars all at 100% breadth carry no information; length does, and the
    #  breadth is stated per bar so a gap would still be visible)
    clen_plot = [r["clen"] if r["clen"] != "" else L for r, L in zip(rows, reflen)]
    cols_b = [ps.SERIES[3] if b >= 99.99 else ps.STATUS["critical"] for b in breadth]
    b3 = ax3.bar(x, clen_plot, color=cols_b, width=0.62)
    for b, cl, v in zip(b3, clen_plot, breadth):
        ax3.annotate(f"{cl:,}", (b.get_x() + b.get_width()/2, b.get_height()),
                     xytext=(0, 3), textcoords="offset points",
                     ha="center", fontsize=8, color=ps.INK)
        ax3.annotate(f"{v:.0f}%", (b.get_x() + b.get_width()/2, b.get_height()/2),
                     ha="center", va="center", fontsize=8,
                     color="white", fontweight="bold", rotation=90)
    ax3.set_ylim(0, max(clen_plot) * 1.18)
    n_full = sum(1 for v in breadth if v >= 99.99)
    ax3.set_title(f"Consensus length  ·  breadth in bar  ·  {n_full}/{len(rows)} at 100%",
                  fontsize=10)
    ax3.set_ylabel("Length (nt)")

    # quality: two measures, same scale (Phred-like 0-60)
    ax4.plot(x, mapq, "o-", color=ps.SERIES[2], markersize=7,
             markeredgecolor="white", markeredgewidth=1.2, label="Mean MAPQ (max 60)")
    ax4.plot(x, baseq, "s-", color=ps.SERIES[0], markersize=6,
             markeredgecolor="white", markeredgewidth=1.2, label="Mean base quality")
    for xi, v in zip(x, mapq):
        ax4.annotate(f"{v:.1f}", (xi, v), xytext=(0, 8), textcoords="offset points",
                     ha="center", fontsize=8, color=ps.INK)
    for xi, v in zip(x, baseq):
        ax4.annotate(f"{v:.1f}", (xi, v), xytext=(0, -14), textcoords="offset points",
                     ha="center", fontsize=8, color=ps.INK)
    ax4.set_ylim(0, 70)
    ax4.set_title("Alignment and base quality", fontsize=10)
    ax4.set_ylabel("Phred score")
    ax4.legend(loc="lower right", ncol=1)

    for ax in (ax1, ax2, ax3, ax4):
        ax.set_xticks(list(x))
        ax.set_xticklabels(labels)
        ax.set_xlabel("Segment")

    fig.tight_layout(rect=(0, 0, 1, 0.96))
    ps.save(fig, os.path.join(a.outdir, "fig_consensus_summary.png"))


if __name__ == "__main__":
    main()
