#!/usr/bin/env python3
"""Step 03b - figure of the Flye contigs: length against coverage.

Reads 03_assembly_flye/assembly_info.txt (and contig_assignments.tsv if step 05
has run) and writes fig_flye_contigs.png plus flye_contig_table.tsv.
Contigs longer than the longest flu segment, or with low coverage, are the ones
to treat with suspicion - the figure marks both.
"""
import argparse, csv, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import plotstyle as ps
import matplotlib.pyplot as plt

LONGEST_FLU_SEGMENT = 2400      # bp; PB2 is the longest at ~2341 nt
LOW_COVERAGE = 100              # contigs below this are usually assembly noise


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--sample", default="sample")
    a = ap.parse_args()
    ps.apply_style()

    info = os.path.join(a.outdir, "assembly_info.txt")
    if not os.path.exists(info):
        sys.exit(f"missing {info}")

    rows = []
    with open(info) as fh:
        for rec in csv.DictReader(fh, delimiter="\t"):
            name = rec.get("#seq_name") or rec.get("seq_name")
            rows.append({"contig": name, "length": int(rec["length"]),
                         "coverage": float(rec["cov."]), "mult": rec.get("mult.", "")})
    if not rows:
        sys.exit("no contigs in " + info)

    # attach the segment each contig matched, if step 03 could run minimap2
    assign = {}
    ap_path = os.path.join(a.outdir, "contig_assignments.tsv")
    if os.path.exists(ap_path):
        with open(ap_path) as fh:
            for rec in csv.DictReader(fh, delimiter="\t"):
                assign.setdefault(rec["contig"], []).append(
                    (ps.short_seg(rec["segment"]), float(rec["pct_identity"])))

    for r in rows:
        hits = assign.get(r["contig"], [])
        segs = sorted({s for s, _ in hits})
        r["segments"] = ",".join(segs) if segs else "unassigned"
        r["n_segments_matched"] = len(segs)
        r["flag"] = ("chimeric?" if len(segs) > 1
                     else "over-length" if r["length"] > LONGEST_FLU_SEGMENT
                     else "low-coverage" if r["coverage"] < LOW_COVERAGE
                     else "ok")

    out_tsv = os.path.join(a.outdir, "flye_contig_table.tsv")
    with open(out_tsv, "w") as fh:
        cols = ["contig", "length", "coverage", "mult", "segments",
                "n_segments_matched", "flag"]
        fh.write("\t".join(cols) + "\n")
        for r in sorted(rows, key=lambda x: -x["length"]):
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")
    print(f"table written: {out_tsv}")

    colour = {"ok": ps.SERIES[0], "low-coverage": ps.SERIES[4],
              "over-length": ps.SERIES[3], "chimeric?": ps.SERIES[2]}
    fig, ax = plt.subplots(figsize=(8, 5))
    for flag in ["ok", "low-coverage", "over-length", "chimeric?"]:
        pts = [r for r in rows if r["flag"] == flag]
        if pts:
            ax.scatter([r["length"] for r in pts], [max(r["coverage"], 1) for r in pts],
                       s=90, color=colour[flag], edgecolor="white", linewidth=1.2,
                       label=f"{flag} (n={len(pts)})", zorder=3)
    for r in rows:
        ax.annotate(r["contig"].replace("contig_", "c"),
                    (r["length"], max(r["coverage"], 1)),
                    textcoords="offset points", xytext=(7, 4),
                    fontsize=8, color=ps.MUTED)
    ax.axvline(LONGEST_FLU_SEGMENT, color=ps.MUTED, linestyle=":", linewidth=1.5)
    ax.annotate("longest flu segment (~2.4 kb)", xy=(LONGEST_FLU_SEGMENT, 1),
                xytext=(-6, 10), textcoords="offset points", rotation=90,
                ha="right", va="bottom", fontsize=8, color=ps.MUTED)
    ax.set_yscale("log")
    ax.set_xlabel("Contig length (bp)")
    ax.set_ylabel("Contig coverage (x, log scale)")
    ax.set_title(f"{a.sample} — Flye contigs: length against coverage")
    ax.legend(loc="upper right")
    ps.save(fig, os.path.join(a.outdir, "fig_flye_contigs.png"))


if __name__ == "__main__":
    main()
