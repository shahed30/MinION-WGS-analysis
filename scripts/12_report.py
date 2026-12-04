#!/usr/bin/env python3
"""Step 12 - gather every step's output into one HTML + Markdown report.

Reads whatever tables exist under RESULTS/, so it works even when some steps
have not been run yet; anything missing is listed as "not run".
"""
import argparse, csv, html, os, sys, datetime, glob

DIRS = dict(logs="00_logs", raw="01_raw", qc="02_qc", flye="03_assembly_flye",
            irma="04_irma", ref="05_references", mapping="06_mapping",
            cons="07_consensus", annot="08_annotation", geno="09_genotype",
            ha="10_ha_cleavage", phylo="11_phylogeny", report="12_report")


def read_tsv(path):
    if not path or not os.path.exists(path):
        return None
    with open(path) as fh:
        rows = [r for r in csv.reader(fh, delimiter="\t") if r and not r[0].startswith("##")]
    return rows or None


def kv(path):
    rows = read_tsv(path)
    if not rows:
        return {}
    return {r[0].lstrip("#"): r[1] for r in rows[1:] if len(r) >= 2}


def tbl_html(rows, caption=""):
    if not rows:
        return f'<p class="missing">{html.escape(caption)}: not run</p>'
    out = ['<table>']
    if caption:
        out.append(f"<caption>{html.escape(caption)}</caption>")
    head, body = rows[0], rows[1:]
    out.append("<thead><tr>" + "".join(
        f"<th>{html.escape(c.lstrip('#'))}</th>" for c in head) + "</tr></thead><tbody>")
    for r in body:
        cls = ' class="note"' if r[0].startswith("#") else ""
        out.append(f"<tr{cls}>" + "".join(
            f"<td>{html.escape(c.lstrip('#'))}</td>" for c in r) + "</tr>")
    out.append("</tbody></table>")
    return "\n".join(out)


def tbl_md(rows, caption=""):
    if not rows:
        return f"**{caption}**: not run\n"
    head, body = rows[0], rows[1:]
    w = len(head)
    lines = [f"**{caption}**\n" if caption else "",
             "| " + " | ".join(c.lstrip("#") for c in head) + " |",
             "|" + "---|" * w]
    for r in body:
        r = (r + [""] * w)[:w]
        lines.append("| " + " | ".join(c.lstrip("#") for c in r) + " |")
    return "\n".join(lines) + "\n"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", required=True)
    ap.add_argument("--sample", default="sample")
    ap.add_argument("--run-label", default="")
    a = ap.parse_args()
    R = a.results
    P = lambda *p: os.path.join(R, *p)
    OUT = P(DIRS["report"])
    os.makedirs(OUT, exist_ok=True)

    qc        = read_tsv(P(DIRS["qc"], "qc_summary.tsv"))
    seqkit    = read_tsv(P(DIRS["qc"], "seqkit_stats.tsv"))
    flye      = read_tsv(P(DIRS["flye"], "flye_contig_table.tsv"))
    irma      = read_tsv(P(DIRS["irma"], "irma_segment_summary.tsv"))
    refprov   = read_tsv(P(DIRS["ref"], "reference_provenance.tsv"))
    cov       = read_tsv(P(DIRS["mapping"], "coverage_summary.tsv"))
    consqc    = read_tsv(P(DIRS["cons"], "consensus_qc.tsv"))
    conssum   = read_tsv(P(DIRS["cons"], "consensus_summary.tsv"))
    orf       = read_tsv(P(DIRS["annot"], "orf_check.tsv"))
    geno      = read_tsv(P(DIRS["geno"], "genoflu_result.tsv"))
    hacl      = read_tsv(P(DIRS["ha"], "ha_cleavage.tsv"))
    vers      = read_tsv(P(DIRS["logs"], "versions.tsv"))
    deps      = read_tsv(P(DIRS["logs"], "dependencies.tsv"))

    qcd, consd, had = kv(P(DIRS["qc"], "qc_summary.tsv")), \
                      kv(P(DIRS["cons"], "consensus_qc.tsv")), \
                      kv(P(DIRS["ha"], "ha_cleavage.tsv"))

    # ---- headline numbers ---------------------------------------------------
    head = []
    if qcd.get("reads"):
        head.append(("Reads sequenced", f"{int(qcd['reads']):,}"))
    if cov:
        mapped = next((r[1] for r in cov if r[0].startswith("#total_reads_mapped")), None)
        full = next((r[1] for r in cov if r[0].startswith("#segments_fully_covered")), None)
        if mapped:
            head.append(("Reads mapped", f"{int(mapped):,}"))
        if full:
            head.append(("Segments at 100% breadth", full))
    if consd.get("ambiguous_bases") is not None:
        head.append(("Ambiguous bases in consensus", consd.get("ambiguous_bases", "-")))
    if orf:
        last = [r for r in orf if r[0].startswith("#overall")]
        head.append(("ORF check", last[0][1] if last else "-"))
    if geno and len(geno) > 1 and len(geno[1]) > 3:
        head.append(("GenoFLU genotype", geno[1][3]))
    if had.get("cleavage_motif"):
        head.append(("HA cleavage motif", had["cleavage_motif"]))
        head.append(("HA sequence indicator", had.get("sequence_indicator", "-")))

    figures = sorted(glob.glob(P("*", "fig_*.png")))
    now = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")

    # ---- markdown -----------------------------------------------------------
    md = [f"# {a.sample} — influenza whole-genome analysis report", "",
          f"Run label: {a.run_label or '-'}  ", f"Generated: {now}  ",
          f"Results directory: `{R}`", "", "## Headline", "",
          "| Metric | Value |", "|---|---|"]
    md += [f"| {k} | {v} |" for k, v in head] or ["| (no steps completed yet) | |"]
    md += ["", "## 02 Read QC", "", tbl_md(qc, "Read summary"),
           tbl_md(seqkit, "seqkit stats"),
           "## 03 De novo assembly (Flye)", "", tbl_md(flye, "Contigs"),
           "## 04 IRMA", "", tbl_md(irma, "IRMA segments"),
           "## 05 Reference", "", tbl_md(refprov, "Reference provenance"),
           "## 06 Mapping and coverage", "", tbl_md(cov, "Coverage per segment"),
           "## 07 Consensus", "", tbl_md(conssum, "Per-segment consensus summary"),
           tbl_md(consqc, "Consensus QC"),
           "## 08 ORF check and annotation", "", tbl_md(orf, "ORF validation"),
           "## 09 Genotype (GenoFLU)", "", tbl_md(geno, "GenoFLU"),
           "## 10 HA cleavage site", "", tbl_md(hacl, "HA cleavage"),
           "", "> The HA cleavage motif is a sequence-based indicator only.",
           "> Pathotype is confirmed by official laboratory assessment.", "",
           "## Software versions", "", tbl_md(vers, "Versions recorded during the run"),
           tbl_md(deps, "Dependency check"),
           "", "## Figures", ""]
    md += [f"- `{os.path.relpath(f, R)}`" for f in figures] or ["- none yet"]
    md_path = os.path.join(OUT, f"{a.sample}_report.md")
    open(md_path, "w").write("\n".join(md) + "\n")

    # ---- html ---------------------------------------------------------------
    cards = "".join(
        f'<div class="card"><div class="k">{html.escape(k)}</div>'
        f'<div class="v">{html.escape(str(v))}</div></div>' for k, v in head)
    figs = "".join(
        f'<figure><img src="../{html.escape(os.path.relpath(f, R))}" '
        f'alt="{html.escape(os.path.basename(f))}">'
        f'<figcaption>{html.escape(os.path.relpath(f, R))}</figcaption></figure>'
        for f in figures)

    sections = [("02 Read QC", tbl_html(qc, "Read summary") + tbl_html(seqkit, "seqkit stats")),
                ("03 De novo assembly (Flye)", tbl_html(flye, "Contigs")),
                ("04 IRMA", tbl_html(irma, "IRMA segments")),
                ("05 Reference", tbl_html(refprov, "Reference provenance")),
                ("06 Mapping and coverage", tbl_html(cov, "Coverage per segment")),
                ("07 Consensus", tbl_html(conssum, "Per-segment consensus summary")
                 + tbl_html(consqc, "Consensus QC")),
                ("08 ORF check and annotation", tbl_html(orf, "ORF validation")),
                ("09 Genotype (GenoFLU)", tbl_html(geno, "GenoFLU")),
                ("10 HA cleavage site", tbl_html(hacl, "HA cleavage") +
                 '<p class="caveat">Sequence-based indicator only. Pathotype is '
                 'confirmed by official laboratory assessment, not by this pipeline.</p>'),
                ("Software versions", tbl_html(vers, "Versions recorded during the run") +
                 tbl_html(deps, "Dependency check"))]
    body = "".join(f"<section><h2>{html.escape(t)}</h2>{c}</section>" for t, c in sections)

    html_doc = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{html.escape(a.sample)} — influenza analysis report</title>
<style>
 :root{{--ink:#1a1a1a;--muted:#5c5c5c;--line:#e3e3e3;--accent:#257de0;--warn:#f18a59}}
 *{{box-sizing:border-box}}
 body{{margin:0;padding:2rem 1.25rem 4rem;font:15px/1.6 -apple-system,BlinkMacSystemFont,"Segoe UI",system-ui,sans-serif;color:var(--ink);background:#fff;max-width:1100px;margin-inline:auto}}
 h1{{font-size:1.7rem;margin:0 0 .25rem}} h2{{font-size:1.1rem;margin:2.5rem 0 .75rem;padding-bottom:.35rem;border-bottom:2px solid var(--line)}}
 .meta{{color:var(--muted);font-size:.88rem;margin-bottom:1.5rem}}
 .cards{{display:grid;grid-template-columns:repeat(auto-fit,minmax(190px,1fr));gap:.75rem;margin:1.5rem 0}}
 .card{{border:1px solid var(--line);border-radius:10px;padding:.85rem 1rem}}
 .card .k{{font-size:.72rem;text-transform:uppercase;letter-spacing:.05em;color:var(--muted)}}
 .card .v{{font-size:1.25rem;font-weight:650;margin-top:.2rem;word-break:break-word}}
 table{{border-collapse:collapse;width:100%;margin:.5rem 0 1.5rem;font-size:.88rem}}
 caption{{text-align:left;font-weight:650;padding:.4rem 0;color:var(--muted);font-size:.82rem}}
 th,td{{border-bottom:1px solid var(--line);padding:.45rem .6rem;text-align:left;vertical-align:top}}
 th{{background:#f9f9f9;font-weight:600;white-space:nowrap}}
 tr.note td{{color:var(--muted);font-style:italic}}
 .missing{{color:var(--muted);font-style:italic}}
 .caveat{{border-left:3px solid var(--warn);padding:.5rem .8rem;background:#fdf7f3;font-size:.88rem;color:var(--muted)}}
 figure{{margin:0 0 1.5rem}} figure img{{max-width:100%;border:1px solid var(--line);border-radius:8px}}
 figcaption{{color:var(--muted);font-size:.8rem;margin-top:.35rem;font-family:ui-monospace,monospace}}
 @media print{{body{{padding:0}} h2{{break-after:avoid}} figure,table{{break-inside:avoid}}}}
</style></head><body>
<h1>{html.escape(a.sample)} — influenza whole-genome analysis</h1>
<p class="meta">Run label {html.escape(a.run_label or '-')} · generated {now} · <code>{html.escape(R)}</code></p>
<div class="cards">{cards or '<div class="card"><div class="k">status</div><div class="v">no steps completed</div></div>'}</div>
{body}
<section><h2>Figures</h2>{figs or '<p class="missing">no figures yet</p>'}</section>
</body></html>"""
    html_path = os.path.join(OUT, f"{a.sample}_report.html")
    open(html_path, "w").write(html_doc)

    print(f"report written: {html_path}")
    print(f"report written: {md_path}")
    for k, v in head:
        print(f"{k}\t{v}")


if __name__ == "__main__":
    main()
