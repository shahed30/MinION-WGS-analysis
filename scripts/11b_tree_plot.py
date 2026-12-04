#!/usr/bin/env python3
"""Step 11b - figure of the maximum-likelihood tree, with the query highlighted.

Draws the IQ-TREE result with this sample's tip in colour and bold, support
values printed on internal branches, and poorly supported branches marked so a
placement that should not be trusted is visible rather than implied.

  tree_summary.tsv      taxa, model, support of the query's branch
  fig_phylogeny.png     the tree
"""
import argparse, os, re, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import plotstyle as ps
import matplotlib.pyplot as plt

UFBOOT_OK, ALRT_OK = 95, 80


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--treefile", required=True, help="IQ-TREE .treefile")
    ap.add_argument("--iqtree-log", help="IQ-TREE .log, for the chosen model")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--sample", default="sample")
    ap.add_argument("--query-pattern", default="QUERY",
                    help="substring identifying this sample's tip")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    ps.apply_style()

    try:
        from Bio import Phylo
    except ImportError:
        sys.exit("biopython is required: conda install -c conda-forge biopython")

    tree = Phylo.read(a.treefile, "newick")
    tips = tree.get_terminals()
    n = len(tips)
    query = next((t for t in tips if a.query_pattern in (t.name or "")), None)

    model = ""
    if a.iqtree_log and os.path.exists(a.iqtree_log):
        for line in open(a.iqtree_log):
            m = re.search(r"Best-fit model:\s*(\S+)", line)
            if m:
                model = m.group(1)
                break

    # IQ-TREE writes "SH-aLRT/UFboot" into the internal node labels
    def support(clade):
        lab = (clade.confidence if clade.confidence is not None else clade.name) or ""
        nums = re.findall(r"[\d.]+", str(lab))
        if len(nums) >= 2:
            return float(nums[0]), float(nums[1])
        if len(nums) == 1:
            return None, float(nums[0])
        return None, None

    q_alrt = q_boot = None
    if query:
        path = tree.get_path(query)
        if len(path) >= 2:
            q_alrt, q_boot = support(path[-2])

    out_tsv = os.path.join(a.outdir, "tree_summary.tsv")
    with open(out_tsv, "w") as fh:
        fh.write("field\tvalue\n")
        fh.write(f"sample\t{a.sample}\ntreefile\t{os.path.basename(a.treefile)}\n")
        fh.write(f"taxa\t{n}\n")
        fh.write(f"best_fit_model\t{model or 'see .iqtree file'}\n")
        fh.write(f"query_tip\t{query.name if query else 'not found'}\n")
        fh.write(f"query_branch_sh_alrt\t{q_alrt if q_alrt is not None else ''}\n")
        fh.write(f"query_branch_ufboot\t{q_boot if q_boot is not None else ''}\n")
        if q_boot is not None:
            ok = (q_boot >= UFBOOT_OK) and (q_alrt is None or q_alrt >= ALRT_OK)
            fh.write(f"query_placement_supported\t{'yes' if ok else 'no'}\n")
        fh.write(f"#support_thresholds\tUFboot>={UFBOOT_OK}, SH-aLRT>={ALRT_OK}\n")
    print(f"table written: {out_tsv}")

    fig, ax = plt.subplots(figsize=(7.2, max(3.0, 0.17 * n + 1.4)))

    def label(c):
        if not c.is_terminal():
            return ""
        name = (c.name or "").replace("_", " ")
        return f"  {name}"

    Phylo.draw(tree, axes=ax, do_show=False, label_func=label,
               branch_labels=lambda c: "")
    for line in ax.get_lines():
        line.set_color(ps.INK)
        line.set_linewidth(0.8)

    # highlight the query tip
    for txt in ax.texts:
        if a.query_pattern in txt.get_text():
            txt.set_color(ps.SERIES[2])
            txt.set_fontweight("bold")
        txt.set_fontsize(7.5)

    # support values on internal branches
    for clade in tree.get_nonterminals():
        alrt, boot = support(clade)
        if boot is None:
            continue
        try:
            x = sum(c.branch_length or 0 for c in tree.get_path(clade))
            ys = [t for t in clade.get_terminals()]
            y = (tips.index(ys[0]) + tips.index(ys[-1])) / 2 + 1
        except Exception:
            continue
        weak = boot < UFBOOT_OK or (alrt is not None and alrt < ALRT_OK)
        ax.annotate(f"{alrt:.0f}/{boot:.0f}" if alrt is not None else f"{boot:.0f}",
                    (x, y), xytext=(-2, 3), textcoords="offset points",
                    ha="right", fontsize=6.5,
                    color=ps.STATUS["critical"] if weak else ps.MUTED)

    ax.set_xlabel(f"Substitutions per site\nBranch labels: SH-aLRT/UFboot; "
                  f"red marks support below {ALRT_OK}/{UFBOOT_OK}")
    ax.set_ylabel("")
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    sub = f"  ·  {model}" if model else ""
    sup = ""
    if q_boot is not None:
        sup = f"  ·  query branch {q_alrt:.0f}/{q_boot:.0f}" if q_alrt is not None \
              else f"  ·  query UFboot {q_boot:.0f}"
    ax.set_title(f"{a.sample} — maximum-likelihood tree, {n} taxa{sub}{sup}", loc="left")
    ps.save(fig, os.path.join(a.outdir, "fig_phylogeny.png"))


if __name__ == "__main__":
    main()
