#!/usr/bin/env python3
"""Step 10 - HA cleavage-site extraction and pathotype assessment.

Rather than slicing fixed coordinates (which shift between strains), the
cleavage site is located by the conserved HA2 N-terminus (GLFGAIAGFIE...):
the residues immediately BEFORE it are the cleavage motif.

A run of basic residues (K/R) at the motif is the molecular marker of a highly
pathogenic avian influenza (HPAI) virus; a single basic residue indicates low
pathogenicity (LPAI). This is a sequence-based indicator only - pathotype is
confirmed by in-vivo testing and official laboratory assessment, not by this
script.

Input : the protein FASTA from step 08 (preferred) or an HA nucleotide FASTA
Output: 10_ha_cleavage/ha_cleavage.tsv and ha_cleavage_site.faa
"""
import argparse, os, re, sys

HA2_MOTIFS = ["GLFGAIAGFIE", "GLFGAIAGFIEG", "GIFGAIAGFIE", "GLFGAIAGFIK"]
MIN_BASIC_FOR_HPAI = 4          # K/R residues in the motif


def read_fasta(path):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name:
                    yield name, "".join(seq)
                name, seq = line[1:], []
            else:
                seq.append(line)
    if name:
        yield name, "".join(seq)


def translate(nt):
    code = {}
    bases = "TCAG"
    aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
    for i, b1 in enumerate(bases):
        for j, b2 in enumerate(bases):
            for k, b3 in enumerate(bases):
                code[b1 + b2 + b3] = aas[i * 16 + j * 4 + k]
    nt = nt.upper().replace("U", "T")
    return "".join(code.get(nt[i:i + 3], "X") for i in range(0, len(nt) - 2, 3))


def find_ha_protein(path):
    """Return (header, protein) for HA from a protein FASTA, else None."""
    for name, seq in read_fasta(path):
        tag = name.upper()
        if re.search(r"\bHA\b|\|HA\||HEMAGGLUTININ", tag):
            return name, seq.replace("*", "")
    return None


def cleavage_from_protein(prot):
    """Return (motif, ha2_start_index) or (None, None)."""
    for m in HA2_MOTIFS:
        idx = prot.find(m)
        if idx > 0:
            # the motif is the basic run immediately before HA2
            upstream = prot[max(0, idx - 12):idx]
            mm = re.search(r"[KR][KRX\-]*$", upstream)
            motif = mm.group(0) if mm else upstream[-1:]
            return upstream, idx, motif
    return None, None, None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--proteins", help="consensus_proteins.faa from step 08")
    ap.add_argument("--ha-nt", help="HA nucleotide FASTA (fallback)")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--sample", default="sample")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    header = prot = None
    source = ""
    if a.proteins and os.path.exists(a.proteins):
        hit = find_ha_protein(a.proteins)
        if hit:
            header, prot = hit
            source = os.path.basename(a.proteins)
    if prot is None and a.ha_nt and os.path.exists(a.ha_nt):
        for name, seq in read_fasta(a.ha_nt):
            # try all three frames, keep the one that contains an HA2 motif
            for f in (0, 1, 2):
                p = translate(seq[f:])
                if any(m in p for m in HA2_MOTIFS):
                    header, prot, source = name, p, os.path.basename(a.ha_nt)
                    break
            if prot:
                break
    if prot is None:
        sys.exit("could not find an HA protein - pass --proteins from step 08, "
                 "or --ha-nt with the HA nucleotide sequence")

    upstream, ha2_idx, motif = cleavage_from_protein(prot)
    out_tsv = os.path.join(a.outdir, "ha_cleavage.tsv")
    faa = os.path.join(a.outdir, "ha_cleavage_site.faa")

    if motif is None:
        with open(out_tsv, "w") as fh:
            fh.write("field\tvalue\n")
            fh.write(f"sample\t{a.sample}\nsource\t{source}\nha_header\t{header}\n")
            fh.write("result\tHA2 N-terminus not found - cleavage site could not be located\n")
        sys.exit("HA2 N-terminus not found in the HA protein; nothing written beyond "
                 + out_tsv)

    basic = sum(1 for c in motif if c in "KR")
    context = prot[max(0, ha2_idx - 15):ha2_idx + 11]
    indicator = ("multibasic (HPAI indicator)" if basic >= MIN_BASIC_FOR_HPAI
                 else "monobasic / low-count basic (LPAI indicator)")

    rows = [("sample", a.sample), ("source", source), ("ha_header", header),
            ("ha_protein_length_aa", len(prot)),
            ("cleavage_motif", motif), ("basic_residues_in_motif", basic),
            ("hpai_threshold_basic_residues", MIN_BASIC_FOR_HPAI),
            ("sequence_indicator", indicator),
            ("ha1_end_position_aa", ha2_idx),
            ("context_HA1_HA2_junction", f"{prot[max(0, ha2_idx-15):ha2_idx]} | {prot[ha2_idx:ha2_idx+11]}")]
    with open(out_tsv, "w") as fh:
        fh.write("field\tvalue\n")
        for k, v in rows:
            fh.write(f"{k}\t{v}\n")
        fh.write("note\tSequence-based indicator only. Pathotype is confirmed by "
                 "official laboratory assessment, not by this script.\n")
    with open(faa, "w") as fh:
        fh.write(f">{a.sample}|HA_cleavage_region motif={motif} basic={basic}\n{context}\n")

    for k, v in rows:
        print(f"{k}\t{v}")
    print(f"\ntable written: {out_tsv}")
    print(f"region written: {faa}")
    print("Sequence-based indicator only - confirm pathotype through official "
          "laboratory assessment.")


if __name__ == "__main__":
    main()
