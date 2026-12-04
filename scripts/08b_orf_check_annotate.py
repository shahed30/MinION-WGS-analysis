#!/usr/bin/env python3
"""ORF validation + annotation for a segmented-virus consensus.

Transfers the CDS coordinates of an annotated GenBank reference onto the
consensus by global pairwise alignment, translates every product, and checks
that each one is full length, free of internal stops and correctly terminated.
A failure is the signature of an uncorrected ONT indel (homopolymer
frameshift) - the consensus must not be reported until it passes.

Outputs:
  --out  ORF check table (TSV), always written
  --gff  GFF3 of gene + CDS features in consensus coordinates
  --faa  protein FASTA of every translated product
GFF3 and FAA are written only if every product passes, unless --force.

Merged from orf_check.py (validation) and annotate_consensus.py (annotation);
the validation logic and TSV format are unchanged from orf_check.py.
"""
import argparse
import sys
from Bio import SeqIO, Align
from Bio.Seq import Seq

SEGMAP = {'1': 'PB2', '2': 'PB1', '3': 'PA', '4': 'HA',
          '5': 'NP', '6': 'NA', '7': 'MP', '8': 'NS'}

# Consensus headers vary with how the consensus was made: samtools gives
# 'NS1_QB371827.1', IRMA gives 'A_NS', a hand rename gives 'NS1' or 'NS'.
# Normalising both sides stops a whole segment being skipped in silence.
ALIASES = {'NS': 'NS', 'NS1': 'NS', 'NS2': 'NS', 'NEP': 'NS',
           'MP': 'MP', 'M': 'MP', 'M1': 'MP', 'M2': 'MP'}


def norm(name):
    """Reduce a sequence name to a canonical segment name."""
    base = name.split()[0].split('|')[-1].split('_')[0].upper()
    if base in ('A', 'B') and '_' in name:          # IRMA style: A_NS, A_HA
        base = name.split()[0].split('_')[1].upper()
    return ALIASES.get(base, base)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--consensus', required=True)
    p.add_argument('--genbank', required=True, help='reference segments, annotated')
    p.add_argument('--out', required=True, help='ORF check table (TSV)')
    p.add_argument('--gff', help='output GFF3 annotation')
    p.add_argument('--faa', help='output protein FASTA')
    p.add_argument('--sample', default='sample', help='prefix for protein names')
    p.add_argument('--force', action='store_true',
                   help='write GFF3/FAA even if some products fail')
    a = p.parse_args()

    raw = {r.id: str(r.seq).upper() for r in SeqIO.parse(a.consensus, 'fasta')}
    cons, original = {}, {}
    for rid, seq in raw.items():
        key = norm(rid)
        if key in cons:
            sys.exit(f'ERROR: two consensus sequences map to segment {key}: '
                     f'{original[key]} and {rid}')
        cons[key], original[key] = seq, rid
    if not cons:
        sys.exit('ERROR: no sequences read from ' + a.consensus)
    aligner = Align.PairwiseAligner(mode='global', match_score=2, mismatch_score=-4,
                                    open_gap_score=-8, extend_gap_score=-1)
    aligner.end_gap_score = 0

    rows, failures, unmatched = [], 0, []
    gff = ['##gff-version 3'] + [f'##sequence-region {sid} 1 {len(s)}'
                                 for sid, s in cons.items()]
    faa = []

    for rec in SeqIO.parse(a.genbank, 'genbank'):
        seg = (rec.features[0].qualifiers.get('segment', [rec.id])[0]
               if rec.features else rec.id)
        seg = ALIASES.get(SEGMAP.get(seg, seg).upper(), SEGMAP.get(seg, seg).upper())
        if seg not in cons:
            # A reference segment with no consensus counterpart means part of
            # the genome goes unchecked. Never pass over it quietly.
            genes = ','.join(f.qualifiers.get('gene', ['?'])[0]
                             for f in rec.features if f.type == 'CDS')
            unmatched.append((rec.id, seg, genes))
            continue
        ref, con = str(rec.seq).upper(), cons[seg]
        aln = aligner.align(ref, con)[0]
        m = {}
        for (rs, re_), (cs, _) in zip(aln.aligned[0], aln.aligned[1]):
            for k in range(re_ - rs):
                m[rs + k] = cs + k

        for f in (f for f in rec.features if f.type == 'CDS'):
            gene = f.qualifiers.get('gene', ['?'])[0]
            product = f.qualifiers.get('product', [gene])[0]
            expect = str(f.extract(rec.seq).translate()).rstrip('*')
            try:
                parts = [(m[int(pt.start)], m[int(pt.end) - 1] + 1)   # 0-based, end-exclusive
                         for pt in f.location.parts]
            except KeyError:
                rows.append((seg, gene, 'NA', len(expect), 'FAIL', 'CDS boundary unmappable'))
                failures += 1
                continue

            # --- validation (as orf_check.py) ---
            nt = ''.join(con[s:e] for s, e in parts)
            prot = str(Seq(nt).translate())
            internal = prot.rstrip('*').count('*')
            ok = prot.endswith('*') and internal == 0 and len(prot.rstrip('*')) == len(expect)
            failures += (not ok)
            rows.append((seg, gene, len(prot.rstrip('*')), len(expect),
                         'PASS' if ok else 'FAIL',
                         f'internal_stops={internal}; terminated={prot.endswith("*")}'))

            # --- annotation ---
            fid = f'{seg}_{gene}'.replace(' ', '_')
            gff.append(f'{seg}\tref_transfer\tgene\t{min(s for s, _ in parts) + 1}\t'
                       f'{max(e for _, e in parts)}\t.\t+\t.\tID=gene-{fid};Name={gene};gene={gene}')
            done = 0
            for s, e in parts:
                gff.append(f'{seg}\tref_transfer\tCDS\t{s + 1}\t{e}\t.\t+\t{(3 - done % 3) % 3}\t'
                           f'ID=cds-{fid};Parent=gene-{fid};Name={gene};gene={gene};'
                           f'product={product};orf_check={"PASS" if ok else "FAIL"}')
                done += e - s
            faa.append((f'{a.sample}|{seg}|{gene} {product} '
                        f'[{len(prot.rstrip("*"))} aa; ref {rec.id}]', prot.rstrip('*')))

    # --- ORF check table (format unchanged) ---
    with open(a.out, 'w') as fh:
        fh.write('segment\tproduct\taa_len\taa_len_expected\tresult\tnote\n')
        for r in rows:
            fh.write('\t'.join(map(str, r)) + '\n')
        fh.write(f'#overall\t{"PASS" if failures == 0 else "FAIL"}\t{failures} failing product(s)\n')
        if unmatched:
            for acc, seg, genes in unmatched:
                fh.write(f'#unmatched\t{acc}\tsegment {seg} has no consensus '
                         f'sequence; {genes} NOT CHECKED\n')
    print(f'{len(rows)} products checked, {failures} failures')

    if unmatched:
        print(f'ERROR: {len(unmatched)} reference segment(s) had no matching '
              f'consensus sequence, so part of the genome was NOT checked:',
              file=sys.stderr)
        for acc, seg, genes in unmatched:
            print(f'  {acc}: expected a sequence named {seg}; '
                  f'{genes} not validated', file=sys.stderr)
        print(f'  consensus contains: {", ".join(sorted(original.values()))}',
              file=sys.stderr)
    if len(rows) == 0:
        print('WARNING: no products checked - consensus names do not match '
              'reference segments (expected PB2, PB1, PA, HA, NP, NA, MP, NS)', file=sys.stderr)

    # --- annotation files (gated on a pass) ---
    if a.gff or a.faa:
        if (failures or unmatched) and not a.force:
            print('GFF3/FAA not written: resolve the failures or unmatched '
                  'segments first, or rerun with --force', file=sys.stderr)
        else:
            if a.gff:
                with open(a.gff, 'w') as fh:
                    fh.write('\n'.join(gff) + '\n')
                print(f'GFF3 written: {a.gff}')
            if a.faa:
                with open(a.faa, 'w') as fh:
                    for h, s in faa:
                        fh.write(f'>{h}\n')
                        for i in range(0, len(s), 60):
                            fh.write(s[i:i + 60] + '\n')
                print(f'{len(faa)} proteins written: {a.faa}')

    sys.exit(1 if failures or unmatched or not rows else 0)


if __name__ == '__main__':
    main()
