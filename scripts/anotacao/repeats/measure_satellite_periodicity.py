#!/usr/bin/env python3
"""
Mede periodicidade e organizacao em tandem de satelites a partir do .out
do RepeatMasker, sem depender do TRF.

Motivacao: o monomero de McapSat01 tem 2.523 bp, acima do MaxPeriod=500
usado no TRF e acima do limite pratico da ferramenta. A periodicidade e
inferida pelo espacamento entre inicios de anotacoes consecutivas do
RepeatMasker no mesmo scaffold.

McapSat02 (monomero 197 bp) serve como controle positivo: se os
espacamentos nao recuperarem ~197/~394, o metodo nao e confiavel.
"""

import argparse
import os
import sys
from collections import Counter, defaultdict
from statistics import median


def parse_rm_out(path, name_filter):
    hits = defaultdict(list)
    n_total = 0
    with open(path) as fh:
        for i, line in enumerate(fh):
            if i < 3:
                continue
            f = line.split()
            if len(f) < 15:
                continue
            n_total += 1
            if name_filter not in f[9]:
                continue
            hits[f[4]].append((int(f[5]), int(f[6]), f[8]))
    return hits, n_total


def mode_binned(values, binsize):
    if not values:
        return None, 0
    c = Counter(v // binsize for v in values)
    b, n = c.most_common(1)[0]
    return b * binsize + binsize // 2, n


def multiplicity_test(spacings, monomer, tol=0.10, kmax=6):
    out = {}
    total = len(spacings)
    if total == 0:
        return out
    for k in range(1, kmax + 1):
        target = k * monomer
        lo, hi = target * (1 - tol), target * (1 + tol)
        n = sum(1 for s in spacings if lo <= s <= hi)
        out[k] = (n, 100.0 * n / total)
    return out


def modulo_test(spacings, monomer, window=2):
    """Distribuicao de spacing % monomer. Resto 0 dominante = fase travada."""
    if not spacings:
        return [], 0.0
    rests = [s % monomer for s in spacings]
    c = Counter(rests)
    near_zero = sum(n for r, n in c.items()
                    if r <= window or r >= monomer - window)
    return c.most_common(10), 100.0 * near_zero / len(rests)


def analyze(hits, monomer, label, out_prefix):
    spacings = []
    gaps = []
    lengths = []
    per_scaffold = {}

    for qname, hl in hits.items():
        hl = sorted(hl, key=lambda x: x[0])
        for (s, e, _) in hl:
            lengths.append(e - s + 1)
        for j in range(len(hl) - 1):
            d = hl[j + 1][0] - hl[j][0]
            g = hl[j + 1][0] - hl[j][1] - 1
            if d > 0:
                spacings.append(d)
                gaps.append(g)
        per_scaffold[qname] = (len(hl), sum(e - s + 1 for s, e, _ in hl))

    with open(f"{out_prefix}.spacings.tsv", "w") as fh:
        fh.write("spacing_bp\n")
        for s in spacings:
            fh.write(f"{s}\n")

    with open(f"{out_prefix}.hitlengths.tsv", "w") as fh:
        fh.write("hit_length_bp\n")
        for l in lengths:
            fh.write(f"{l}\n")

    with open(f"{out_prefix}.per_scaffold.tsv", "w") as fh:
        fh.write("seqid\tn_hits\ttotal_bp\n")
        for k in sorted(per_scaffold, key=lambda x: -per_scaffold[x][1]):
            n, b = per_scaffold[k]
            fh.write(f"{k}\t{n}\t{b}\n")

    binsize = max(1, monomer // 20)
    L = []
    L.append(f"=== {label} (monomero de referencia: {monomer} bp) ===")
    L.append(f"hits totais:              {sum(len(v) for v in hits.values())}")
    L.append(f"scaffolds com hits:       {len(hits)}")
    L.append(f"bp totais (soma bruta):   {sum(lengths)}")
    L.append("")

    L.append("-- comprimento dos hits --")
    if lengths:
        ls = sorted(lengths)
        L.append(f"mediana:   {median(ls)}")
        L.append(f"min / max: {ls[0]} / {ls[-1]}")
        m, n = mode_binned(lengths, binsize)
        L.append(f"moda (bin {binsize} bp): ~{m} (n={n})")
        L.append(f"razao mediana/monomero: {median(ls)/monomer:.2f}")
    L.append("")

    L.append("-- espacamento entre inicios consecutivos --")
    if spacings:
        ss = sorted(spacings)
        L.append(f"n:         {len(ss)}")
        L.append(f"mediana:   {median(ss)}")
        L.append(f"Q1 / Q3:   {ss[len(ss)//4]} / {ss[3*len(ss)//4]}")
        m, n = mode_binned(spacings, binsize)
        L.append(f"moda (bin {binsize} bp): ~{m} (n={n}, {100.0*n/len(ss):.1f}%)")
        L.append(f"razao moda/monomero: {m/monomer:.2f}")
        L.append("")

        L.append("top 20 espacamentos EXATOS mais frequentes:")
        for v, n in Counter(spacings).most_common(20):
            L.append(f"  {v:>9} bp   n={n:>8}   k={v/monomer:.3f}")
        L.append("")

        L.append("teste de multiplicidade (espacamento ~ k * monomero, +/-10%):")
        acc = 0.0
        for k, (n, pct) in multiplicity_test(spacings, monomer).items():
            acc += pct
            L.append(f"  k={k}: n={n:>8}  ({pct:>5.1f}%)")
        L.append(f"  soma k=1..6: {acc:.1f}%")
        L.append("")

        top_rests, pct_zero = modulo_test(spacings, monomer)
        L.append(f"teste de modulo {monomer} (resto 0 dominante = fase travada):")
        for r, n in top_rests:
            L.append(f"  resto={r:<6} n={n:>8}  ({100.0*n/len(ss):>5.1f}%)")
        L.append(f"  restos dentro de +/-2 de zero: {pct_zero:.1f}%")
        L.append("  (distribuicao plana ~ {:.1f}% esperado se sem fase)".format(
            100.0 * 5 / monomer))
    L.append("")

    L.append("-- gap entre fim de um hit e inicio do seguinte --")
    if gaps:
        gs = sorted(gaps)
        L.append(f"mediana:   {median(gs)}")
        L.append(f"Q1 / Q3:   {gs[len(gs)//4]} / {gs[3*len(gs)//4]}")
        contig = sum(1 for g in gaps if -50 <= g <= 50)
        L.append(f"gaps entre -50 e +50 bp (arranjo continuo): "
                 f"{contig} ({100.0*contig/len(gs):.1f}%)")
    L.append("")

    txt = "\n".join(L)
    with open(f"{out_prefix}.summary.txt", "w") as fh:
        fh.write(txt + "\n")
    print(txt)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rm-out", required=True, help="Mcapixaba.satellites.out")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    if not os.path.isfile(args.rm_out):
        sys.exit(f"ERRO: nao encontrado: {args.rm_out}")
    os.makedirs(args.outdir, exist_ok=True)

    for name_filter, monomer, label in [
        ("McapSat02", 197, "McapSat02-197 (CONTROLE POSITIVO)"),
        ("McapSat01", 2523, "McapSat01-2523 (ALVO)"),
    ]:
        hits, n_total = parse_rm_out(args.rm_out, name_filter)
        if not hits:
            print(f"AVISO: nenhum hit para {name_filter} "
                  f"(linhas lidas: {n_total}). Verifique o campo 10.",
                  file=sys.stderr)
            continue
        analyze(hits, monomer, label, os.path.join(args.outdir, name_filter))
        print()


if __name__ == "__main__":
    main()
