"""Pileup dobrado (círculo x3 -> L) dos reads da organela: profundidade, consenso e variantes.
Uso: 03_pileup.py bam montagem.fa prefixo"""
import sys
from collections import Counter
import numpy as np
import pysam
import re

bam = pysam.AlignmentFile(sys.argv[1])
ref = "".join(l.strip() for l in open(sys.argv[2]) if l[0] != ">").upper()
pre = sys.argv[3]
L = len(ref)
BI = {b: i for i, b in enumerate("ACGT")}
base = np.zeros((2, L, 4), int)
dele = np.zeros((2, L), int)
ins = [Counter() for _ in range(L)]        # inserção depois da posição
span = np.zeros(L, int)                    # reads que cobrem i e i+1 (denominador de inserções)
for a in bam:
    if a.is_unmapped or a.is_secondary:
        continue
    s = int(a.is_reverse)
    q = a.query_sequence
    qi, r = 0, a.reference_start
    lo, hi = a.reference_start + 10, a.reference_end - 10   # descarta pontas
    for op, n in a.cigartuples:
        if op in (0, 7, 8):
            for k in range(n):
                p = r + k
                if lo <= p < hi:
                    j = BI.get(q[qi + k])
                    if j is not None:
                        base[s, p % L, j] += 1
                    if p + 1 < hi:
                        span[p % L] += 1
            qi += n; r += n
        elif op == 2:
            if lo <= r < hi:
                for k in range(n):
                    dele[s, (r + k) % L] += 1
                    span[(r + k) % L] += 1
            r += n
        elif op == 1:
            if lo <= r - 1 < hi:
                ins[(r - 1) % L][q[qi:qi + n]] += 1
            qi += n
        elif op == 4:
            qi += n

def hp(i):
    c = ref[i]; a = b = i
    while a > 0 and ref[a - 1] == c: a -= 1
    while b < L - 1 and ref[b + 1] == c: b += 1
    return b - a + 1

with open(pre + ".por_posicao.tsv", "w") as o:
    print("pos ref prof prof_fwd prof_rev A C G T del ins homopol".replace(" ", "\t"), file=o)
    for i in range(L):
        b = base[:, i].sum(0); d = dele[:, i].sum()
        f = base[0, i].sum() + dele[0, i]; rv = base[1, i].sum() + dele[1, i]
        print(i + 1, ref[i], b.sum() + d, f, rv, *b, d, sum(ins[i].values()), hp(i), sep="\t", file=o)

with open(pre + ".variantes.tsv", "w") as o:
    print("pos tipo ref alt n prof freq freq_fwd freq_rev homopol contexto".replace(" ", "\t"), file=o)
    for i in range(L):
        depth = base[:, i].sum() + dele[:, i].sum()
        if depth == 0:
            continue
        ctx = (ref * 2)[(i - 10) % L:(i - 10) % L + 21]
        sd = base[:, i].sum(1) + dele[:, i]
        for alt, j in BI.items():
            if alt == ref[i]:
                continue
            n = base[:, i, j].sum()
            if n >= 5 and n / depth >= 0.03:
                fs = base[:, i, j] / np.maximum(sd, 1)
                print(i + 1, "SNV", ref[i], alt, n, depth, f"{n/depth:.4f}", f"{fs[0]:.4f}", f"{fs[1]:.4f}", hp(i), ctx, sep="\t", file=o)
        n = dele[:, i].sum()
        if n >= 5 and n / depth >= 0.10:
            fs = dele[:, i] / np.maximum(sd, 1)
            print(i + 1, "DEL", ref[i], "-", n, depth, f"{n/depth:.4f}", f"{fs[0]:.4f}", f"{fs[1]:.4f}", hp(i), ctx, sep="\t", file=o)
        n = sum(ins[i].values())
        if n >= 5 and span[i] and n / span[i] >= 0.10:
            seq, c = ins[i].most_common(1)[0]
            print(i + 1, "INS", ref[i], f"+{seq}({c})", n, span[i], f"{n/span[i]:.4f}", ".", ".", hp(i), ctx, sep="\t", file=o)
