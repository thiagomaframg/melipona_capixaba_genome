"""Compares the control region segments (organellar reads) with each other and with the assembly.
Usage (inside 03_regiao_controle): 04b_compare_segments.py prefix assembly.fa"""
import collections
import sys
import edlib
import numpy as np

pre = sys.argv[1]
org = set(open("../02_validacao/entrada.organela.ids").read().split())
segs, k = {}, None
for l in open(pre + ".segmentos.fa"):
    if l[0] == ">":
        k = l[1:].strip()
    elif k.rsplit(":", 1)[0] in org:
        segs[k] = l.strip()
K = list(segs); n = len(K)
ref = "".join(l.strip() for l in open(sys.argv[2]) if l[0] != ">").upper()
asm = (ref + ref)[14850:len(ref) + 100]
print("segments from organellar reads:", n, "| length in the assembly:", len(asm))
L = np.array([len(segs[x]) for x in K])
print("length: quantiles 0/10/25/50/75/90/100", np.percentile(L, [0, 10, 25, 50, 75, 90, 100]))
D = np.full((n, n), np.nan)
for i in range(n):
    for j in range(i + 1, n):
        D[i, j] = D[j, i] = edlib.align(segs[K[i]], segs[K[j]], task="distance")["editDistance"] / max(L[i], L[j])
m = np.nanmin(D, 1)
print("difference fraction to the nearest neighbour: quantiles", np.percentile(m, [0, 10, 25, 50, 75, 90, 100]).round(4))
print("median over all pairs", np.nanmedian(D).round(4))
for name, sl in (("5' 0-120", slice(0, 120)), ("5' 0-560 (regular repeat)", slice(0, 560)),
                 ("3' last 100", slice(-100, None)), ("3' last 200", slice(-200, None))):
    c = collections.Counter(s[sl] for s in segs.values()); ex = asm[sl]
    dd = [edlib.align(s[sl], ex, task="distance")["editDistance"] for s in segs.values()]
    print(f"{name}: distinct variants {len(c)}; most frequent {[v for _, v in c.most_common(5)]}; identical to the assembly {c.get(ex, 0)}; "
          f"median differences {np.median(dd)}; <=2 differences: {sum(x <= 2 for x in dd)}")

def pref(a, b):
    i = 0
    while i < min(len(a), len(b)) and a[i] == b[i]:
        i += 1
    return i

for nm, v in (("exact prefix shared with the assembly", sorted(pref(s, asm) for s in segs.values())),
                ("exact suffix shared with the assembly", sorted(pref(s[::-1], asm[::-1]) for s in segs.values()))):
    print(nm, "(bp) quantiles 0/10/25/50/75/90/100", [v[int(q * (n - 1))] for q in (0, .1, .25, .5, .75, .9, 1)])
i = int(np.argmin([np.nanmedian(D[k]) for k in range(n)]))
print(f"medoid (most central segment): {K[i]}, {L[i]} bp, median difference {np.nanmedian(D[i]):.4f}")
open("segmento_medoide.fa", "w").write(f">medoid {K[i]} {L[i]}bp\n{segs[K[i]]}\n")
M = [edlib.align(asm, segs[x], task="distance")["editDistance"] / max(len(asm), len(segs[x])) for x in K]
mm = [np.nanmedian(D[k]) for k in range(n)]
print(f"assembly x reads: min {min(M):.4f}, median {np.median(M):.4f}; reads more central than the assembly: {sum(v < np.median(M) for v in mm)} of {n}")
