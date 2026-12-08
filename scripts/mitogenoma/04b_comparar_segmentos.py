"""Compara entre si os segmentos da região controle (reads da organela) e com a montagem.
Uso (dentro de 03_regiao_controle): 04b_comparar_segmentos.py prefixo montagem.fa"""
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
print("segmentos de reads da organela:", n, "| comprimento na montagem:", len(asm))
L = np.array([len(segs[x]) for x in K])
print("comprimento: quantis 0/10/25/50/75/90/100", np.percentile(L, [0, 10, 25, 50, 75, 90, 100]))
D = np.full((n, n), np.nan)
for i in range(n):
    for j in range(i + 1, n):
        D[i, j] = D[j, i] = edlib.align(segs[K[i]], segs[K[j]], task="distance")["editDistance"] / max(L[i], L[j])
m = np.nanmin(D, 1)
print("fração de diferença ao vizinho mais próximo: quantis", np.percentile(m, [0, 10, 25, 50, 75, 90, 100]).round(4))
print("mediana entre todos os pares", np.nanmedian(D).round(4))
for name, sl in (("5' 0-120", slice(0, 120)), ("5' 0-560 (repetição regular)", slice(0, 560)),
                 ("3' últimas 100", slice(-100, None)), ("3' últimas 200", slice(-200, None))):
    c = collections.Counter(s[sl] for s in segs.values()); ex = asm[sl]
    dd = [edlib.align(s[sl], ex, task="distance")["editDistance"] for s in segs.values()]
    print(f"{name}: variantes distintas {len(c)}; mais frequentes {[v for _, v in c.most_common(5)]}; idênticos à montagem {c.get(ex, 0)}; "
          f"mediana de diferenças {np.median(dd)}; <=2 diferenças: {sum(x <= 2 for x in dd)}")

def pref(a, b):
    i = 0
    while i < min(len(a), len(b)) and a[i] == b[i]:
        i += 1
    return i

for nome, v in (("prefixo exato com a montagem", sorted(pref(s, asm) for s in segs.values())),
                ("sufixo exato com a montagem", sorted(pref(s[::-1], asm[::-1]) for s in segs.values()))):
    print(nome, "(pb) quantis 0/10/25/50/75/90/100", [v[int(q * (n - 1))] for q in (0, .1, .25, .5, .75, .9, 1)])
i = int(np.argmin([np.nanmedian(D[k]) for k in range(n)]))
print(f"medoide (segmento mais central): {K[i]}, {L[i]} pb, mediana de diferença {np.nanmedian(D[i]):.4f}")
open("segmento_medoide.fa", "w").write(f">medoide {K[i]} {L[i]}pb\n{segs[K[i]]}\n")
M = [edlib.align(asm, segs[x], task="distance")["editDistance"] / max(len(asm), len(segs[x])) for x in K]
mm = [np.nanmedian(D[k]) for k in range(n)]
print(f"montagem x reads: mín {min(M):.4f}, mediana {np.median(M):.4f}; reads mais centrais que a montagem: {sum(v < np.median(M) for v in mm)} de {n}")
