#!/usr/bin/env python3
# 02_oxford_plot.py — mapeia scaffolds HapHiC <-> cromossomos da referencia via BUSCOs compartilhados
import sys, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

TAB_MCAP  = sys.argv[1]   # busco_mcap/run_.../full_table.tsv
TAB_MQUAD = sys.argv[2]   # busco_mquad/run_.../full_table.tsv
PREFIXO   = sys.argv[3] if len(sys.argv) > 3 else "sintenia"

def ler(p):
    df = pd.read_csv(p, sep="\t", comment="#", header=None,
                     names=["busco","status","seq","start","end","strand",
                            "score","length","url","desc"], usecols=range(8))
    df = df[df.status == "Complete"]          # so copia unica completa
    return df[["busco","seq","start"]]

mcap, mquad = ler(TAB_MCAP), ler(TAB_MQUAD)
m = mcap.merge(mquad, on="busco", suffixes=("_cap","_quad"))
print(f"BUSCOs completos compartilhados: {len(m)}")

# tabela de correspondencia: quantos BUSCOs cada scaffold compartilha com cada cromossomo
tab = pd.crosstab(m.seq_cap, m.seq_quad)
tab.to_csv(f"{PREFIXO}_matriz.tsv", sep="\t")

# melhor atribuicao por scaffold
best = tab.idxmax(axis=1).to_frame("cromossomo_ref")
best["n_buscos"]  = tab.max(axis=1)
best["total"]     = tab.sum(axis=1)
best["pureza"]    = (best.n_buscos / best.total).round(3)
best.sort_values("n_buscos", ascending=False).to_csv(f"{PREFIXO}_atribuicao.tsv", sep="\t")
print(best.sort_values("n_buscos", ascending=False).head(30))

# Oxford plot: so os scaffolds com >=10 BUSCOs
grandes = best[best.n_buscos >= 10].index
sub = m[m.seq_cap.isin(grandes)]
cap_ord  = sorted(sub.seq_cap.unique())
quad_ord = sorted(sub.seq_quad.unique())
fig, ax = plt.subplots(figsize=(11, 9))
ax.scatter([quad_ord.index(q) for q in sub.seq_quad],
           [cap_ord.index(c)  for c in sub.seq_cap], s=6, alpha=.5)
ax.set_xticks(range(len(quad_ord))); ax.set_xticklabels(quad_ord, rotation=90, fontsize=7)
ax.set_yticks(range(len(cap_ord)));  ax.set_yticklabels(cap_ord, fontsize=7)
ax.set_xlabel("M. quadrifasciata (referencia)"); ax.set_ylabel("M. capixaba (HapHiC)")
plt.tight_layout(); plt.savefig(f"{PREFIXO}_oxford.png", dpi=200)
print(f"Figuras/tabelas geradas com prefixo {PREFIXO}")
