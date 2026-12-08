#!/usr/bin/env python3
# 02_oxford_plot.py — maps HapHiC scaffolds <-> reference chromosomes via shared BUSCOs
import sys, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

TAB_MCAP  = sys.argv[1]   # busco_mcap/run_.../full_table.tsv
TAB_MQUAD = sys.argv[2]   # busco_mquad/run_.../full_table.tsv
PREFIX   = sys.argv[3] if len(sys.argv) > 3 else "sintenia"

def load_file(p):
    df = pd.read_csv(p, sep="\t", comment="#", header=None,
                     names=["busco","status","seq","start","end","strand",
                            "score","length","url","desc"], usecols=range(8))
    df = df[df.status == "Complete"]          # complete single-copy only
    return df[["busco","seq","start"]]

mcap, mquad = load_file(TAB_MCAP), load_file(TAB_MQUAD)
m = mcap.merge(mquad, on="busco", suffixes=("_cap","_quad"))
print(f"Shared complete BUSCOs: {len(m)}")

# correspondence table: how many BUSCOs each scaffold shares with each chromosome
tab = pd.crosstab(m.seq_cap, m.seq_quad)
tab.to_csv(f"{PREFIX}_matriz.tsv", sep="\t")

# best assignment per scaffold
best = tab.idxmax(axis=1).to_frame("ref_chromosome")
best["n_busco"]  = tab.max(axis=1)
best["total"]     = tab.sum(axis=1)
best["purity"]    = (best.n_busco / best.total).round(3)
best.sort_values("n_busco", ascending=False).to_csv(f"{PREFIX}_atribuicao.tsv", sep="\t")
print(best.sort_values("n_busco", ascending=False).head(30))

# Oxford plot: only scaffolds with >=10 BUSCOs
large = best[best.n_busco >= 10].index
sub = m[m.seq_cap.isin(large)]
cap_ord  = sorted(sub.seq_cap.unique())
quad_ord = sorted(sub.seq_quad.unique())
fig, ax = plt.subplots(figsize=(11, 9))
ax.scatter([quad_ord.index(q) for q in sub.seq_quad],
           [cap_ord.index(c)  for c in sub.seq_cap], s=6, alpha=.5)
ax.set_xticks(range(len(quad_ord))); ax.set_xticklabels(quad_ord, rotation=90, fontsize=7)
ax.set_yticks(range(len(cap_ord)));  ax.set_yticklabels(cap_ord, fontsize=7)
ax.set_xlabel("M. quadrifasciata (reference)"); ax.set_ylabel("M. capixaba (HapHiC)")
plt.tight_layout(); plt.savefig(f"{PREFIX}_oxford.png", dpi=200)
print(f"Figures/tables generated with prefix {PREFIX}")
