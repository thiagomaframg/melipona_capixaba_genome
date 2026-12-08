"""Figura: profundidade por fita ao longo do círculo e comprimentos da região controle nos reads.
Uso (na pasta de trabalho): /usr/bin/python3 scripts/10_figura.py"""
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

P = list(csv.DictReader(open("02_validacao/entrada.por_posicao.tsv"), delimiter="\t"))
R = list(csv.DictReader(open("02_validacao/evidencia_por_regiao.tsv"), delimiter="\t"))
org = set(open("02_validacao/entrada.organela.ids").read().split())
S = [int(r["comprimento"]) for r in csv.DictReader(open("03_regiao_controle/entrada.segmentos.tsv"), delimiter="\t")
     if r["segmento"].rsplit(":", 1)[0] in org]
x = [int(p["pos"]) for p in P]
fig, (a, g, h) = plt.subplots(3, 1, figsize=(13, 8.5), gridspec_kw={"height_ratios": [3, 1, 2.2]})
a.plot(x, [int(p["prof"]) for p in P], color="#222222", lw=1, label="total")
a.plot(x, [int(p["prof_fwd"]) for p in P], color="#0072B2", lw=1, label="fita +")
a.plot(x, [int(p["prof_rev"]) for p in P], color="#D55E00", lw=1, label="fita -")
a.axvspan(14950, 18900, color="#999999", alpha=.2); a.axvspan(1, 100, color="#999999", alpha=.2)
a.set_xlim(1, 18900); a.set_ylim(0); a.set_ylabel("reads da organela (n)"); a.legend(frameon=False, loc="lower left", ncol=3)
a.set_title("M. capixaba CQ947: profundidade HiFi (cinza = região controle)")
cor = {"CDS": "#0072B2", "rRNA": "#009E73", "tRNA": "#E69F00", "misc_feature": "#999999"}
for r in R:
    if r["tipo"] not in cor:
        continue
    i, f = int(r["início"]), int(r["fim"])
    y = {"tRNA": 0.0}.get(r["tipo"], 1.0)
    g.add_patch(plt.Rectangle((i, y), f - i + 1, .8, color=cor[r["tipo"]]))
    if r["tipo"] in ("CDS", "rRNA") and f - i > 300:
        g.text((i + f) / 2, y + .4, r["região"], ha="center", va="center", color="white", fontsize=8)
g.set_xlim(1, 18900); g.set_ylim(-.1, 1.9); g.set_yticks([.4, 1.4]); g.set_yticklabels(["tRNA", "genes / RC"]); g.set_xlabel("posição (pb)")
h.hist(S, bins=range(3500, 6600, 100), color="#56B4E9", edgecolor="white")
h.axvline(4150, color="black", ls="--", lw=1); h.text(4160, h.get_ylim()[1] * .9, "montagem (4.150 pb)")
h.set_xlabel("comprimento do trecho entre as posições 14.850 (fim de rrnS) e 100 (antes de trnI), por read (pb)")
h.set_ylabel("reads (n)"); h.set_title(f"Região controle: {len(S)} reads que a atravessam")
plt.tight_layout(); plt.savefig("final/evidencia_reads.png", dpi=150)
print(len(S), min(S), max(S))
