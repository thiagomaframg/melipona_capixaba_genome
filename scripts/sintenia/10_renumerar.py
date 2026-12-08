#!/usr/bin/env python3
# 10_renumerar.py — renumera os cromossomos por tamanho decrescente
import re
from collections import OrderedDict

AGP_IN  = "mcap_curated.agp"
AGP_OUT = "mcap_renamed.agp"
TAB_OUT = "equivalencia_cromossomos.tsv"
MAP_OUT = "mapa_renomeacao.txt"     # para o seqkit replace

# --- comprimento de cada cromossomo a partir da AGP ---
tam, linhas = OrderedDict(), []
for line in open(AGP_IN):
    f = line.rstrip("\n").split("\t")
    linhas.append(f)
    if f[0].startswith("Chr"):
        tam[f[0]] = max(tam.get(f[0], 0), int(f[2]))

# --- referencia de origem (Chr01 veio de Mquad_scaffold_1, etc.) ---
ref = {c: f"Mquad_scaffold_{int(c[3:])}" for c in tam}

# --- novo nome por tamanho decrescente ---
ordem = sorted(tam, key=lambda c: -tam[c])
novo  = {c: f"Chr{i:02d}" for i, c in enumerate(ordem, 1)}

with open(AGP_OUT, "w") as fh:
    for f in linhas:
        if f[0] in novo: f[0] = novo[f[0]]
        fh.write("\t".join(f) + "\n")

with open(MAP_OUT, "w") as fh:
    for antigo, n in novo.items():
        fh.write(f"{antigo}\t{n}\n")

with open(TAB_OUT, "w") as fh:
    fh.write("cromossomo\ttamanho_Mb\tnome_provisorio\tortologo_M_quadrifasciata\n")
    for c in ordem:
        fh.write(f"{novo[c]}\t{tam[c]/1e6:.2f}\t{c}\t{ref[c]}\n")

print(f"{'novo':8s} {'Mb':>8s}  {'provisorio':12s} {'ortologo':22s}")
for c in ordem:
    print(f"{novo[c]:8s} {tam[c]/1e6:8.2f}  {c:12s} {ref[c]:22s}")
