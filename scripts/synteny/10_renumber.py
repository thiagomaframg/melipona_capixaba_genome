#!/usr/bin/env python3
# 10_renumber.py — renumbers the chromosomes by decreasing size
import re
from collections import OrderedDict

AGP_IN  = "mcap_curated.agp"
AGP_OUT = "mcap_renamed.agp"
TAB_OUT = "equivalencia_cromossomos.tsv"
MAP_OUT = "mapa_renomeacao.txt"     # for seqkit replace

# --- length of each chromosome from the AGP ---
sz, row_lines = OrderedDict(), []
for line in open(AGP_IN):
    f = line.rstrip("\n").split("\t")
    row_lines.append(f)
    if f[0].startswith("Chr"):
        sz[f[0]] = max(sz.get(f[0], 0), int(f[2]))

# --- source reference (Chr01 came from Mquad_scaffold_1, etc.) ---
ref = {c: f"Mquad_scaffold_{int(c[3:])}" for c in sz}

# --- new name by decreasing size ---
sort_order = sorted(sz, key=lambda c: -sz[c])
new_one  = {c: f"Chr{i:02d}" for i, c in enumerate(sort_order, 1)}

with open(AGP_OUT, "w") as fh:
    for f in row_lines:
        if f[0] in new_one: f[0] = new_one[f[0]]
        fh.write("\t".join(f) + "\n")

with open(MAP_OUT, "w") as fh:
    for old_one, n in new_one.items():
        fh.write(f"{old_one}\t{n}\n")

with open(TAB_OUT, "w") as fh:
    fh.write("chromosome\tsize_Mb\tprovisional_name\tM_quadrifasciata_ortholog\n")
    for c in sort_order:
        fh.write(f"{new_one[c]}\t{sz[c]/1e6:.2f}\t{c}\t{ref[c]}\n")

print(f"{'new':8s} {'Mb':>8s}  {'provisional':12s} {'ortholog':22s}")
for c in sort_order:
    print(f"{new_one[c]:8s} {sz[c]/1e6:8.2f}  {c:12s} {ref[c]:22s}")
