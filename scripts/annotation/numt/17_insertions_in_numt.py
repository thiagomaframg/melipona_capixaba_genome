#!/usr/bin/env python3
"""Transposable elements inserted INSIDE nuclear mitochondrial copies: for each annotation
(non-mitochondrial family) in the assembly, checks whether there are mtDNA alignments
(organelle CQ947, id>=80, >=300 bp) ending/starting <=30 bp from each side and whether
both sides are contiguous in the mtDNA (same strand, jump <=100 bp = simple insertion).
Usage: python3 -I -B scripts/17_insertions_in_numt.py
"""
import os
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_intervals import read_rm_out, MITO_FAMS

C = "/home/thiagomafra/projetos/asf/capixaba"
R = f"{C}/anotacao/repeats/Mcapixaba_repeat_annotation"
O = f"{C}/anotacao/repeats/numt_revisao"
inter = read_rm_out(f"{R}/Mcapixaba.interspersed.out")
hs = defaultdict(list)
with open(f"{O}/01_busca/genoma.vs_mito.tsv") as fh:
    for l in fh:
        f = l.split("\t")
        if f[1].startswith("Mcap") and float(f[2]) >= 80 and int(f[3]) >= 300:
            a, b, c, d = int(f[6]) - 1, int(f[7]), int(f[8]), int(f[9])
            hs[f[0]].append((a, b, c, d))
fams = {r[3] for r in inter if r[3] not in MITO_FAMS and (r[4] == "Unknown" or "/" in r[4])}
byfam = defaultdict(list)
for r in inter:
    if r[3] in fams:
        byfam[(r[3], r[4])].append((r[0], r[1], r[2]))
out = []
for (fam, cls), iv in byfam.items():
    both = simple = 0
    pos = Counter()
    for c, s, e in iv:
        left = [h for h in hs.get(c, []) if abs(h[1] - s) <= 30 and h[0] < s]
        right = [h for h in hs.get(c, []) if abs(h[0] - e) <= 30 and h[1] > e]
        if not (left and right):
            continue
        both += 1
        x, y = max(left, key=lambda h: h[1] - h[0]), max(right, key=lambda h: h[1] - h[0])
        sx, sy = x[3] >= x[2], y[3] >= y[2]
        if sx == sy and abs(y[2] - x[3]) <= 100:
            simple += 1
            pos[int(round((x[3] + y[2]) / 2, -2))] += 1
    if both >= 10:
        lens = sorted(e - s for c, s, e in iv)
        out.append((fam, cls, len(iv), lens[len(lens) // 2], both, simple,
                    "; ".join(f"{p}:{n}" for p, n in pos.most_common(4))))
out.sort(key=lambda r: -r[4])
txt = ("family\tclass_name\tannotations\tmedian_length\twith_mtDNA_on_both_sides\t"
       "simple_insertion\tposition_in_mtDNA(bin 100 bp):n\n")
txt += "".join("\t".join(map(str, r)) + "\n" for r in out)
print(txt)
open(f"{O}/03_tabelas/T31_insercoes_em_NUMT.tsv", "w").write(txt)
