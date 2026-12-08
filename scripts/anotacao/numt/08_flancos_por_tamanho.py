#!/usr/bin/env python3
"""Vizinhança imediata (500 pb) dos loci mitocondriais, por classe de tamanho,
e posição no mtDNA dos loci vizinhos a McapSat02.
Uso: python3 -I -B scripts/08_flancos_por_tamanho.py
"""
import os
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_intervalos import total, intersect, subtract, read_bed, read_rm_out, group

C = "/home/thiagomafra/projetos/asf/capixaba"
R = f"{C}/anotacao/repeats/Mcapixaba_repeat_annotation"
O = f"{C}/anotacao/repeats/numt_revisao"
FAI = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(f"{R}/Mcapixaba.fasta.fai")}
sat = read_rm_out(f"{R}/Mcapixaba.satellites.out")
S1 = group(sat, lambda r: r[4].startswith("Satellite/McapSat01"))
S2 = group(sat, lambda r: r[4] == "Satellite/McapSat02")
mito = read_bed(f"{O}/01_busca/mito_regioes.bed")
loci = read_bed(f"{O}/01_busca/mito_loci_gap2kb.bed")
hs = defaultdict(list)
with open(f"{O}/01_busca/genoma.vs_mito.tsv") as fh:
    for l in fh:
        f = l.split("\t")
        if f[1].startswith("Mcap") and float(f[2]) >= 80 and int(f[3]) >= 50:
            a, b = sorted((int(f[6]), int(f[7])))
            c, d = sorted((int(f[8]), int(f[9])))
            hs[f[0]].append((a - 1, b, c, d))

classes = [(0, 500, "<500 pb"), (500, 1000, "500-999"), (1000, 5000, "1-5 kb"),
           (5000, 15000, "5-15 kb"), (15000, 10**9, ">=15 kb")]
agg = defaultdict(Counter)
mtpos = defaultdict(Counter)
for c, iv in loci.items():
    for s, e in iv:
        lab = next(l for lo, hi, l in classes if lo <= e - s < hi)
        nb = []
        for a, b in ((s - 500, s), (e, e + 500)):
            if a < 0 or b > FAI[c]:
                agg[lab]["ponta da sequência"] += 1
                continue
            w = {c: [(a, b)]}
            v = {"McapSat01": total(intersect(w, {c: S1.get(c, [])})),
                 "McapSat02": total(intersect(w, {c: S2.get(c, [])}))}
            top = max(v, key=v.get)
            k = top if v[top] > 250 else "outro/misto"
            agg[lab][k] += 1
            nb.append(k)
        if "McapSat02" in nb:
            h = [x for x in hs.get(c, []) if x[0] < e and x[1] > s]
            if h:
                mtpos[lab][(min(x[2] for x in h) // 500 * 500, -(-max(x[3] for x in h) // 500) * 500)] += 1
keys = ["McapSat01", "McapSat02", "outro/misto", "ponta da sequência"]
out = ["classe\t" + "\t".join(keys)]
for lo, hi, lab in classes:
    out.append(lab + "\t" + "\t".join(str(agg[lab][k]) for k in keys))
out.append("\nloci com flanco McapSat02: intervalo no mtDNA (bins 500 pb) mais frequente")
for lo, hi, lab in classes:
    for k, v in mtpos[lab].most_common(4):
        out.append(f"{lab}\tmt {k[0]}-{k[1]}\t{v} de {sum(mtpos[lab].values())}")
txt = "\n".join(out) + "\n"
print(txt)
with open(f"{O}/03_tabelas/T26_flancos_por_tamanho.tsv", "w") as fh:
    fh.write(txt)
