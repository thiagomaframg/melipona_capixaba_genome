#!/usr/bin/env python3
"""Describes the amplified mitochondrial unit: arrangement of the mtDNA stretches in the
genomic copies (Chr + unplaced) and the immediately adjacent satellite.

Uses the HSPs against the M. capixaba mtDNA (id>=80, >=300 bp).
Usage: python3 -I -B scripts/07_amplified_unit.py
"""
import os
import sys
from collections import Counter, defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_intervals import merge, read_rm_out

C = "/home/thiagomafra/projetos/asf/capixaba"
R = f"{C}/anotacao/repeats/Mcapixaba_repeat_annotation"
O = f"{C}/anotacao/repeats/numt_revisao"

h = defaultdict(list)
with open(f"{O}/01_busca/genoma.vs_mito.tsv") as fh:
    for l in fh:
        f = l.split("\t")
        if not f[1].startswith("Mcap") or float(f[2]) < 80 or int(f[3]) < 300:
            continue
        a, b, c, d = int(f[6]) - 1, int(f[7]), int(f[8]), int(f[9])
        h[f[0]].append((a, b, c, d))

sig = Counter()
ex = {}
nloc = 0
for s, lst in h.items():
    lst.sort(key=lambda x: (x[0], -x[1]))
    keep = []
    for x in lst:
        if keep and x[1] <= keep[-1][1] + 100:
            continue
        keep.append(x)
    loci = []
    for x in keep:
        if loci and x[0] - loci[-1][-1][1] <= 2000:
            loci[-1].append(x)
        else:
            loci.append([x])
    for lo in loci:
        if lo[-1][1] - lo[0][0] < 15000:
            continue
        nloc += 1
        seg = [(x[2], x[3]) for x in lo]
        # canonical form: independent of locus strand
        fwd = tuple(("+" if c <= d else "-", round(min(c, d) / 500) * 500, round(max(c, d) / 500) * 500)
                    for c, d in seg)
        rev = tuple(("-" if st == "+" else "+", lo_, hi) for st, lo_, hi in reversed(fwd))
        k = min(fwd, rev)
        sig[k] += 1
        ex.setdefault(k, (s, lo[0][0] + 1, lo[-1][1]))
out = [f"loci >=15 kb assessed: {nloc}; distinct arrangements (coordinates in 500 bp bins): {len(sig)}",
       "n\tpct\tarrangement (strand:mt_start-mt_end, in locus order)\texample"]
for k, v in sig.most_common(12):
    out.append(f"{v}\t{100*v/nloc:.1f}\t" + " | ".join(f"{a}:{b}-{c}" for a, b, c in k)
               + f"\t{ex[k][0]}:{ex[k][1]}-{ex[k][2]}")
txt = "\n".join(out) + "\n"
print(txt)
with open(f"{O}/03_tabelas/T25_arranjo_unidade.txt", "w") as fh:
    fh.write(txt)
