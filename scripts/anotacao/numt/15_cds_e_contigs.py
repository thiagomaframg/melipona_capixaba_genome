#!/usr/bin/env python3
"""(a) Genes codificadores cujo CDS se sobrepõe a sequência de origem mitocondrial;
(b) sequências da montagem em que >=50% do comprimento é similar ao mtDNA, com a
identidade média contra a organela (CQ947).

Entrada: 01_busca/mito_regioes.bed e genoma.vs_mito.tsv; GFF do EGAPx.
Uso    : python3 -I -B scripts/15_cds_e_contigs.py
"""
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_intervalos import merge, total, intersect, read_bed

C = "/home/thiagomafra/projetos/asf/capixaba"
R = f"{C}/anotacao/repeats/Mcapixaba_repeat_annotation"
O = f"{C}/anotacao/repeats/numt_revisao"
GFF = f"{C}/anotacao/egapx/out_Mcapixaba_final_egapx_rnaseq/complete.genomic.gff"
T = f"{O}/03_tabelas"
FAI = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(f"{R}/Mcapixaba.fasta.fai")}
MITO = read_bed(f"{O}/01_busca/mito_regioes.bed")

att = lambda s: dict(x.split("=", 1) for x in s.split(";") if "=" in x)
coding, cds, prod = set(), defaultdict(list), {}
parent = {}
with open(GFF) as fh:
    for l in fh:
        if l.startswith("#"):
            continue
        f = l.rstrip("\n").split("\t")
        if len(f) < 9:
            continue
        a = att(f[8])
        if f[2] == "gene" and a.get("gene_biotype") == "protein_coding":
            coding.add(a["ID"])
        elif f[2] in ("mRNA", "transcript"):
            parent[a["ID"]] = a.get("Parent")
        elif f[2] == "CDS":
            g = parent.get(a.get("Parent"))
            if g in coding:
                cds[(g, f[0])].append((int(f[3]) - 1, int(f[4])))
                prod[g] = a.get("product", "")

rows = []
for (g, c), iv in cds.items():
    u = merge({c: iv})
    n, ov = total(u), total(intersect(u, MITO))
    if ov:
        rows.append((g, c, n, ov, f"{100*ov/n:.1f}", prod[g]))
rows.sort(key=lambda r: -float(r[4]))
with open(f"{T}/T23_genes_CDS_x_mito.tsv", "w") as fh:
    fh.write("gene\tseq\tCDS_bp\tCDS_bp_mito\tpct\tproduto\n")
    for r in rows:
        fh.write("\t".join(map(str, r)) + "\n")
print(f"genes codificadores: {len(coding)}; com CDS sobre mito: {len(rows)}; "
      f">=50%: {sum(float(r[4]) >= 50 for r in rows)}; >=10%: {sum(float(r[4]) >= 10 for r in rows)}")
for r in rows[:8]:
    print(*r, sep="\t")

# identidade por base (melhor HSP contra a organela) nas sequências com >=50% mito
sel = {c for c, iv in MITO.items() if sum(e - s for s, e in iv) >= 0.5 * FAI[c]}
hs = defaultdict(list)
with open(f"{O}/01_busca/genoma.vs_mito.tsv") as fh:
    for l in fh:
        f = l.split("\t")
        if f[0] in sel and f[1].startswith("Mcap") and float(f[2]) >= 80 and int(f[3]) >= 50:
            a, b = sorted((int(f[6]), int(f[7])))
            hs[f[0]].append((float(f[2]), a - 1, b))
out = ["seq\tcomprimento\tpct_mito\tbp_alinhados_organela\tident_media_pct\tpct_bases_ident>=99"]
for c in sorted(sel, key=lambda c: -sum(e - s for s, e in MITO[c]) / FAI[c]):
    best = {}
    for pid, a, b in sorted(hs[c]):
        for i in range(a, b):
            best[i] = pid
    v = list(best.values())
    out.append(f"{c}\t{FAI[c]}\t{100*sum(e-s for s, e in MITO[c])/FAI[c]:.1f}\t{len(v)}\t"
               f"{sum(v)/len(v):.2f}\t{100*sum(x >= 99 for x in v)/len(v):.1f}")
txt = "\n".join(out) + "\n"
print(txt)
open(f"{T}/T24_sequencias_maioria_mito.tsv", "w").write(txt)
