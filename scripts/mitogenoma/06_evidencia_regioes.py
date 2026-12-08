"""Evidência de reads por região anotada (genes, intergênicas >=20 pb e região controle).
Uso: 06_evidencia_regioes.py anotado.gb prefixo_pileup saida.tsv
prefixo_pileup = saída de 02_classificar_e_mapear.sh (usa .organela.bam, .por_posicao.tsv, .variantes.tsv)."""
import csv
import sys
import numpy as np
import pysam
from Bio import SeqIO

rec = SeqIO.read(sys.argv[1], "genbank")
pre = sys.argv[2]
L = len(rec)
P = list(csv.DictReader(open(pre + ".por_posicao.tsv"), delimiter="\t"))
assert len(P) == L, "pileup e GenBank têm comprimentos diferentes"
depth = np.array([int(p["prof"]) for p in P])
fwd = np.array([int(p["prof_fwd"]) for p in P])
agree = np.array([int(p[p["ref"]]) for p in P])
V = list(csv.DictReader(open(pre + ".variantes.tsv"), delimiter="\t"))
aln = [(a.reference_start, a.reference_end) for a in pysam.AlignmentFile(pre + ".organela.bam")
       if not (a.is_unmapped or a.is_secondary)]
regs, covered = [], np.zeros(L, bool)
for f in rec.features:
    if f.type in ("source", "gene"):
        continue
    for part in f.location.parts:
        a, b = int(part.start), int(part.end)
        name = f.qualifiers.get("gene", f.qualifiers.get("product", f.qualifiers.get("note", [f.type])))[0]
        regs.append((name if f.type != "misc_feature" else "região controle", f.type, a, b))
        covered[a:b] = True
i = 0
while i < L:
    if not covered[i]:
        j = i
        while j < L and not covered[j]:
            j += 1
        if j - i >= 20:
            regs.append(("intergênica", "-", i, j))
        i = j
    else:
        i += 1
with open(sys.argv[3], "w") as o:
    print("região tipo início fim pb prof_min prof_mediana frac_fwd reads_cobrindo_inteira concordancia_media concordancia_min SNV>=3% indel>=10% posicoes_com_maioria_diferente".replace(" ", "\t"), file=o)
    for name, t, a, b in sorted(regs, key=lambda r: r[2]):
        d = depth[a:b]; fr = agree[a:b] / np.maximum(d, 1)
        # reads que cobrem a região inteira com >=50 pb de folga de cada lado (coordenadas x3)
        n = sum(any(s <= a + k * L - 50 and e >= b + k * L + 50 for k in (0, 1, 2)) for s, e in aln)
        v = [x for x in V if a < int(x["pos"]) <= b]
        print(name, t, a + 1, b, b - a, d.min(), int(np.median(d)), f"{fwd[a:b].sum()/max(d.sum(),1):.2f}", n,
              f"{fr.mean():.4f}", f"{fr.min():.3f}", sum(x["tipo"] == "SNV" for x in v),
              sum(x["tipo"] != "SNV" for x in v), int((fr < 0.5).sum()), sep="\t", file=o)
