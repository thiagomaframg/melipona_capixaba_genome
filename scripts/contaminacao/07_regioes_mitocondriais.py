#!/usr/bin/env python3
"""Reúne em blocos os trechos do assembly com hit em registros mitocondriais.

Usa todos os hits (não só o melhor) cujo título contenha "mitochondrion", dos
lotes já concluídos. Blocos separados por até JUNTAR pb são unidos.
Saída: blastn_core_nt/analise/blocos_mitocondriais.tsv (coordenadas 1-based).
"""
import glob
import os
from collections import defaultdict

BLAST = os.path.dirname(os.path.abspath(__file__)) + "/../blastn_core_nt"
JUNTAR = 200

comp = {}
with open(f"{BLAST}/sequencias.tsv") as fh:
    next(fh)
    for linha in fh:
        c = linha.split("\t")
        comp[c[0]] = int(c[1])

iv = defaultdict(list)
for arq in sorted(glob.glob(f"{BLAST}/hits/lote_*.tsv")):
    with open(arq) as fh:
        for linha in fh:
            c = linha.rstrip("\n").split("\t")
            if "mitochondrion" not in c[14].lower():
                continue
            seq, coord = c[0].rsplit(":", 1)
            d = int(coord.split("-")[0]) - 1
            a, b = sorted((int(c[4]), int(c[5])))
            iv[seq].append((a + d, b + d, float(c[8]), int(c[9])))

with open(f"{BLAST}/analise/blocos_mitocondriais.tsv", "w") as out:
    out.write("sequencia\tcomprimento\tinicio\tfim\ttamanho\tidentidade_max_no_maior_alinhamento\n")
    for seq in sorted(iv):
        blocos = []
        for a, b, pid, aln in sorted(iv[seq]):
            if blocos and a - blocos[-1][1] <= JUNTAR:
                blocos[-1][1] = max(blocos[-1][1], b)
                blocos[-1][2] = max(blocos[-1][2], (aln, pid))
            else:
                blocos.append([a, b, (aln, pid)])
        for a, b, (_, pid) in blocos:
            out.write(f"{seq}\t{comp[seq]}\t{a}\t{b}\t{b - a + 1}\t{pid}\n")
