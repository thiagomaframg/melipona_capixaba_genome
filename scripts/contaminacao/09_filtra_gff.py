#!/usr/bin/env python3
"""Cria cópias dos GFFs sem o contig mitocondrial e com cabeçalhos corrigidos.

A partir dos GFFs de assembly_renamed/ (não alterados): retira os registros e a
linha ##sequence-region do contig removido e troca, só nas linhas
##sequence-region, os nomes antigos ptg* pelos novos de
sequence_correspondence.tsv. Todas as outras linhas são copiadas sem mudança.
Saída: contaminacao/montagem_sem_mito/<nome>.sem_mito.gff
"""
import csv
import os

P = os.path.dirname(os.path.abspath(__file__)) + "/../.."
ORIG = f"{P}/assembly_renamed"
SAIDA = f"{P}/contaminacao/montagem_sem_mito"
REMOVER = "unplaced_02010"
GFFS = ["Mcapixaba.interspersed.renamed", "Mcapixaba.satellites.renamed",
        "complete.genomic.renamed"]

with open(f"{ORIG}/sequence_correspondence.tsv") as fh:
    novo_nome = {r["nome_original"]: r["nome_final"] for r in csv.DictReader(fh, delimiter="\t")}

for base in GFFS:
    destino = f"{SAIDA}/{base}.sem_mito.gff"
    registros = cab_fora = renomeados = 0
    with open(f"{ORIG}/{base}.gff", "rb") as ent, open(destino + ".parcial", "wb") as sai:
        for linha in ent:
            if linha.startswith(b"##sequence-region"):
                antigo = linha.split()[1]
                novo = novo_nome.get(antigo.decode(), antigo.decode())
                if novo == REMOVER:
                    cab_fora += 1
                    continue
                if novo.encode() != antigo:
                    linha = linha.replace(antigo, novo.encode(), 1)
                    renomeados += 1
            elif linha.split(b"\t", 1)[0] == REMOVER.encode():
                registros += 1
                continue
            sai.write(linha)
    os.replace(destino + ".parcial", destino)
    print(f"{base}: registros retirados={registros} cabeçalhos retirados={cab_fora} "
          f"cabeçalhos renomeados={renomeados}")
