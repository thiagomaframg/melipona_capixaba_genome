#!/usr/bin/env python3
"""Corrobora as regiões com melhor hit fora de Hymenoptera.

Para cada região de analise/regioes_nao_himenopteros.tsv: profundidade HiFi,
reads primários que a atravessam com FLANCO pb de cada lado (todos e MAPQ>=20)
e fração coberta por repetições intercaladas do próprio genoma.
Saída: analise/corroboracao_regioes.tsv
"""
import csv
import os
import re
import subprocess

P = os.path.dirname(os.path.abspath(__file__)) + "/../.."
A = f"{P}/contaminacao/blastn_core_nt/analise"
S = "/opt/apps/GeneMark-ETP/tools/samtools"
BAM = f"{P}/blobtools/hifi_vs_mcap_final.sorted.bam"
FLANCO = 1000


def tab(caminho):
    with open(caminho) as fh:
        return list(csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE))


def sam(*args):
    return subprocess.run([S, *args], capture_output=True, text=True, check=True).stdout.splitlines()


orig = {r["nome_final"]: r["nome_original"]
        for r in tab(f"{P}/assembly_renamed/sequence_correspondence.tsv")}
rep = {}
with open(f"{P}/assembly_renamed/Mcapixaba.interspersed.renamed.gff") as fh:
    for linha in fh:
        if not linha.startswith("#"):
            c = linha.rstrip("\n").split("\t")
            rep.setdefault(c[0], []).append((int(c[3]), int(c[4])))
media = {}

campos = ["sequencia", "inicio", "fim", "grupo", "bp_atribuidas", "identidade", "especie",
          "prof_trecho", "prof_sequencia", "reads_atravessam", "reads_atravessam_mapq20",
          "pct_repeticao", "titulo"]
with open(f"{A}/corroboracao_regioes.tsv", "w") as out:
    out.write("\t".join(campos) + "\n")
    for r in tab(f"{A}/regioes_nao_himenopteros.tsv"):
        s, a, b, n = r["sequencia"], int(r["inicio"]), int(r["fim"]), int(r["comprimento"])
        o = orig.get(s, s)
        if s not in media:
            media[s] = sam("coverage", "-r", o, BAM)[1].split("\t")[6]
        prof = sam("coverage", "-r", f"{o}:{a}-{b}", BAM)[1].split("\t")[6]
        esq, dir_ = max(1, a - FLANCO), min(n, b + FLANCO)
        todos = bons = 0
        for linha in sam("view", "-F", "0x904", BAM, f"{o}:{a}-{b}"):
            c = linha.split("\t", 6)
            ini = int(c[3])
            fim = ini - 1 + sum(int(x) for x, op in re.findall(r"(\d+)([MIDNSHP=X])", c[5])
                                if op in "MDN=X")
            if ini <= esq and fim >= dir_:
                todos += 1
                bons += int(c[4]) >= 20
        cob, p = 0, a
        for x, y in sorted(rep.get(s, [])):
            x, y = max(x, p), min(y, b)
            if y >= x:
                cob += y - x + 1
                p = y + 1
        out.write("\t".join(map(str, [s, a, b, r["grupo"], r["bp_atribuidas"], r["identidade"],
                  r["especie"], prof, media[s], todos, bons, round(100 * cob / (b - a + 1)),
                  r["titulo"]])) + "\n")
