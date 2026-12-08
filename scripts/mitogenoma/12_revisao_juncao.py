#!/usr/bin/env python3
"""Revisão de trnL1 e nad1 na v1: (1) hastes de trnL1 com 62 e 69 nt; (2) inícios possíveis de nad1; (3) o que o
RNA-seq (07_revisao_trnL1_nad1/v1.rna.bam, MAPQ>=20) mostra nas junções rrnL|trnL1 e trnL1|nad1 (fita -).
Saída: 07_revisao_trnL1_nad1/juncao.txt
Uso: ~/bin/anaconda3/envs/paqman/bin/python -I -B scripts/12_revisao_juncao.py
"""
import collections
import re
import subprocess
from pathlib import Path

from Bio import SeqIO
from Bio.SeqFeature import FeatureLocation

W = Path.home() / "projetos/asf/capixaba/montagem/mitogenoma_organela_CQ947"
O = W / "07_revisao_trnL1_nad1"
ST = Path.home() / "bin/anaconda3/envs/busco/bin/samtools"
rec = SeqIO.read(W / "final/Mcapixaba_CQ947_mitogenoma_v1.gb", "genbank")
G = str(rec.seq).upper()
PAR = {"AT", "TA", "GC", "CG", "GT", "TG"}
rel = []


def diz(*a):
    rel.append(" ".join(map(str, a)))
    print(*a)


diz("== trnL1 (fita -, 5' em 12705): pares W-C ou G-U por haste")
for n in (62, 69):
    t = str(FeatureLocation(12705 - n, 12705, -1).extract(rec.seq)).upper()
    hastes = [("aceptor", 1, n - 1 if n == 69 else 61, 7)] + (
        [("D", 10, 21, 4), ("anticodon", 23, 39, 5), ("T", 45, 61, 5)] if n == 69 else [])
    v = [f"{h} {sum(t[i - 1 + k] + t[j - 1 - k] in PAR for k in range(m))}/{m}" for h, i, j, m in hastes]
    diz(f"{12706 - n}..12705 ({n} nt): {', '.join(v)}; anticódon {t[29:32]}\n   {t}")
diz("== nad1 (fita -, ponta 3' em 11710): inícios possíveis")
for fim in (12642, 12639, 12636, 12633):
    s = FeatureLocation(11709, fim, -1).extract(rec.seq)
    p = str(s.translate(table=5))
    diz(f"11710..{fim}: {len(s)} nt, início {s[:3]}, {len(p) - 1} aa, paradas {p.count('*')}, N-terminal {p[:10]}; "
        f"sobreposição com trnL1 de 69 nt: {max(0, fim - 12636)} pb")

r = subprocess.run([str(ST), "view", "-F", "0x904", "-q", "20", str(O / "v1.rna.bam"), "Mcap_CQ947_mt:12600-12740"],
                   capture_output=True, text=True, check=True).stdout
prof, ini, fimc = collections.Counter(), collections.Counter(), collections.Counter()
E, D = collections.defaultdict(list), collections.defaultdict(list)
for line in r.splitlines():
    f = line.split("\t", 11)
    pos, s = int(f[3]), f[9]
    c = [(int(x), y) for x, y in re.findall(r"(\d+)([MIDS])", f[5])]
    fim = pos + sum(x for x, y in c if y in "MD") - 1
    for i in range(pos, fim + 1):
        prof[i] += 1
    if c[0][1] != "S":
        ini[pos] += 1
    elif c[0][0] >= 3:
        E[pos].append(s[:c[0][0]])
    if c[-1][1] != "S":
        fimc[fim] += 1
    elif c[-1][0] >= 3:
        D[fim].append(s[-c[-1][0]:])
polit = lambda q: q.count("T") >= 0.9 * len(q)
diz("== RNA-seq: pos, base, profundidade, alinhamentos que começam/terminam ali sem corte; cortes à esquerda (e quantos "
    "são poli-T = poli-A de transcrito da fita -; quantos terminam em TGG = CCA de tRNA) e à direita")
diz("pos\tbase\tprof\tini\tfim\tcorte_E\tpoliT_E\tTGG_E\tcorte_D")
for i in list(range(12625, 12649)) + list(range(12696, 12719)):
    diz(f"{i}\t{G[i - 1]}\t{prof[i]}\t{ini[i]}\t{fimc[i]}\t{len(E[i])}\t{sum(map(polit, E[i]))}\t"
        f"{sum(q.endswith('TGG') for q in E[i])}\t{len(D[i])}")
diz("== sequências cortadas mais comuns (posições com >=5 cortes entre 12625 e 12718)")
for rot, d, corta in (("esquerda", E, lambda q: q[-14:]), ("direita", D, lambda q: q[:14])):
    for i in sorted(d):
        if 12625 <= i <= 12718 and len(d[i]) >= 5:
            diz(f"{rot} {i}: {collections.Counter(map(corta, d[i])).most_common(4)}")
(O / "juncao.txt").write_text("\n".join(rel) + "\n")
print("12 revisao juncao ok")
