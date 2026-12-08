#!/usr/bin/env python3
"""Review of trnL1 and nad1 in v1: (1) trnL1 stems with 62 and 69 nt; (2) possible nad1 starts; (3) what the
RNA-seq (07_revisao_trnL1_nad1/v1.rna.bam, MAPQ>=20) shows at the rrnL|trnL1 and trnL1|nad1 junctions (- strand).
Output: 07_revisao_trnL1_nad1/juncao.txt
Usage: ~/bin/anaconda3/envs/paqman/bin/python -I -B scripts/12_junction_review.py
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


def says(*a):
    rel.append(" ".join(map(str, a)))
    print(*a)


says("== trnL1 (- strand, 5' at 12705): W-C or G-U pairs per stem")
for n in (62, 69):
    t = str(FeatureLocation(12705 - n, 12705, -1).extract(rec.seq)).upper()
    stems = [("aceptor", 1, n - 1 if n == 69 else 61, 7)] + (
        [("D", 10, 21, 4), ("anticodon", 23, 39, 5), ("T", 45, 61, 5)] if n == 69 else [])
    v = [f"{h} {sum(t[i - 1 + k] + t[j - 1 - k] in PAR for k in range(m))}/{m}" for h, i, j, m in stems]
    says(f"{12706 - n}..12705 ({n} nt): {', '.join(v)}; anticodon {t[29:32]}\n   {t}")
says("== nad1 (- strand, 3' end at 11710): possible starts")
for end_pos in (12642, 12639, 12636, 12633):
    s = FeatureLocation(11709, end_pos, -1).extract(rec.seq)
    p = str(s.translate(table=5))
    says(f"11710..{end_pos}: {len(s)} nt, start {s[:3]}, {len(p) - 1} aa, stops {p.count('*')}, N-terminus {p[:10]}; "
        f"overlap with the 69 nt trnL1: {max(0, end_pos - 12636)} bp")

r = subprocess.run([str(ST), "view", "-F", "0x904", "-q", "20", str(O / "v1.rna.bam"), "Mcap_CQ947_mt:12600-12740"],
                   capture_output=True, text=True, check=True).stdout
prof, start_pos, cut_end = collections.Counter(), collections.Counter(), collections.Counter()
E, D = collections.defaultdict(list), collections.defaultdict(list)
for line in r.splitlines():
    f = line.split("\t", 11)
    pos, s = int(f[3]), f[9]
    c = [(int(x), y) for x, y in re.findall(r"(\d+)([MIDS])", f[5])]
    end_pos = pos + sum(x for x, y in c if y in "MD") - 1
    for i in range(pos, end_pos + 1):
        prof[i] += 1
    if c[0][1] != "S":
        start_pos[pos] += 1
    elif c[0][0] >= 3:
        E[pos].append(s[:c[0][0]])
    if c[-1][1] != "S":
        cut_end[end_pos] += 1
    elif c[-1][0] >= 3:
        D[end_pos].append(s[-c[-1][0]:])
polit = lambda q: q.count("T") >= 0.9 * len(q)
says("== RNA-seq: pos, base, depth, alignments starting/ending there without clipping; left clips (and how many "
    "are poly-T = poly-A of a - strand transcript; how many end in TGG = tRNA CCA) and right clips")
says("pos\tbase\tprof\tstart_pos\tend_pos\tcorte_E\tpoliT_E\tTGG_E\tcorte_D")
for i in list(range(12625, 12649)) + list(range(12696, 12719)):
    says(f"{i}\t{G[i - 1]}\t{prof[i]}\t{start_pos[i]}\t{cut_end[i]}\t{len(E[i])}\t{sum(map(polit, E[i]))}\t"
        f"{sum(q.endswith('TGG') for q in E[i])}\t{len(D[i])}")
says("== most common clipped sequences (positions with >=5 clips between 12625 and 12718)")
for rot, d, cut_it in (("left_end", E, lambda q: q[-14:]), ("right_side", D, lambda q: q[:14])):
    for i in sorted(d):
        if 12625 <= i <= 12718 and len(d[i]) >= 5:
            says(f"{rot} {i}: {collections.Counter(map(cut_it, d[i])).most_common(4)}")
(O / "juncao.txt").write_text("\n".join(rel) + "\n")
print("12 junction review ok")
