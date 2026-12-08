#!/usr/bin/env python3
"""Confere a descrição de Métodos "Reclassification of intra-array structure".

(1) reproduz o que 10_intersticios.sh + 13_reclassificacao_exata.sh fazem;
(2) aplica literalmente o texto do manuscrito (arrays = bedtools merge -d 0 das
    anotações McapSat);
(3) análise exploratória: o que existe nas lacunas de arrays de McapSat01, que a
    definição baseada em TRF (período 395 pb) não examina.
Uso: python3 -I -B scripts/10_conferir_metodo_intraarray.py
"""
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_intervalos import (merge, total, union, intersect, subtract,
                            read_bed, read_rm_out, group, MITO5, MITO_FAMS)

C = "/home/thiagomafra/projetos/asf/capixaba"
R = f"{C}/anotacao/repeats/Mcapixaba_repeat_annotation"
A = f"{R}/trf_satellite_validation_final"
T = f"{C}/anotacao/repeats/numt_revisao/03_tabelas"

sat = read_rm_out(f"{R}/Mcapixaba.satellites.out")
inter = read_rm_out(f"{R}/Mcapixaba.interspersed.out")
S1 = group(sat, lambda r: r[4].startswith("Satellite/McapSat01"))
S2 = group(sat, lambda r: r[4] == "Satellite/McapSat02")
SATU = union(S1, S2)
P395 = read_bed(f"{A}/07_revisao/period395.merged.bed")
INT = subtract(P395, SATU)
INT_used = read_bed(f"{A}/10_intersticios/intersticios.bed")
fam = defaultdict(lambda: defaultdict(list))
cls = {}
for c, s, e, f, k in inter:
    fam[f][c].append((s, e))
    cls[f] = k
fam = {f: merge(d) for f, d in fam.items()}

n = lambda d: sum(len(v) for v in d.values())
print("== 1. Definição efetivamente usada pelos scripts ==")
print(f"arrays TRF período 395 (merge): {n(P395)} intervalos, {total(P395)} bp")
print(f"interstícios (arrays 395 - McapSat01/02), recalculado: {n(INT)} intervalos, {total(INT)} bp")
print(f"interstícios salvos por 10_intersticios.sh: {total(INT_used)} bp; "
      f"diferença simétrica = {total(subtract(INT, INT_used)) + total(subtract(INT_used, INT))} bp")
with open(f"{A}/10_intersticios/intersticios.bed") as fh:
    L = sorted(int(f[2]) - int(f[1]) for f in (l.split("\t") for l in fh))
m = len(L)
print(f"lacunas no arquivo: n={m}; Q1={L[m//4]}; mediana={L[m//2]}; Q3={L[3*m//4]}; máx={L[-1]}")

over, conf = [], []
for f, d in fam.items():
    hit = total(intersect(d, INT_used))
    if hit:
        tot = total(d)
        over.append((f, cls[f], tot, hit, 100 * hit / tot))
        if 100 * hit / tot >= 90:
            conf.append(f)
RC = union(*[intersect(fam[f], INT_used) for f in conf])
outside = union(*[subtract(fam[f], INT_used) for f in conf])
print(f"famílias com sobreposição nos interstícios: {len(over)}; confinadas >=90%: {len(conf)}")
print(f"bp reclassificados (pegada das confinadas DENTRO dos interstícios): {total(RC)}")
print(f"pegada das confinadas FORA dos interstícios (permanece como interspersa): {total(outside)} bp")
print(f"famílias mitocondriais entre as que sobrepõem: "
      f"{[(r[0], r[3], round(r[4], 3)) for r in over if r[0] in MITO_FAMS]}")
with open(f"{T}/T12_confinamento_todas_familias.tsv", "w") as fh:
    fh.write("familia\tclasse\tpegada_bp\tbp_em_intersticios\tconfinamento_pct\tmitocondrial\n")
    for r in sorted(over, key=lambda r: -r[4]):
        fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]:.2f}\t{'sim' if r[0] in MITO_FAMS else 'nao'}\n")

print("\n== 2. Texto do manuscrito aplicado literalmente (merge -d 0 das anotações McapSat) ==")
res = sorted(((100 * total(intersect(d, SATU)) / total(d), f, total(d)) for f, d in fam.items()
              if cls[f] not in ("Simple_repeat", "Low_complexity")), reverse=True)
big = [r for r in res if r[2] >= 1000]
print(f"famílias de novo com confinamento >=90%: {sum(1 for r in res if r[0] >= 90)} "
      f"(com pegada >=1 kb: {sum(1 for r in big if r[0] >= 90)})")
print(f"maior confinamento entre famílias com pegada >=1 kb: {big[0]}")
allf = union(*[fam[f] for f in fam])
print(f"toda a 2a rodada dentro desses arrays: {total(intersect(allf, SATU))} de {total(allf)} bp")
c65 = [100 * total(intersect(fam[f], SATU)) / total(fam[f]) for f in conf]
print(f"as 65 famílias reclassificadas, sob o texto literal: confinamento máximo = {max(c65):.2f}%")

print("\n== 3. Arrays de McapSat01 ==")
print(f"McapSat01 total: {total(S1)} bp; dentro de arrays TRF 395: {total(intersect(S1, P395))} bp "
      f"({100*total(intersect(S1, P395))/total(S1):.3f}%)")
rows = []
for gap in (100, 500, 1000, 5000, 25000):
    arr = merge(S1, gap=gap)
    holes = subtract(subtract(arr, SATU), INT_used)
    conf1, mito_pct = [], []
    for f, d in fam.items():
        if cls[f] in ("Simple_repeat", "Low_complexity"):
            continue
        p = 100 * total(intersect(d, holes)) / total(d)
        if f in MITO_FAMS:
            if f not in MITO5:
                continue
            mito_pct.append(p)
        elif p >= 90 and f not in conf:
            conf1.append(f)
    bp = total(union(*[intersect(fam[f], holes) for f in conf1])) if conf1 else 0
    mbp = total(union(*[intersect(fam[f], holes) for f in MITO5]))
    rows.append((gap, total(holes), len(conf1), bp, f"{min(mito_pct):.1f}-{max(mito_pct):.1f}", mbp))
hdr = ["lacuna_max_entre_anotacoes_bp", "bp_em_lacunas_McapSat01",
       "familias_nao_mito_>=90pct", "bp_dessas_familias_nas_lacunas",
       "confinamento_das_5_mito_pct", "bp_das_5_mito_nas_lacunas"]
with open(f"{T}/T13_lacunas_McapSat01_exploratorio.tsv", "w") as fh:
    fh.write("\t".join(hdr) + "\n")
    for r in rows:
        fh.write("\t".join(map(str, r)) + "\n")
print("\t".join(hdr))
for r in rows:
    print("\t".join(map(str, r)))
