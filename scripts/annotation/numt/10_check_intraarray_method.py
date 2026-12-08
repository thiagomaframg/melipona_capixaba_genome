#!/usr/bin/env python3
"""Checks the Methods description "Reclassification of intra-array structure".

(1) reproduces what 10_interstices.sh + 13_exact_reclassification.sh do;
(2) applies the manuscript text literally (arrays = bedtools merge -d 0 of the
    McapSat annotations);
(3) exploratory analysis: what lies in the gaps of McapSat01 arrays, which the
    TRF-based definition (395 bp period) does not examine.
Usage: python3 -I -B scripts/10_check_intraarray_method.py
"""
import os
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_intervals import (merge, total, union, intersect, subtract,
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
print("== 1. Definition actually used by the scripts ==")
print(f"TRF period-395 arrays (merge): {n(P395)} intervals, {total(P395)} bp")
print(f"interstices (395 arrays - McapSat01/02), recomputed: {n(INT)} intervals, {total(INT)} bp")
print(f"interstices saved by 10_interstices.sh: {total(INT_used)} bp; "
      f"symmetric difference = {total(subtract(INT, INT_used)) + total(subtract(INT_used, INT))} bp")
with open(f"{A}/10_intersticios/intersticios.bed") as fh:
    L = sorted(int(f[2]) - int(f[1]) for f in (l.split("\t") for l in fh))
m = len(L)
print(f"gaps in the file: n={m}; Q1={L[m//4]}; median={L[m//2]}; Q3={L[3*m//4]}; max={L[-1]}")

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
print(f"families overlapping the interstices: {len(over)}; >=90% confined: {len(conf)}")
print(f"reclassified bp (footprint of confined families INSIDE the interstices): {total(RC)}")
print(f"footprint of confined families OUTSIDE the interstices (stays interspersed): {total(outside)} bp")
print(f"mitochondrial families among the overlapping ones: "
      f"{[(r[0], r[3], round(r[4], 3)) for r in over if r[0] in MITO_FAMS]}")
with open(f"{T}/T12_confinamento_todas_familias.tsv", "w") as fh:
    fh.write("family\tclass_name\tfootprint_bp\tbp_in_interstices\tconfinement_pct\tmitochondrial\n")
    for r in sorted(over, key=lambda r: -r[4]):
        fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]:.2f}\t{'yes' if r[0] in MITO_FAMS else 'no'}\n")

print("\n== 2. Manuscript text applied literally (merge -d 0 of the McapSat annotations) ==")
res = sorted(((100 * total(intersect(d, SATU)) / total(d), f, total(d)) for f, d in fam.items()
              if cls[f] not in ("Simple_repeat", "Low_complexity")), reverse=True)
big = [r for r in res if r[2] >= 1000]
print(f"de novo families with >=90% confinement: {sum(1 for r in res if r[0] >= 90)} "
      f"(with footprint >=1 kb: {sum(1 for r in big if r[0] >= 90)})")
print(f"highest confinement among families with footprint >=1 kb: {big[0]}")
allf = union(*[fam[f] for f in fam])
print(f"whole 2nd round inside these arrays: {total(intersect(allf, SATU))} of {total(allf)} bp")
c65 = [100 * total(intersect(fam[f], SATU)) / total(fam[f]) for f in conf]
print(f"the 65 reclassified families, under the literal text: maximum confinement = {max(c65):.2f}%")

print("\n== 3. McapSat01 arrays ==")
print(f"McapSat01 total: {total(S1)} bp; inside TRF 395 arrays: {total(intersect(S1, P395))} bp "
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
hdr = ["max_gap_between_annotations_bp", "bp_in_gaps_McapSat01",
       "non_mito_families_>=90pct", "bp_of_these_families_in_gaps",
       "confinement_of_5_mito_pct", "bp_of_5_mito_in_gaps"]
with open(f"{T}/T13_lacunas_McapSat01_exploratorio.tsv", "w") as fh:
    fh.write("\t".join(hdr) + "\n")
    for r in rows:
        fh.write("\t".join(map(str, r)) + "\n")
print("\t".join(hdr))
for r in rows:
    print("\t".join(map(str, r)))
