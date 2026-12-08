#!/usr/bin/env python3
"""Quantifies sequences of mitochondrial origin in the assembly and the annotation.

Input  : 01_busca/genoma.vs_mito.tsv (genome = query; from 03_search_mtDNA.sh), .out of both rounds of
          RepeatMasker and reclassificar.merged.bed (intra-array structure).
Output : 01_busca/*.bed and tables in 03_tabelas/.
Usage  : python3 -I -B scripts/04_genome_summary.py
"""
import os
import sys
from collections import defaultdict, Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_intervals import (merge, total, union, intersect, subtract,
                            read_bed, write_bed, read_rm_out, group,
                            MITO5, MITO_FAMS)

C = "/home/thiagomafra/projetos/asf/capixaba"
R = f"{C}/anotacao/repeats/Mcapixaba_repeat_annotation"
O = f"{C}/anotacao/repeats/numt_revisao"
B, T = f"{O}/01_busca", f"{O}/03_tabelas"
MIN_ID, MIN_LEN = 80.0, 50          # main filter
CHROMS = [f"Chr0{i}" for i in range(1, 10)]

os.makedirs(T, exist_ok=True)
FAI = {}
with open(f"{R}/Mcapixaba.fasta.fai") as fh:
    for l in fh:
        f = l.split("\t")
        FAI[f[0]] = int(f[1])
G = sum(FAI.values())


def tsv(name, header, rows):
    with open(f"{T}/{name}", "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")
    print(f"\n## {name}")
    print("\t".join(header))
    for r in rows[:60]:
        print("\t".join(str(x) for x in r))
    if len(rows) > 60:
        print(f"... ({len(rows)} rows)")


def hsps(path):
    out = []
    with open(path) as fh:
        for l in fh:
            f = l.split("\t")
            a, b = int(f[6]), int(f[7])
            out.append((f[0], min(a, b) - 1, max(a, b), f[1], float(f[2]), int(f[3]),
                        int(f[8]), int(f[9])))
    return out


real = hsps(f"{B}/genoma.vs_mito.tsv")
ctrl = hsps(f"{B}/genoma.vs_mito_rev.tsv")


def filt(h, mid, mlen, ref=None):
    return merge(_coll(h, mid, mlen, ref))


def _coll(h, mid, mlen, ref):
    d = defaultdict(list)
    for r in h:
        if r[4] >= mid and r[5] >= mlen and (ref is None or r[3].startswith(ref)):
            d[r[0]].append((r[1], r[2]))
    return d


# 1. sensitivity to the filter, with reversed control
rows = []
for mid in (65, 70, 75, 80, 85, 90):
    for mlen in (0, 50, 100, 500):
        a, b = total(filt(real, mid, mlen)), total(filt(ctrl, mid, mlen))
        rows.append((mid, mlen, a, f"{100*a/G:.3f}", b))
tsv("T01_sensibilidade_filtro.tsv",
    ["id_min", "min_aln_bp", "union_bp", "pct_assembly", "reversed_control_bp"], rows)

mito = filt(real, MIN_ID, MIN_LEN)
write_bed(mito, f"{B}/mito_regioes.bed")
MB = total(mito)
rows = [("M. capixaba, organelle CQ947", total(filt(real, MIN_ID, MIN_LEN, "Mcap"))),
        ("M. scutellaris KP202303", total(filt(real, MIN_ID, MIN_LEN, "Mscut"))),
        ("union of both", MB)]
tsv("T02_total_por_referencia.tsv", ["reference", "union_bp"], rows)


# 2. size of the stretches and loci
def sizebins(d):
    edges = [(0, 100), (100, 500), (500, 1000), (1000, 5000), (5000, 15000), (15000, 10**9)]
    labs = ["<100", "100-499", "500-999", "1-5 kb", "5-15 kb", ">=15 kb"]
    n, s = Counter(), Counter()
    for iv in d.values():
        for a, e in iv:
            for (lo, hi), lab in zip(edges, labs):
                if lo <= e - a < hi:
                    n[lab] += 1
                    s[lab] += e - a
    return [(lab, n[lab], s[lab]) for lab in labs]


loci = merge(mito, gap=2000)
write_bed(loci, f"{B}/mito_loci_gap2kb.bed")
frag = sizebins(mito)
loc = sizebins(loci)
tsv("T03_tamanhos.tsv",
    ["class", "stretches_n", "stretches_bp", "loci_gap2kb_n", "loci_span_bp"],
    [(a[0], a[1], a[2], b[1], b[2]) for a, b in zip(frag, loc)])

# 3. annotation categories (partition with priority)
sat = read_rm_out(f"{R}/Mcapixaba.satellites.out")
inter = read_rm_out(f"{R}/Mcapixaba.interspersed.out")
S1 = group(sat, lambda r: r[4].startswith("Satellite/McapSat01"))
S2 = group(sat, lambda r: r[4] == "Satellite/McapSat02")
SATU = union(S1, S2)
SIMP = group(sat, lambda r: r[4] in ("Simple_repeat", "Low_complexity"))
INTALL = group(inter)
RECL = read_bed(f"{R}/trf_satellite_validation_final/13_reclassificacao_exata/reclassificar.merged.bed")
F5 = group(inter, lambda r: r[3] in MITO5)
F7 = group(inter, lambda r: r[3] in MITO_FAMS)

CLASSGRP = lambda c: ("Retroelements" if c.split("/")[0] in ("LTR", "LINE", "SINE") else
                      "DNA transposons" if c.split("/")[0] == "DNA" else
                      "Rolling circles" if c.startswith("RC") else
                      "Unclassified" if c == "Unknown" else
                      "Simple/low complexity" if c in ("Simple_repeat", "Low_complexity") else
                      "Small RNA/other")

done = {}
parts = []


def take(label, d):
    global done
    d = subtract(d, done)
    done = union(done, d)
    parts.append((label, d))


take("McapSat01/McapSat02 (round 1)", SATU)
take("Simple/low complexity (round 1)", SIMP)
take("intra-array reclassified", RECL)
take("7 mitochondrial families", F7)
for g in ("Retroelements", "DNA transposons", "Unclassified", "Rolling circles",
          "Simple/low complexity", "Small RNA/other"):
    take(f"round 2: {g}", group(inter, lambda r: CLASSGRP(r[4]) == g and r[3] not in MITO_FAMS))
allG = {c: [(0, L)] for c, L in FAI.items()}
take("unmasked", allG)
rows = [(lab, total(d), f"{100*total(d)/G:.3f}", total(intersect(d, mito)),
         f"{100*total(intersect(d, mito))/MB:.3f}") for lab, d in parts]
rows.append(("TOTAL", sum(r[1] for r in rows), "100", sum(r[3] for r in rows), "100"))
tsv("T04_particao_montagem_e_mito.tsv",
    ["category (priority from top to bottom)", "bp", "pct_assembly",
     "bp_similar_mtDNA", "pct_of_mito"], rows)

# 4. library families with mitochondrial overlap
fam_iv = defaultdict(lambda: defaultdict(list))
fam_cls = {}
for c, s, e, f, k in inter:
    fam_iv[f][c].append((s, e))
    fam_cls[f] = k
rows = []
for f, d in fam_iv.items():
    d = merge(d)
    ov = total(intersect(d, mito))
    if ov:
        rows.append((f, fam_cls[f], total(d), ov, f"{100*ov/total(d):.2f}"))
rows.sort(key=lambda r: -r[3])
tsv("T05_familias_com_mito.tsv",
    ["family", "class", "footprint_bp", "mtDNA_similar_bp", "pct_of_family"], rows)
mito_like = [r for r in rows if float(r[4]) >= 50]
print(f"\nfamilies with >=50% of the footprint similar to mtDNA: {len(mito_like)}; "
      f"sum = {sum(r[3] for r in mito_like)} bp")
for r in mito_like:
    print("  ", r)

# 5. check of the initial lead (5 families)
u5 = total(F5)
l5 = merge(F5, gap=2000)
rows = [("union of 5 families (bp)", u5), ("pct of assembly", f"{100*u5/G:.3f}"),
        ("bp of the 5 families similar to mtDNA", total(intersect(F5, mito))),
        ("bp similar to mtDNA outside the 5 families", total(subtract(mito, F5))),
        ("loci >=15 kb (5 families, gap<=2 kb)",
         sum(1 for iv in l5.values() for s, e in iv if e - s >= 15000)),
        ("overlap with reclassified intra-array (bp)", total(intersect(F5, RECL))),
        ("overlap with McapSat01/02 (bp)", total(intersect(F5, SATU))),
        ("mito x McapSat01/02 (bp)", total(intersect(mito, SATU))),
        ("mito x intra-array reclassified (bp)", total(intersect(mito, RECL)))]
for f in MITO5:
    rows.append((f"footprint {f} (bp)", total(merge(fam_iv[f]))))
rows += [("union of 7 families (bp)", total(F7)),
         ("bp of the 7 families similar to mtDNA", total(intersect(F7, mito))),
         ("bp similar to mtDNA outside the 7 families", total(subtract(mito, F7)))]
tsv("T06_cinco_familias.tsv", ["measure", "value"], rows)

# 6. per sequence
rows = []
for c, L in FAI.items():
    m = sum(e - s for s, e in mito.get(c, []))
    if m:
        rows.append((c, L, m, f"{100*m/L:.2f}",
                     f"{100*sum(e-s for s, e in S1.get(c, []))/L:.2f}"))
rows.sort(key=lambda r: -float(r[3]))
tsv("T07_por_sequencia.tsv",
    ["seq", "length", "mito_bp", "pct_mito", "pct_McapSat01"], rows)
chrm = sum(r[2] for r in rows if r[0] in CHROMS)
summ = [("sequences with any stretch", len(rows)),
        ("sequences >=50% mito", sum(1 for r in rows if float(r[3]) >= 50)),
        ("sequences >=80% mito", sum(1 for r in rows if float(r[3]) >= 80)),
        ("sequences >=90% mito", sum(1 for r in rows if float(r[3]) >= 90)),
        ("mito in Chr01-Chr09 (bp)", chrm),
        ("mito in unplaced (bp)", MB - chrm)]
for ch in CHROMS:
    summ.append((f"mito {ch} (bp)", sum(e - s for s, e in mito.get(ch, []))))
tsv("T08_resumo_sequencias.tsv", ["measure", "value"], summ)


# 7. per-base identity (best HSP of each base) against each reference
def idhist(ref):
    sel = sorted((r for r in real if r[3].startswith(ref) and r[4] >= MIN_ID and r[5] >= MIN_LEN),
                 key=lambda r: -r[4])
    byc = defaultdict(list)
    for r in sel:
        byc[r[0]].append(r)
    hist = Counter()
    for c, lst in byc.items():
        cov = bytearray(FAI[c])
        for r in lst:
            s, e = r[1], r[2]
            new = (e - s) - cov.count(1, s, e)
            if new:
                hist[int(r[4])] += new
                cov[s:e] = b"\x01" * (e - s)
    return hist


rows = []
H = {k: idhist(k) for k in ("Mcap", "Mscut")}
for i in range(80, 101):
    rows.append((i, H["Mcap"].get(i, 0), H["Mscut"].get(i, 0)))
tsv("T09_identidade_por_base.tsv",
    ["identity_pct (floor)", "bp_vs_Mcap", "bp_vs_Mscut"], rows)
for k, h in H.items():
    n = sum(h.values())
    acc = 0
    q = {}
    for i in sorted(h):
        acc += h[i]
        for p in (0.1, 0.5, 0.9):
            if p not in q and acc >= p * n:
                q[p] = i
    print(f"{k}: n={n} bp; identity percentiles 10/50/90 = {q}; >=99%: {sum(v for i, v in h.items() if i >= 99)} bp")

# 8. genomic copies per position of the capixaba mtDNA (500 bp bins)
cov = Counter()
MT = len("".join(l.strip() for l in open(f"{B}/mtDNA_organela_CQ947.fa") if not l.startswith(">")))
for r in real:
    if r[3].startswith("Mcap") and r[4] >= MIN_ID and r[5] >= MIN_LEN:
        a, b = sorted((r[6], r[7]))
        for p in range((a - 1) // 500, (b - 1) // 500 + 1):
            cov[p] += max(0, min(b, (p + 1) * 500) - max(a - 1, p * 500))
rows = [(p * 500 + 1, min((p + 1) * 500, MT),
         f"{cov[p]/(min((p+1)*500, MT)-p*500):.0f}") for p in range((MT + 499) // 500)]
tsv("T10_copias_por_posicao_mtDNA.tsv", ["mt_start", "mt_end", "approx_genomic_copies"], rows)


# 9. neighbourhood of loci >=15 kb
def cat_fracs(c, s, e):
    L = e - s
    if L <= 0:
        return None
    w = {c: [(s, e)]}
    res = {}
    rem = w
    for lab, d in (("McapSat01", S1), ("McapSat02", S2), ("mito", mito),
                   ("intra-array", RECL), ("simple/low", SIMP), ("interspersed", INTALL)):
        sub = {c: d.get(c, [])}
        hit = intersect(rem, sub)
        res[lab] = total(hit)
        rem = subtract(rem, sub)
    res["unmasked"] = total(rem)
    return res


big = [(c, s, e) for c in loci for s, e in loci[c] if e - s >= 15000]
cats = ["McapSat01", "McapSat02", "mito", "intra-array", "simple/low", "interspersed", "unmasked"]
rows = []
for flank in (500, 10000):
    agg = Counter()
    major = Counter()
    n = trunc = 0
    for c, s, e in big:
        for a, b in ((s - flank, s), (e, e + flank)):
            if a < 0 or b > FAI[c]:
                trunc += 1
                continue
            fr = cat_fracs(c, a, b)
            n += 1
            agg.update(fr)
            top = max(fr, key=fr.get)
            major[top if fr[top] > flank / 2 else "mixed"] += 1
    for k in cats + ["mixed"]:
        rows.append((flank, n, trunc, k, f"{100*agg[k]/(n*flank):.2f}" if k != "mixed" else "-",
                     major[k]))
tsv("T11_flancos_loci15kb.tsv",
    ["flank_bp", "flanks_assessed", "flanks_truncated_at_end", "category",
     "pct_of_bases", "flanks_with_majority"], rows)
inner = [d for d in big if d[1] > 50000 and FAI[d[0]] - d[2] > 50000]
print(f"\nloci >=15 kb: {len(big)}; more than 50 kb from both sequence ends: {len(inner)}; "
      f"sequences with >=1 locus: {len(set(d[0] for d in big))}")
ls = sorted(e - s for c, s, e in big)
print(f"length of loci >=15 kb: min {ls[0]}, median {ls[len(ls)//2]}, max {ls[-1]}")
