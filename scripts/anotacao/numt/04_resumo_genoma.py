#!/usr/bin/env python3
"""Quantifica as sequências de origem mitocondrial na montagem e na anotação.

Entrada : 01_busca/genoma.vs_mito.tsv (genoma = query; de 03_busca_mtDNA.sh), .out das duas rodadas do
          RepeatMasker e reclassificar.merged.bed (estrutura intra-array).
Saída   : 01_busca/*.bed e tabelas em 03_tabelas/.
Uso     : python3 -I -B scripts/04_resumo_genoma.py
"""
import os
import sys
from collections import defaultdict, Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_intervalos import (merge, total, union, intersect, subtract,
                            read_bed, write_bed, read_rm_out, group,
                            MITO5, MITO_FAMS)

C = "/home/thiagomafra/projetos/asf/capixaba"
R = f"{C}/anotacao/repeats/Mcapixaba_repeat_annotation"
O = f"{C}/anotacao/repeats/numt_revisao"
B, T = f"{O}/01_busca", f"{O}/03_tabelas"
MIN_ID, MIN_LEN = 80.0, 50          # filtro principal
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
        print(f"... ({len(rows)} linhas)")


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


# 1. sensibilidade ao filtro, com controle invertido
rows = []
for mid in (65, 70, 75, 80, 85, 90):
    for mlen in (0, 50, 100, 500):
        a, b = total(filt(real, mid, mlen)), total(filt(ctrl, mid, mlen))
        rows.append((mid, mlen, a, f"{100*a/G:.3f}", b))
tsv("T01_sensibilidade_filtro.tsv",
    ["id_min", "alin_min_bp", "uniao_bp", "pct_montagem", "controle_invertido_bp"], rows)

mito = filt(real, MIN_ID, MIN_LEN)
write_bed(mito, f"{B}/mito_regioes.bed")
MB = total(mito)
rows = [("M. capixaba, organela CQ947", total(filt(real, MIN_ID, MIN_LEN, "Mcap"))),
        ("M. scutellaris KP202303", total(filt(real, MIN_ID, MIN_LEN, "Mscut"))),
        ("união das duas", MB)]
tsv("T02_total_por_referencia.tsv", ["referencia", "uniao_bp"], rows)


# 2. tamanho dos trechos e dos loci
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
    ["classe", "trechos_n", "trechos_bp", "loci_gap2kb_n", "loci_extensao_bp"],
    [(a[0], a[1], a[2], b[1], b[2]) for a, b in zip(frag, loc)])

# 3. categorias da anotação (partição com prioridade)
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


take("McapSat01/McapSat02 (1a rodada)", SATU)
take("Simple/low complexity (1a rodada)", SIMP)
take("intra-array reclassificado", RECL)
take("7 famílias mitocondriais", F7)
for g in ("Retroelements", "DNA transposons", "Unclassified", "Rolling circles",
          "Simple/low complexity", "Small RNA/other"):
    take(f"2a rodada: {g}", group(inter, lambda r: CLASSGRP(r[4]) == g and r[3] not in MITO_FAMS))
allG = {c: [(0, L)] for c, L in FAI.items()}
take("não mascarado", allG)
rows = [(lab, total(d), f"{100*total(d)/G:.3f}", total(intersect(d, mito)),
         f"{100*total(intersect(d, mito))/MB:.3f}") for lab, d in parts]
rows.append(("TOTAL", sum(r[1] for r in rows), "100", sum(r[3] for r in rows), "100"))
tsv("T04_particao_montagem_e_mito.tsv",
    ["categoria (prioridade de cima para baixo)", "bp", "pct_montagem",
     "bp_similar_mtDNA", "pct_do_mito"], rows)

# 4. famílias da biblioteca com sobreposição mitocondrial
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
    ["familia", "classe", "pegada_bp", "bp_similar_mtDNA", "pct_da_familia"], rows)
mito_like = [r for r in rows if float(r[4]) >= 50]
print(f"\nfamílias com >=50% da pegada similar ao mtDNA: {len(mito_like)}; "
      f"soma = {sum(r[3] for r in mito_like)} bp")
for r in mito_like:
    print("  ", r)

# 5. conferência do indício inicial (5 famílias)
u5 = total(F5)
l5 = merge(F5, gap=2000)
rows = [("união 5 famílias (bp)", u5), ("pct da montagem", f"{100*u5/G:.3f}"),
        ("bp das 5 famílias similares ao mtDNA", total(intersect(F5, mito))),
        ("bp similares ao mtDNA fora das 5 famílias", total(subtract(mito, F5))),
        ("loci >=15 kb (5 famílias, lacuna<=2 kb)",
         sum(1 for iv in l5.values() for s, e in iv if e - s >= 15000)),
        ("sobreposição com intra-array reclassificado (bp)", total(intersect(F5, RECL))),
        ("sobreposição com McapSat01/02 (bp)", total(intersect(F5, SATU))),
        ("mito x McapSat01/02 (bp)", total(intersect(mito, SATU))),
        ("mito x intra-array reclassificado (bp)", total(intersect(mito, RECL)))]
for f in MITO5:
    rows.append((f"pegada {f} (bp)", total(merge(fam_iv[f]))))
rows += [("união 7 famílias (bp)", total(F7)),
         ("bp das 7 famílias similares ao mtDNA", total(intersect(F7, mito))),
         ("bp similares ao mtDNA fora das 7 famílias", total(subtract(mito, F7)))]
tsv("T06_cinco_familias.tsv", ["medida", "valor"], rows)

# 6. por sequência
rows = []
for c, L in FAI.items():
    m = sum(e - s for s, e in mito.get(c, []))
    if m:
        rows.append((c, L, m, f"{100*m/L:.2f}",
                     f"{100*sum(e-s for s, e in S1.get(c, []))/L:.2f}"))
rows.sort(key=lambda r: -float(r[3]))
tsv("T07_por_sequencia.tsv",
    ["seq", "comprimento", "mito_bp", "pct_mito", "pct_McapSat01"], rows)
chrm = sum(r[2] for r in rows if r[0] in CHROMS)
summ = [("sequências com algum trecho", len(rows)),
        ("sequências >=50% mito", sum(1 for r in rows if float(r[3]) >= 50)),
        ("sequências >=80% mito", sum(1 for r in rows if float(r[3]) >= 80)),
        ("sequências >=90% mito", sum(1 for r in rows if float(r[3]) >= 90)),
        ("mito em Chr01-Chr09 (bp)", chrm),
        ("mito em não ancorados (bp)", MB - chrm)]
for ch in CHROMS:
    summ.append((f"mito {ch} (bp)", sum(e - s for s, e in mito.get(ch, []))))
tsv("T08_resumo_sequencias.tsv", ["medida", "valor"], summ)


# 7. identidade por base (melhor HSP de cada base) contra cada referência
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
    ["identidade_pct (piso)", "bp_vs_Mcap", "bp_vs_Mscut"], rows)
for k, h in H.items():
    n = sum(h.values())
    acc = 0
    q = {}
    for i in sorted(h):
        acc += h[i]
        for p in (0.1, 0.5, 0.9):
            if p not in q and acc >= p * n:
                q[p] = i
    print(f"{k}: n={n} bp; percentis 10/50/90 de identidade = {q}; >=99%: {sum(v for i, v in h.items() if i >= 99)} bp")

# 8. cópias genômicas por posição do mtDNA do capixaba (bins de 500 pb)
cov = Counter()
MT = len("".join(l.strip() for l in open(f"{B}/mtDNA_organela_CQ947.fa") if not l.startswith(">")))
for r in real:
    if r[3].startswith("Mcap") and r[4] >= MIN_ID and r[5] >= MIN_LEN:
        a, b = sorted((r[6], r[7]))
        for p in range((a - 1) // 500, (b - 1) // 500 + 1):
            cov[p] += max(0, min(b, (p + 1) * 500) - max(a - 1, p * 500))
rows = [(p * 500 + 1, min((p + 1) * 500, MT),
         f"{cov[p]/(min((p+1)*500, MT)-p*500):.0f}") for p in range((MT + 499) // 500)]
tsv("T10_copias_por_posicao_mtDNA.tsv", ["mt_inicio", "mt_fim", "copias_genomicas_aprox"], rows)


# 9. vizinhança dos loci >=15 kb
def cat_fracs(c, s, e):
    L = e - s
    if L <= 0:
        return None
    w = {c: [(s, e)]}
    res = {}
    rem = w
    for lab, d in (("McapSat01", S1), ("McapSat02", S2), ("mito", mito),
                   ("intra-array", RECL), ("simple/low", SIMP), ("interspersos", INTALL)):
        sub = {c: d.get(c, [])}
        hit = intersect(rem, sub)
        res[lab] = total(hit)
        rem = subtract(rem, sub)
    res["não mascarado"] = total(rem)
    return res


big = [(c, s, e) for c in loci for s, e in loci[c] if e - s >= 15000]
cats = ["McapSat01", "McapSat02", "mito", "intra-array", "simple/low", "interspersos", "não mascarado"]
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
            major[top if fr[top] > flank / 2 else "misto"] += 1
    for k in cats + ["misto"]:
        rows.append((flank, n, trunc, k, f"{100*agg[k]/(n*flank):.2f}" if k != "misto" else "-",
                     major[k]))
tsv("T11_flancos_loci15kb.tsv",
    ["flanco_bp", "flancos_avaliados", "flancos_truncados_ponta", "categoria",
     "pct_das_bases", "flancos_com_maioria"], rows)
inner = [d for d in big if d[1] > 50000 and FAI[d[0]] - d[2] > 50000]
print(f"\nloci >=15 kb: {len(big)}; a >50 kb das duas pontas da sequência: {len(inner)}; "
      f"sequências com >=1 locus: {len(set(d[0] for d in big))}")
ls = sorted(e - s for c, s, e in big)
print(f"comprimento dos loci >=15 kb: mín {ls[0]}, mediana {ls[len(ls)//2]}, máx {ls[-1]}")
