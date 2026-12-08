#!/usr/bin/env python3
"""Junções mtDNA + satélite em reads HiFi individuais.

Entrada: 02_reads/<amostra>.segmentos.blast.tsv.gz (blastn read x mtDNA/satélites).
Cada read é contado uma única vez. Definições:
  segmento mito : HSPs id>=80 e >=100 pb contra o mtDNA, unidos (lacuna <=100 pb)
  satélite      : HSPs id>=70 e >=60 pb contra McapSat01/02 (lacuna <=200 pb),
                  descontados os segmentos mito
  só mito       : menos de 500 pb do read fora dos segmentos mito (excluídos)
  junção        : segmento mito >=500 pb com >=500 pb de read ao lado, sendo esses
                  500 pb >=50% cobertos por um satélite (início a <=100 pb da borda)
  identidade    : por base, melhor HSP contra a região codificadora da organela CQ947;
                  >=98% = compatível com a organela; <98% = cópia divergente (NUMT)
Uso: python3 -I -B scripts/06_analise_reads.py CQ947 CP743
"""
import gzip
import os
import sys
from collections import Counter, defaultdict
from itertools import groupby

O = "/home/thiagomafra/projetos/asf/capixaba/anotacao/repeats/numt_revisao"
D, T = f"{O}/02_reads", f"{O}/03_tabelas"
FLANK = 500
ORG = 98.0


def merge(iv, gap=0):
    res = []
    for s, e in sorted(iv):
        if res and s <= res[-1][1] + gap:
            res[-1][1] = max(res[-1][1], e)
        else:
            res.append([s, e])
    return res


def subtract(a, b):
    res = []
    for s, e in a:
        cur = s
        for x, y in b:
            if y <= cur or x >= e:
                continue
            if x > cur:
                res.append([cur, x])
            cur = max(cur, y)
        if cur < e:
            res.append([cur, e])
    return res


def cov(iv, s, e):
    return sum(max(0, min(e, y) - max(s, x)) for x, y in iv)


def q(v, p):
    v = sorted(v)
    return v[min(len(v) - 1, int(p * len(v)))] if v else 0


def analyse(sample):
    own = "Mcap_org_CQ947"
    MLEN = 15120                          # região codificadora usada na segmentação
    total = {}
    with open(f"{D}/{sample}.todos.stats.tsv") as fh:
        h = fh.readline().split()
        v = fh.readline().rstrip("\n").split("\t")
        total = dict(zip(h, v))
    n_all, bp_all = int(total["num_seqs"]), int(total["sum_len"])
    with open(f"{D}/{sample}.ids.txt") as fh:
        n_ids = sum(1 for _ in fh)

    cls_n, seen = Counter(), set()
    ident_hist = defaultdict(Counter)         # classe -> identidade inteira -> bp
    mito_bp = Counter()                       # organela / NUMT
    seg_len, flank_len, rd_len = defaultdict(list), defaultdict(list), defaultdict(list)
    bp_mito_mt, bp_mito_sat = Counter(), Counter()
    internal = Counter()
    both_sides = Counter()
    junc_rows = []

    with gzip.open(f"{D}/{sample}.segmentos.blast.tsv.gz", "rt") as fh:
        rows = (l.rstrip("\n").split("\t") for l in fh)
        for rid, grp in groupby(rows, key=lambda f: f[0]):
            if rid in seen:
                raise SystemExit(f"read repetido em blocos separados: {rid}")
            seen.add(rid)
            mh, s1, s2, L = [], [], [], 0
            for f in grp:
                s, pid, ln = f[1], float(f[2]), int(f[3])
                a, b, c, d = int(f[4]) - 1, int(f[5]), int(f[6]), int(f[7])
                L = int(f[9])
                if s.startswith(("Mcap_org", "Mscut")):
                    if pid >= 80 and ln >= 100:
                        mh.append((a, b, c, d, pid, s == own, float(f[8])))
                elif pid >= 70 and ln >= 60:
                    (s1 if s.startswith("McapSat01") else s2).append((a, b))
            if not mh:
                cls_n["sem segmento mito (id>=80, >=100 pb)"] += 1
                continue
            mito = merge([(h[0], h[1]) for h in mh], 100)
            s1 = subtract(merge(s1, 200), mito)
            s2 = subtract(merge(s2, 200), mito)
            mbp = sum(e - s for s, e in mito)
            # identidade por base contra o mtDNA do capixaba
            best = bytearray(L)
            for h in sorted((h for h in mh if h[5]), key=lambda h: h[4]):
                best[h[0]:h[1]] = bytes([int(h[4])]) * (h[1] - h[0])
            hist = Counter(best)
            hist.pop(0, None)
            nb = sum(hist.values())
            mean_id = sum(k * v for k, v in hist.items()) / nb if nb else 0
            organ = mean_id >= ORG
            mito_bp["organela" if organ else "NUMT"] += mbp
            long_seg = [(s, e) for s, e in mito if e - s >= 500]

            junctions = []
            for s, e in long_seg:
                sides = {}
                for side, w, edge in (("esq", (s - FLANK, s), s), ("dir", (e, e + FLANK), e)):
                    if w[0] < 0 or w[1] > L:
                        continue
                    for name, iv in (("McapSat01", s1), ("McapSat02", s2)):
                        near = any((abs(y - edge) <= 100 if side == "esq" else abs(x - edge) <= 100)
                                   for x, y in iv)
                        if near and cov(iv, *w) >= FLANK / 2:
                            sides[side] = name
                    if side not in sides:
                        sides[side] = "outro"
                for side, name in sides.items():
                    junctions.append((s, e, side, name))
                if e - s >= 15000 and set(sides) == {"esq", "dir"}:
                    both_sides[f"{sides['esq']} | {sides['dir']}"] += 1

            if L - mbp < FLANK:
                cat = "só mito (excluído)"
            elif not long_seg:
                cat = "mito <500 pb"
            elif any(j[3] == "McapSat01" for j in junctions) and any(j[3] == "McapSat02" for j in junctions):
                cat = "junção mito+McapSat01 e +McapSat02"
            elif any(j[3] == "McapSat01" for j in junctions):
                cat = "junção mito+McapSat01"
            elif any(j[3] == "McapSat02" for j in junctions):
                cat = "junção mito+McapSat02"
            elif junctions:
                cat = "junção mito+sequência não satélite"
            else:
                cat = "mito >=500 pb, flanco <500 pb ou não contíguo"
            key = (cat, "organela (>=98%)" if organ else "NUMT (<98%)")
            cls_n[key] += 1
            ident_hist[cat].update(hist)
            rd_len[key].append(L)
            if cat.startswith("junção"):
                for s, e, side, name in junctions:
                    seg_len[(name, organ)].append(e - s)
                    edge = s if side == "esq" else e
                    rest = s if side == "esq" else L - e
                    flank_len[(name, organ)].append(rest)
                    # coordenada no mtDNA na borda da junção (HSP Mcap que toca a borda)
                    cand = [h for h in mh if h[5] and abs((h[0] if side == "esq" else h[1]) - edge) <= 30]
                    if cand:
                        h = max(cand, key=lambda h: h[6])
                        mt = ((h[2] if side == "esq" else h[3]) - 1) % MLEN + 1
                        strand = "+" if h[3] >= h[2] else "-"
                        gap_ok = name != "outro"
                        if gap_ok and not organ:
                            bp_mito_mt[(name, (mt - 1) // 100 * 100 + 1, side, strand)] += 1
                    junc_rows.append((rid, L, s, e, side, name, f"{mean_id:.1f}",
                                      mt if cand else "NA"))
            # junções internas mito-mito (rearranjo), só em cópias NUMT
            if not organ:
                hs = sorted((h for h in mh if h[5] and h[1] - h[0] >= 300), key=lambda h: (h[0], -h[1]))
                keep = []
                for h in hs:
                    if keep and h[1] <= keep[-1][1] + 100:
                        continue
                    keep.append(h)
                found = set()
                for x, y in zip(keep, keep[1:]):
                    if abs(y[0] - x[1]) > 100:
                        continue
                    sx = "+" if x[3] >= x[2] else "-"
                    sy = "+" if y[3] >= y[2] else "-"
                    p1, p2 = (x[3] - 1) % MLEN + 1, (y[2] - 1) % MLEN + 1
                    jump = min((p2 - p1) % MLEN, (p1 - p2) % MLEN)
                    if sx == sy and jump <= 500:
                        continue
                    a1, a2 = (p1 + 100) // 200 * 200, (p2 + 100) // 200 * 200
                    # forma canônica (independe da fita do read)
                    k1 = (a1, sx, a2, sy)
                    k2 = (a2, "-" if sy == "+" else "+", a1, "-" if sx == "+" else "+")
                    found.add(min(k1, k2))
                internal.update(found)

    out = []
    p = out.append
    p(f"##### {sample}")
    p(f"reads totais: {n_all} ({bp_all} bp); recrutados por minimap2: {n_ids}; "
      f"com saída blastn: {len(seen)}")
    p(f"bp em segmentos mito: NUMT {mito_bp['NUMT']} ({100*mito_bp['NUMT']/bp_all:.3f}% das bases "
      f"sequenciadas); organela {mito_bp['organela']} ({100*mito_bp['organela']/bp_all:.3f}%)")
    p("\ncategoria\torigem\treads\tcomprimento_mediano_do_read")
    for k, v in sorted(cls_n.items(), key=str):
        if isinstance(k, tuple):
            p(f"{k[0]}\t{k[1]}\t{v}\t{q(rd_len[k], .5)}")
        else:
            p(f"{k}\t-\t{v}\t-")
    p("\njunções (por borda): vizinho\torigem\tn\tmito_pb(p10/p50/p90/máx)\tflanco_pb_no_read(p10/p50/p90/máx)")
    for k in sorted(seg_len):
        a, b = seg_len[k], flank_len[k]
        p(f"{k[0]}\t{'organela' if k[1] else 'NUMT'}\t{len(a)}\t{q(a,.1)}/{q(a,.5)}/{q(a,.9)}/{max(a)}\t"
          f"{q(b,.1)}/{q(b,.5)}/{q(b,.9)}/{max(b)}")
    p("\nblocos mito >=15 kb com os dois lados observáveis (esq | dir): " + str(dict(both_sides)))
    p("\npontos de junção mito/satélite mais frequentes (NUMT): satélite, posição mt (bin 100 pb), lado no read, fita, n")
    tot_bp = sum(bp_mito_mt.values())
    for k, v in bp_mito_mt.most_common(15):
        p(f"{k[0]}\t{k[1]}\t{k[2]}\t{k[3]}\t{v}\t{100*v/tot_bp:.1f}%")
    p(f"total de bordas mito/satélite com coordenada: {tot_bp}")
    p("\njunções internas mito|mito não colineares (NUMT): pos_fim, fita, pos_início, fita, reads")
    for k, v in internal.most_common(10):
        p("\t".join(map(str, k)) + f"\t{v}")
    p("\nidentidade vs mtDNA da organela (CQ947), % das bases mito por categoria")
    p("categoria\tbp\t<90\t90-92\t93-95\t96-97\t98\t99-100")
    for cat, h in sorted(ident_hist.items()):
        n = sum(h.values())
        if not n:
            continue
        f = lambda lo, hi: f"{100*sum(v for k, v in h.items() if lo <= k <= hi)/n:.1f}"
        p(f"{cat}\t{n}\t{f(0,89)}\t{f(90,92)}\t{f(93,95)}\t{f(96,97)}\t{f(98,98)}\t{f(99,100)}")
    txt = "\n".join(out) + "\n"
    print(txt)
    with open(f"{T}/T14_reads_{sample}.txt", "w") as fh:
        fh.write(txt)
    with gzip.open(f"{D}/{sample}.juncoes.tsv.gz", "wt") as fh:
        fh.write("read\tcomprimento\tmito_inicio\tmito_fim\tlado\tvizinho\tident_media\tpos_mt\n")
        for r in junc_rows:
            fh.write("\t".join(map(str, r)) + "\n")


for s in sys.argv[1:]:
    analyse(s)
