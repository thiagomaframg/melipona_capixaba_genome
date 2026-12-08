#!/usr/bin/env python3
"""mtDNA + satellite junctions in individual HiFi reads.

Input: 02_reads/<sample>.segmentos.blast.tsv.gz (blastn read x mtDNA/satellites).
Each read is counted only once. Definitions:
  mito segment  : HSPs id>=80 and >=100 bp against the mtDNA, merged (gap <=100 bp)
  satellite     : HSPs id>=70 and >=60 bp against McapSat01/02 (gap <=200 bp),
                  mito segments excluded
  mito only     : less than 500 bp of the read outside the mito segments (excluded)
  junction      : mito segment >=500 bp with >=500 bp of read beside it, those
                  500 bp being >=50% covered by a satellite (starting <=100 bp from the edge)
  identity      : per base, best HSP against the coding region of the CQ947 organelle;
                  >=98% = compatible with the organelle; <98% = divergent copy (NUMT)
Usage: python3 -I -B scripts/06_read_analysis.py CQ947 CP743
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
    MLEN = 15120                          # coding region used in the segmentation
    total = {}
    with open(f"{D}/{sample}.todos.stats.tsv") as fh:
        h = fh.readline().split()
        v = fh.readline().rstrip("\n").split("\t")
        total = dict(zip(h, v))
    n_all, bp_all = int(total["num_seqs"]), int(total["sum_len"])
    with open(f"{D}/{sample}.ids.txt") as fh:
        n_ids = sum(1 for _ in fh)

    cls_n, seen = Counter(), set()
    ident_hist = defaultdict(Counter)         # class -> integer identity -> bp
    mito_bp = Counter()                       # organelle / NUMT
    seg_len, flank_len, rd_len = defaultdict(list), defaultdict(list), defaultdict(list)
    bp_mito_mt, bp_mito_sat = Counter(), Counter()
    internal = Counter()
    both_sides = Counter()
    junc_rows = []

    with gzip.open(f"{D}/{sample}.segmentos.blast.tsv.gz", "rt") as fh:
        rows = (l.rstrip("\n").split("\t") for l in fh)
        for rid, grp in groupby(rows, key=lambda f: f[0]):
            if rid in seen:
                raise SystemExit(f"read repeated in separate blocks: {rid}")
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
                cls_n["no mito segment (id>=80, >=100 bp)"] += 1
                continue
            mito = merge([(h[0], h[1]) for h in mh], 100)
            s1 = subtract(merge(s1, 200), mito)
            s2 = subtract(merge(s2, 200), mito)
            mbp = sum(e - s for s, e in mito)
            # per-base identity against the capixaba mtDNA
            best = bytearray(L)
            for h in sorted((h for h in mh if h[5]), key=lambda h: h[4]):
                best[h[0]:h[1]] = bytes([int(h[4])]) * (h[1] - h[0])
            hist = Counter(best)
            hist.pop(0, None)
            nb = sum(hist.values())
            mean_id = sum(k * v for k, v in hist.items()) / nb if nb else 0
            organ = mean_id >= ORG
            mito_bp["organelle" if organ else "NUMT"] += mbp
            long_seg = [(s, e) for s, e in mito if e - s >= 500]

            junctions = []
            for s, e in long_seg:
                sides = {}
                for side, w, edge in (("left", (s - FLANK, s), s), ("right", (e, e + FLANK), e)):
                    if w[0] < 0 or w[1] > L:
                        continue
                    for name, iv in (("McapSat01", s1), ("McapSat02", s2)):
                        near = any((abs(y - edge) <= 100 if side == "left" else abs(x - edge) <= 100)
                                   for x, y in iv)
                        if near and cov(iv, *w) >= FLANK / 2:
                            sides[side] = name
                    if side not in sides:
                        sides[side] = "other"
                for side, name in sides.items():
                    junctions.append((s, e, side, name))
                if e - s >= 15000 and set(sides) == {"left", "right"}:
                    both_sides[f"{sides['left']} | {sides['right']}"] += 1

            if L - mbp < FLANK:
                cat = "mito only (excluded)"
            elif not long_seg:
                cat = "mito <500 bp"
            elif any(j[3] == "McapSat01" for j in junctions) and any(j[3] == "McapSat02" for j in junctions):
                cat = "junction mito+McapSat01 and +McapSat02"
            elif any(j[3] == "McapSat01" for j in junctions):
                cat = "junction mito+McapSat01"
            elif any(j[3] == "McapSat02" for j in junctions):
                cat = "junction mito+McapSat02"
            elif junctions:
                cat = "junction mito+non-satellite sequence"
            else:
                cat = "mito >=500 bp, flank <500 bp or not contiguous"
            key = (cat, "organelle (>=98%)" if organ else "NUMT (<98%)")
            cls_n[key] += 1
            ident_hist[cat].update(hist)
            rd_len[key].append(L)
            if cat.startswith("junction"):
                for s, e, side, name in junctions:
                    seg_len[(name, organ)].append(e - s)
                    edge = s if side == "left" else e
                    rest = s if side == "left" else L - e
                    flank_len[(name, organ)].append(rest)
                    # mtDNA coordinate at the junction edge (Mcap HSP touching the edge)
                    cand = [h for h in mh if h[5] and abs((h[0] if side == "left" else h[1]) - edge) <= 30]
                    if cand:
                        h = max(cand, key=lambda h: h[6])
                        mt = ((h[2] if side == "left" else h[3]) - 1) % MLEN + 1
                        strand = "+" if h[3] >= h[2] else "-"
                        gap_ok = name != "other"
                        if gap_ok and not organ:
                            bp_mito_mt[(name, (mt - 1) // 100 * 100 + 1, side, strand)] += 1
                    junc_rows.append((rid, L, s, e, side, name, f"{mean_id:.1f}",
                                      mt if cand else "NA"))
            # internal mito-mito junctions (rearrangement), NUMT copies only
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
                    # canonical form (independent of read strand)
                    k1 = (a1, sx, a2, sy)
                    k2 = (a2, "-" if sy == "+" else "+", a1, "-" if sx == "+" else "+")
                    found.add(min(k1, k2))
                internal.update(found)

    out = []
    p = out.append
    p(f"##### {sample}")
    p(f"total reads: {n_all} ({bp_all} bp); recruited by minimap2: {n_ids}; "
      f"with blastn output: {len(seen)}")
    p(f"bp in mito segments: NUMT {mito_bp['NUMT']} ({100*mito_bp['NUMT']/bp_all:.3f}% of sequenced "
      f"bases); organelle {mito_bp['organelle']} ({100*mito_bp['organelle']/bp_all:.3f}%)")
    p("\ncategory\torigin\treads\tmedian_read_length")
    for k, v in sorted(cls_n.items(), key=str):
        if isinstance(k, tuple):
            p(f"{k[0]}\t{k[1]}\t{v}\t{q(rd_len[k], .5)}")
        else:
            p(f"{k}\t-\t{v}\t-")
    p("\njunctions (per edge): neighbour\torigin\tn\tmito_bp(p10/p50/p90/max)\tflank_bp_in_read(p10/p50/p90/max)")
    for k in sorted(seg_len):
        a, b = seg_len[k], flank_len[k]
        p(f"{k[0]}\t{'organelle' if k[1] else 'NUMT'}\t{len(a)}\t{q(a,.1)}/{q(a,.5)}/{q(a,.9)}/{max(a)}\t"
          f"{q(b,.1)}/{q(b,.5)}/{q(b,.9)}/{max(b)}")
    p("\nmito blocks >=15 kb with both sides observable (left | right): " + str(dict(both_sides)))
    p("\nmost frequent mito/satellite junction points (NUMT): satellite, mt position (100 bp bin), side in read, strand, n")
    tot_bp = sum(bp_mito_mt.values())
    for k, v in bp_mito_mt.most_common(15):
        p(f"{k[0]}\t{k[1]}\t{k[2]}\t{k[3]}\t{v}\t{100*v/tot_bp:.1f}%")
    p(f"total mito/satellite edges with coordinate: {tot_bp}")
    p("\nnon-collinear internal mito|mito junctions (NUMT): end_pos, strand, start_pos, strand, reads")
    for k, v in internal.most_common(10):
        p("\t".join(map(str, k)) + f"\t{v}")
    p("\nidentity vs organellar mtDNA (CQ947), % of mito bases per category")
    p("category\tbp\t<90\t90-92\t93-95\t96-97\t98\t99-100")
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
        fh.write("read\tlength\tmito_start\tmito_end\tside\tneighbour\tmean_ident\tpos_mt\n")
        for r in junc_rows:
            fh.write("\t".join(map(str, r)) + "\n")


for s in sys.argv[1:]:
    analyse(s)
