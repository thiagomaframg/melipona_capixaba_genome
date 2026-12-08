#!/usr/bin/env python3
"""Checks the read edges classified as "other" (non-satellite neighbour): in a random
sample (fixed seed) per mtDNA position range, realigns the 500 bp window next to the
mito segment against McapSat01/02 with sensitive blastn (word 11).
Usage: python3 -I -B scripts/16_unclassified_edges.py CQ947 CP743
"""
import gzip
import random
import subprocess
import sys
import tempfile
from collections import defaultdict

C = "/home/thiagomafra/projetos/asf/capixaba"
R = f"{C}/anotacao/repeats/Mcapixaba_repeat_annotation"
O = f"{C}/anotacao/repeats/numt_revisao"
N = 600
sats, k = {}, None
for l in open(f"{R}/Mcapixaba.known_satellites.fa"):
    if l[0] == ">":
        k = l[1:].split()[0].split("#")[0]
        sats[k] = ""
    else:
        sats[k] += l.strip().upper()
out = ["sample\tgroup\tedges\tsampled\t>=50%_McapSat01\t>=50%_McapSat02\t>=50%_mito\tnone"]
org = "".join(l.strip() for l in open(f"{O}/01_busca/mtDNA_organela_CQ947.fa") if l[0] != ">")
for s in sys.argv[1:]:
    groups = defaultdict(list)
    with gzip.open(f"{O}/02_reads/{s}.juncoes.tsv.gz", "rt") as fh:
        next(fh)
        for l in fh:
            r = l.rstrip("\n").split("\t")
            if r[5] != "other" or float(r[6]) >= 98 or r[7] == "NA":
                continue
            p = int(r[7])
            g = "mt 14,8-15,12 kb" if p >= 14800 else "mt 11,6-12,0 kb" if 11600 <= p < 12000 else "remaining"
            groups[g].append((r[0], int(r[2]), int(r[3]), r[4]))
    rnd = random.Random(1)
    pick = {g: rnd.sample(v, min(N, len(v))) for g, v in groups.items()}
    need = {x[0] for v in pick.values() for x in v}
    seqs, k = {}, None
    with open(f"{O}/02_reads/{s}.recrutados.fa") as fh:
        for l in fh:
            if l[0] == ">":
                k = l[1:].split()[0]
                keep = k in need
                if keep:
                    seqs[k] = []
            elif keep:
                seqs[k].append(l.strip().upper())
    seqs = {k: "".join(v) for k, v in seqs.items()}
    for g, v in sorted(pick.items()):
        with tempfile.TemporaryDirectory() as tmp:
            with open(f"{tmp}/q.fa", "w") as fq:
                for i, (rid, a, b, side) in enumerate(v):
                    w = seqs[rid][a - 500:a] if side == "left" else seqs[rid][b:b + 500]
                    fq.write(f">w{i}\n{w}\n")
            with open(f"{tmp}/db.fa", "w") as fd:
                for name, q in sats.items():
                    fd.write(f">{name}\n{q * (2 if len(q) > 1000 else 8)}\n")
                fd.write(f">mito\n{org + org}\n")
            res = subprocess.run(
                ["blastn", "-task", "blastn", "-dust", "no", "-soft_masking", "false", "-evalue", "1e-5",
                 "-num_threads", "1", "-query", f"{tmp}/q.fa", "-subject", f"{tmp}/db.fa",
                 "-outfmt", "6 qseqid sseqid pident length qstart qend"],
                capture_output=True, text=True, check=True).stdout.split("\n")
        cov = defaultdict(set)
        for l in res:
            if not l:
                continue
            q, t, pid, ln, a, b = l.split("\t")
            cls = "McapSat01" if t.startswith("McapSat01") else "McapSat02" if t.startswith("McapSat02") else "mito"
            if float(pid) >= (80 if cls == "mito" else 70) and int(ln) >= (100 if cls == "mito" else 60):
                cov[(q, cls)].update(range(int(a) - 1, int(b)))
        cnt = defaultdict(int)
        for i in range(len(v)):
            c = {x: len(cov.get((f"w{i}", x), ())) for x in ("McapSat01", "McapSat02", "mito")}
            top = max(c, key=c.get)
            cnt[top if c[top] >= 250 else "none"] += 1
        out.append(f"{s}\t{g}\t{len(groups[g])}\t{len(v)}\t{cnt['McapSat01']}\t{cnt['McapSat02']}\t"
                   f"{cnt['mito']}\t{cnt['none']}")
txt = "\n".join(out) + "\n"
print(txt)
open(f"{O}/03_tabelas/T27_bordas_outro.tsv", "w").write(txt)
