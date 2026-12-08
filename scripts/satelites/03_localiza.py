#!/usr/bin/env python3
"""Localiza na montagem os representantes das famílias mais abundantes.

Uso: 03_localiza.py [N_FAMILIAS]   (famílias com < 50% de McapSat01/02)
"""
import os, subprocess, sys
from collections import defaultdict

D = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ASM = "/home/thiagomafra/projetos/asf/capixaba/sintenia/vs_mquadri/mcap_final_sorted.fa"
OUT = f"{D}/04_localizacao"
os.makedirs(OUT, exist_ok=True)
N = int(sys.argv[1]) if len(sys.argv) > 1 else 20
MIN_ID = 75.0
CLUSTER = 5_000     # bp mínimos para contar um cromossomo como "com a família"
WIN = 1_000_000


def merge(iv, gap=0):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + 1 + gap:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


size = lambda iv: sum(e - s + 1 for s, e in iv)

seqs = {}
for block in open(f"{D}/03_familias/representantes.fa").read().split(">")[1:]:
    h, s = block.split("\n", 1)
    seqs[h.split()[0]] = s.replace("\n", "")

sel = []
for line in open(f"{D}/03_familias/familias.tsv").read().splitlines()[1:]:
    x = line.split("\t")
    if float(x[6]) + float(x[7]) < 0.5:
        sel.append(x[0])
    if len(sel) == N:
        break

q = f"{OUT}/candidatos_multimero.fa"
with open(q, "w") as o:
    for f in sel:
        s = seqs[f]
        o.write(f">{f}\n{(s * (1000 // len(s) + 2))[:max(1000, 2 * len(s))]}\n")

db = f"{OUT}/montagem_db"
if not os.path.exists(db + ".nsq") and not os.path.exists(db + ".00.nsq"):
    subprocess.run(["makeblastdb", "-in", ASM, "-dbtype", "nucl", "-out", db],
                   check=True, stdout=subprocess.DEVNULL)

length = {l.split("\t")[0]: int(l.split("\t")[1])
          for l in open("/home/thiagomafra/projetos/asf/capixaba/mcap_final_genome.fa.fai")}

iv = defaultdict(lambda: defaultdict(list))
p = subprocess.Popen(
    ["blastn", "-task", "blastn", "-db", db, "-query", q, "-evalue", "1e-5", "-dust", "no",
     "-soft_masking", "false", "-num_threads", "16", "-mt_mode", "1",
     "-max_target_seqs", "100000", "-outfmt", "6 qseqid sseqid pident sstart send"],
    stdout=subprocess.PIPE, text=True)
for line in p.stdout:
    f, s, pid, a, b = line.split("\t")
    if float(pid) < MIN_ID:
        continue
    a, b = sorted((int(a), int(b)))
    iv[f][s].append((a, b))
if p.wait():
    sys.exit("blastn falhou")

chroms = [f"Chr0{i}" for i in range(1, 10)]
with open(f"{OUT}/por_cromossomo.tsv", "w") as o, open(f"{OUT}/janelas_1Mb.tsv", "w") as w, \
     open(f"{OUT}/arranjos.bed", "w") as bed:
    o.write("familia\ttotal_kb\tkb_cromossomos\tkb_nao_posicionados\tn_chr_ge5kb\t" +
            "\t".join(f"{c}_kb" for c in chroms) + "\t" +
            "\t".join(f"{c}_frac_maior_janela" for c in chroms) + "\n")
    w.write("familia\tchr\tinicio\tbp\n")
    for f in sel:
        per = {}
        for s, v in iv[f].items():
            m = merge(v, gap=50)
            per[s] = size(m)
            for a, b in m:
                bed.write(f"{s}\t{a - 1}\t{b}\t{f}\n")
        kb, conc = [], []
        for c in chroms:
            win = defaultdict(int)
            for a, b in merge(iv[f].get(c, []), gap=50):
                for k in range(a // WIN, b // WIN + 1):
                    win[k] += min(b, (k + 1) * WIN - 1) - max(a, k * WIN) + 1
            for k in sorted(win):
                w.write(f"{f}\t{c}\t{k * WIN}\t{win[k]}\n")
            tot = per.get(c, 0)
            kb.append(tot / 1000)
            # fração da família no cromossomo concentrada na janela mais rica
            conc.append(max(win.values()) / tot if tot else 0)
        tot = sum(per.values()) / 1000
        o.write(f"{f}\t{tot:.0f}\t{sum(kb):.0f}\t{tot - sum(kb):.0f}\t"
                f"{sum(k * 1000 >= CLUSTER for k in kb)}\t" +
                "\t".join(f"{k:.1f}" for k in kb) + "\t" +
                "\t".join(f"{c:.2f}" for c in conc) + "\n")
print(f"{len(sel)} famílias localizadas")
