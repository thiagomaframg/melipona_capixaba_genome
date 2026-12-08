#!/usr/bin/env python3
"""Agrupa os consensos do TRF em famílias e mede a abundância nas reads.

1. Em cada read, mantém arranjos não redundantes (maior score primeiro).
2. Agrupa consensos de período >= MIN_P por BLAST contra o representante em
   multímero (insensível à fase da unidade e a monômero x dímero).
"""
import glob, os, subprocess, sys
from collections import defaultdict

D = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = f"{D}/03_familias"
os.makedirs(OUT, exist_ok=True)

MIN_P = 20          # período mínimo para entrar no agrupamento
MIN_SPAN = 300      # tamanho mínimo do arranjo na read (bp)
MIN_ID = 75.0       # identidade mínima com o representante
MIN_COV = 0.70      # fração do consenso coberta pelo representante
MAX_FAM = 1500      # limite de famílias


def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def size(iv):
    return sum(e - s + 1 for s, e in iv)


def overlap(s, e, iv):
    return sum(max(0, min(e, b) - max(s, a) + 1) for a, b in iv)


total_bp = 0
with open(f"{D}/01_amostra/hifi_amostra.fa") as fh:
    for line in fh:
        if not line.startswith(">"):
            total_bp += len(line.strip())

# intervalos dos satélites conhecidos em cada read
known = defaultdict(lambda: defaultdict(list))
for f in glob.glob(f"{D}/02_trf/known/*.tsv"):
    for line in open(f):
        q, s, pid, ln, qs, qe, bs = line.split("\t")
        known[q][s].append((int(qs), int(qe)))
known = {q: {s: merge(v) for s, v in d.items()} for q, d in known.items()}

# TRF
hits = defaultdict(list)
for f in glob.glob(f"{D}/02_trf/dat/*.dat"):
    read = None
    for line in open(f):
        if line.startswith("@"):
            read = line[1:].split()[0]
            continue
        x = line.split()
        if len(x) < 15:
            continue
        s, e, per, score = int(x[0]), int(x[1]), int(x[2]), int(x[7])
        hits[read].append((score, s, e, per, x[13]))

arrays = []          # (read, s, e, periodo, consenso)
micro = []
tr_all = 0
for read, hs in hits.items():
    used = []
    for score, s, e, per, cons in sorted(hs, reverse=True):
        if overlap(s, e, used) > 0.3 * (e - s + 1):
            continue
        used = merge(used + [[s, e]])
        if e - s + 1 < MIN_SPAN:
            continue
        (arrays if per >= MIN_P else micro).append((read, s, e, per, cons))
    tr_all += size(used)

# consensos idênticos viram uma única entrada
uniq = defaultdict(list)
for i, a in enumerate(arrays):
    uniq[a[4]].append(i)
seqs = list(uniq)
weight = [sum(arrays[i][2] - arrays[i][1] + 1 for i in uniq[c]) for c in seqs]
order = sorted(range(len(seqs)), key=lambda i: -weight[i])
print(f"arranjos: {len(arrays)}  consensos distintos: {len(seqs)}", flush=True)

qfa = f"{OUT}/consensos.fa"
with open(qfa, "w") as o:
    for i in order:
        c = seqs[i]
        # unidades curtas são repetidas para o BLAST ter comprimento útil
        k = 1
        while len(c) * k < 100:
            k += 1
        o.write(f">c{i}\n{c * k}\n")
subprocess.run(["makeblastdb", "-in", qfa, "-dbtype", "nucl", "-parse_seqids"],
               check=True, stdout=subprocess.DEVNULL)

fam = {}             # índice do consenso -> família
reps = []
for i in order:
    if i in fam:
        continue
    if len(reps) >= MAX_FAM:
        break
    n = len(reps)
    rep = seqs[i]
    fam[i] = n
    reps.append(i)
    # BLAST invertido: representante (multímero) contra todos os consensos
    mult = rep * max(3, 4200 // len(rep) + 1)
    mult = mult[:max(4200, 3 * len(rep))]
    r = subprocess.run(
        ["blastn", "-task", "blastn", "-db", qfa, "-query", "-", "-evalue", "1e-5",
         "-dust", "no", "-soft_masking", "false", "-num_threads", "8", "-mt_mode", "0",
         "-max_target_seqs", "10000000", "-max_hsps", "50",
         "-outfmt", "6 sseqid pident sstart send slen"],
        input=f">rep\n{mult}\n", capture_output=True, text=True, check=True)
    cov = defaultdict(list)
    slen = {}
    for line in r.stdout.splitlines():
        sid, pid, a, b, ln = line.split("\t")
        if float(pid) < MIN_ID:
            continue
        j = int(sid.rstrip("|").split("|")[-1].lstrip("c"))
        a, b = sorted((int(a), int(b)))
        cov[j].append((a, b))
        slen[j] = int(ln)
    for j, iv in cov.items():
        if j not in fam and size(merge(iv)) >= MIN_COV * slen[j]:
            fam[j] = n

# resumo por família
agg = defaultdict(lambda: {"iv": defaultdict(list), "per": defaultdict(int)})
for j, n in fam.items():
    for i in uniq[seqs[j]]:
        read, s, e, per, _ = arrays[i]
        agg[n]["iv"][read].append((s, e))
        agg[n]["per"][per] += e - s + 1

rows = []
for n, d in agg.items():
    bp = 0
    ov = defaultdict(int)
    for read, iv in d["iv"].items():
        m = merge(iv)
        bp += size(m)
        for sat, kiv in known.get(read, {}).items():
            ov[sat] += sum(overlap(s, e, kiv) for s, e in m)
    rows.append((bp, n, len(d["iv"]), d["per"], ov))
rows.sort(key=lambda r: -r[0])

with open(f"{OUT}/familias.tsv", "w") as o, open(f"{OUT}/representantes.fa", "w") as rf:
    o.write("familia\tbp\tpct_reads_bp\tn_reads\tperiodo_rep\tperiodos_principais\t"
            "frac_McapSat01\tfrac_McapSat02\tGC_rep\n")
    for k, (bp, n, nreads, per, ov) in enumerate(rows, 1):
        rep = seqs[reps[n]]
        name = f"TR{k:03d}"
        top = ",".join(f"{p}({100 * v / sum(per.values()):.0f}%)"
                       for p, v in sorted(per.items(), key=lambda t: -t[1])[:4])
        fr = {s: v / bp for s, v in ov.items()}
        gc = 100 * (rep.count("G") + rep.count("C")) / len(rep)
        o.write(f"{name}\t{bp}\t{100 * bp / total_bp:.3f}\t{nreads}\t{len(rep)}\t{top}\t"
                f"{fr.get('McapSat01-2523', 0):.2f}\t{fr.get('McapSat02-197', 0):.2f}\t{gc:.1f}\n")
        rf.write(f">{name} period={len(rep)}\n{rep}\n")

def per_union(arr):
    d = defaultdict(list)
    for read, s, e, per, _ in arr:
        d[read].append((s, e))
    return sum(size(merge(v)) for v in d.values())


with open(f"{OUT}/totais.tsv", "w") as o:
    o.write("medida\tbp\tpct\n")
    sat_tot = defaultdict(int)
    union = 0
    for d in known.values():
        for s, iv in d.items():
            sat_tot[s] += size(iv)
        union += size(merge([x for iv in d.values() for x in iv]))
    items = [("amostra_total", total_bp), ("TRF_qualquer_periodo", tr_all),
             (f"TRF_periodo>={MIN_P}", per_union(arrays)),
             ("TRF_em_familias", sum(r[0] for r in rows)),
             ("conhecidos_uniao", union)] + sorted(sat_tot.items())
    items.append((f"microssatelites_periodo<{MIN_P}", sum(a[2] - a[1] + 1 for a in micro)))
    for k, v in items:
        o.write(f"{k}\t{v}\t{100 * v / total_bp:.2f}\n")
print(f"famílias: {len(rows)}")
