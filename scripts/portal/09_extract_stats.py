#!/usr/bin/env python3
# 09_extract_stats.py
# Extrai as estatisticas que as paginas de conteudo vao mostrar, a partir dos arquivos
# ja presentes no chapolin. Nada e' transcrito a mao. Escreve data/stats.json + imprime resumo.
import os, re, sys, csv, json, gzip, glob
from collections import defaultdict, Counter

_m = sys.maxsize
while True:
    try: csv.field_size_limit(_m); break
    except OverflowError: _m = int(_m/10)

PROJ   = os.path.expanduser("~/projetos/asf/capixaba")
PORTAL = f"{PROJ}/portal_mcapixaba_final"
JB     = f"{PORTAL}/jbrowse"
DP     = f"{PORTAL}/data_processed/functional_annotation"
FAI    = f"{JB}/Mcapixaba_final_genome.fasta.gz.fai"
BYGENE = f"{DP}/Mcapixaba_functional_by_gene.tsv"
NCRNA  = f"{DP}/Mcapixaba_ncrnas.tsv"
os.makedirs(f"{PORTAL}/data", exist_ok=True)
stats = {}

def n50(lengths):
    s = sorted(lengths, reverse=True); half = sum(s)/2; c = 0
    for L in s:
        c += L
        if c >= half: return L
    return 0

# ---------- 1. assembly (.fai) ----------
chr_sizes, unplaced = {}, []
with open(FAI) as fh:
    for line in fh:
        name, length = line.split("\t")[:2]; length = int(length)
        if re.match(r'^Chr', name): chr_sizes[name] = length
        else: unplaced.append(length)
all_len = list(chr_sizes.values()) + unplaced
stats["assembly"] = {
    "total_bp": sum(all_len), "n_seqs": len(all_len),
    "n_chr": len(chr_sizes), "n_unplaced": len(unplaced),
    "chr_span_bp": sum(chr_sizes.values()), "unplaced_span_bp": sum(unplaced),
    "scaffold_n50": n50(all_len), "largest": max(all_len), "smallest": min(all_len),
    "chromosomes": [{"name": k, "bp": v} for k, v in sorted(chr_sizes.items())],
}
print(f"[assembly] {stats['assembly']['total_bp']:,} bp, {len(chr_sizes)} Chr, {len(unplaced)} unplaced, N50 {stats['assembly']['scaffold_n50']:,}")

# ---------- 2. BUSCO (genoma e proteina) ----------
busco = []
for ss in glob.glob(f"{PROJ}/**/short_summary*.txt", recursive=True):
    txt = open(ss).read()
    m = re.search(r'C:([\d.]+)%\[S:([\d.]+)%,D:([\d.]+)%\],F:([\d.]+)%,M:([\d.]+)%,n:(\d+)', txt)
    if m:
        mode = "protein" if ("prot" in ss.lower()) else ("genome" if ("busco_final" in ss or "genome" in ss.lower()) else "?")
        busco.append({"path": ss, "mode": mode, "C": float(m.group(1)), "S": float(m.group(2)),
                      "D": float(m.group(3)), "F": float(m.group(4)), "M": float(m.group(5)), "n": int(m.group(6))})
stats["busco"] = busco
for b in busco: print(f"[busco:{b['mode']}] C={b['C']} S={b['S']} D={b['D']} F={b['F']} M={b['M']} n={b['n']}")

# ---------- 3. anotacao / funcional ----------
genes_per_chr = Counter(); cog = Counter(); pfam = Counter(); go = Counter()
cov = Counter(); total_coding = 0
with open(BYGENE) as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        chrom = row["seqid"] if re.match(r'^Chr', row["seqid"]) else "unplaced"
        if row["biotype"] == "protein_coding":
            total_coding += 1; genes_per_chr[chrom] += 1
            for c in (row.get("cog_category") or ""):
                if c.isalpha(): cog[c] += 1
            for pf in filter(None, (row.get("pfam") or "").split("|")): pfam[pf] += 1
            for g in filter(None, (row.get("go") or "").split("|")): go[g] += 1
            if row.get("interpro"): cov["interpro"] += 1
            if row.get("pfam"): cov["pfam"] += 1
            if row.get("go"): cov["go"] += 1
            if row.get("kegg_ko"): cov["kegg"] += 1
            if row.get("eggnog_desc") or row.get("eggnog_ogs"): cov["eggnog"] += 1
            if row.get("signalp"): cov["signalp"] += 1
stats["annotation"] = {
    "protein_coding": total_coding,
    "genes_per_chr": [{"chr": k, "n": genes_per_chr[k]} for k in
                      [f"Chr{n:02d}" for n in range(1, 10)] + ["unplaced"]],
    "coverage": dict(cov),
    "cog": [{"cat": k, "n": v} for k, v in cog.most_common()],
    "top_pfam": [{"pfam": k, "n": v} for k, v in pfam.most_common(25)],
    "top_go": [{"go": k, "n": v} for k, v in go.most_common(25)],
}
print(f"[annot] coding={total_coding}  cobertura={dict(cov)}")

# ---------- 4. ncRNAs ----------
nc = Counter()
with open(NCRNA) as fh:
    for row in csv.DictReader(fh, delimiter="\t"): nc[row["type"]] += 1
stats["ncrna"] = {"by_type": [{"type": k, "n": v} for k, v in nc.most_common()], "total": sum(nc.values())}
print(f"[ncrna] {dict(nc)}")

# ---------- 5. cobertura de repeats (merge de intervalos das tracks) ----------
def merged_bp(gz):
    iv = defaultdict(list)
    with gzip.open(gz, "rt") as fh:
        for line in fh:
            if line.startswith("#"): continue
            f = line.split("\t")
            if len(f) < 5: continue
            iv[f[0]].append((int(f[3]), int(f[4])))
    tot = 0
    for s, lst in iv.items():
        lst.sort(); cs, ce = lst[0]
        for a, b in lst[1:]:
            if a <= ce + 1: ce = max(ce, b)
            else: tot += ce - cs + 1; cs, ce = a, b
        tot += ce - cs + 1
    return tot

G = stats["assembly"]["total_bp"]
rep = {}
for key, path in [("McapSat01", f"{JB}/tracks/satellites/Mcapixaba_McapSat01.sorted.gff3.gz"),
                  ("McapSat02", f"{JB}/tracks/satellites/Mcapixaba_McapSat02.sorted.gff3.gz"),
                  ("interspersed", f"{JB}/tracks/repeats/Mcapixaba_interspersed_repeats.sorted.gff3.gz"),
                  ("simple", f"{JB}/tracks/repeats/Mcapixaba_simple_repeats.sorted.gff3.gz")]:
    if os.path.isfile(path):
        bp = merged_bp(path); rep[key] = {"bp": bp, "pct": round(100*bp/G, 2)}
        print(f"[repeat] {key}: {bp/1e6:.1f} Mb ({rep[key]['pct']}%)")
stats["repeats"] = rep

json.dump(stats, open(f"{PORTAL}/data/stats.json", "w"), indent=1)
print(f"\nstats.json escrito em {PORTAL}/data/stats.json")
