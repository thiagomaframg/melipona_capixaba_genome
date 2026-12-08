#!/usr/bin/env python3
"""Integridade dos 13 CDS: tblastn (código 5) das proteínas de M. scutellaris (KP202303)
contra a organela reconstruída (CQ947 e CP743), o mitogenoma curado, o contig
ptg002539l_1 e o consenso NUMT principal. Um gene íntegro aparece em um único alinhamento
longo, sem códons de parada.
Uso: python3 -I -B scripts/14_genes_integros.py
"""
import re
import subprocess
import tempfile

exec(open(__file__.replace("14_genes_integros.py", "13_comparar_mitogenoma_curado.py")).read().split("org = one(")[0])
ms, mf = parse_gb(f"{C}/montagem/mitogenoma/Mscutellaris_mtDNA_full.gb")
prots = {}
for f in mf:
    if f["type"] != "CDS":
        continue
    a, b = [int(x) for x in re.findall(r"\d+", f["loc"])][:2]
    nt = ms[a - 1:b]
    if f["loc"].startswith("complement"):
        nt = rc(nt)
    prots[f["gene"]] = "".join(CODE.get(nt[i:i + 3], "X") for i in range(0, len(nt) - len(nt) % 3, 3)).split("*")[0]
cur, _ = parse_gb(GB)
g = fasta(f"{R}/Mcapixaba.fasta")["ptg002539l_1"]
lib = fasta(f"{R}/Mcapixaba.repeatmodeler.consensi.fa.classified")
targets = {
    "organela_CQ947": one(f"{O}/01_busca/mtDNA_organela_CQ947.fa") * 2,
    "organela_CP743": one(f"{O}/01_busca/mtDNA_organela_CP743.fa") * 2,
    "contig_ptg002539l_1": g,
    "curado": cur * 2,
    "NUMT_rnd-2_family-3": next(v for k, v in lib.items() if k.startswith("rnd-2_family-3#")),
}
out = ["gene\taa_scutellaris\t" + "\t".join(f"{t}: aa_alinhados/ident%/stops" for t in targets)]
with tempfile.TemporaryDirectory() as tmp:
    for k, v in targets.items():
        open(f"{tmp}/{k}.fa", "w").write(f">{k}\n{v}\n")
    for gene, p in prots.items():
        open(f"{tmp}/q.fa", "w").write(f">{gene}\n{p}\n")
        row = [gene, str(len(p))]
        for k in targets:
            res = subprocess.run(
                ["tblastn", "-db_gencode", "5", "-seg", "no", "-comp_based_stats", "0", "-evalue", "1e-3",
                 "-query", f"{tmp}/q.fa", "-subject", f"{tmp}/{k}.fa",
                 "-outfmt", "6 bitscore qstart qend pident sseq"],
                capture_output=True, text=True, check=True).stdout.split("\n")
            hits = [l.split("\t") for l in res if l]
            if hits:
                h = max(hits, key=lambda x: float(x[0]))
                row.append(f"{int(h[2])-int(h[1])+1}/{float(h[3]):.1f}/{h[4].count('*')}")
            else:
                row.append("-")
        out.append("\t".join(row))
txt = "\n".join(out) + "\n"
print(txt)
open(f"{O}/03_tabelas/T30_genes_integros.tsv", "w").write(txt)
