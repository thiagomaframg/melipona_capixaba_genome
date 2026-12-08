#!/usr/bin/env python3
# 05_integrate_functional.py
# Integra a anotacao estrutural EGAPx com eggNOG-mapper e InterProScan, por gene.
# - Normaliza IDs (remove prefixo gnl|WGS:ZZZZ|).
# - eggNOG lido pelo cabeçalho (#query...). InterProScan lido por posicao, com
#   deteccao do numero de colunas e relatorio do esquema (nao adivinha em silencio).
# - Ausente = campo vazio. Nao inventa valores.
# Saidas em portal_mcapixaba_final/data_processed/.
import os, re, json, csv, sys
from collections import defaultdict

PROJ  = os.path.expanduser("~/projetos/asf/capixaba")
EGAPX = f"{PROJ}/anotacao/egapx/out_Mcapixaba_final_egapx_rnaseq"
GENE_GFF  = f"{EGAPX}/complete.genomic.gff"
EGGNOG    = f"{EGAPX}/functional_annotation/eggnog_mapper_run/full_eukaryota/Mcapixaba_EGAPx_eggnog_eukaryota.emapper.annotations"
IPS_TSV   = f"{EGAPX}/functional_annotation/interproscan6/Mcapixaba_go_pathways_out/mcap_proteins_longest.faa.tsv"
PROT_LONG = f"{EGAPX}/mcap_proteins_longest.faa"

OUT  = f"{PROJ}/portal_mcapixaba_final/data_processed/functional_annotation"
SUMD = f"{PROJ}/portal_mcapixaba_final/data_processed/summary_tables"
os.makedirs(OUT, exist_ok=True); os.makedirs(SUMD, exist_ok=True)

for p in (GENE_GFF, EGGNOG, IPS_TSV, PROT_LONG):
    if not os.path.isfile(p): sys.exit(f"NAO ENCONTREI: {p}")

def strip_prefix(x):
    x = x.strip()
    return x.split("|")[-1] if x.startswith("gnl|") else x

def attrs(c9):
    d = {}
    for kv in c9.rstrip(";").split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1); d[k] = v
    return d

def gid_from(x): return re.sub(r'^gene-', '', x)

# ---------- 1. GFF: genes, biotipos, coords, produtos, ncRNAs ----------
genes, gene_product, ncrnas = {}, {}, []
NC_TYPES = ("rRNA","tRNA","snRNA","snoRNA","scaRNA","lncRNA","ncRNA","pseudogenic_rRNA","transcript")
with open(GENE_GFF) as fh:
    for line in fh:
        if line.startswith("#"): continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9: continue
        seqid, src, typ, start, end, sc, strand, ph, a9 = f[:9]
        A = attrs(a9)
        if typ in ("gene", "pseudogene"):
            gid = gid_from(A.get("ID", ""))
            genes[gid] = {"gene_id": gid, "seqid": seqid, "start": start, "end": end,
                          "strand": strand, "biotype": A.get("gene_biotype", typ),
                          "gene_symbol": A.get("gene", ""), "description": A.get("description", "")}
        elif typ == "mRNA":
            par = gid_from(A.get("Parent", ""))
            if par and A.get("product") and not gene_product.get(par):
                gene_product[par] = A["product"]
        elif typ in NC_TYPES:
            ncrnas.append({"rna_id": re.sub(r'^rna-', '', A.get("ID", "")),
                           "gene_id": gid_from(A.get("Parent", "")), "type": typ, "seqid": seqid,
                           "start": start, "end": end, "strand": strand,
                           "product": A.get("product", ""), "description": A.get("description", ""),
                           "anticodon": A.get("anticodon", "")})

# ---------- 2. proteinas representantes -> gene ----------
gene2rep = {}
with open(PROT_LONG) as fh:
    for line in fh:
        if line.startswith(">"):
            pid = strip_prefix(line[1:].split()[0])
            gene2rep[re.sub(r'-P\d+$', '', pid)] = pid

# ---------- 3. eggNOG (por cabecalho) ----------
egg = {}
with open(EGGNOG) as fh:
    header = None
    for line in fh:
        if line.startswith("##"): continue
        if line.startswith("#query"):
            header = line.lstrip("#").rstrip("\n").split("\t"); continue
        if line.startswith("#") or not header: continue
        f = line.rstrip("\n").split("\t")
        if len(f) < len(header): continue
        row = dict(zip(header, f))
        egg[strip_prefix(row["query"])] = row

# ---------- 4. InterProScan (posicional, com deteccao de esquema) ----------
ips = defaultdict(lambda: {"interpro": {}, "pfam": set(), "go": set(),
                           "path": set(), "signalp": False, "phobius": False})
ncol, analyses = None, defaultdict(int)
with open(IPS_TSV) as fh:
    for line in fh:
        if not line.strip(): continue
        f = line.rstrip("\n").split("\t")
        if ncol is None: ncol = len(f)
        pid = strip_prefix(f[0])
        analysis = f[3] if len(f) > 3 else ""
        analyses[analysis] += 1
        sig = f[4] if len(f) > 4 else ""
        if len(f) > 12 and f[11] and f[11] != "-":
            ips[pid]["interpro"][f[11]] = f[12]
        if analysis.lower() == "pfam" and sig and sig != "-":
            ips[pid]["pfam"].add(sig)
        al = analysis.lower()
        if "signalp" in al: ips[pid]["signalp"] = True
        if "phobius" in al: ips[pid]["phobius"] = True
        if len(f) > 13 and f[13] and f[13] != "-":
            ips[pid]["go"].update(re.findall(r'GO:\d+', f[13]))
        if len(f) > 14 and f[14] and f[14] != "-":
            ips[pid]["path"].add(f[14])

print(f"[IPS] colunas detectadas: {ncol}  (GO={'sim' if (ncol or 0)>13 else 'nao'}, "
      f"pathways={'sim' if (ncol or 0)>14 else 'nao'})")
print("[IPS] analises encontradas:", ", ".join(f"{k}({v})" for k, v in sorted(analyses.items())))

def J(x): return "|".join(sorted(x)) if isinstance(x, (set, list)) else (x or "")
def clean(x): return "" if x in ("-", None) else x

# ---------- 5. tabela por gene ----------
by_gene_cols = ["gene_id","seqid","start","end","strand","biotype","gene_symbol","product",
                "rep_protein","interpro","pfam","go","kegg_ko","kegg_pathway","cog_category",
                "eggnog_desc","eggnog_ogs","ec","cazy","reactome_ips","signalp","phobius"]
with open(f"{OUT}/Mcapixaba_functional_by_gene.tsv", "w", newline="") as out:
    w = csv.writer(out, delimiter="\t"); w.writerow(by_gene_cols)
    stats = defaultdict(int)
    for gid, g in sorted(genes.items()):
        rep = gene2rep.get(gid, "")
        ip = ips.get(rep, {}); eg = egg.get(rep, {})
        product = g["description"] or gene_product.get(gid, "") or clean(eg.get("Description", ""))
        interpro = "|".join(f"{k}:{v}" for k, v in sorted(ip.get("interpro", {}).items()))
        pfam = J(ip.get("pfam", set())) or clean(eg.get("PFAMs", ""))
        go   = J(ip.get("go", set()))
        w.writerow([gid, g["seqid"], g["start"], g["end"], g["strand"], g["biotype"],
                    g["gene_symbol"], product, rep, interpro, pfam, go,
                    clean(eg.get("KEGG_ko","")), clean(eg.get("KEGG_Pathway","")),
                    clean(eg.get("COG_category","")), clean(eg.get("Description","")),
                    clean(eg.get("eggNOG_OGs","")), clean(eg.get("EC","")),
                    clean(eg.get("CAZy","")), J(ip.get("path", set())),
                    "yes" if ip.get("signalp") else "", "yes" if ip.get("phobius") else ""])
        stats["genes"] += 1
        if g["biotype"] == "protein_coding": stats["protein_coding"] += 1
        if g["biotype"] == "pseudogene": stats["pseudogene"] += 1
        if rep in ips: stats["with_ips"] += 1
        if interpro: stats["with_interpro"] += 1
        if pfam: stats["with_pfam"] += 1
        if go: stats["with_go"] += 1
        if rep in egg: stats["with_eggnog"] += 1
        if clean(eg.get("KEGG_ko","")): stats["with_kegg"] += 1
        if clean(eg.get("CAZy","")): stats["with_cazy"] += 1

# ---------- 6. ncRNAs ----------
with open(f"{OUT}/Mcapixaba_ncrnas.tsv", "w", newline="") as out:
    w = csv.writer(out, delimiter="\t")
    w.writerow(["rna_id","gene_id","type","seqid","start","end","strand","product","anticodon"])
    for n in ncrnas:
        w.writerow([n["rna_id"], n["gene_id"], n["type"], n["seqid"], n["start"], n["end"],
                    n["strand"], n["product"] or n["description"], n["anticodon"]])

# ---------- 7. tabela de busca unificada (genes + ncRNAs) ----------
with open(f"{OUT}/Mcapixaba_gene_search_table.tsv", "w", newline="") as out:
    w = csv.writer(out, delimiter="\t")
    w.writerow(["record_id","kind","display","seqid","start","end","strand","biotype","product","searchable"])
    nrec = 0
    for gid, g in sorted(genes.items()):
        rep = gene2rep.get(gid, ""); ip = ips.get(rep, {}); eg = egg.get(rep, {})
        product = g["description"] or gene_product.get(gid, "") or clean(eg.get("Description",""))
        searchable = " ".join(filter(None, [
            gid, g["gene_symbol"], product, "|".join(ip.get("interpro", {}).keys()),
            J(ip.get("pfam", set())), J(ip.get("go", set())),
            clean(eg.get("KEGG_ko","")), clean(eg.get("COG_category",""))]))
        w.writerow([gid, "gene", g["gene_symbol"] or gid, g["seqid"], g["start"], g["end"],
                    g["strand"], g["biotype"], product, searchable]); nrec += 1
    for n in ncrnas:
        w.writerow([n["rna_id"], "ncRNA", n["rna_id"], n["seqid"], n["start"], n["end"],
                    n["strand"], n["type"], n["product"] or n["description"],
                    " ".join(filter(None, [n["rna_id"], n["type"], n["product"]]))]); nrec += 1

# ---------- 8. resumo ----------
summary = dict(stats); summary["ncrna_transcripts"] = len(ncrnas)
summary["search_records"] = nrec; summary["ips_columns"] = ncol
with open(f"{SUMD}/Mcapixaba_portal_summary.json", "w") as out:
    json.dump(summary, out, indent=2)
print("\nResumo:")
for k, v in summary.items(): print(f"  {k:20s} {v}")
print(f"\nSaidas em: {OUT}")
