#!/usr/bin/env python3
# 06_enrich_gene_gff.py
# Injeta anotacao funcional compacta (product, pfam, interpro, kegg_ko, cog, go_count,
# signalp, phobius, rep_protein) nas linhas gene/mRNA do GFF EGAPx, para o hovercard do
# JBrowse. Listas completas (GO/Reactome) NAO entram no GFF (ficam nas TSV p/ ficha do gene).
# Valores sao percent-encoded para manter o GFF3 valido. Regenera a track de genes.
import os, re, sys, csv, subprocess

# alguns campos (ex.: reactome_ips) passam de 128 KB; eleva o limite do csv com seguranca
_m = sys.maxsize
while True:
    try: csv.field_size_limit(_m); break
    except OverflowError: _m = int(_m / 10)

PROJ  = os.path.expanduser("~/projetos/asf/capixaba")
EGAPX = f"{PROJ}/anotacao/egapx/out_Mcapixaba_final_egapx_rnaseq"
GENE_GFF = f"{EGAPX}/complete.genomic.gff"
BYGENE   = f"{PROJ}/portal_mcapixaba_final/data_processed/functional_annotation/Mcapixaba_functional_by_gene.tsv"
JB       = f"{PROJ}/portal_mcapixaba_final/jbrowse"
OUTGZ    = f"{JB}/tracks/genes/Mcapixaba_EGAPx_genes.sorted.gff3.gz"
TMP      = f"{JB}/tracks/genes/_enriched.gff3"

for p in (GENE_GFF, BYGENE):
    if not os.path.isfile(p): sys.exit(f"NAO ENCONTREI: {p}")

def enc(v):  # percent-encode chars reservados do GFF3
    if v is None: return ""
    for a, b in [("%", "%25"), ("\t", "%09"), (";", "%3B"), ("=", "%3D"),
                 ("&", "%26"), (",", "%2C")]:
        v = v.replace(a, b)
    return v

# ---------- 1. carrega anotacao funcional por gene ----------
fn = {}
with open(BYGENE) as fh:
    r = csv.DictReader(fh, delimiter="\t")
    for row in r:
        go = row.get("go", "")
        interpro_accs = "|".join(x.split(":")[0] for x in row["interpro"].split("|") if x) if row.get("interpro") else ""
        fn[row["gene_id"]] = {
            "product": row.get("product", ""),
            "rep_protein": row.get("rep_protein", ""),
            "interpro": interpro_accs,
            "pfam": row.get("pfam", ""),
            "kegg_ko": row.get("kegg_ko", ""),
            "cog": row.get("cog_category", ""),
            "go_count": str(len([g for g in go.split("|") if g])) if go else "0",
            "signalp": row.get("signalp", ""),
            "phobius": row.get("phobius", ""),
        }

def extra_attrs(gid, has_product):
    d = fn.get(gid)
    if not d: return ""
    parts = []
    if d["product"] and not has_product: parts.append(f'product={enc(d["product"])}')
    for key in ("rep_protein", "interpro", "pfam", "kegg_ko", "cog", "signalp", "phobius"):
        if d[key]: parts.append(f"{key}={enc(d[key])}")
    if d["go_count"] != "0": parts.append(f'go_count={d["go_count"]}')
    return (";" + ";".join(parts)) if parts else ""

def gid_of(attr, is_gene):
    m = re.search(r'(?:^|;)ID=gene-([^;]+)', attr) if is_gene else re.search(r'(?:^|;)Parent=gene-([^;]+)', attr)
    return m.group(1) if m else None

# ---------- 2. reescreve o GFF com atributos extras em gene/mRNA ----------
with open(GENE_GFF) as fh, open(TMP, "w") as out:
    for line in fh:
        if line.startswith("#"):
            out.write(line); continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9: out.write(line); continue
        typ, a9 = f[2], f[8]
        if typ in ("gene", "pseudogene"):
            gid = gid_of(a9, True)
            if gid: f[8] = a9 + extra_attrs(gid, "product=" in a9)
        elif typ == "mRNA":
            gid = gid_of(a9, False)
            if gid: f[8] = a9 + extra_attrs(gid, True)   # mRNA ja tem product
        out.write("\t".join(f) + "\n")

# ---------- 3. sort + bgzip + tabix (sobrescreve a track) ----------
sorted_gff = TMP.replace("_enriched.gff3", "_enriched.sorted.gff3")
with open(sorted_gff, "w") as out:
    out.write("##gff-version 3\n")
    subprocess.run("grep -v '^#' %s | sort -k1,1 -k4,4n -k5,5n" % TMP,
                   shell=True, stdout=out, check=True)
subprocess.run(f"bgzip -f -c {sorted_gff} > {OUTGZ}", shell=True, check=True)
subprocess.run(f"tabix -f -p gff {OUTGZ}", shell=True, check=True)
os.remove(TMP); os.remove(sorted_gff)

n = subprocess.run(f"zcat {OUTGZ} | grep -vc '^#'", shell=True, capture_output=True, text=True).stdout.strip()
print(f"Track de genes enriquecida: {OUTGZ} ({n} features)")
print("Exemplo (gene com anotacao):")
subprocess.run(f"zcat {OUTGZ} | awk '$3==\"gene\"' | grep -m1 'pfam=' | cut -c1-320", shell=True)
print("\nConfig.json inalterado (mesmo nome de arquivo). Reinicie o serve.sh e recarregue.")
