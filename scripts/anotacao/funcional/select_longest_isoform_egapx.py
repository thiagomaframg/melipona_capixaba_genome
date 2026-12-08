#!/usr/bin/env python3

import re
from collections import defaultdict
from Bio import SeqIO

gff_file = "complete.genomic.gff"
protein_fasta = "complete.proteins.faa"

out_fasta = "egapx.longest_isoform_per_gene.proteins.faa"
out_map = "egapx.longest_isoform_per_gene.tsv"

# transcript/protein -> gene
mrna_to_gene = {}

def parse_attrs(attr):
    d = {}
    for field in attr.strip().split(";"):
        if not field:
            continue
        if "=" in field:
            k, v = field.split("=", 1)
            d[k] = v
    return d

with open(gff_file) as gff:
    for line in gff:
        if line.startswith("#"):
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 9:
            continue

        feature = parts[2]
        attrs = parse_attrs(parts[8])

        if feature in {"mRNA", "transcript"}:
            tid = attrs.get("ID")
            parent = attrs.get("Parent")
            gene = attrs.get("gene") or parent

            if tid and gene:
                mrna_to_gene[tid] = gene

# Também tenta capturar protein_id -> Parent a partir de CDS
protein_to_gene = {}

with open(gff_file) as gff:
    for line in gff:
        if line.startswith("#"):
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 9:
            continue

        feature = parts[2]
        attrs = parse_attrs(parts[8])

        if feature == "CDS":
            parent = attrs.get("Parent")
            protein_id = attrs.get("protein_id") or attrs.get("Name") or attrs.get("ID")

            if parent:
                gene = mrna_to_gene.get(parent, parent)
                if protein_id:
                    protein_to_gene[protein_id] = gene

                # Alguns FASTAs usam o próprio Parent/mRNA como ID
                protein_to_gene[parent] = gene

# Lê proteínas e escolhe a maior por gene
best = {}
protein_to_gene_used = {}

for rec in SeqIO.parse(protein_fasta, "fasta"):
    pid = rec.id

    gene = None

    # tentativa direta
    if pid in protein_to_gene:
        gene = protein_to_gene[pid]

    # tenta remover sufixos comuns
    if gene is None:
        clean_pid = re.sub(r"\s.*$", "", pid)
        gene = protein_to_gene.get(clean_pid)

    # tenta localizar por substring em IDs do GFF
    if gene is None:
        for key in (pid, pid.split()[0]):
            if key in protein_to_gene:
                gene = protein_to_gene[key]
                break

    # fallback: se não encontrar gene, mantém a própria proteína como grupo
    if gene is None:
        gene = pid

    protein_to_gene_used[pid] = gene

    if gene not in best or len(rec.seq) > len(best[gene].seq):
        best[gene] = rec

with open(out_fasta, "w") as out:
    SeqIO.write(best.values(), out, "fasta")

with open(out_map, "w") as out:
    out.write("gene_id\tselected_protein_id\tprotein_length\n")
    for gene, rec in sorted(best.items()):
        out.write(f"{gene}\t{rec.id}\t{len(rec.seq)}\n")

print(f"Input proteins: {sum(1 for _ in SeqIO.parse(protein_fasta, 'fasta'))}")
print(f"Genes/groups represented: {len(best)}")
print(f"Output FASTA: {out_fasta}")
print(f"Output map: {out_map}")
