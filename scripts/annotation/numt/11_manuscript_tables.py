#!/usr/bin/env python3
"""Recomputes the manuscript numbers after separating the copies of mitochondrial origin.

New category = footprint of the 7 mitochondrial "Unknown" families in the 2nd RepeatMasker
round, minus the bases also annotated as other interspersed families
(which stay where they were). The accounting starts from the published numbers.
Usage: python3 -I -B scripts/11_manuscript_tables.py
"""
import os
import sys
from collections import defaultdict, Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_intervals import (merge, total, union, intersect, subtract,
                            read_bed, write_bed, read_rm_out, group,
                            MITO_FAMS)

C = "/home/thiagomafra/projetos/asf/capixaba"
R = f"{C}/anotacao/repeats/Mcapixaba_repeat_annotation"
A = f"{R}/trf_satellite_validation_final"
O = f"{C}/anotacao/repeats/numt_revisao"
T, B = f"{O}/03_tabelas", f"{O}/01_busca"
GFF = f"{C}/anotacao/egapx/out_Mcapixaba_final_egapx_rnaseq/complete.genomic.gff"
G = 1367608389
# published values
INT_PUB, UNK_PUB, NONSAT_PUB, SATSPACE_PUB = 106794745, 80200673, 331347809, 1021426837

FAI = {}
with open(f"{R}/Mcapixaba.fasta.fai") as fh:
    for l in fh:
        f = l.split("\t")
        FAI[f[0]] = int(f[1])
sat = read_rm_out(f"{R}/Mcapixaba.satellites.out")
inter = read_rm_out(f"{R}/Mcapixaba.interspersed.out")
SATU = union(group(sat, lambda r: r[4].startswith("Satellite")))
PASS1 = group(sat)
RECL = read_bed(f"{A}/13_reclassificacao_exata/reclassificar.merged.bed")
F5 = group(inter, lambda r: r[3] in MITO_FAMS)
is_int = lambda k: k == "Unknown" or k.split("/")[0] in ("LTR", "LINE", "SINE", "DNA")
OTHER = group(inter, lambda r: r[3] not in MITO_FAMS and is_int(r[4]))
NUMT = subtract(F5, union(OTHER, RECL))
write_bed(NUMT, f"{B}/numt_categoria_manuscrito.bed")
N = total(NUMT)
MITO = read_bed(f"{B}/mito_regioes.bed")


def save(name, header, rows):
    with open(f"{T}/{name}", "w") as fh:
        fh.write("\t".join(header) + "\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    print(f"\n## {name}\n" + "\t".join(header))
    for r in rows:
        print("\t".join(map(str, r)))


pc = lambda a, b: f"{100*a/b:.2f}"
int_new, unk_new = INT_PUB - N, UNK_PUB - N
rows = [
    ("Satellite array space", SATSPACE_PUB, pc(SATSPACE_PUB, G), SATSPACE_PUB, pc(SATSPACE_PUB, G)),
    ("Mitochondrial-derived (NUMT) sequence", "-", "-", N, pc(N, G)),
    ("Interspersed repeats", INT_PUB, pc(INT_PUB, G), int_new, pc(int_new, G)),
    ("- retroelements", 14012176, "1.02", 14012176, "1.02"),
    ("- DNA transposons", 12581896, "0.92", 12581896, "0.92"),
    ("- unclassified", UNK_PUB, pc(UNK_PUB, G), unk_new, pc(unk_new, G)),
    ("Simple repeats and low complexity", 15150243, "1.11", 15150243, "1.11"),
    ("Total masked", 1142475435, "83.54", 1142475435, "83.54"),
    ("Unmasked", 225132954, "16.46", 225132954, "16.46"),
]
save("T15_Tabela2_antes_depois.tsv",
     ["category", "published_bp", "published_pct", "corrected_bp", "corrected_pct"], rows)

# denominators
n_in_nonsat = total(subtract(NUMT, PASS1))     # NUMT within what the 2nd round could see
satspace_comp = G - SATSPACE_PUB
rows = [
    ("published", INT_PUB, NONSAT_PUB, pc(INT_PUB, NONSAT_PUB)),
    ("A) NUMT out of interspersed; published denominator (recommended)", int_new, NONSAT_PUB, pc(int_new, NONSAT_PUB)),
    ("B) NUMT out of interspersed and out of the denominator", int_new, NONSAT_PUB - n_in_nonsat, pc(int_new, NONSAT_PUB - n_in_nonsat)),
    ("C) assembly - satellite space (as the text defines); NUMT not corrected", INT_PUB, satspace_comp, pc(INT_PUB, satspace_comp)),
    ("D) as C, NUMT out of interspersed", int_new, satspace_comp, pc(int_new, satspace_comp)),
    ("E) as C, NUMT out of interspersed and out of the denominator", int_new, satspace_comp - N, pc(int_new, satspace_comp - N)),
]
save("T16_denominadores.tsv", ["option", "interspersed_bp", "denominator_bp", "pct"], rows)

save("T17_decomposicao.tsv", ["measure", "bp"], [
    ("footprint of the 7 families (union .out)", total(F5)),
    ("also annotated as other interspersed families (stay where they were)", total(F5) - N),
    ("NUMT category of the manuscript", N),
    ("NUMT x stretches masked in the 1st round (also counted in simple repeats)", total(intersect(NUMT, PASS1))),
    ("NUMT within the non-satellite denominator", n_in_nonsat),
    ("mtDNA similarity (blastn) outside the NUMT category", total(subtract(MITO, NUMT))),
    ("total similar to mtDNA (blastn)", total(MITO)),
    ("published denominator: assembly - satellite space - denominator", satspace_comp - NONSAT_PUB),
    ("round 1: simple repeats + low complexity (.tbl)", 12871427 + 2038984),
    ("mitochondrial contig ptg002539l_1: length", FAI["ptg002539l_1"]),
    ("mitochondrial contig ptg002539l_1: bp in the NUMT category", sum(e - s for s, e in NUMT.get("ptg002539l_1", []))),
    ("mitochondrial contig ptg002539l_1: bp in McapSat01/02", sum(e - s for s, e in SATU.get("ptg002539l_1", []))),
])

# Table S3: by RepeatMasker class (footprint merged per class, as in 13_*.sh)
famcls = defaultdict(set)
for r in inter:
    famcls[r[4]].add(r[3])
rows = []
for k in sorted(famcls):
    d = group(inter, lambda r: r[4] == k)
    a = total(d)
    ri = total(intersect(d, RECL))
    rm = total(intersect(d, NUMT)) if k == "Unknown" else 0
    rows.append((k, a, ri, rm, a - ri - rm))
rows.sort(key=lambda r: -r[1])
save("T18_TabelaS3_classes.tsv",
     ["class", "before_bp", "intra_array_bp", "NUMT_bp", "after_bp"], rows)
print(f"RepeatMasker classes in round 2: {len(rows)}")

# per pseudochromosome (Table S6/S9)
genes = defaultdict(list)
with open(GFF) as fh:
    for l in fh:
        if l.startswith("#"):
            continue
        f = l.rstrip("\n").split("\t")
        if len(f) > 8 and f[2] in ("gene", "pseudogene"):
            att = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
            genes[att.get("gene_biotype", f[2])].append((f[0], int(f[3]) - 1, int(f[4]), att.get("ID"), att))
chroms = [f"Chr0{i}" for i in range(1, 10)]
rows = []
tot = Counter()
for c in chroms + ["unplaced"]:
    sel = [c] if c in FAI else [x for x in FAI if x not in chroms]
    L = sum(FAI[x] for x in sel)
    s = sum(e - a for x in sel for a, e in SATU.get(x, []))
    m = sum(e - a for x in sel for a, e in NUMT.get(x, []))
    rows.append((c, L, s, pc(s, L), L - s, m, pc(m, L), L - s - m))
    if c in chroms:
        tot.update(dict(L=L, s=s, back=L - s, m=m, back2=L - s - m))
rows.append(("sum Chr01-09", tot["L"], tot["s"], pc(tot["s"], tot["L"]), tot["back"], tot["m"],
             pc(tot["m"], tot["L"]), tot["back2"]))
save("T19_por_cromossomo.tsv",
     ["seq", "length", "satellite_bp", "satellite_pct", "non_satellite_backbone_bp",
      "NUMT_bp", "NUMT_pct", "backbone_without_NUMT_bp"], rows)

# annotated genes x mtDNA similarity
rows = []
hits = []
for bt, lst in sorted(genes.items()):
    n50 = n_any = 0
    for c, s, e, gid, att in lst:
        ov = total(intersect({c: [(s, e)]}, MITO))
        if ov:
            n_any += 1
        if ov >= 0.5 * (e - s):
            n50 += 1
            hits.append((gid, bt, c, s + 1, e, f"{100*ov/(e-s):.0f}", att.get("description", att.get("product", ""))))
    rows.append((bt, len(lst), n_any, n50))
save("T20_genes_x_mito.tsv", ["biotype", "genes", "with_overlap", "with_>=50pct"], rows)
with open(f"{T}/T21_genes_>=50pct_mito.tsv", "w") as fh:
    fh.write("gene\tbiotype\tseq\tstart\tend\tpct_mito\tdescription\n")
    for h in hits:
        fh.write("\t".join(map(str, h)) + "\n")

pcg = genes.get("protein_coding", [])
comp = G - total(SATU)
in_comp = sum(1 for c, s, e, *_ in pcg if total(intersect({c: [((s + e) // 2, (s + e) // 2 + 1)]}, SATU)) == 0)
m_in = total(subtract(NUMT, SATU))
save("T22_densidade_genica.tsv", ["measure", "value"], [
    ("non-satellite compartment (bp)", comp),
    ("coding genes (total)", len(pcg)),
    ("genes with midpoint outside McapSat01/02", in_comp),
    ("published density recomputed (genes/Mb)", f"{in_comp/comp*1e6:.1f}"),
    ("compartment without NUMT (bp)", comp - m_in),
    ("density without NUMT (genes/Mb)", f"{in_comp/(comp-m_in)*1e6:.1f}"),
])
