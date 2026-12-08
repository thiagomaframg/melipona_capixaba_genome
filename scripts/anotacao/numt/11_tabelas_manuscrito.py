#!/usr/bin/env python3
"""Recalcula os números do manuscrito ao separar as cópias de origem mitocondrial.

Categoria nova = pegada das 7 famílias "Unknown" mitocondriais na 2a rodada do
RepeatMasker, descontadas as bases também anotadas em outras famílias intersperas
(que permanecem onde estavam). A contabilidade parte dos números publicados.
Uso: python3 -I -B scripts/11_tabelas_manuscrito.py
"""
import os
import sys
from collections import defaultdict, Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lib_intervalos import (merge, total, union, intersect, subtract,
                            read_bed, write_bed, read_rm_out, group,
                            MITO_FAMS)

C = "/home/thiagomafra/projetos/asf/capixaba"
R = f"{C}/anotacao/repeats/Mcapixaba_repeat_annotation"
A = f"{R}/trf_satellite_validation_final"
O = f"{C}/anotacao/repeats/numt_revisao"
T, B = f"{O}/03_tabelas", f"{O}/01_busca"
GFF = f"{C}/anotacao/egapx/out_Mcapixaba_final_egapx_rnaseq/complete.genomic.gff"
G = 1367608389
# valores publicados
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
     ["categoria", "publicado_bp", "publicado_pct", "corrigido_bp", "corrigido_pct"], rows)

# denominadores
n_in_nonsat = total(subtract(NUMT, PASS1))     # NUMT dentro do que a 2a rodada enxergava
satspace_comp = G - SATSPACE_PUB
rows = [
    ("publicado", INT_PUB, NONSAT_PUB, pc(INT_PUB, NONSAT_PUB)),
    ("A) NUMT fora dos interspersos; denominador publicado (recomendado)", int_new, NONSAT_PUB, pc(int_new, NONSAT_PUB)),
    ("B) NUMT fora dos interspersos e do denominador", int_new, NONSAT_PUB - n_in_nonsat, pc(int_new, NONSAT_PUB - n_in_nonsat)),
    ("C) montagem - espaço satélite (como o texto define); sem corrigir NUMT", INT_PUB, satspace_comp, pc(INT_PUB, satspace_comp)),
    ("D) como C, NUMT fora dos interspersos", int_new, satspace_comp, pc(int_new, satspace_comp)),
    ("E) como C, NUMT fora dos interspersos e do denominador", int_new, satspace_comp - N, pc(int_new, satspace_comp - N)),
]
save("T16_denominadores.tsv", ["opcao", "interspersos_bp", "denominador_bp", "pct"], rows)

save("T17_decomposicao.tsv", ["medida", "bp"], [
    ("pegada das 7 famílias (união .out)", total(F5)),
    ("também anotadas em outras famílias intersperas (ficam onde estavam)", total(F5) - N),
    ("categoria NUMT do manuscrito", N),
    ("NUMT x trechos mascarados na 1a rodada (contados também em simple repeats)", total(intersect(NUMT, PASS1))),
    ("NUMT dentro do denominador não satélite", n_in_nonsat),
    ("similaridade ao mtDNA (blastn) fora da categoria NUMT", total(subtract(MITO, NUMT))),
    ("total similar ao mtDNA (blastn)", total(MITO)),
    ("denominador publicado: montagem - espaço satélite - denominador", satspace_comp - NONSAT_PUB),
    ("1a rodada: simple repeats + low complexity (.tbl)", 12871427 + 2038984),
    ("contig mitocondrial ptg002539l_1: comprimento", FAI["ptg002539l_1"]),
    ("contig mitocondrial ptg002539l_1: bp na categoria NUMT", sum(e - s for s, e in NUMT.get("ptg002539l_1", []))),
    ("contig mitocondrial ptg002539l_1: bp em McapSat01/02", sum(e - s for s, e in SATU.get("ptg002539l_1", []))),
])

# Tabela S3: por classe do RepeatMasker (pegada unida por classe, como em 13_*.sh)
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
     ["classe", "antes_bp", "intra_array_bp", "NUMT_bp", "depois_bp"], rows)
print(f"classes RepeatMasker na 2a rodada: {len(rows)}")

# por pseudocromossomo (Tabela S6/S9)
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
for c in chroms + ["não ancorados"]:
    sel = [c] if c in FAI else [x for x in FAI if x not in chroms]
    L = sum(FAI[x] for x in sel)
    s = sum(e - a for x in sel for a, e in SATU.get(x, []))
    m = sum(e - a for x in sel for a, e in NUMT.get(x, []))
    rows.append((c, L, s, pc(s, L), L - s, m, pc(m, L), L - s - m))
    if c in chroms:
        tot.update(dict(L=L, s=s, back=L - s, m=m, back2=L - s - m))
rows.append(("soma Chr01-09", tot["L"], tot["s"], pc(tot["s"], tot["L"]), tot["back"], tot["m"],
             pc(tot["m"], tot["L"]), tot["back2"]))
save("T19_por_cromossomo.tsv",
     ["seq", "comprimento", "satelite_bp", "satelite_pct", "backbone_nao_satelite_bp",
      "NUMT_bp", "NUMT_pct", "backbone_sem_NUMT_bp"], rows)

# genes anotados x similaridade ao mtDNA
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
save("T20_genes_x_mito.tsv", ["biotipo", "genes", "com_sobreposicao", "com_>=50pct"], rows)
with open(f"{T}/T21_genes_>=50pct_mito.tsv", "w") as fh:
    fh.write("gene\tbiotipo\tseq\tinicio\tfim\tpct_mito\tdescricao\n")
    for h in hits:
        fh.write("\t".join(map(str, h)) + "\n")

pcg = genes.get("protein_coding", [])
comp = G - total(SATU)
in_comp = sum(1 for c, s, e, *_ in pcg if total(intersect({c: [((s + e) // 2, (s + e) // 2 + 1)]}, SATU)) == 0)
m_in = total(subtract(NUMT, SATU))
save("T22_densidade_genica.tsv", ["medida", "valor"], [
    ("compartimento não satélite (bp)", comp),
    ("genes codificadores (total)", len(pcg)),
    ("genes com ponto médio fora de McapSat01/02", in_comp),
    ("densidade publicada recalculada (genes/Mb)", f"{in_comp/comp*1e6:.1f}"),
    ("compartimento sem NUMT (bp)", comp - m_in),
    ("densidade sem NUMT (genes/Mb)", f"{in_comp/(comp-m_in)*1e6:.1f}"),
])
