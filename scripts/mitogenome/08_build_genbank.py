"""Writes the final FASTA and GenBank. The sequence is that of the input assembly, unedited.
Boundaries: CDS as in MitoFinder, adjusted for incomplete stop codons (ND2, ND4, CYTB) and checked
against 6 Melipona mitogenomes; tRNAs = MiTFi; rRNAs delimited by the neighbouring genes.
Usage: 08_build_genbank.py assembly.fa output_prefix [v2]
"v2" uses the same sequence and changes two boundaries (07_revisao_trnL1_nad1/REVISAO.md, approved by the user): trnL1 with
69 nt (from the secondary structure) and nad1 starting at the ATA right after it."""
import sys
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import CompoundLocation, FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord

seq = SeqIO.read(sys.argv[1], "fasta").seq.upper()
L = len(seq)
assert L == 18900
CDS = [  # gene, start, end, strand, product
    ("nad2", 441, 1422, 1, "NADH dehydrogenase subunit 2"),
    ("cox1", 1675, 3240, 1, "cytochrome c oxidase subunit I"),
    ("cox2", 3306, 3983, 1, "cytochrome c oxidase subunit II"),
    ("atp8", 4065, 4223, 1, "ATP synthase F0 subunit 8"),
    ("atp6", 4214, 4897, 1, "ATP synthase F0 subunit 6"),
    ("cox3", 4913, 5692, 1, "cytochrome c oxidase subunit III"),
    ("nad3", 5769, 6122, 1, "NADH dehydrogenase subunit 3"),
    ("nad5", 6483, 8102, -1, "NADH dehydrogenase subunit 5"),
    ("nad4", 8193, 9498, -1, "NADH dehydrogenase subunit 4"),
    ("nad4L", 9502, 9777, -1, "NADH dehydrogenase subunit 4L"),
    ("nad6", 9977, 10501, 1, "NADH dehydrogenase subunit 6"),
    ("cytb", 10502, 11645, 1, "cytochrome b"),
    ("nad1", 11710, 12642, -1, "NADH dehydrogenase subunit 1"),
]
# gene, start, end, strand, amino acid, anticodon, note
TRNA = [
    ("trnI", 101, 167, 1, "Ile", "gau", ""), ("trnA", 167, 227, 1, "Ala", "ugc", ""),
    ("trnK", 228, 296, -1, "Lys", "uuu", ""), ("trnM", 303, 372, 1, "Met", "cau", ""),
    ("trnC", 1423, 1485, 1, "Cys", "gca", ""), ("trnW", 1486, 1550, 1, "Trp", "uca", ""),
    ("trnY", 1552, 1618, -1, "Tyr", "gua", ""), ("trnL2", 3241, 3305, 1, "Leu", "uaa", ""),
    ("trnD", 3990, 4055, 1, "Asp", "guc", ""), ("trnG", 5703, 5768, 1, "Gly", "ucc", ""),
    ("trnR", 6125, 6190, -1, "Arg", "ucg", ""), ("trnN", 6194, 6257, 1, "Asn", "guu", ""),
    ("trnS1", 6262, 6318, 1, "Ser", "ucu", ""),
    ("trnE", 6321, 6388, 1, "Glu", "uuc", "low-scoring prediction"),
    ("trnF", 6383, 6448, -1, "Phe", "gaa", ""), ("trnH", 8130, 8192, -1, "His", "gug", ""),
    ("trnT", 9800, 9866, -1, "Thr", "ugu", ""), ("trnP", 9867, 9932, -1, "Pro", "ugg", ""),
    ("trnS2", 11646, 11711, 1, "Ser", "uga", ""),
    ("trnL1", 12644, 12705, -1, "Leu", "uag", "low-scoring prediction"),
    ("trnV", 14033, 14100, -1, "Val", "uac", ""), ("trnQ", 14883, 14949, -1, "Gln", "uug", ""),
]
RRNA = [("rrnL", 12706, 14032, -1, "16S ribosomal RNA"), ("rrnS", 14101, 14855, -1, "12S ribosomal RNA")]
CR = (14950, 100)
assert sys.argv[3:] in ([], ["v2"]), sys.argv[3:]
GENE_NOTE = {}
if sys.argv[3:] == ["v2"]:
    CDS = [(g, a, 12636 if g == "nad1" else b, st, prod) for g, a, b, st, prod in CDS]
    TRNA = [(g, 12637 if g == "trnL1" else a, b, st, aa, ac, obs) for g, a, b, st, aa, ac, obs in TRNA]
    GENE_NOTE = {"trnL1": "3' end set manually from the cloverleaf secondary structure",
                 "nad1": "start codon set at the ATA immediately downstream of trnL1"}

rec = SeqRecord(seq, id="Mcap_CQ947_mt", name="Mcap_CQ947_mt",
                description="Melipona capixaba isolate CQ947 mitochondrion, complete genome (draft; control region unresolved)")
rec.annotations.update(molecule_type="DNA", topology="circular", data_file_division="INV",
                       organism="Melipona capixaba", source="mitochondrion Melipona capixaba", date="26-NOV-2026")
F = [SeqFeature(FeatureLocation(0, L, 1), type="source", qualifiers={
    "organism": ["Melipona capixaba"], "organelle": ["mitochondrion"], "mol_type": ["genomic DNA"], "isolate": ["CQ947"]})]
body = []
for g, a, b, st, prod in CDS:
    loc = FeatureLocation(a - 1, b, st)
    nt = loc.extract(seq)
    q = {"gene": [g], "codon_start": [1], "transl_table": [5], "product": [prod]}
    rest = len(nt) % 3
    if rest:
        assert str(nt[-rest:]) in ("T", "TA"), (g, str(nt[-6:]))
        p = str(nt[:-rest].translate(table=5))
        assert "*" not in p, g
        x, y = (b - rest + 1, b) if st == 1 else (a, a + rest - 1)
        pos = f"{x}" if x == y else f"{x}..{y}"
        pos = pos if st == 1 else f"complement({pos})"
        q["transl_except"] = [f"(pos:{pos},aa:TERM)"]
        q["note"] = ["TAA stop codon is completed by the addition of 3' A residues to the mRNA"]
    else:
        p = str(nt.translate(table=5))
        assert p.endswith("*") and p.count("*") == 1, g
        p = p[:-1]
    assert str(nt[:3]) in ("ATG", "ATA", "ATT"), (g, str(nt[:3]))
    q["translation"] = ["M" + p[1:]]
    if g in GENE_NOTE:
        q.setdefault("note", []).append(GENE_NOTE[g])
    body += [SeqFeature(loc, type="gene", qualifiers={"gene": [g]}), SeqFeature(loc, type="CDS", qualifiers=q)]
for g, a, b, st, aa, ac, obs in TRNA:
    loc = FeatureLocation(a - 1, b, st)
    note = f"anticodon: {ac}" + (f"; {obs}" if obs else "") + (f"; {GENE_NOTE[g]}" if g in GENE_NOTE else "")
    body += [SeqFeature(loc, type="gene", qualifiers={"gene": [g]}),
             SeqFeature(loc, type="tRNA", qualifiers={"gene": [g], "product": [f"tRNA-{aa}"], "note": [note]})]
for g, a, b, st, prod in RRNA:
    loc = FeatureLocation(a - 1, b, st)
    body += [SeqFeature(loc, type="gene", qualifiers={"gene": [g]}),
             SeqFeature(loc, type="rRNA", qualifiers={"gene": [g], "product": [prod],
                                                      "note": ["boundaries inferred from adjacent genes and homology"]})]
body.sort(key=lambda f: (int(f.location.start), f.type != "gene"))
body.append(SeqFeature(CompoundLocation([FeatureLocation(CR[0] - 1, L, 1), FeatureLocation(0, CR[1], 1)]),
                       type="misc_feature", qualifiers={"note": [
                           "A+T-rich control region; tandem repeats. Internal sequence is one representative "
                           "variant: length and sequence differ among HiFi reads and are not resolved"]}))
rec.features = F + body
SeqIO.write(rec, sys.argv[2] + ".gb", "genbank")
with open(sys.argv[2] + ".fasta", "w") as o:
    s = str(seq)
    o.write(">Mcap_CQ947_mt [organism=Melipona capixaba] [location=mitochondrion] [topology=circular] [mgcode=5] [isolate=CQ947]\n")
    o.write("".join(s[i:i + 70] + "\n" for i in range(0, L, 70)))

# check: reread the GenBank and compare translations
r = SeqIO.read(sys.argv[2] + ".gb", "genbank")
assert str(r.seq) == str(seq)
n = {t: sum(f.type == t for f in r.features) for t in ("CDS", "tRNA", "rRNA")}
assert n == {"CDS": 13, "tRNA": 22, "rRNA": 2}, n
for f in r.features:
    if f.type == "CDS":
        nt = f.extract(r.seq); p = str(nt[:len(nt) // 3 * 3].translate(table=5)).rstrip("*")
        assert "M" + p[1:] == f.qualifiers["translation"][0]
        print(f.qualifiers["gene"][0], f.location, len(nt), "nt", len(f.qualifiers["translation"][0]), "aa", nt[:3],
              "incomplete stop" if len(nt) % 3 else nt[-3:])
print(n, "L =", L, "GC = %.2f%%" % (100 * (str(seq).count("G") + str(seq).count("C")) / L))
