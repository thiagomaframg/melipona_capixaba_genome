"""Read evidence per annotated region (genes, intergenic >=20 bp and control region).
Usage: 06_region_evidence.py annotated.gb pileup_prefix output.tsv
pileup_prefix = output of 02_classify_and_map.sh (uses .organela.bam, .por_posicao.tsv, .variantes.tsv)."""
import csv
import sys
import numpy as np
import pysam
from Bio import SeqIO

rec = SeqIO.read(sys.argv[1], "genbank")
pre = sys.argv[2]
L = len(rec)
P = list(csv.DictReader(open(pre + ".por_posicao.tsv"), delimiter="\t"))
assert len(P) == L, "pileup and GenBank have different lengths"
depth = np.array([int(p["prof"]) for p in P])
fwd = np.array([int(p["prof_fwd"]) for p in P])
agree = np.array([int(p[p["ref"]]) for p in P])
V = list(csv.DictReader(open(pre + ".variantes.tsv"), delimiter="\t"))
aln = [(a.reference_start, a.reference_end) for a in pysam.AlignmentFile(pre + ".organela.bam")
       if not (a.is_unmapped or a.is_secondary)]
regs, covered = [], np.zeros(L, bool)
for f in rec.features:
    if f.type in ("source", "gene"):
        continue
    for part in f.location.parts:
        a, b = int(part.start), int(part.end)
        name = f.qualifiers.get("gene", f.qualifiers.get("product", f.qualifiers.get("note", [f.type])))[0]
        regs.append((name if f.type != "misc_feature" else "control region", f.type, a, b))
        covered[a:b] = True
i = 0
while i < L:
    if not covered[i]:
        j = i
        while j < L and not covered[j]:
            j += 1
        if j - i >= 20:
            regs.append(("intergenic", "-", i, j))
        i = j
    else:
        i += 1
with open(sys.argv[3], "w") as o:
    print("region type start end bp depth_min depth_median frac_fwd reads_spanning_all mean_concordance min_concordance SNV>=3% indel>=10% positions_with_different_majority".replace(" ", "\t"), file=o)
    for name, t, a, b in sorted(regs, key=lambda r: r[2]):
        d = depth[a:b]; fr = agree[a:b] / np.maximum(d, 1)
        # reads spanning the whole region with >=50 bp to spare on each side (x3 coordinates)
        n = sum(any(s <= a + k * L - 50 and e >= b + k * L + 50 for k in (0, 1, 2)) for s, e in aln)
        v = [x for x in V if a < int(x["pos"]) <= b]
        print(name, t, a + 1, b, b - a, d.min(), int(np.median(d)), f"{fwd[a:b].sum()/max(d.sum(),1):.2f}", n,
              f"{fr.mean():.4f}", f"{fr.min():.3f}", sum(x["type"] == "SNV" for x in v),
              sum(x["type"] != "SNV" for x in v), int((fr < 0.5).sum()), sep="\t", file=o)
