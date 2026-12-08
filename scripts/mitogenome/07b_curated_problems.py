"""Genes of the old curated version with problems (ND5, ND1, ND6) and control region, against the new mitogenome.
Usage (in the working directory): 07b_curated_problems.py new.gb curated.gb cr_segments.fa"""
import re
import sys
import edlib
from Bio import SeqIO
from Bio.Seq import Seq

rec = SeqIO.read(sys.argv[1], "genbank"); new = str(rec.seq)
old = SeqIO.read(sys.argv[2], "genbank"); s = old.seq.upper(); L = len(s)
rc = str(s.reverse_complement()); t = rc + rc          # same orientation as the new one
g = Seq(str(s[19379:]) + str(s[:378])).reverse_complement(); p = str(g.translate(table=5))
print("ND6 of the curated version, joining 19380..19526 + 1..378 (crosses the file origin):", len(g), "nt;", str(g[:3]), "...", str(g[-3:]),
      "; internal stops", p[:-1].count("*"))
for gene in ("nad5", "nad1"):
    f = next(f for f in rec.features if f.type == "CDS" and f.qualifiers["gene"][0] == gene)
    q = new[int(f.location.start):int(f.location.end)]        # genomic strand
    r = edlib.align(q, t, mode="HW", task="path"); a, b = r["locations"][0]
    hom = Seq(t[a:b + 1]).reverse_complement()
    c = [(int(n), op) for n, op in re.findall(r"(\d+)([=XID])", r["cigar"])]
    print(f"\n{gene}: homologous region in the reverse-complemented curated version {a+1}..{b+1} (in the file: {L-b}..{L-a}); {len(hom)} nt (new {len(q)}); "
          f"substitutions {sum(n for n, op in c if op == 'X')}; indel events {sum(op in 'ID' for n, op in c)}")
    for fr in range(3):
        tr = str(hom[fr:fr + (len(hom) - fr) // 3 * 3].translate(table=5))
        print(f"   curated frame {fr}: stops {tr.count('*')}, longest stretch without stop {max(map(len, tr.split('*')))} aa")
    qi = ti = 0
    for n, op in c:
        if op in "ID":          # I = base only in the new one; D = base only in the curated one
            cds = len(q) - qi if f.location.strand == -1 else qi + 1
            print(f"   {'missing in curated' if op == 'I' else 'extra in curated'} {n} bp at nt ~{cds} of the new CDS; curated file ~{L-(a+ti)}; "
                  f"new {q[max(0,qi-12):qi]}[{q[qi:qi+n] if op=='I' else ''}]{q[qi+(n if op=='I' else 0):qi+12]}  curated {t[a+ti-12:a+ti]}[{t[a+ti:a+ti+n] if op=='D' else ''}]{t[a+ti+(n if op=='D' else 0):a+ti+12]}")
        if op in "=XI": qi += n
        if op in "=XD": ti += n
i = L - 17278 + 1
print(f"\nposition 17278 of the curated version: base {s[17277]}; context (coding strand of nad1) {str(Seq(str(s[17270:17285])).reverse_complement())}")
E = new[14550:14850]; D = new[100:400]
e = edlib.align(E, t, mode="HW", task="locations", k=40); j = e["locations"][0][1] + 1
d = edlib.align(D, t[j:], mode="HW", task="locations", k=40)
seg = t[j:j + d["locations"][0][0]]; asm = new[14850:] + new[:100]
print(f"\nregion between the rrnS..trnI flanks: curated {len(seg)} bp; new {len(asm)} bp; edit distance {edlib.align(seg, asm, task='distance')['editDistance']}")
x = sorted(edlib.align(seg, y.strip(), task="distance")["editDistance"] / max(len(seg), len(y.strip())) for y in open(sys.argv[3]) if y[0] != ">")
print("curated x CQ947 read segments: difference fraction min %.4f, median %.4f" % (x[0], x[len(x) // 2]))
