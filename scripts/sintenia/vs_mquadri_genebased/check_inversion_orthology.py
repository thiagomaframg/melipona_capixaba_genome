#!/usr/bin/env python3
from collections import defaultdict

def load_bed(path):
    d = {}
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        d[f[3]] = (f[0], int(f[1]), int(f[2]))
    return d

def genes_in_range(bed, chrom, start, end):
    return [g for g, (c, s, e) in bed.items() if c == chrom and s >= start and e <= end]

def load_blast_hits(path):
    hits = defaultdict(list)
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        q, s = f[0], f[1]
        bitscore = float(f[-1])
        hits[q].append((s, bitscore))
    return hits

def main():
    mquad_bed = load_bed("mquad.bed")
    mcap_bed = load_bed("mcap.bed")
    hits = load_blast_hits("mquad.mcap.blast.mrnaids")

    # os dois blocos de inversao pequenos identificados no anchors_bp.tsv
    blocks = [
        ("Mquad_scaffold_7", 8466, 1003536, "Chr06", 32152687, 33120327),
        ("Mquad_scaffold_8", 21427954, 22991778, "Chr02", 69539585, 71192772),
    ]

    for qchr, qs, qe, schr, ss, se in blocks:
        print(f"\n=== Bloco {qchr}:{qs}-{qe} <-> {schr}:{ss}-{se} ===")
        qgenes = genes_in_range(mquad_bed, qchr, qs, qe)
        print(f"{len(qgenes)} genes mquad na regiao")
        for g in qgenes:
            hs = sorted(hits.get(g, []), key=lambda x: -x[1])
            if not hs:
                print(f"  {g}: sem hit (nao deveria acontecer, e uma ancora)")
                continue
            top_s, top_score = hs[0]
            top_chr = mcap_bed.get(top_s, ("?",))[0]
            ambiguous = len(hs) > 1 and hs[1][1] >= 0.9 * top_score
            flag = " <<< AMBIGUO (hit secundario quase tao bom quanto o primeiro)" if ambiguous else ""
            second = ""
            if len(hs) > 1:
                s2, sc2 = hs[1]
                c2 = mcap_bed.get(s2, ("?",))[0]
                second = f" | 2o hit: {s2} ({c2}) score={sc2:.1f}"
            print(f"  {g}: melhor hit {top_s} ({top_chr}) score={top_score:.1f}{second}{flag}")

if __name__ == "__main__":
    main()
