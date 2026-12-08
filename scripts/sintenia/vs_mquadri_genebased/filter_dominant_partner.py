#!/usr/bin/env python3
import sys
from collections import defaultdict

def load_bed(path):
    d = {}
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        d[f[3]] = f[0]  # gene_id -> chrom
    return d

def main():
    simple_in, mquad_bed_path, mcap_bed_path, simple_out = sys.argv[1:5]
    qchr_of = load_bed(mquad_bed_path)
    schr_of = load_bed(mcap_bed_path)

    rows = []
    totals = defaultdict(lambda: defaultdict(int))
    for line in open(simple_in):
        f = line.rstrip("\n").split("\t")
        qg0, qg1, sg0, sg1, n, orient = f
        qchr = qchr_of[qg0]
        schr = schr_of[sg0]
        rows.append((qchr, schr, f, int(n)))
        totals[qchr][schr] += int(n)

    dominant = {q: max(d, key=d.get) for q, d in totals.items()}

    kept, dropped = 0, 0
    with open(simple_out, "w") as fout:
        for qchr, schr, f, n in rows:
            if schr == dominant[qchr]:
                fout.write("\t".join(f) + "\n")
                kept += 1
            else:
                dropped += 1
                print(f"descartado (parceiro nao-dominante): {qchr} -> {schr}  N={n}")

    print(f"\nmantidos: {kept} | descartados: {dropped}")
    print("dominante por cromossomo mquad:", dict(dominant))

if __name__ == "__main__":
    main()

