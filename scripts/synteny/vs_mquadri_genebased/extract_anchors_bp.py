#!/usr/bin/env python3
import sys

def load_bed(path):
    d = {}
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        chrom, start, end, gid = f[0], int(f[1]), int(f[2]), f[3]
        d[gid] = (chrom, start, end)
    return d

def main():
    simple_file, mquad_bed_path, mcap_bed_path, out_path = sys.argv[1:5]
    mquad_bed = load_bed(mquad_bed_path)
    mcap_bed = load_bed(mcap_bed_path)

    with open(simple_file) as fin, open(out_path, "w") as fout:
        for line in fin:
            f = line.rstrip("\n").split("\t")
            qg0, qg1, sg0, sg1, n, orient = f
            qchr, qs0, qe0 = mquad_bed[qg0]
            _, qs1, qe1 = mquad_bed[qg1]
            schr, ss0, se0 = mcap_bed[sg0]
            _, ss1, se1 = mcap_bed[sg1]
            q_start = min(qs0, qe0, qs1, qe1)
            q_end = max(qs0, qe0, qs1, qe1)
            s_start = min(ss0, se0, ss1, se1)
            s_end = max(ss0, se0, ss1, se1)
            fout.write(f"{qchr}\t{q_start}\t{q_end}\t{schr}\t{s_start}\t{s_end}\t{orient}\n")

    print(f"Written: {out_path}")

if __name__ == "__main__":
    main()
