#!/usr/bin/env python3
"""
Removes from self.paf the hits where BOTH sides of the alignment
are dominated by satellite (McapSat01/02), preventing
purge_dups from classifying satellite-vs-satellite as duplicates.
Handles names in the <contig>:<start>-<end> format produced by split_fa.
Usage: filter_sat_paf.py satellite_regions.bed self.paf.gz filtered.self.paf.gz
"""
import sys, gzip
from intervaltree import IntervalTree
from collections import defaultdict

THRESH = 0.9  # minimum fraction of the alignment block covered by satellite

def load_bed(path):
    trees = defaultdict(IntervalTree)
    with open(path) as f:
        for line in f:
            c, s, e = line.split()[:3]
            s, e = int(s), int(e)
            if e > s:
                trees[c][s:e] = True
    return trees

def overlap_len(tree, start, end):
    if start >= end:
        return 0
    total = 0
    for iv in tree.overlap(start, end):
        total += min(iv.end, end) - max(iv.begin, start)
    return total

def parse_name(field):
    # "ptg000001l:1-10068386" -> ("ptg000001l", offset=0)
    if ":" in field:
        base, coords = field.rsplit(":", 1)
        start = int(coords.split("-")[0])
        return base, start - 1
    return field, 0

def main():
    bed_path, paf_in, paf_out = sys.argv[1:4]
    sat = load_bed(bed_path)
    n_total = n_removed = 0
    opener_in = gzip.open if paf_in.endswith(".gz") else open
    opener_out = gzip.open if paf_out.endswith(".gz") else open
    with opener_in(paf_in, "rt") as fin, opener_out(paf_out, "wt") as fout:
        for line in fin:
            n_total += 1
            f = line.rstrip("\n").split("\t")
            qname_raw, qstart, qend = f[0], int(f[2]), int(f[3])
            tname_raw, tstart, tend = f[5], int(f[7]), int(f[8])

            qname, qoff = parse_name(qname_raw)
            tname, toff = parse_name(tname_raw)
            qstart, qend = qstart + qoff, qend + qoff
            tstart, tend = tstart + toff, tend + toff

            qfrac = overlap_len(sat.get(qname, IntervalTree()), qstart, qend) / max(qend - qstart, 1)
            tfrac = overlap_len(sat.get(tname, IntervalTree()), tstart, tend) / max(tend - tstart, 1)
            if qfrac >= THRESH and tfrac >= THRESH:
                n_removed += 1
                continue
            fout.write(line)
    sys.stderr.write(f"Total: {n_total}  Removed (sat-sat): {n_removed}  ({100*n_removed/n_total:.1f}%)\n")

if __name__ == "__main__":
    main()
