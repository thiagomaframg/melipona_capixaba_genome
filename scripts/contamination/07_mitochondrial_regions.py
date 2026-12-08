#!/usr/bin/env python3
"""Gathers into blocks the assembly stretches with hits to mitochondrial records.

Uses all hits (not only the best one) whose title contains "mitochondrion", from the
finished batches. Blocks separated by up to MERGE_GAP bp are merged.
Output: blastn_core_nt/analise/blocos_mitocondriais.tsv (1-based coordinates).
"""
import glob
import os
from collections import defaultdict

BLAST = os.path.dirname(os.path.abspath(__file__)) + "/../blastn_core_nt"
MERGE_GAP = 200

comp = {}
with open(f"{BLAST}/sequencias.tsv") as fh:
    next(fh)
    for row_line in fh:
        c = row_line.split("\t")
        comp[c[0]] = int(c[1])

iv = defaultdict(list)
for path_name in sorted(glob.glob(f"{BLAST}/hits/lote_*.tsv")):
    with open(path_name) as fh:
        for row_line in fh:
            c = row_line.rstrip("\n").split("\t")
            if "mitochondrion" not in c[14].lower():
                continue
            seq, coord = c[0].rsplit(":", 1)
            d = int(coord.split("-")[0]) - 1
            a, b = sorted((int(c[4]), int(c[5])))
            iv[seq].append((a + d, b + d, float(c[8]), int(c[9])))

with open(f"{BLAST}/analise/blocos_mitocondriais.tsv", "w") as out:
    out.write("sequence\tlength\tstart\tend\tsize\tmax_identity_in_longest_alignment\n")
    for seq in sorted(iv):
        block_list = []
        for a, b, pid, aln in sorted(iv[seq]):
            if block_list and a - block_list[-1][1] <= MERGE_GAP:
                block_list[-1][1] = max(block_list[-1][1], b)
                block_list[-1][2] = max(block_list[-1][2], (aln, pid))
            else:
                block_list.append([a, b, (aln, pid)])
        for a, b, (_, pid) in block_list:
            out.write(f"{seq}\t{comp[seq]}\t{a}\t{b}\t{b - a + 1}\t{pid}\n")
