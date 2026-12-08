#!/usr/bin/env python3
# 09_agp_to_fasta.py — writes the final FASTA by extracting pieces from scaffolds.fa
import sys
from pyfaidx import Fasta

SCAF   = "/home/thiagomafra/projetos/asf/capixaba/montagem/hic_scaffold/haphic_run/hifiasm9_correctedV2/04.build_out/04.build/scaffolds.fa"
RAW    = "/home/thiagomafra/projetos/asf/capixaba/montagem/hic_scaffold/haphic_run/hifiasm9_correctedV2/04.build_out/04.build/scaffolds.raw.agp"
CUR    = "mcap_curated.agp"
OUT    = "mcap_curated.fa"

COMP = {}   # (cid, cbeg, cend) -> (scaffold, obeg, oend, ori_no_scaffold)
for line in open(RAW):
    if line.startswith("#"): continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9 or f[4] in ("N","U"): continue
    COMP[(f[5], int(f[6]), int(f[7]))] = (f[0], int(f[1]), int(f[2]), f[8])

TR = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
def rc(s): return s.translate(TR)[::-1]

fa = Fasta(SCAF, as_raw=True, sequence_always_upper=False)
seqs, current, part_list = {}, None, []

for line in open(CUR):
    f = line.rstrip("\n").split("\t")
    obj, kind_name = f[0], f[4]
    if obj != current:
        if current: seqs[current] = "".join(part_list)
        current, part_list = obj, []
    if kind_name == "U":
        part_list.append("N" * int(f[5]))
    else:
        cid, cbeg, cend, ori = f[5], int(f[6]), int(f[7]), f[8]
        k = (cid, cbeg, cend)
        if k not in COMP:
            sys.exit(f"ERROR: component {k} missing from the original AGP")
        scaf, obeg, oend, ori0 = COMP[k]
        s = fa[scaf][obeg-1:oend]          # piece as it is in the scaffold
        if ori0 == "-": s = rc(s)          # back to the contig orientation
        if ori == "-":  s = rc(s)          # apply the curated orientation
        part_list.append(s)
if current: seqs[current] = "".join(part_list)

with open(OUT, "w") as fh:
    for k, v in seqs.items():
        fh.write(f">{k}\n")
        for i in range(0, len(v), 60):
            fh.write(v[i:i+60] + "\n")
print(f"{len(seqs)} sequences, {sum(map(len, seqs.values()))/1e6:.2f} Mb")
