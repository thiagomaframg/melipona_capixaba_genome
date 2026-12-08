#!/usr/bin/env python3
# 04_contig_level.py — maps BUSCOs from group coordinates to contigs via the AGP
import sys, pandas as pd, numpy as np
from intervaltree import IntervalTree

AGP      = sys.argv[1]   # scaffolds.raw.agp
TAB_CAP  = sys.argv[2]
TAB_QUAD = sys.argv[3]

# --- read AGP: components (contigs) per object (group) ---
comp, clen = {}, {}
with open(AGP) as fh:
    for line in fh:
        if line.startswith("#"): continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[4] in ("N", "U"): continue   # skip gaps
        obj, obeg, oend = f[0], int(f[1]), int(f[2])
        cid, cbeg, cend, ori = f[5], int(f[6]), int(f[7]), f[8]
        comp.setdefault(obj, IntervalTree()).addi(obeg, oend + 1, (cid, obeg, oend, ori))
        clen[cid] = cend - cbeg + 1

def load_file(p):
    d = pd.read_csv(p, sep="\t", comment="#", header=None,
                    names=["busco","status","seq","start","end","strand","score","length"],
                    usecols=range(8))
    return d[d.status == "Complete"][["busco","seq","start"]]

cap, quad = load_file(TAB_CAP), load_file(TAB_QUAD)

# --- convert group position -> contig + local position ---
regs = []
for _, r in cap.iterrows():
    if r.seq in comp:
        hit = comp[r.seq][r.start]
        if not hit: continue
        cid, obeg, oend, ori = list(hit)[0].data
        off = r.start - obeg
        loc = (oend - obeg - off) if ori == "-" else off   # flip if the contig is '-'
        regs.append((r.busco, cid, loc, r.seq))
    else:
        regs.append((r.busco, r.seq, r.start, None))       # loose contig, already a contig

capc = pd.DataFrame(regs, columns=["busco","contig","pos","origin_group"])
m = capc.merge(quad, on="busco").rename(columns={"seq":"chr_ref","start":"pos_ref"})

# --- summary per contig ---
out = []
for cid, g in m.groupby("contig"):
    top = g.chr_ref.value_counts()
    ch  = top.index[0]
    sub = g[g.chr_ref == ch]
    r   = np.corrcoef(sub.pos, sub.pos_ref)[0,1] if len(sub) > 2 else np.nan
    out.append({"contig": cid, "group_name": g.origin_group.iloc[0], "chr_ref": ch,
                "n": int(top.iloc[0]), "total": len(g),
                "purity": round(top.iloc[0]/len(g), 3),
                "pos_med_ref": sub.pos_ref.median(),
                "ori": "+" if (r or 0) > 0 else "-", "r": round(r, 3) if r == r else None,
                "len_bp": clen.get(cid)})

df = pd.DataFrame(out).sort_values(["chr_ref","pos_med_ref"])
df.to_csv("contig_atribuicao.tsv", sep="\t", index=False)

for ch, sub in df.groupby("chr_ref"):
    tot = sub.len_bp.sum(skipna=True)
    print(f"\n== {ch} ==  ({len(sub)} contigs, {tot/1e6:.1f} Mb)")
    for _, x in sub.iterrows():
        flag = "  <-- IMPURE" if x.purity < 0.9 else ""
        print(f"  {x.contig:22s} {x.ori}  n={x.n:4d} pur={x.purity:.2f} "
              f"pos={x.pos_med_ref/1e6:6.2f}Mb len={(x.len_bp or 0)/1e6:6.2f}Mb "
              f"[{x.group_name}]{flag}")
