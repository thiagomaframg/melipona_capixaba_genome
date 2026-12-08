#!/usr/bin/env python3
# 05_blocks.py — splits each group into monotonic blocks vs. synteny
import pandas as pd
AGP = "/home/thiagomafra/projetos/asf/capixaba/montagem/hic_scaffold/haphic_run/hifiasm9_correctedV2/04.build_out/04.build/scaffolds.raw.agp"
agp = pd.read_csv(AGP, sep="\t", header=None, comment="#",
                  names=["obj","obeg","oend","idx","type","cid","cbeg","cend","ori"])
w = agp[agp.type=="W"].copy()
w["obeg"] = w.obeg.astype(int); w["len"] = w.cend.astype(int)-w.cbeg.astype(int)+1
att = pd.read_csv("contig_atribuicao.tsv", sep="\t").set_index("contig")

for grp, sub in w.groupby("obj"):
    if not grp.startswith("group"): continue
    sub = sub.sort_values("obeg")
    print(f"\n===== {grp} =====")
    block_id, last_chr, last_pos, sense_dir = 1, None, None, None
    for _, x in sub.iterrows():
        if x.cid in att.index:
            a = att.loc[x.cid]
            new_one = (a.chr_ref != last_chr)
            if not new_one and last_pos is not None:
                d = a.pos_med_ref - last_pos
                s = "+" if d > 0 else "-"
                if sense_dir and s != sense_dir: new_one = True
                sense_dir = s
            if new_one and last_chr is not None:
                block_id += 1; sense_dir = None
            print(f"  B{block_id} {x.cid:22s} {x.len/1e6:6.2f}Mb  {a.chr_ref} @ {a.pos_med_ref/1e6:6.2f}Mb")
            last_chr, last_pos = a.chr_ref, a.pos_med_ref
        else:
            print(f"  B{block_id} {x.cid:22s} {x.len/1e6:6.2f}Mb  (no BUSCO)")
