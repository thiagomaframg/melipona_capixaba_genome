#!/usr/bin/env python3
# 05_blocos.py — decompoe cada grupo em blocos monotonicos vs. sintenia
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
    bloco, ultimo_chr, ultima_pos, sentido = 1, None, None, None
    for _, x in sub.iterrows():
        if x.cid in att.index:
            a = att.loc[x.cid]
            novo = (a.chr_ref != ultimo_chr)
            if not novo and ultima_pos is not None:
                d = a.pos_med_ref - ultima_pos
                s = "+" if d > 0 else "-"
                if sentido and s != sentido: novo = True
                sentido = s
            if novo and ultimo_chr is not None:
                bloco += 1; sentido = None
            print(f"  B{bloco} {x.cid:22s} {x.len/1e6:6.2f}Mb  {a.chr_ref} @ {a.pos_med_ref/1e6:6.2f}Mb")
            ultimo_chr, ultima_pos = a.chr_ref, a.pos_med_ref
        else:
            print(f"  B{bloco} {x.cid:22s} {x.len/1e6:6.2f}Mb  (sem BUSCO)")
