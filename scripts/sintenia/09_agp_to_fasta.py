#!/usr/bin/env python3
# 09_agp_to_fasta.py — gera o FASTA final extraindo pecas do scaffolds.fa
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
seqs, atual, partes = {}, None, []

for line in open(CUR):
    f = line.rstrip("\n").split("\t")
    obj, tipo = f[0], f[4]
    if obj != atual:
        if atual: seqs[atual] = "".join(partes)
        atual, partes = obj, []
    if tipo == "U":
        partes.append("N" * int(f[5]))
    else:
        cid, cbeg, cend, ori = f[5], int(f[6]), int(f[7]), f[8]
        k = (cid, cbeg, cend)
        if k not in COMP:
            sys.exit(f"ERRO: componente {k} ausente na AGP original")
        scaf, obeg, oend, ori0 = COMP[k]
        s = fa[scaf][obeg-1:oend]          # peca como esta no scaffold
        if ori0 == "-": s = rc(s)          # volta para a orientacao do contig
        if ori == "-":  s = rc(s)          # aplica a orientacao curada
        partes.append(s)
if atual: seqs[atual] = "".join(partes)

with open(OUT, "w") as fh:
    for k, v in seqs.items():
        fh.write(f">{k}\n")
        for i in range(0, len(v), 60):
            fh.write(v[i:i+60] + "\n")
print(f"{len(seqs)} sequencias, {sum(map(len, seqs.values()))/1e6:.2f} Mb")
