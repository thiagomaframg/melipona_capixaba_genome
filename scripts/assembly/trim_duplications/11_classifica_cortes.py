#!/usr/bin/env python3
"""Classifies each stretch of remover.bed by its position relative to gaps (N) and sequence ends."""
import os
from collections import defaultdict
C = os.path.expanduser('~/projetos/asf/capixaba'); W = f'{C}/avaliacao_duplicacoes'; os.chdir(W)
SNAP = 2000
comp = {l.split()[0]: int(l.split()[1]) for l in open(f'{C}/sintenia/vs_mquadri/mcap_final_sorted.fa.fai')}
runsN = defaultdict(list)
for l in open('runs_N.bed'):
    c, s, e = l.split(); runsN[c].append((int(s), int(e)))
bl = [l.rstrip('\n').split('\t') for l in open('blocos_MIN50000.tsv')][1:]
print('seq\tini\tfim\ttam_kb\ttipo\tcontig_do_lado_esq\tcontig_do_lado_dir')
rows = []
for l in open('remover.bed'):
    c, s, e = l.split(); s, e = int(s), int(e)
    bordas_ini = [0] + [b for a, b in runsN[c]]          # where an N-free stretch may start
    bordas_fim = [comp[c]] + [a for a, b in runsN[c]]
    ini = min(bordas_ini, key=lambda x: abs(x - s)); fim = min(bordas_fim, key=lambda x: abs(x - e))
    t_ini, t_fim = abs(ini - s) <= SNAP, abs(fim - e) <= SNAP
    tipo = 'peca_inteira' if t_ini and t_fim else 'termina_em_emenda' if t_fim else 'comeca_em_emenda' if t_ini else 'interno'
    rows.append((c, s, e, tipo, ini if t_ini else None, fim if t_fim else None))
    print(f'{c}\t{s}\t{e}\t{(e-s)/1000:.0f}\t{tipo}\t{ini if t_ini else "-"}\t{fim if t_fim else "-"}')
from collections import Counter
cnt = Counter(); mb = Counter()
for c, s, e, t, *_ in rows:
    cnt[t] += 1; mb[t] += e - s
print()
for t in cnt: print(f'{t:20s} {cnt[t]:3d} trechos {mb[t]/1e6:6.2f} Mb')
