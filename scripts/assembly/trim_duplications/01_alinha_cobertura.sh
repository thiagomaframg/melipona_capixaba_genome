#!/usr/bin/env bash
# Self-alignment of the final M. capixaba assembly (satellites as N) and HiFi depth in 1 kb windows.
set -euo pipefail
H=$HOME/projetos/asf/capixaba; W=$H/avaliacao_duplicacoes; cd $W
G=$H/sintenia/vs_mquadri/mcap_final_sorted.fa
# satellite_regions uses the new names; convert to those of mcap_final_sorted
python3 - <<'P'
import os, csv
H = os.path.expanduser('~/projetos/asf/capixaba/assembly_renamed')
rows = [l.rstrip('\n').split('\t') for l in open(f'{H}/sequence_correspondence.tsv')]
orig = {r[1]: r[0] for r in rows[1:]}
with open('sat.bed', 'w') as o:
    for l in open(f'{H}/satellite_regions.renamed.bed'):
        x = l.rstrip('\n').split('\t')
        o.write(f'{orig.get(x[0], x[0])}\t{x[1]}\t{x[2]}\n')
P
python3 - "$G" <<'P'
import sys
from collections import defaultdict
sat = defaultdict(list)
for l in open('sat.bed'):
    c, s, e = l.split()[:3]
    sat[c].append((int(s), int(e)))
n, buf, tot, masc, usados = None, [], 0, 0, set()
def flush(o):
    global masc, tot
    if n is None: return
    s = bytearray(''.join(buf), 'ascii'); L = len(s)
    for a, b in sat.get(n, []):
        s[a:b] = b'N' * (min(b, L) - a)
    usados.add(n); tot += L; masc += s.count(78)
    o.write(f'>{n}\n{s.decode()}\n')
with open('semsat.fa', 'w') as o:
    for l in open(sys.argv[1]):
        if l[0] == '>':
            flush(o); n, buf = l[1:].split()[0], []
        else: buf.append(l.strip())
    flush(o)
print(f'total {tot/1e6:.1f} Mb, em N {masc/1e6:.1f} Mb; contigs com satélite sem nome na montagem: {len(set(sat)-usados)}')
P
samtools faidx semsat.fa
minimap2 -t 12 -x asm5 -DP --no-long-join semsat.fa semsat.fa 2> minimap2.log > self.paf
echo "alinhamento ok: $(wc -l < self.paf) linhas"
~/bin/anaconda3/envs/paqman/bin/mosdepth -t 6 -n -b 1000 -Q 0 hifi $H/sintenia/hifi_vs_curated.bam
echo "cobertura ok"
