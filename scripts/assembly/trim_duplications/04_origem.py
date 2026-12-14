#!/usr/bin/env python3
"""Position of each artificial block relative to the hifiasm contigs (AGP of the final assembly).

For each side of the block: contig, distance to the contig ends and fraction of the contig covered by the block.
Classes: whole contig (the copy is >= 80% of a contig = haplotig not removed);
overlap at a junction (the two copies are in neighbouring contigs, each touching the junction);
contig end (at least one side touches a contig end); internal on both sides.
"""
import csv, os
from collections import defaultdict

H = os.path.expanduser('~/projetos/asf/capixaba')
os.chdir(f'{H}/avaliacao_duplicacoes')
PONTA = 100000
comp = {l.split()[0]: int(l.split()[1]) for l in open(f'{H}/sintenia/vs_mquadri/mcap_final_sorted.fa.fai')}
ctg = defaultdict(list)
for l in open(f'{H}/sintenia/vs_mquadri/mcap_renamed_reordered.agp'):
    x = l.rstrip('\n').split('\t')
    if l[0] != '#' and x[4] == 'W':
        ctg[x[0]].append((int(x[1]) - 1, int(x[2]), x[5]))
for c, n in comp.items():
    if c not in ctg:
        ctg[c] = [(0, n, c)]


def lado(c, s, e):
    i = max(range(len(ctg[c])), key=lambda i: min(e, ctg[c][i][1]) - max(s, ctg[c][i][0]))
    a, b, nome = ctg[c][i]
    sob = min(e, b) - max(s, a)
    return dict(c=c, i=i, nome=nome, n=b - a, frac=sob / (b - a), esq=max(0, s - a), dir=max(0, b - e),
                cruza=(e - s - sob) > 0.2 * (e - s))


cls = defaultdict(lambda: [0, 0])
with open('origem_blocos.tsv', 'w') as o:
    o.write('classe\talinhado\tsomaA_B\tA\tcontigA\tfracA\tpontaA\tB\tcontigB\tfracB\tpontaB\n')
    for r in csv.DictReader(open('blocos.tsv'), delimiter='\t'):
        if r['classe'] != 'duplicacao_artificial':
            continue
        A = lado(r['contigA'], int(r['iniA']), int(r['fimA']))
        B = lado(r['contigB'], int(r['iniB']), int(r['fimB']))
        pa, pb = min(A['esq'], A['dir']), min(B['esq'], B['dir'])
        if max(A['frac'], B['frac']) >= 0.8:
            k = 'contig_inteiro'
        elif A['c'] == B['c'] and abs(A['i'] - B['i']) == 1 and A['dir'] <= PONTA and B['esq'] <= PONTA:
            k = 'sobreposicao_na_emenda'
        elif min(pa, pb) <= PONTA:
            k = 'ponta_de_contig'
        else:
            k = 'interno_em_ambos'
        al = int(r['alinhado'])
        cls[k][0] += 1
        cls[k][1] += al
        o.write(f"{k}\t{al}\t{r['soma']}\t{r['contigA']}:{r['iniA']}-{r['fimA']}\t{A['nome']}\t{A['frac']:.2f}\t{pa}\t"
                f"{r['contigB']}:{r['iniB']}-{r['fimB']}\t{B['nome']}\t{B['frac']:.2f}\t{pb}\n")
for k, (n, bp) in sorted(cls.items(), key=lambda x: -x[1][1]):
    print(f'{k:24s} {n:3d} blocos  {bp/1e6:6.2f} Mb')
