#!/usr/bin/env python3
"""Duplicated stretches of the final M. capixaba assembly and the HiFi depth of both copies.

Input: self.paf (minimap2 asm5 -DP, satellites as N), hifi.regions.bed.gz (mosdepth, 1 kb).
1. Alignments >= 5 kb with estimated divergence (dv) <= 3%, joined into collinear blocks (gaps <= 100 kb).
2. Blocks with >= MIN (50 kb) in windows with up to MAXHIT partners and >= 40% of the interval covered. Depth of each copy only in non-satellite windows.
3. Sum of ratios (copy / genome median) 0.6-1.4 = one copy assembled twice;
   > 1.7 = two real copies; the rest is undetermined.
"""
import gzip, os, statistics
from collections import defaultdict

H = os.path.expanduser('~/projetos/asf/capixaba')
W = f'{H}/avaliacao_duplicacoes'
os.chdir(W)
JAN = 1000
MIN = int(os.environ.get('MIN', 50000))

# depth per window, only windows with < 20% satellite
sat = defaultdict(lambda: defaultdict(int))
for l in open('sat.bed'):
    c, s, e = l.split()[:3]
    s, e = int(s), int(e)
    for j in range(s // JAN, (e - 1) // JAN + 1):
        sat[c][j] += min(e, (j + 1) * JAN) - max(s, j * JAN)
cov = defaultdict(dict)
for l in gzip.open('hifi.regions.bed.gz', 'rt'):
    c, s, e, d = l.split()
    j = int(s) // JAN
    if sat[c].get(j, 0) < 0.2 * JAN:
        cov[c][j] = float(d)
MED = statistics.median(d for v in cov.values() for d in v.values())

comp = {l.split()[0]: int(l.split()[1]) for l in open('semsat.fa.fai')}

# number of alignments covering each window: separates a two-copy stretch from a repetitive element
MAXHIT = int(os.environ.get('MAXHIT', 3))
hits = defaultdict(lambda: defaultdict(int))

aln = []
for l in open('self.paf'):
    x = l.split('\t')
    q, qs, qe, st, t, ts, te, m, bl = x[0], int(x[2]), int(x[3]), x[4], x[5], int(x[7]), int(x[8]), int(x[9]), int(x[10])
    de = next((float(v[5:]) for v in x[12:] if v.startswith(('de:f:', 'dv:f:'))), 1.0)
    if bl < 5000 or de > 0.03:
        continue
    if q == t and min(qe, te) - max(qs, ts) > 0:
        continue
    for j in range((qs + JAN // 2) // JAN, (qe + JAN // 2) // JAN):
        hits[q][j] += 1
    if (t, ts) < (q, qs):            # minimap2 -P reports both directions; keep one
        continue
    aln.append((q, t, st, qs, qe, ts, te, 1 - de, qe - qs))

grupos = defaultdict(list)
for a in aln:
    grupos[(a[0], a[1], a[2])].append(a)

blocos = []
for (q, t, st), v in grupos.items():
    v.sort(key=lambda a: a[3])
    abertos = []
    for a in v:
        _, _, _, qs, qe, ts, te, ident, n = a
        for b in abertos:
            dq = qs - b['qe']
            dt = ts - b['te'] if st == '+' else b['ts'] - te
            if -50000 <= dq <= 100000 and -50000 <= dt <= 100000:
                b['qe'] = max(b['qe'], qe)
                b['ts'], b['te'] = min(b['ts'], ts), max(b['te'], te)
                b['seg'].append(a)
                break
        else:
            abertos.append({'q': q, 't': t, 'st': st, 'qs': qs, 'qe': qe, 'ts': ts, 'te': te, 'seg': [a]})
    blocos += abertos


def une(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def unicas(c, iv):
    return [j for s, e in iv for j in range(s // JAN, (e - 1) // JAN + 1) if 0 < hits[c].get(j, 0) <= MAXHIT]


def razao(c, iv):
    v = [cov[c][j] for j in unicas(c, iv) if j in cov[c]]
    return (statistics.mean(v) / MED, len(v)) if v else (None, 0)


res = []
for b in blocos:
    iq = une((a[3], a[4]) for a in b['seg'])
    it = une((a[5], a[6]) for a in b['seg'])
    alinhado = sum(e - s for s, e in iq)
    # long and dense block: discards chains of scattered repetitive elements
    if alinhado < MIN or alinhado < 0.4 * (b['qe'] - b['qs']) or sum(e - s for s, e in it) < 0.4 * (b['te'] - b['ts']):
        continue
    ident = sum(a[7] * a[8] for a in b['seg']) / sum(a[8] for a in b['seg'])
    if min(len(unicas(b['q'], iq)), len(unicas(b['t'], it))) * JAN < MIN:
        continue
    rq, nq = razao(b['q'], iq)
    rt, nt = razao(b['t'], it)
    if b['q'] == b['t'] and min(b['qe'], b['te']) - max(b['qs'], b['ts']) > 5000:
        # both sides overlap: tandem repeat, not two copies of a haplotype
        classe, soma = 'repeticao_em_tandem', None
    elif nq < 5 or nt < 5:
        classe, soma = 'sem_cobertura_fora_de_satelite', None
    else:
        soma = rq + rt
        classe = 'duplicacao_artificial' if 0.6 <= soma <= 1.4 else 'duas_copias_reais' if soma > 1.7 else 'indefinido'
    res.append(dict(b, alinhado=alinhado, ident=ident, rq=rq, rt=rt, soma=soma, classe=classe, iq=iq, it=it))

res.sort(key=lambda b: -b['alinhado'])
with open('blocos.tsv', 'w') as o:
    o.write('contigA\tiniA\tfimA\tcontigB\tiniB\tfimB\tfita\talinhado\tidentidade\trazaoA\trazaoB\tsoma\tclasse\n')
    f = lambda v: '-' if v is None else f'{v:.2f}'
    for b in res:
        o.write(f"{b['q']}\t{b['qs']}\t{b['qe']}\t{b['t']}\t{b['ts']}\t{b['te']}\t{b['st']}\t{b['alinhado']}\t"
                f"{100*b['ident']:.2f}\t{f(b['rq'])}\t{f(b['rt'])}\t{f(b['soma'])}\t{b['classe']}\n")

print(f'mediana de cobertura fora de satélite: {MED:.1f}x')
tot = defaultdict(lambda: [0, 0])
for b in res:
    tot[b['classe']][0] += 1
    tot[b['classe']][1] += b['alinhado']
for k, (n, bp) in sorted(tot.items()):
    print(f'{k:32s} {n:4d} blocos  {bp/1e6:7.2f} Mb alinhados (uma cópia)')

# copy to remove: the one with the lowest depth in each artificial block
rem = defaultdict(list)
for b in res:
    if b['classe'] != 'duplicacao_artificial':
        continue
    if b['rq'] <= b['rt']:
        rem[b['q']].append((b['qs'], b['qe']))
    else:
        rem[b['t']].append((b['ts'], b['te']))
total = 0
with open('remover.bed', 'w') as o:
    for c in sorted(rem):
        for s, e in une(rem[c]):
            total += e - s
            o.write(f'{c}\t{s}\t{e}\n')
satrem = 0
for l in open('remover.bed'):
    c, s, e = l.split()
    s, e = int(s), int(e)
    satrem += sum(min(sat[c].get(j, 0), JAN) for j in range(s // JAN, e // JAN + 1))
print(f'cópias a retirar (união): {total/1e6:.2f} Mb, dos quais ~{satrem/1e6:.2f} Mb de satélite, '
      f'em {len(rem)} sequências')
print('\n15 maiores blocos artificiais:')
for b in [b for b in res if b['classe'] == 'duplicacao_artificial'][:15]:
    print(f"  {b['q']}:{b['qs']/1e6:.2f}-{b['qe']/1e6:.2f} ({b['rq']:.2f})  x  {b['t']}:{b['ts']/1e6:.2f}-{b['te']/1e6:.2f} ({b['rt']:.2f})  "
          f"{b['alinhado']/1e3:.0f} kb  {100*b['ident']:.1f}%")
