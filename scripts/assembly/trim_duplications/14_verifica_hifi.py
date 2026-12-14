#!/usr/bin/env python3
"""Checks the trimmed version with the HiFi reads mapped to it (13_mapeia_hifi.sh).
 (1) depth of the retained copy of each block: should rise to ~1x (before, reads were split between the two copies);
 (2) reads spanning each changed gap (>= 500 bp aligned on each side, MAPQ >= 5), with unchanged gaps as control.
"""
import gzip, os, re, random, statistics, subprocess
from bisect import bisect_right
from collections import defaultdict

C = os.path.expanduser('~/projetos/asf/capixaba'); W = f'{C}/avaliacao_duplicacoes'; os.chdir(W)
V = 'versao_aparada'; JAN = 1000
ST = '/opt/apps/GeneMark-ETP/tools/samtools'; MD = os.path.expanduser('~/bin/anaconda3/envs/paqman/bin/mosdepth')

# original non-satellite windows and original depth
sat = defaultdict(lambda: defaultdict(int))
for l in open('sat.bed'):
    c, s, e = l.split()[:3]; s, e = int(s), int(e)
    for j in range(s // JAN, (e - 1) // JAN + 1):
        sat[c][j] += min(e, (j + 1) * JAN) - max(s, j * JAN)
cov = defaultdict(dict)
for l in gzip.open('hifi.regions.bed.gz', 'rt'):
    c, s, e, d = l.split(); j = int(s) // JAN
    if sat[c].get(j, 0) < 0.2 * JAN: cov[c][j] = float(d)
MED = statistics.median(d for v in cov.values() for d in v.values())

# liftover
seg = defaultdict(list)
for l in list(open(f'{V}/liftover.tsv'))[1:]:
    n, ns, ne, o, os_, oe = l.split()
    seg[o].append((int(os_), int(oe), n, int(ns)))
for v in seg.values(): v.sort()
def lift(c, a, b):
    v = seg.get(c, []); i = bisect_right([x[0] for x in v], a) - 1
    if i >= 0 and v[i][0] <= a and b <= v[i][1]:
        return v[i][2], v[i][3] + a - v[i][0], v[i][3] + b - v[i][0]

# blocks and retained side
blocos = []
for l in list(open('blocos_MIN50000.tsv'))[1:]:
    x = l.rstrip('\n').split('\t')
    if x[12] == 'duplicacao_artificial':
        blocos.append(dict(A=(x[0], int(x[1]), int(x[2])), B=(x[3], int(x[4]), int(x[5])), ra=float(x[9]), rb=float(x[10])))
def retido(side):
    c, s, e = side
    js = [j for j in range(s // JAN, (e - 1) // JAN + 1) if j in cov[c]]
    ok = [j for j in js if lift(c, j * JAN, (j + 1) * JAN)]
    return len(ok) / len(js) if js else 0, ok
wins = []
for k, b in enumerate(blocos):
    fa, ja = retido(b['A']); fb, jb = retido(b['B'])
    b['kept'] = 'A' if fa >= fb else 'B'
    c = b[b['kept']][0]; js = ja if b['kept'] == 'A' else jb
    b['js'] = js; b['c'] = c; b['f'] = max(fa, fb)
    for j in js:
        n, s, e = lift(c, j * JAN, (j + 1) * JAN)
        wins.append((n, s, e, f'b{k}'))
with open(f'{V}/janelas_mantidas.bed', 'w') as o:
    for w in sorted(wins): o.write('\t'.join(map(str, w)) + '\n')
subprocess.run([MD, '-t', '4', '-n', '-b', f'{V}/janelas_mantidas.bed', '-Q', '0', f'{V}/mosd', f'{V}/hifi_vs_aparada.bam'], check=True)
depth = defaultdict(list)
for l in gzip.open(f'{V}/mosd.regions.bed.gz', 'rt'):
    c, s, e, nm, d = l.split(); depth[nm].append(float(d))

print(f'mediana de cobertura fora de satélite: {MED:.1f}x')
print('\n(1) cobertura da cópia mantida (razão à mediana)')
print('bloco\tkb\tantes_mantida\tantes_soma_2_copias\tdepois_mantida\tjanelas\tresultado')
res = {'ok': 0, 'alta': 0, 'baixa': 0, 'sem_janelas': 0}
linhas = []
for k, b in enumerate(blocos):
    d = depth.get(f'b{k}', [])
    if len(d) < 5:
        res['sem_janelas'] += 1; continue
    antes = statistics.mean(cov[b['c']][j] for j in b['js']) / MED
    depois = statistics.mean(d) / MED
    soma = b['ra'] + b['rb']
    r = 'ok' if 0.75 <= depois <= 1.25 else 'alta' if depois > 1.25 else 'baixa'
    res[r] += 1
    linhas.append((k, (b['A'][2] - b['A'][1]) // 1000, antes, soma, depois, len(d), r, b['A'], b['B'], b['kept']))
for k, kb, a, s, dp, n, r, A, B, kp in sorted(linhas, key=lambda x: -x[1])[:15]:
    print(f'{A[0]}:{A[1]/1e6:.2f}x{B[0]}:{B[1]/1e6:.2f}\t{kb}\t{a:.2f}\t{s:.2f}\t{dp:.2f}\t{n}\t{r}')
print('resumo:', res, '| mediana antes (mantida) %.2f, soma antes %.2f, depois %.2f' % (
    statistics.median(x[2] for x in linhas), statistics.median(x[3] for x in linhas), statistics.median(x[4] for x in linhas)))
with open(f'{V}/verificacao_cobertura.tsv', 'w') as o:
    o.write('bloco\tcopiaA\tcopiaB\tmantida\tkb\tantes_mantida\tantes_soma\tdepois_mantida\tjanelas\tresultado\n')
    for k, kb, a, s, dp, n, r, A, B, kp in linhas:
        o.write(f'b{k}\t{A[0]}:{A[1]}-{A[2]}\t{B[0]}:{B[1]}-{B[2]}\t{kp}\t{kb}\t{a:.2f}\t{s:.2f}\t{dp:.2f}\t{n}\t{r}\n')

# (2) reads spanning gaps
def ref_len(cigar):
    return sum(int(n) for n, op in re.findall(r'(\d+)([MDN=X])', cigar))
def sobre(c, a, b):
    """read name -> bp overlapping the window, MAPQ >= 5 only"""
    out = defaultdict(int)
    p = subprocess.run([ST, 'view', '-F', '0x904', '-q', '5', f'{V}/hifi_vs_aparada.bam', f'{c}:{a+1}-{b}'], capture_output=True, text=True)
    for l in p.stdout.splitlines():
        x = l.split('\t'); s = int(x[3]) - 1; e = s + ref_len(x[5])
        out[x[0]] += max(0, min(e, b) - max(s, a))
    return out
juncs = [l.rstrip('\n').split('\t') for l in list(open(f'{V}/juncoes.tsv'))[1:]]
alt = [j for j in juncs if j[5] == 'True']; ctl = [j for j in juncs if j[5] != 'True']
random.seed(1); ctl = random.sample(ctl, min(60, len(ctl)))
def conta(j, F=2000, MINB=500):
    c, gs, ge = j[0], int(j[1]), int(j[2])
    L = sobre(c, max(0, gs - F), gs); R = sobre(c, ge, ge + F)
    return sum(1 for n in L if L[n] >= MINB and R.get(n, 0) >= MINB)
ra = [(j, conta(j)) for j in alt]; rc = [(j, conta(j)) for j in ctl]
print(f'\n(2) leituras que atravessam a lacuna')
for nome, r in (('alteradas', ra), ('controle (não alteradas)', rc)):
    n = [x[1] for x in r]
    print(f'{nome}: {len(r)} lacunas; mediana {statistics.median(n):.0f} leituras; com >= 3 leituras: {sum(v >= 3 for v in n)}; com 0: {sum(v == 0 for v in n)}')
with open(f'{V}/verificacao_juncoes.tsv', 'w') as o:
    o.write('grupo\tseq\tlacuna_ini\tlacuna_fim\tleituras_atravessando\n')
    for g, r in (('alterada', ra), ('controle', rc)):
        for j, n in r: o.write(f'{g}\t{j[0]}\t{j[1]}\t{j[2]}\t{n}\n')
print('\nalteradas com menos de 3 leituras:')
for j, n in ra:
    if n < 3: print(f'  {j[0]}:{j[1]}-{j[2]}  {n}')
