#!/usr/bin/env python3
"""Builds the trimmed version of the M. capixaba assembly without changing the original.

Rules (decided before looking at the result):
 1. Only the artificial-duplication blocks of blocos_MIN50000.tsv (summed depth 0.6-1.4x).
 2. In each block the copy at the END of a stretch (contig between 100-N gaps) is removed; if both
    or neither are at an end, the one with the lowest depth is removed. The cut abuts the gap (2 kb tolerance),
    so the existing gap is kept and no new junction is created.
 3. A cut that would fall inside a stretch (creating a new gap with no read support) is NOT applied.
 4. Remnants < 1 kb between gaps are discarded.
Outputs in versao_aparada/: mcap_aparada.fa, cortes_aplicados.tsv, cortes_nao_aplicados.tsv, liftover.tsv, juncoes.tsv.
"""
import os, re
from collections import defaultdict

C = os.path.expanduser('~/projetos/asf/capixaba'); W = f'{C}/avaliacao_duplicacoes'; os.chdir(W)
SNAP, GAP, RESTO = 2000, 100, 1000
FA = f'{C}/sintenia/vs_mquadri/mcap_final_sorted.fa'

seqs, nomes = {}, []
nome = None
for l in open(FA):
    if l[0] == '>':
        nome = l[1:].split()[0]; nomes.append(nome); seqs[nome] = []
    else:
        seqs[nome].append(l.strip())
seqs = {k: ''.join(v) for k, v in seqs.items()}

pecas = {}                                   # stretches between N gaps
for c, s in seqs.items():
    p, ini = [], 0
    for m in re.finditer(r'N{20,}', s.upper()):
        p.append([ini, m.start()]); ini = m.end()
    p.append([ini, len(s)])
    pecas[c] = [x for x in p if x[1] > x[0]]


def partes(c, s, e):
    """Splits [s,e) by the stretches; returns [(stretch_idx, a, b, ends_at_tip)]."""
    out = []
    for i, (ps, pe) in enumerate(pecas[c]):
        a, b = max(s, ps), min(e, pe)
        if b - a < 1:
            continue
        ini_t, fim_t = a - ps <= SNAP, pe - b <= SNAP
        out.append((i, ps if ini_t else a, pe if fim_t else b, ini_t or fim_t))
    return out


bl = []
for l in list(open('blocos_MIN50000.tsv'))[1:]:
    x = l.rstrip('\n').split('\t')
    if x[12] == 'duplicacao_artificial':
        bl.append(dict(A=(x[0], int(x[1]), int(x[2])), B=(x[3], int(x[4]), int(x[5])), ra=float(x[9]), rb=float(x[10])))

rem = defaultdict(list)                     # c -> [(idx, a, b, tip)]
escolha = {'ponta': 0, 'cobertura': 0}
for b in bl:
    pa, pb = partes(*b['A']), partes(*b['B'])
    ia, ib = sum(not p[3] for p in pa), sum(not p[3] for p in pb)
    if ia != ib:
        lado = 'A' if ia < ib else 'B'; escolha['ponta'] += 1
    else:
        lado = 'A' if b['ra'] <= b['rb'] else 'B'; escolha['cobertura'] += 1
    b['sai'] = lado
    for p in (pa if lado == 'A' else pb):
        rem[b[lado][0]].append(p)

# union per stretch
final, nao = defaultdict(list), []
for c, v in rem.items():
    por = defaultdict(list)
    for i, a, b_, t in v:
        por[i].append([a, b_, t])
    for i, iv in por.items():
        iv.sort(); u = []
        for a, b_, t in iv:
            if u and a <= u[-1][1]:
                u[-1][1] = max(u[-1][1], b_); u[-1][2] = u[-1][2] and t
            else:
                u.append([a, b_, t])
        for a, b_, t in u:
            (final if t else None) and None
            if t:
                final[c].append((i, a, b_))
            else:
                nao.append((c, a, b_, 'interno ao trecho'))

# no block may lose both copies
perdidos = 0
for b in bl:
    def frac(side):
        c, s, e = side
        return sum(max(0, min(e, bb) - max(s, a)) for _, a, bb in final.get(c, [])) / (e - s)
    if frac(b['A']) > 0.5 and frac(b['B']) > 0.5:
        perdidos += 1
        print('AVISO: as duas cópias seriam retiradas:', b['A'], b['B'])

# build
out, lift, junc, cortes = {}, [], [], []
descartados = []
for c in nomes:
    retira = defaultdict(list)
    for i, a, b_ in final.get(c, []):
        retira[i].append((a, b_))
    mant = []                                # (old_start, old_end, changed)
    for i, (ps, pe) in enumerate(pecas[c]):
        ivs = sorted(retira.get(i, []))
        pos, partes_ = ps, []
        for a, b_ in ivs:
            if a > pos: partes_.append((pos, a))
            pos = max(pos, b_)
        if pos < pe: partes_.append((pos, pe))
        for a, b_ in partes_:
            if b_ - a < RESTO and ivs:
                descartados.append((c, a, b_)); continue
            mant.append((a, b_, bool(ivs), i))
    if not mant:
        cortes.append((c, 0, len(seqs[c]), 'sequência inteira removida')); continue
    s, pos = [], 0
    for k, (a, b_, alt, i) in enumerate(mant):
        if k:
            gs = pos; s.append('N' * GAP); pos += GAP
            pi = mant[k - 1][3]
            # changed = the side facing the gap changed (trimmed end) or there was a stretch in between
            alterada = mant[k - 1][1] != pecas[c][pi][1] or a != pecas[c][i][0] or i - pi != 1
            junc.append((c, gs, pos, mant[k - 1][1], a, alterada))
        lift.append((c, pos, pos + b_ - a, c, a, b_))
        s.append(seqs[c][a:b_]); pos += b_ - a
    out[c] = ''.join(s)
    for i, a, b_ in final.get(c, []):
        cortes.append((c, a, b_, 'peça inteira' if (a, b_) == tuple(pecas[c][i]) else 'ponta'))

with open('versao_aparada/mcap_aparada.fa', 'w') as o:
    for c in nomes:
        if c in out:
            o.write(f'>{c}\n')
            for k in range(0, len(out[c]), 80): o.write(out[c][k:k + 80] + '\n')
w = lambda f, h, rows: open(f'versao_aparada/{f}', 'w').write(h + '\n' + ''.join('\t'.join(map(str, r)) + '\n' for r in rows))
w('cortes_aplicados.tsv', 'seq\tini\tfim\ttipo', sorted(cortes))
w('cortes_nao_aplicados.tsv', 'seq\tini\tfim\tmotivo', sorted(nao))
w('liftover.tsv', 'seq_nova\tini_nova\tfim_nova\tseq_antiga\tini_antiga\tfim_antiga', lift)
w('juncoes.tsv', 'seq\tlacuna_ini\tlacuna_fim\tfim_esq_antigo\tini_dir_antigo\talterada', junc)
ap = sum(b_ - a for _, a, b_, t in cortes if t != 'sequência inteira removida')
print(f'blocos {len(bl)}; lado escolhido por ponta {escolha["ponta"]}, por cobertura {escolha["cobertura"]}; blocos com as duas cópias retiradas: {perdidos}')
print(f'cortes aplicados: {len(cortes)} trechos, {ap/1e6:.2f} Mb; não aplicados: {len(nao)} trechos, {sum(b_-a for _,a,b_,_ in nao)/1e6:.2f} Mb; restos descartados: {len(descartados)}')
print(f'sequências: {len(nomes)} -> {len(out)}; tamanho {sum(map(len, seqs.values()))/1e6:.1f} -> {sum(map(len, out.values()))/1e6:.1f} Mb; junções alteradas: {sum(j[5] for j in junc)}')
