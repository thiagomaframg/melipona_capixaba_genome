#!/usr/bin/env python3
"""Extrai os trechos não mascarados do assembly e os agrupa em lotes para o BLASTn.

Trechos são separados por corridas de >= MIN_GAP bases N (corridas menores ficam
dentro do trecho), cortados em no máximo MAX_TRECHO pb e descartados se tiverem
menos de MIN_BP bases não mascaradas. IDs: sequência:início-fim (base 1).
Sequências menores entram nos primeiros lotes. O 1º lote é menor, para validar a
execução e estimar o tempo.
Uso: 04_prepara_lotes.py <assembly_mascarado.fa> <dir_saida>
"""
import os
import re
import sys

MIN_GAP, MIN_BP, MAX_TRECHO = 100, 100, 50_000
PRIMEIRO_LOTE, LOTE_BP = 10_000_000, 40_000_000

fasta, saida = sys.argv[1:3]


def registros(caminho):
    nome, partes = None, []
    with open(caminho) as fh:
        for linha in fh:
            if linha.startswith(">"):
                if nome:
                    yield nome, "".join(partes)
                nome, partes = linha[1:].split()[0], []
            else:
                partes.append(linha.strip())
    if nome:
        yield nome, "".join(partes)


def trechos(seq):
    """Intervalos [a, b) separados por corridas longas de N, sem N nas pontas."""
    ini = 0
    cortes = [m.span() for m in re.finditer("[Nn]{%d,}" % MIN_GAP, seq)]
    for a, b in cortes + [(len(seq), len(seq))]:
        s = seq[ini:a]
        esq = ini + len(s) - len(s.lstrip("Nn"))
        dir_ = ini + len(s.rstrip("Nn"))
        for p in range(esq, dir_, MAX_TRECHO):
            yield p, min(p + MAX_TRECHO, dir_)
        ini = b


seqs = sorted(registros(fasta), key=lambda r: (len(r[1]), r[0]))

os.makedirs(f"{saida}/lotes", exist_ok=True)
n_lote, acumulado, limite, out = 0, 0, 0, None
total_bp, n_trechos, sem_trecho = 0, 0, 0
with open(f"{saida}/trechos.tsv", "w") as tab, open(f"{saida}/sequencias.tsv", "w") as res:
    tab.write("trecho\tsequencia\tcomprimento_trecho\tbp_nao_mascaradas\tlote\n")
    res.write("sequencia\tcomprimento\tbp_nao_mascaradas\tbp_pesquisadas\ttrechos\n")
    for nome, seq in seqs:
        pesquisadas, n_seq = 0, 0
        for a, b in trechos(seq):
            s = seq[a:b]
            uteis = len(s) - s.count("N") - s.count("n")
            if uteis < MIN_BP:
                continue
            if acumulado >= limite:
                if out:
                    out.close()
                n_lote, acumulado = n_lote + 1, 0
                limite = PRIMEIRO_LOTE if n_lote == 1 else LOTE_BP
                out = open(f"{saida}/lotes/lote_{n_lote:03d}.fa", "w")
            ident = f"{nome}:{a + 1}-{b}"
            out.write(f">{ident}\n")
            out.writelines(s[i:i + 80] + "\n" for i in range(0, len(s), 80))
            acumulado += len(s)
            pesquisadas += uteis
            n_seq += 1
            tab.write(f"{ident}\t{nome}\t{len(s)}\t{uteis}\tlote_{n_lote:03d}\n")
        nao_masc = len(seq) - seq.count("N") - seq.count("n")
        res.write(f"{nome}\t{len(seq)}\t{nao_masc}\t{pesquisadas}\t{n_seq}\n")
        total_bp += pesquisadas
        n_trechos += n_seq
        sem_trecho += n_seq == 0
if out:
    out.close()

print(f"lotes={n_lote} trechos={n_trechos} bp_nao_mascaradas_pesquisadas={total_bp}")
print(f"sequências sem nenhum trecho pesquisável: {sem_trecho}/{len(seqs)}")
