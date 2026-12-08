#!/usr/bin/env python3
"""Classifica hits contra o UniVec nas categorias do VecScreen (NCBI).

Terminal (até 25 pb de uma extremidade): forte >=24, moderado 19-23, fraco 16-18.
Interno: forte >=30, moderado 25-29, fraco 23-24.
"""
import csv
import sys
from collections import Counter

entrada, saida = sys.argv[1], sys.argv[2]


def classifica(qlen, ini, fim, score):
    terminal = ini <= 26 or qlen - fim <= 25
    cortes = (24, 19, 16) if terminal else (30, 25, 23)
    for nome, corte in zip(("forte", "moderado", "fraco"), cortes):
        if score >= corte:
            return ("terminal" if terminal else "interno"), nome
    return None


linhas = []
with open(entrada) as fh:
    for r in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
        qlen, a, b, score = (int(r[k]) for k in ("qlen", "qstart", "qend", "score"))
        c = classifica(qlen, min(a, b), max(a, b), score)
        if c:
            r["posicao"], r["categoria"] = c
            linhas.append(r)

campos = ["qseqid", "qlen", "qstart", "qend", "posicao", "categoria", "score",
          "pident", "length", "evalue", "sseqid", "sstart", "send", "stitle"]
with open(f"{saida}/vecscreen_classificado.tsv", "w") as fh:
    w = csv.DictWriter(fh, campos, delimiter="\t", extrasaction="ignore",
                       quoting=csv.QUOTE_NONE, escapechar="\\")
    w.writeheader()
    w.writerows(sorted(linhas, key=lambda r: (r["qseqid"], int(r["qstart"]), -int(r["score"]))))

# Intervalos fundidos por sequência (vários vetores costumam cobrir o mesmo trecho).
ordem = {"forte": 3, "moderado": 2, "fraco": 1}
relevantes = [r for r in linhas if r["categoria"] == "forte"
              or (r["posicao"] == "terminal" and r["categoria"] == "moderado")]
relevantes.sort(key=lambda r: (r["qseqid"], int(r["qstart"])))
blocos = []
for r in relevantes:
    q, a, b, s = r["qseqid"], int(r["qstart"]), int(r["qend"]), int(r["score"])
    u = blocos[-1] if blocos else None
    if u and u["q"] == q and a <= u["fim"] + 1:
        u["fim"] = max(u["fim"], b)
        u["n"] += 1
        if (ordem[r["categoria"]], s) > (ordem[u["cat"]], u["score"]):
            u.update(cat=r["categoria"], score=s, pos=r["posicao"],
                     pid=r["pident"], tit=r["stitle"], alen=r["length"])
    else:
        blocos.append(dict(q=q, qlen=r["qlen"], ini=a, fim=b, n=1, cat=r["categoria"],
                           score=s, pos=r["posicao"], pid=r["pident"],
                           tit=r["stitle"], alen=r["length"]))

with open(f"{saida}/vecscreen_regioes.tsv", "w") as fh:
    fh.write("sequencia\tcomprimento\tinicio\tfim\tn_hits\tposicao\tcategoria\t"
             "melhor_score\tidentidade\talinhamento_pb\tmelhor_vetor\n")
    for u in blocos:
        fh.write("\t".join(str(u[k]) for k in ("q", "qlen", "ini", "fim", "n", "pos",
                 "cat", "score", "pid", "alen", "tit")) + "\n")

print("Hits por (posição, categoria):",
      dict(Counter((r["posicao"], r["categoria"]) for r in linhas)))
print("Regiões fortes (qualquer posição) ou moderadas terminais:", len(blocos))
