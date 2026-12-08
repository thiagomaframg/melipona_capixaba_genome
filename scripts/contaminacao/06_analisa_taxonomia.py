#!/usr/bin/env python3
"""Classifica taxonomicamente os hits do BLASTn e aponta possíveis contaminantes.

Cada posição de um trecho é atribuída ao grupo do hit de maior bitscore que a
cobre (pedaços descobertos menores que MIN_PEDACO são ignorados). Considera
apenas os lotes já concluídos, portanto pode ser rodado durante a busca.
Uso: 06_analisa_taxonomia.py [dir_blastn] [dir_taxdb]
"""
import os
import sqlite3
import sys
from collections import Counter, defaultdict

RAIZ = os.path.dirname(os.path.abspath(__file__)) + "/.."
BLAST = sys.argv[1] if len(sys.argv) > 1 else f"{RAIZ}/blastn_core_nt"
TAXDB = sys.argv[2] if len(sys.argv) > 2 else "/data/databases/core_nt_2026-11-21"
MIN_PEDACO, JUNTAR = 50, 1000

# do mais específico para o mais geral: vale o primeiro ancestral encontrado
CHAVES = {7399: "Hymenoptera", 50557: "outros_insetos", 6656: "outros_artropodes",
          40674: "mamiferos", 33208: "outros_animais", 4751: "fungos",
          33090: "plantas", 2759: "outros_eucariotos", 2: "bacterias",
          2157: "arqueias", 10239: "virus"}
GRUPOS = list(CHAVES.values()) + ["sem_taxonomia"]
ARTROPODES = {"Hymenoptera", "outros_insetos", "outros_artropodes"}

db = sqlite3.connect(f"file:{TAXDB}/taxonomy4blast.sqlite3?mode=ro&immutable=1", uri=True)
cache = {}


def grupo(taxid):
    if taxid not in cache:
        t, vistos = taxid, set()
        while t not in CHAVES and t not in vistos:
            vistos.add(t)
            linha = db.execute("select parent from TaxidInfo where taxid=?", (t,)).fetchone()
            if not linha:
                break
            t = linha[0]
        cache[taxid] = CHAVES.get(t, "sem_taxonomia")
    return cache[taxid]


def descobertos(a, b, cobertos):
    """Partes de [a, b] (inclusive) fora dos intervalos já cobertos."""
    p = a
    for x, y in sorted(cobertos):
        if y < p or x > b:
            continue
        if x > p:
            yield p, x - 1
        p = y + 1
    if p <= b:
        yield p, b


def sobreposicao(a, b, intervalos):
    total, p = 0, a
    for x, y in sorted(intervalos):
        x, y = max(x, p), min(y, b)
        if y >= x:
            total += y - x + 1
            p = y + 1
    return total


def tabela(caminho):
    with open(caminho) as fh:
        cab = fh.readline().rstrip("\n").split("\t")
        for linha in fh:
            yield dict(zip(cab, linha.rstrip("\n").split("\t")))


feitos = {f[:-4] for f in os.listdir(f"{BLAST}/hits") if f.endswith(".tsv")}
trechos_seq = defaultdict(list)
for r in tabela(f"{BLAST}/trechos.tsv"):
    trechos_seq[r["sequencia"]].append(r)
seqs = {r["sequencia"]: r for r in tabela(f"{BLAST}/sequencias.tsv")}

hits = defaultdict(list)
for lote in sorted(feitos):
    with open(f"{BLAST}/hits/{lote}.tsv") as fh:
        for linha in fh:
            c = linha.rstrip("\n").split("\t")
            tax = int(c[1].split(";")[0]) if c[1].split(";")[0].isdigit() else 0
            a, b = sorted((int(c[4]), int(c[5])))
            hits[c[0]].append(dict(bit=float(c[2]), a=a, b=b, g=grupo(tax), pid=c[8],
                                   aln=c[9], acc=c[11], sp=c[13], tit=c[14]))

bp = defaultdict(Counter)
especies = defaultdict(Counter)
mito = Counter()
pedacos = defaultdict(list)
for q, lista in hits.items():
    seq, coord = q.rsplit(":", 1)
    desloc = int(coord.split("-")[0]) - 1
    hym = [(h["a"], h["b"]) for h in lista if h["g"] == "Hymenoptera"]
    cobertos = []
    for h in sorted(lista, key=lambda h: -h["bit"]):
        for a, b in list(descobertos(h["a"], h["b"], cobertos)):
            n = b - a + 1
            if n < MIN_PEDACO:
                continue
            cobertos.append((a, b))
            bp[seq][h["g"]] += n
            especies[seq][h["sp"]] += n
            if "mitochondri" in h["tit"].lower():
                mito[seq] += n
            if h["g"] != "Hymenoptera":
                pedacos[(seq, h["g"])].append((a + desloc, b + desloc,
                                               sobreposicao(a, b, hym), h))

saida = f"{BLAST}/analise"
os.makedirs(saida, exist_ok=True)
resumo, totais, situacao = [], Counter(), Counter()
for seq, info in seqs.items():
    partes = trechos_seq.get(seq, [])
    if not partes:
        classe = "nao_testada_sem_trecho"
    elif any(p["lote"] not in feitos for p in partes):
        classe = "pendente"
    else:
        c = bp[seq]
        com_hit = sum(c.values())
        fora = com_hit - sum(c[g] for g in ARTROPODES)
        if com_hit == 0:
            classe = "sem_hit"
        elif fora > com_hit - fora and fora >= 500:
            classe = "candidato_contaminante"
        elif com_hit - c["Hymenoptera"] >= 1000:
            classe = "verificar"
        else:
            classe = "sem_indicio"
    situacao[classe] += 1
    if classe in ("pendente", "nao_testada_sem_trecho"):
        continue
    c = bp[seq]
    totais.update(c)
    top = "; ".join(f"{s} ({n})" for s, n in especies[seq].most_common(3))
    resumo.append([seq, info["comprimento"], info["bp_pesquisadas"], sum(c.values()),
                   classe, mito[seq]] + [c[g] for g in GRUPOS] + [top])

with open(f"{saida}/resumo_por_sequencia.tsv", "w") as fh:
    fh.write("\t".join(["sequencia", "comprimento", "bp_pesquisadas", "bp_com_hit", "classe",
                        "bp_hit_mitocondrial"] + GRUPOS + ["principais_especies_bp"]) + "\n")
    ordem = {"candidato_contaminante": 0, "verificar": 1, "sem_hit": 2, "sem_indicio": 3}
    for r in sorted(resumo, key=lambda r: (ordem[r[4]], r[0])):
        fh.write("\t".join(map(str, r)) + "\n")

regioes = []
for (seq, g), lista in pedacos.items():
    atual = None
    for a, b, sobre_hym, h in sorted(lista, key=lambda x: x[:2]):
        if atual and a - atual["fim"] <= JUNTAR:
            atual["fim"] = max(atual["fim"], b)
        else:
            atual = dict(seq=seq, g=g, ini=a, fim=b, bp=0, hym=0, h=h)
            regioes.append(atual)
        atual["bp"] += b - a + 1
        atual["hym"] += sobre_hym
        if h["bit"] > atual["h"]["bit"]:
            atual["h"] = h
with open(f"{saida}/regioes_nao_himenopteros.tsv", "w") as fh:
    fh.write("sequencia\tcomprimento\tinicio\tfim\tgrupo\tbp_atribuidas\tbp_tambem_com_hit_"
             "himenoptero\tmelhor_bitscore\tidentidade\talinhamento_pb\tespecie\tacesso\ttitulo\n")
    for r in sorted(regioes, key=lambda r: (r["g"] in ARTROPODES, -r["bp"])):
        h = r["h"]
        fh.write("\t".join(map(str, [r["seq"], seqs[r["seq"]]["comprimento"], r["ini"], r["fim"],
                 r["g"], r["bp"], r["hym"], h["bit"], h["pid"], h["aln"], h["sp"], h["acc"],
                 h["tit"]])) + "\n")

print(f"lotes concluídos: {len(feitos)}")
print("sequências:", dict(situacao))
print("bp atribuídas (sequências completas):",
      {g: n for g, n in totais.most_common()})
