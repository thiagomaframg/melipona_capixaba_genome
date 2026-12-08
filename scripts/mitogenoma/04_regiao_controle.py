"""Segmento entre dois flancos únicos que cercam a região controle, read a read.
Uso: 04_regiao_controle.py reads.fa montagem.fa por_read.tsv prefixo INI_RC FIM_FLANCO_DIR
Flanco esquerdo = 300 pb antes de INI_RC (0-based); flanco direito = FIM_FLANCO_DIR..+300."""
import sys
from collections import Counter
import edlib
import pysam

reads_fa, asm, tab, pre, ini, dire = sys.argv[1:5] + [int(sys.argv[5]), int(sys.argv[6])]
ref = "".join(l.strip() for l in open(asm) if l[0] != ">").upper()
L = len(ref); F = 300; K = 9               # flanco de 300 pb, até 3% de diferenças
fl = {"E": ref[ini - F:ini], "D": ref[dire:dire + F]}
expected = (ref + ref)[ini:L + dire]
seqs = pysam.FastaFile(reads_fa)
comp = str.maketrans("ACGT", "TGCA")
rows, segs, cens = [], {}, []


def achar(q, t):
    """Todas as ocorrências (não sobrepostas) de q em t com distância <= K."""
    found, off = [], 0
    while len(t) - off >= len(q) - K:
        r = edlib.align(q, t[off:], mode="HW", task="locations", k=K)
        if r["editDistance"] < 0:
            break
        s0, e0 = r["locations"][0]
        # procura também ocorrências anteriores à melhor
        found += achar(q, t[off:off + s0]) if s0 >= len(q) - K else []
        found.append((off + s0, off + e0 + 1))
        off += e0 + 1
    return found


for rid in seqs.references:
    s = seqs.fetch(rid).upper(); n = len(s)
    for strand in "+-":
        t = s if strand == "+" else s.translate(comp)[::-1]
        E = [e for _, e in achar(fl["E"], t)]      # 0-based: 1ª base após o flanco E
        Dh = [a for a, _ in achar(fl["D"], t)]     # 0-based: 1ª base do flanco D
        E.sort(); Dh.sort()
        used = set()
        for e in E:
            nxt = [d for d in Dh if d > e]
            ne = [x for x in E if x > e]
            if nxt and (not ne or nxt[0] < ne[0]):
                d = nxt[0]; used.add(d)
                seg = t[e:d]
                ed = edlib.align(seg, expected, mode="NW", task="distance")["editDistance"]
                key = f"{rid}:{e}-{d}{strand}"
                segs[key] = seg
                rows.append((key, len(seg), len(seg) - len(expected), ed))
            else:
                cens.append((rid, strand, "apos_E", n - e))
        for d in Dh:
            if d not in used:
                cens.append((rid, strand, "antes_D", d))
assert len({r[0] for r in rows}) == len(rows)
with open(pre + ".segmentos.tsv", "w") as o:
    print("segmento\tcomprimento\tdif_montagem\tdist_edicao", file=o)
    for r in sorted(rows, key=lambda r: r[1]):
        print(*r, sep="\t", file=o)
with open(pre + ".segmentos.fa", "w") as o:
    for k, v in segs.items():
        print(f">{k}\n{v}", file=o)
with open(pre + ".incompletos.tsv", "w") as o:
    print("read\tfita\tlado\tpb_disponiveis", file=o)
    for r in cens:
        print(*r, sep="\t", file=o)
print("comprimento esperado pela montagem:", len(expected))
print("segmentos completos:", len(rows), "reads distintos:", len({r[0].rsplit(':', 1)[0] for r in rows}))
if rows:
    c = Counter(r[1] for r in rows)
    print("comprimentos mais frequentes:", c.most_common(15))
    print("distância de edição 0 / <=2 / <=10:", sum(r[3] == 0 for r in rows), sum(r[3] <= 2 for r in rows), sum(r[3] <= 10 for r in rows))
    print("seqs idênticas mais frequentes (n, comprimento):", [(v, len(k)) for k, v in Counter(segs.values()).most_common(8)])
