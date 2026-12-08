"""Alinhamento dos reads recrutados ao círculo e identidade por read na região codificadora.
Uso: 02_classificar_reads.py bam  tabela_saida.tsv
Coordenadas dobradas (círculo x2) são reduzidas módulo L; a região codificadora é [0, COD)."""
import sys
from collections import defaultdict
import pysam

COD = 14700
bam = pysam.AlignmentFile(sys.argv[1])
L = bam.lengths[0] // 2
R = defaultdict(lambda: dict(qlen=0, iv=[], m=0, x=0, g=0, cr=0))
def f(x):
    """Número de posições codificadoras em [0, x) do círculo dobrado."""
    return (x // L) * COD + min(x % L, COD)


for a in bam:
    if a.is_unmapped or a.is_secondary:
        continue
    r = R[a.query_name]
    qlen = a.infer_read_length()
    r["qlen"] = qlen
    cig = a.cigartuples
    lead = cig[0][1] if cig[0][0] in (4, 5) else 0
    tail = cig[-1][1] if cig[-1][0] in (4, 5) else 0
    qs, qe = lead, qlen - tail
    if a.is_reverse:
        qs, qe = qlen - qe, qlen - qs
    r["iv"].append((qs, qe))
    pos = a.reference_start
    for op, n in cig:
        if op in (7, 8):          # = / X
            c = f(pos + n) - f(pos)
            r["m" if op == 7 else "x"] += c
            r["cr"] += n - c
            pos += n
        elif op == 2:
            if pos % L < COD:
                r["g"] += 1 if n < 50 else n
            pos += n
        elif op == 1:
            if pos % L < COD:
                r["g"] += 1 if n < 50 else n
with open(sys.argv[2], "w") as out:
    print("read", "qlen", "frac_alinhada", "pb_cod", "div_cod", "pb_rc", sep="\t", file=out)
    for k, r in R.items():
        end = cov = 0
        for s, e in sorted(r["iv"]):
            cov += max(0, e - max(s, end))
            end = max(end, e)
        cod = r["m"] + r["x"]
        div = (r["x"] + r["g"]) / (cod + r["g"]) if cod else float("nan")
        print(k, r["qlen"], f'{cov / r["qlen"]:.4f}', cod, f"{div:.5f}", r["cr"], sep="\t", file=out)
