"""Genes do curado antigo com problema (ND5, ND1, ND6) e região controle, contra o mitogenoma novo.
Uso (na pasta de trabalho): 07b_curado_problemas.py novo.gb curado.gb segmentos_rc.fa"""
import re
import sys
import edlib
from Bio import SeqIO
from Bio.Seq import Seq

rec = SeqIO.read(sys.argv[1], "genbank"); new = str(rec.seq)
old = SeqIO.read(sys.argv[2], "genbank"); s = old.seq.upper(); L = len(s)
rc = str(s.reverse_complement()); t = rc + rc          # mesma orientação do novo
g = Seq(str(s[19379:]) + str(s[:378])).reverse_complement(); p = str(g.translate(table=5))
print("ND6 do curado, unindo 19380..19526 + 1..378 (atravessa a origem do arquivo):", len(g), "nt;", str(g[:3]), "...", str(g[-3:]),
      "; paradas internas", p[:-1].count("*"))
for gene in ("nad5", "nad1"):
    f = next(f for f in rec.features if f.type == "CDS" and f.qualifiers["gene"][0] == gene)
    q = new[int(f.location.start):int(f.location.end)]        # fita genômica
    r = edlib.align(q, t, mode="HW", task="path"); a, b = r["locations"][0]
    hom = Seq(t[a:b + 1]).reverse_complement()
    c = [(int(n), op) for n, op in re.findall(r"(\d+)([=XID])", r["cigar"])]
    print(f"\n{gene}: região homóloga no curado complemento-reverso {a+1}..{b+1} (no arquivo: {L-b}..{L-a}); {len(hom)} nt (novo {len(q)}); "
          f"substituições {sum(n for n, op in c if op == 'X')}; eventos de indel {sum(op in 'ID' for n, op in c)}")
    for fr in range(3):
        tr = str(hom[fr:fr + (len(hom) - fr) // 3 * 3].translate(table=5))
        print(f"   curado quadro {fr}: paradas {tr.count('*')}, maior trecho sem parada {max(map(len, tr.split('*')))} aa")
    qi = ti = 0
    for n, op in c:
        if op in "ID":          # I = base só no novo; D = base só no curado
            cds = len(q) - qi if f.location.strand == -1 else qi + 1
            print(f"   {'falta no curado' if op == 'I' else 'a mais no curado'} {n} pb em nt ~{cds} da CDS nova; arquivo curado ~{L-(a+ti)}; "
                  f"novo {q[max(0,qi-12):qi]}[{q[qi:qi+n] if op=='I' else ''}]{q[qi+(n if op=='I' else 0):qi+12]}  curado {t[a+ti-12:a+ti]}[{t[a+ti:a+ti+n] if op=='D' else ''}]{t[a+ti+(n if op=='D' else 0):a+ti+12]}")
        if op in "=XI": qi += n
        if op in "=XD": ti += n
i = L - 17278 + 1
print(f"\nposição 17278 do curado: base {s[17277]}; contexto (fita codificante de nad1) {str(Seq(str(s[17270:17285])).reverse_complement())}")
E = new[14550:14850]; D = new[100:400]
e = edlib.align(E, t, mode="HW", task="locations", k=40); j = e["locations"][0][1] + 1
d = edlib.align(D, t[j:], mode="HW", task="locations", k=40)
seg = t[j:j + d["locations"][0][0]]; asm = new[14850:] + new[:100]
print(f"\nregião entre os flancos rrnS..trnI: curado {len(seg)} pb; novo {len(asm)} pb; distância de edição {edlib.align(seg, asm, task='distance')['editDistance']}")
x = sorted(edlib.align(seg, y.strip(), task="distance")["editDistance"] / max(len(seg), len(y.strip())) for y in open(sys.argv[3]) if y[0] != ">")
print("curado x segmentos de reads CQ947: fração de diferença min %.4f, mediana %.4f" % (x[0], x[len(x) // 2]))
