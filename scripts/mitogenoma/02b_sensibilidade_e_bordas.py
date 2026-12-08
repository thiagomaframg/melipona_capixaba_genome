"""Contagem de reads que terminam na borda da região controle e de reads com as duas fitas.
Uso (em 02_validacao): 02b_sensibilidade_e_bordas.py
A análise de sensibilidade (limiar de 2%) está em sens_div2.* e usa 03_pileup.py."""
import collections
import pysam

L = 18900
n = cross = stop = S = Sc = 0
al = collections.defaultdict(set)
for a in pysam.AlignmentFile("entrada.organela.bam"):
    if a.is_secondary:
        continue
    al[a.query_name].add(a.is_reverse)
    s, e = a.reference_start, a.reference_end
    for k in (0, 1, 2):
        o = k * L
        if s <= o + 14700 and e >= o + 14850:
            n += 1
            if e >= o + 15150:
                cross += 1
            elif 14880 + o <= e < 14990 + o:
                stop += 1
        if s <= o + 500 and e >= o + 800:
            S += 1
            if o - L + 18600 >= s:
                Sc += 1
print(f"alinhamentos que chegam a 14850: {n}; seguem até >=15150: {cross}; terminam em 14881-14990: {stop}; outros: {n-cross-stop}")
print(f"alinhamentos que cobrem 501-800: {S}; começam antes de 18600 da volta anterior (atravessam a região controle): {Sc}")
print(f"reads da organela: {len(al)}; com alinhamentos nas duas fitas: {sum(len(v) > 1 for v in al.values())}")
