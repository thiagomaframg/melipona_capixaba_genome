"""Count of reads ending at the control region edge and of reads on both strands.
Usage (in 02_validacao): 02b_sensitivity_and_edges.py
The sensitivity analysis (2% threshold) is in sens_div2.* and uses 03_pileup.py."""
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
print(f"alignments reaching 14850: {n}; continuing to >=15150: {cross}; ending in 14881-14990: {stop}; others: {n-cross-stop}")
print(f"alignments covering 501-800: {S}; starting before 18600 of the previous turn (spanning the control region): {Sc}")
print(f"organellar reads: {len(al)}; with alignments on both strands: {sum(len(v) > 1 for v in al.values())}")
