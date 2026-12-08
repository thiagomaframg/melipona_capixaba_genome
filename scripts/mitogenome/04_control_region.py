"""Segment between the two unique flanks around the control region, read by read.
Usage: 04_control_region.py reads.fa assembly.fa per_read.tsv prefix CR_START RIGHT_FLANK_END
Left flank = 300 bp before CR_START (0-based); right flank = RIGHT_FLANK_END..+300."""
import sys
from collections import Counter
import edlib
import pysam

reads_fa, asm, tab, pre, start_pos, dire = sys.argv[1:5] + [int(sys.argv[5]), int(sys.argv[6])]
ref = "".join(l.strip() for l in open(asm) if l[0] != ">").upper()
L = len(ref); F = 300; K = 9               # 300 bp flank, up to 3% differences
fl = {"E": ref[start_pos - F:start_pos], "D": ref[dire:dire + F]}
expected = (ref + ref)[start_pos:L + dire]
seqs = pysam.FastaFile(reads_fa)
comp = str.maketrans("ACGT", "TGCA")
rows, segs, cens = [], {}, []


def find_it(q, t):
    """All (non-overlapping) occurrences of q in t with distance <= K."""
    found, off = [], 0
    while len(t) - off >= len(q) - K:
        r = edlib.align(q, t[off:], mode="HW", task="locations", k=K)
        if r["editDistance"] < 0:
            break
        s0, e0 = r["locations"][0]
        # also look for occurrences before the best one
        found += find_it(q, t[off:off + s0]) if s0 >= len(q) - K else []
        found.append((off + s0, off + e0 + 1))
        off += e0 + 1
    return found


for rid in seqs.references:
    s = seqs.fetch(rid).upper(); n = len(s)
    for strand in "+-":
        t = s if strand == "+" else s.translate(comp)[::-1]
        E = [e for _, e in find_it(fl["E"], t)]      # 0-based: 1st base after the E flank
        Dh = [a for a, _ in find_it(fl["D"], t)]     # 0-based: 1st base of the D flank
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
                cens.append((rid, strand, "after_E", n - e))
        for d in Dh:
            if d not in used:
                cens.append((rid, strand, "before_D", d))
assert len({r[0] for r in rows}) == len(rows)
with open(pre + ".segmentos.tsv", "w") as o:
    print("segment\tlength\tdiff_assembly\tedit_distance", file=o)
    for r in sorted(rows, key=lambda r: r[1]):
        print(*r, sep="\t", file=o)
with open(pre + ".segmentos.fa", "w") as o:
    for k, v in segs.items():
        print(f">{k}\n{v}", file=o)
with open(pre + ".incompletos.tsv", "w") as o:
    print("read\tstrand\tside\tavailable_bp", file=o)
    for r in cens:
        print(*r, sep="\t", file=o)
print("length expected from the assembly:", len(expected))
print("complete segments:", len(rows), "distinct reads:", len({r[0].rsplit(':', 1)[0] for r in rows}))
if rows:
    c = Counter(r[1] for r in rows)
    print("most frequent lengths:", c.most_common(15))
    print("edit distance 0 / <=2 / <=10:", sum(r[3] == 0 for r in rows), sum(r[3] <= 2 for r in rows), sum(r[3] <= 10 for r in rows))
    print("most frequent identical seqs (n, length):", [(v, len(k)) for k, v in Counter(segs.values()).most_common(8)])
