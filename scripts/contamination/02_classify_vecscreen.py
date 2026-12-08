#!/usr/bin/env python3
"""Classifies hits against UniVec into the VecScreen (NCBI) categories.

Terminal (within 25 bp of an end): strong >=24, moderate 19-23, weak 16-18.
Internal: strong >=30, moderate 25-29, weak 23-24.
"""
import csv
import sys
from collections import Counter

infile, outdir = sys.argv[1], sys.argv[2]


def classify_hit(qlen, start_pos, end_pos, score):
    terminal = start_pos <= 26 or qlen - end_pos <= 25
    cut_list = (24, 19, 16) if terminal else (30, 25, 23)
    for nm, cut in zip(("strong", "moderate", "weak"), cut_list):
        if score >= cut:
            return ("terminal" if terminal else "internal"), nm
    return None


row_lines = []
with open(infile) as fh:
    for r in csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
        qlen, a, b, score = (int(r[k]) for k in ("qlen", "qstart", "qend", "score"))
        c = classify_hit(qlen, min(a, b), max(a, b), score)
        if c:
            r["position"], r["category"] = c
            row_lines.append(r)

field_list = ["qseqid", "qlen", "qstart", "qend", "position", "category", "score",
          "pident", "length", "evalue", "sseqid", "sstart", "send", "stitle"]
with open(f"{outdir}/vecscreen_classificado.tsv", "w") as fh:
    w = csv.DictWriter(fh, field_list, delimiter="\t", extrasaction="ignore",
                       quoting=csv.QUOTE_NONE, escapechar="\\")
    w.writeheader()
    w.writerows(sorted(row_lines, key=lambda r: (r["qseqid"], int(r["qstart"]), -int(r["score"]))))

# Merged intervals per sequence (several vectors usually cover the same stretch).
sort_order = {"strong": 3, "moderate": 2, "weak": 1}
relevant = [r for r in row_lines if r["category"] == "strong"
              or (r["position"] == "terminal" and r["category"] == "moderate")]
relevant.sort(key=lambda r: (r["qseqid"], int(r["qstart"])))
block_list = []
for r in relevant:
    q, a, b, s = r["qseqid"], int(r["qstart"]), int(r["qend"]), int(r["score"])
    u = block_list[-1] if block_list else None
    if u and u["q"] == q and a <= u["end_pos"] + 1:
        u["end_pos"] = max(u["end_pos"], b)
        u["n"] += 1
        if (sort_order[r["category"]], s) > (sort_order[u["cat"]], u["score"]):
            u.update(cat=r["category"], score=s, pos=r["position"],
                     pid=r["pident"], tit=r["stitle"], alen=r["length"])
    else:
        block_list.append(dict(q=q, qlen=r["qlen"], start_pos=a, end_pos=b, n=1, cat=r["category"],
                           score=s, pos=r["position"], pid=r["pident"],
                           tit=r["stitle"], alen=r["length"]))

with open(f"{outdir}/vecscreen_regioes.tsv", "w") as fh:
    fh.write("sequence\tlength\tstart\tend\tn_hits\tposition\tcategory\t"
             "best_score\tidentity\talignment_bp\tbest_vector\n")
    for u in block_list:
        fh.write("\t".join(str(u[k]) for k in ("q", "qlen", "start_pos", "end_pos", "n", "pos",
                 "cat", "score", "pid", "alen", "tit")) + "\n")

print("Hits by (position, category):",
      dict(Counter((r["position"], r["category"]) for r in row_lines)))
print("Strong regions (any position) or terminal moderate ones:", len(block_list))
