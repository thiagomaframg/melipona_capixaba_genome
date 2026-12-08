#!/usr/bin/env python3
"""Circular map of the Melipona capixaba CQ947 mitogenome (v2), with organellar HiFi depth, GC content and GC skew.

Writes figures/mitogenome_map.png and results/mitogenome/genes_v2.tsv in the repository.
Plus strand on the outer ring, minus strand on the inner ring; position 1 at the top, clockwise.
Requires Biopython and matplotlib.
"""
import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge
from Bio import SeqIO

REPO = Path(__file__).resolve().parents[2]
MT = Path.home() / "projetos/asf/capixaba/montagem/mitogenoma_organela_CQ947"
rec = next(SeqIO.parse(MT / "final/Mcapixaba_CQ947_mitogenoma_v2.gb", "genbank"))
seq = str(rec.seq).upper()
L = len(seq)
depth = [int(r.get("depth") or r["prof"]) for r in csv.DictReader(open(MT / "02_validacao/entrada.por_posicao.tsv"), delimiter="\t")]
assert len(depth) == L

COLOR = {"nad": "#2f6db5", "cox": "#c8382f", "atp": "#e88a1a", "cytb": "#3a9a4f"}
C_RRNA, C_TRNA, C_CR = "#7b4fa3", "#555555", "#e6cf5a"
AA = dict(Ala="A", Arg="R", Asn="N", Asp="D", Cys="C", Gln="Q", Glu="E", Gly="G", His="H", Ile="I", Leu="L",
          Lys="K", Met="M", Phe="F", Pro="P", Ser="S", Thr="T", Trp="W", Tyr="Y", Val="V")


def label(f):
    g = f.qualifiers.get("gene", [""])[0]
    if f.type == "tRNA":
        aa = AA.get(f.qualifiers.get("product", [""])[0].replace("tRNA-", ""), "?")
        return aa + (g[4:] if g[4:].isdigit() else "")
    return {"rrnL": "rrnL (16S)", "rrnS": "rrnS (12S)"}.get(g, g)


def ang(pos):
    return 360.0 * pos / L


def arc(start, end, r0, r1, color, **kw):
    ax.add_patch(Wedge((0, 0), r1, 90 - ang(end), 90 - ang(start), width=r1 - r0, facecolor=color,
                       edgecolor="white", linewidth=0.6, **kw))


def xy(a, r):
    a = math.radians(90 - a)
    return r * math.cos(a), r * math.sin(a)


def spread(items, gap):
    items = sorted(items, key=lambda t: t[0])
    pos = [t[0] for t in items]
    for _ in range(200):
        moved = False
        for i in range(1, len(pos)):
            if pos[i] - pos[i - 1] < gap:
                d = (gap - (pos[i] - pos[i - 1])) / 2
                pos[i - 1] -= d
                pos[i] += d
                moved = True
        if not moved:
            break
    return list(zip(pos, items))


fig, ax = plt.subplots(figsize=(14, 14))
ax.set_aspect("equal")
ax.axis("off")
for r in (0.90, 0.68):
    ax.add_patch(plt.Circle((0, 0), r, fill=False, edgecolor="#dddddd", linewidth=0.8))

outer, inner, rows, cr = [], [], [], None
for f in rec.features:
    if f.type == "misc_feature":
        cr = f
        for part in f.location.parts:
            arc(int(part.start), int(part.end), 0.74, 0.84, C_CR, hatch="////", alpha=0.9)
        continue
    if f.type not in ("CDS", "tRNA", "rRNA"):
        continue
    start, end = int(f.location.start), int(f.location.end)
    plus = f.location.strand == 1
    g = f.qualifiers.get("gene", [""])[0]
    r0, r1 = (0.80, 0.90) if plus else (0.68, 0.78)
    if f.type == "tRNA":
        color, r0, r1 = C_TRNA, r0 + 0.02, r1 - 0.02
    elif f.type == "rRNA":
        color = C_RRNA
    else:
        color = next((c for k, c in COLOR.items() if g.lower().startswith(k)), "#888888")
    arc(start, end, r0, r1, color)
    (outer if plus else inner).append(((ang(start) + ang(end)) / 2, label(f), f.type, r1 if plus else r0))
    aa = len(f.qualifiers["translation"][0]) if "translation" in f.qualifiers else ""
    first = stop = ""
    if f.type == "CDS":
        s = str(f.extract(rec.seq)).upper()
        first = s[:3]
        stop = s[-(len(s) % 3):] if len(s) % 3 else s[-3:]
    rows.append([g, f.type, start + 1, end, "+" if plus else "-", end - start, aa, first, stop])

for items, out in ((outer, True), (inner, False)):
    for a, (a0, txt, kind, rb) in spread(items, 2.9 if out else 3.6):
        r = 0.97 if out else (0.56 if "(" in txt else 0.60)
        if kind == "tRNA":
            r += 0.015 if out else -0.015
        x0, y0 = xy(a0, rb)
        x1, y1 = xy(a, r - (0.015 if out else -0.015))
        ax.plot([x0, x1], [y0, y1], color="#999999", linewidth=0.5, zorder=1)
        x, y = xy(a, r)
        rot = 90 - a - (180 if a > 180 else 0)
        if kind == "tRNA":
            ax.text(x, y, txt, ha="center", va="center", fontsize=9, color=C_TRNA, fontweight="bold")
        else:
            ax.text(x, y, txt, ha="center", va="center", fontsize=11.5, rotation=rot, rotation_mode="anchor",
                    color="#222222", fontweight="bold")

cr_len = sum(len(p) for p in cr.location.parts)
cr_start = int(cr.location.parts[0].start)
x, y = xy((ang(cr_start) + ang(L)) / 2, 0.595)
ax.text(x, y, f"Control region\nA+T-rich ({cr_len:,} bp)", ha="center", va="center", fontsize=11,
        color="#6b5d00", fontweight="bold")

for p in range(0, L, 1000):
    big = p % 2000 == 0
    x0, y0 = xy(ang(p), 0.905)
    x1, y1 = xy(ang(p), 0.925 if big else 0.915)
    ax.plot([x0, x1], [y0, y1], color="#444444", linewidth=0.8)
    if p % 4000 == 0:
        x, y = xy(ang(p), 1.13)
        ax.text(x, y, f"{p // 1000} kb" if p else "1", ha="center", va="center", fontsize=9, color="#444444")

WIN, STEP = 500, 100
circ = seq[-WIN:] + seq + seq[:WIN]
mids = list(range(0, L, STEP))
gcw, skew = [], []
for p in mids:
    w = circ[WIN + p - WIN // 2: WIN + p + WIN // 2]
    g, c = w.count("G"), w.count("C")
    gcw.append(100 * (g + c) / len(w))
    skew.append((g - c) / (g + c) if g + c else 0.0)


def ring(positions, radii, base, color):
    ps = list(positions) + [L]
    rs = list(radii) + [radii[0]]
    xs, ys = zip(*(xy(ang(p), r) for p, r in zip(ps, rs)))
    bx, by = zip(*(xy(ang(p), base) for p in reversed(ps)))
    ax.fill(list(xs) + list(bx), list(ys) + list(by), color=color, alpha=0.75, linewidth=0)


def guide(r, style="-", color="#cccccc"):
    ax.add_patch(plt.Circle((0, 0), r, fill=False, edgecolor=color, linewidth=0.6, linestyle=style))


dmax = max(depth)
median = sorted(depth[:cr_start])[cr_start // 2]
track = list(range(0, L, 20))
guide(0.335)
ring(track, [0.335 + 0.12 * depth[p] / dmax for p in track], 0.335, "#4d4d4d")
guide(0.335 + 0.12 * median / dmax, "--", "#222222")

gc = 100 * (seq.count("G") + seq.count("C")) / L
gcmax = max(gcw)
guide(0.230)
ring(mids, [0.230 + 0.085 * v / gcmax for v in gcw], 0.230, "#2a9d8f")
guide(0.230 + 0.085 * gc / gcmax, "--", "#1d6f66")

skmax = max(abs(v) for v in skew) or 1.0
ring(mids, [0.170 + 0.045 * max(v, 0) / skmax for v in skew], 0.170, "#d1495b")
ring(mids, [0.170 + 0.045 * min(v, 0) / skmax for v in skew], 0.170, "#4059ad")
guide(0.170, "-", "#888888")

for r, t in ((0.440, "depth"), (0.300, "GC"), (0.198, "skew")):
    ax.text(0.008, r, t, ha="left", va="center", fontsize=7.5, color="#333333",
            bbox=dict(boxstyle="square,pad=0.1", facecolor="white", edgecolor="none", alpha=0.8))

ax.text(0, 0.050, "Melipona\ncapixaba", ha="center", va="center", fontsize=10, style="italic", fontweight="bold",
        linespacing=1.0)
ax.text(0, -0.015, "mitogenome", ha="center", va="center", fontsize=7.5)
ax.text(0, -0.050, f"{L:,} bp · circular", ha="center", va="center", fontsize=7.5)
ax.text(0, -0.085, f"GC {gc:.1f}%", ha="center", va="center", fontsize=7.5)

legend = [("nad (complex I)", COLOR["nad"]), ("cox (complex IV)", COLOR["cox"]), ("atp (complex V)", COLOR["atp"]),
          ("cytb (complex III)", COLOR["cytb"]), ("rRNA", C_RRNA), ("tRNA (amino acid letter)", C_TRNA),
          ("control region", C_CR)]
for i, (t, c) in enumerate(legend):
    yy, xx = -1.14 - 0.06 * (i // 4), -1.0 + (i % 4) * 0.55
    ax.add_patch(plt.Rectangle((xx, yy), 0.045, 0.045, facecolor=c, edgecolor="white",
                               hatch="////" if "control" in t else None))
    ax.text(xx + 0.06, yy + 0.022, t, ha="left", va="center", fontsize=9)
notes = [
    "genes: outer ring = + strand, inner ring = − strand   ·   position 1 at top, clockwise",
    "Inner tracks, from outermost:",
    f"HiFi depth, organellar reads: 0 to {dmax:,}× (dashed: median outside the control region, {median:,}×)",
    f"GC content ({WIN} bp window, {STEP} bp step): 0 to {gcmax:.1f}% (mean {gc:.1f}%)",
    f"GC skew (G−C)/(G+C): red > 0, blue < 0; range ±{skmax:.2f}",
]
for i, t in enumerate(notes):
    ax.text(0, -1.30 - 0.05 * i, t, ha="center", va="center", fontsize=9, color="#333333")
ax.set_xlim(-1.25, 1.25)
ax.set_ylim(-1.55, 1.2)
(REPO / "figures").mkdir(exist_ok=True)
fig.savefig(REPO / "figures/mitogenome_map.png", dpi=140, bbox_inches="tight", facecolor="white")

with open(REPO / "results/mitogenome/genes_v2.tsv", "w") as out:
    w = csv.writer(out, delimiter="\t", lineterminator="\n")
    w.writerow(["gene", "type", "start", "end", "strand", "length_bp", "aa", "start_codon", "stop"])
    w.writerows(rows)
print(L, f"GC {gc:.2f}", f"CR {cr_len}", f"median depth {median}")
print({t: sum(r[1] == t for r in rows) for t in ("CDS", "tRNA", "rRNA")})
for r in rows:
    if r[1] != "tRNA":
        print(*r, sep="\t")
