#!/usr/bin/env python3
"""Genome composition and satellite architecture of Melipona capixaba.

A: donut of the assembly composition (mitochondrial-derived sequence shown separately).
B: 395-bp McapSat02 unit: per-position conservation of the sampled units, A-B homology ribbon and
   spacing between consecutive annotated copies.
C: 2,523-bp McapSat01 unit: self-homology ribbons, Gypsy-homologous segments (Dfam) and A vs B
   identity profile.

Requires: numpy, matplotlib and EMBOSS needle in the PATH.
Inputs are read from the project directory given by --project (relative paths below).
"""
import argparse
import csv
import math
import subprocess
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib import font_manager as fm
from matplotlib.patches import Circle, FancyBboxPatch, Polygon, Rectangle

REPEATS = "anotacao/repeats"
COMPOSITION = f"{REPEATS}/numt_revisao/03_tabelas/T15_Tabela2_antes_depois.tsv"
DIMER = f"{REPEATS}/Mcapixaba_repeat_annotation/sat02_dimer_analysis"
SAT_OUT = f"{REPEATS}/Mcapixaba_repeat_annotation/Mcapixaba.satellites.out"
SAT01_FASTA = f"{REPEATS}/McapSat01_internal/McapSat01.fa"

ASSEMBLY_BP = 1_367_608_389
SAT01_BP, SAT02_BP, INTRA_BP = 707_916_910, 293_484_363, 20_103_215

# McapSat02 unit: blastn of the 395-bp consensus against the 197-bp monomer and against itself
UNIT, A_END, B_END = 395, 188, 335
A_ID, B_ID = 86.7, 92.5
RIBBON = ((1, 138), (198, 335), 74.6)
AB_ID_SAT02 = 68.3                                   # global alignment between the two halves

# McapSat01 unit: blastn self-alignment of the consensus
L1 = 2523
DOM = dict(flank=(1, 107), A=(108, 1321), link=(1322, 1359), B=(1360, 2514), tail=(2515, 2523))
HSP_HALVES = ((108, 1305), (1360, 2520), 68.2)
HSP_GYPSY = [((49, 167), (2300, 2408), 74.0), ((1191, 1310), (2288, 2414), 73.4), ((73, 160), (1123, 1209), 73.9)]
GYPSY = [((63, 162), 14.1), ((1096, 1314), 17.9), ((2286, 2520), 19.8)]   # Gypsy1-I_Dmoj, RepeatMasker/Dfam
AB_ID_SAT01 = 68.2

C_S1, C_S1L = "#B3205A", "#E58AA9"      # McapSat01
C_S2, C_S2L = "#0B6E6E", "#6FBFB5"      # McapSat02
C_NUMT, C_INTER, C_SIMPLE, C_UNM = "#F2A900", "#27324D", "#CDBE9F", "#F1EEE6"
C_GYP, C_NEUT, INK, SUB = "#6B7F1E", "#B9B6C6", "#1b1f2a", "#5a6070"


def read_fasta(path):
    seqs = []
    for line in open(path):
        if line.startswith(">"):
            seqs.append([])
        else:
            seqs[-1].append(line.strip().upper())
    return ["".join(s) for s in seqs]


def composition(project):
    with open(project / COMPOSITION) as fh:
        bp = {r["categoria"]: int(r["corrigido_bp"]) for r in csv.DictReader(fh, delimiter="\t")}
    pct = lambda n: 100 * n / ASSEMBLY_BP
    return dict(sat01=pct(SAT01_BP), sat02=pct(SAT02_BP), intra=pct(INTRA_BP),
                numt=pct(bp["Mitochondrial-derived (NUMT) sequence"]), inter=pct(bp["Interspersed repeats"]),
                simple=pct(bp["Simple repeats and low complexity"]), unmasked=pct(bp["Unmasked"]),
                masked=pct(bp["Total masked"]), satellite=pct(bp["Satellite array space"]))


def conservation(project):
    """Per-position conservation after putting every sampled 395-bp unit in the same phase (best rotation
    against the consensus; units are cut from tandem arrays, so a rotation restores the phase)."""
    code = {"A": 0, "C": 1, "G": 2, "T": 3}
    consensus = np.array([code[c] for c in read_fasta(project / DIMER / "consensus395.fa")[0]])
    units = np.array([[code.get(c, 9) for c in s] for s in read_fasta(project / DIMER / "units395.fa")
                      if len(s) == UNIT])
    matches = np.array([(np.roll(units, -k, axis=1) == consensus).sum(1) for k in range(UNIT)])
    offset = matches.argmax(0)
    phased = np.array([np.roll(u, -k) for u, k in zip(units, offset)])
    cons = np.empty(UNIT)
    for p in range(UNIT):
        n = np.bincount(phased[:, p][phased[:, p] < 4], minlength=4)
        cons[p] = 100 * n.max() / n.sum()
    return cons, len(units), 100 * (offset == 0).mean()


def spacings(project):
    """Distance between starts of consecutive McapSat02 annotations on the same strand."""
    hits = defaultdict(list)
    with open(project / SAT_OUT) as fh:
        for i, line in enumerate(fh):
            f = line.split()
            if i >= 3 and len(f) >= 15 and "McapSat02" in f[9]:
                hits[f[4]].append((int(f[5]), f[8]))
    sp = Counter()
    for v in hits.values():
        v.sort()
        for (a, sa), (b, sb) in zip(v, v[1:]):
            if sa == sb:
                sp[b - a] += 1
    return sp


def identity_profile(a, b, win=100):
    """Identity in windows along a, from a global alignment of a and b."""
    with tempfile.TemporaryDirectory() as tmp:
        t = Path(tmp)
        (t / "a.fa").write_text(f">a\n{a}\n")
        (t / "b.fa").write_text(f">b\n{b}\n")
        subprocess.run(["needle", "-asequence", t / "a.fa", "-bsequence", t / "b.fa", "-gapopen", "10",
                        "-gapextend", "0.5", "-outfile", t / "o.aln", "-aformat", "fasta", "-auto"],
                       check=True, capture_output=True)
        x, y = read_fasta(t / "o.aln")
    pos, buf, out = 0, [], []
    for i, j in zip(x, y):
        pos += i != "-"
        buf.append(i == j and i != "-")
        if i != "-" and pos % win == 0:
            out.append((pos - win / 2, 100 * sum(buf) / len(buf)))
            buf = []
    return out


def draw(comp, cons, sp, profile, prefix):
    W, H, DPI = 2400, 1700, 200
    fig = plt.figure(figsize=(W / DPI, H / DPI), dpi=DPI)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(H, 0)
    ax.axis("off")

    def text(x, y, s, size=11, weight="normal", ha="left", va="center", color=INK, **kw):
        return ax.text(x, y, s, fontsize=size, fontweight=weight, ha=ha, va=va, color=color, **kw)

    def tag(x, y, letter):
        ax.add_patch(Circle((x, y), 26, fc=INK, ec="none"))
        text(x, y + 1, letter, 15, "bold", "center", color="white")

    def arc(cx, cy, r, a0, a1):
        t = np.linspace(a0, a1, max(2, int(abs(a1 - a0) * 90) + 2))
        return list(zip(cx + r * np.cos(t), cy + r * np.sin(t)))

    def ring(cx, cy, r0, r1, a0, a1, **kw):
        ax.add_patch(Polygon(arc(cx, cy, r1, a0, a1) + arc(cx, cy, r0, a1, a0), closed=True, **kw))

    def box(x, y, size, **kw):
        ax.add_patch(FancyBboxPatch((x, y - size / 2), size, size, boxstyle="round,pad=0,rounding_size=6", **kw))

    # ---------------- A: composition donut ----------------
    tag(50, 50, "A")
    text(100, 50, "Genome composition", 15, "bold")
    text(100, 90, f"{ASSEMBLY_BP / 1e6:,.1f} Mb  ·  {comp['masked']:.2f}% repetitive", 11.5, color=SUB)
    cx, cy, r1, r0 = 280, 450, 245, 132
    slices = [("sat01", C_S1, None, "McapSat01-2523"), ("sat02", C_S2, None, "McapSat02-197"),
              ("intra", C_S2L, "////", "Intra-array structure"), ("numt", C_NUMT, None, "NUMT (mtDNA-derived)"),
              ("inter", C_INTER, None, "Interspersed repeats"), ("simple", C_SIMPLE, None, "Simple / low complexity"),
              ("unmasked", C_UNM, None, "Unmasked")]
    total = sum(comp[s[0]] for s in slices)     # annotation passes overlap slightly, so this is just above 100
    a = -math.pi / 2
    for key, color, hatch, _ in slices:
        da = 2 * math.pi * comp[key] / total
        ring(cx, cy, r0, r1, a, a + da, fc=color, ec="white", lw=1.6, hatch=hatch)
        if comp[key] > 8:
            m, rr = a + da / 2, (r0 + r1) / 2
            text(cx + rr * math.cos(m), cy + rr * math.sin(m), f"{comp[key]:.2f}%", 11, "bold", "center",
                 color=INK if color == C_UNM else "white")
        a += da
    text(cx, cy - 30, f"{comp['masked']:.2f}%", 22, "bold", "center")
    text(cx, cy + 4, "repetitive", 11.5, ha="center", color=SUB)
    text(cx, cy + 34, f"satellite {comp['satellite']:.2f}%", 10, ha="center", color=SUB)
    for i, (key, color, hatch, label) in enumerate(slices):
        y = 245 + 64 * i
        box(565, y, 34, fc=color, ec="#8d8d8d" if color == C_UNM else "none", lw=0.8, hatch=hatch)
        text(765, y, f"{comp[key]:.2f}%", 11.5, "bold", "right")
        text(790, y, label, 11)

    # ---------------- B: McapSat02 395-bp unit ----------------
    tag(1210, 50, "B")
    text(1260, 50, "McapSat02: 395-bp higher-order unit", 15, "bold")
    text(1260, 90, "two diverged ~197-bp monomers · localised divergence", 11.5, color=SUB)
    bx, by, ro1, ro0 = 1480, 470, 250, 212
    angle = lambda p: -math.pi / 2 + 2 * math.pi * p / UNIT
    ring(bx, by, ro0, ro1, angle(0), angle(A_END), fc=C_S2, ec="white", lw=1.4)
    ring(bx, by, ro0, ro1, angle(A_END), angle(B_END), fc=C_S2L, ec="white", lw=1.4)
    ring(bx, by, ro0, ro1, angle(B_END), angle(UNIT), fc="white", ec="#555", lw=0.8, hatch="////")
    rb0, rbh = 140, 62                          # radial bars: conservation, 80 to 100%
    ax.add_patch(Circle((bx, by), rb0, fc="none", ec="#c9ccd3", lw=1.0))
    ax.add_patch(Circle((bx, by), rb0 + rbh, fc="none", ec="#c9ccd3", lw=0.8, ls=(0, (3, 3))))
    for p in range(UNIT):
        v = max(0.0, min(1.0, (cons[p] - 80) / 20))
        color = C_S2 if p < A_END else C_S2L if p < B_END else C_NEUT
        ring(bx, by, rb0, rb0 + rbh * v, angle(p), angle(p + 1) + 0.002, fc=color, ec="none", lw=0)

    def bezier(p0, p1, c):
        t = np.linspace(0, 1, 40)[:, None]
        p0, p1, c = map(np.array, (p0, p1, c))
        return [tuple(q) for q in (1 - t) ** 2 * p0 + 2 * (1 - t) * t * c + t ** 2 * p1]

    (q0, q1), (s0, s1), ident = RIBBON
    pa_ = arc(bx, by, rb0 - 12, angle(q0 - 1), angle(q1))
    pb_ = arc(bx, by, rb0 - 12, angle(s0 - 1), angle(s1))
    ax.add_patch(Polygon(pa_ + bezier(pa_[-1], pb_[0], (bx, by)) + pb_ + bezier(pb_[-1], pa_[0], (bx, by)),
                         closed=True, fc=C_NUMT, ec="#b87d00", lw=0.9, alpha=0.55))
    text(bx, by, "395 bp", 14, "bold", "center", bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="none", alpha=0.85))
    for p in range(0, UNIT, 50):
        t = angle(p)
        ax.plot([bx + (ro1 + 4) * math.cos(t), bx + (ro1 + 16) * math.cos(t)],
                [by + (ro1 + 4) * math.sin(t), by + (ro1 + 16) * math.sin(t)], color="#666", lw=1)
        text(bx + (ro1 + 42) * math.cos(t), by + (ro1 + 42) * math.sin(t), f"{p}", 9.5, ha="center", color="#666")

    lx = 1830

    def key_(y, color, hatch, title, subtitle):
        box(lx, y, 28, fc=color, ec="#777" if color == "white" else "none", lw=0.8, hatch=hatch)
        text(lx + 42, y - 16, title, 11.5, "bold")
        text(lx + 42, y + 16, subtitle, 10, color=SUB)

    key_(165, C_S2, None, f"Monomer A · {A_END} bp", f"{A_ID}% to the 197-bp consensus")
    key_(240, C_S2L, None, f"Monomer B · {B_END - A_END} bp", f"{B_ID}% to the 197-bp consensus")
    key_(315, "white", "////", f"{UNIT - B_END} bp not recognised", "no match to the monomer consensus")
    key_(390, C_NUMT, None, "A↔B homology ribbon",
         f"{AB_ID_SAT02}% global · {ident:.0f}% in {q1 - q0 + 1} bp")

    hax = fig.add_axes([1880 / W, 1 - 740 / H, 480 / W, 215 / H])
    xs = np.arange(60, 2100)
    hax.bar(xs, [sp.get(int(x), 0) for x in xs], width=1.0, color=C_S2, lw=0)
    hax.set_yscale("log")
    hax.set_ylim(1, 2e5)
    hax.set_xlim(0, 2100)
    for k in range(1, 6):
        hax.axvline(UNIT * k, color=C_NUMT, lw=0.9, ls=(0, (2, 2)), zorder=0)
    hax.set_xticks([UNIT * k for k in range(1, 6)])
    hax.set_xticklabels([f"{k}×" for k in range(1, 6)], fontsize=8.5)
    hax.tick_params(axis="y", labelsize=8.5, length=2)
    hax.tick_params(axis="x", length=2)
    hax.spines["top"].set_visible(False)
    hax.spines["right"].set_visible(False)
    hax.set_ylabel("copy pairs", fontsize=9, labelpad=2)
    text(lx, 482, "Spacing between consecutive copies", 10.5, "bold")
    text(lx, 508, f"peaks at multiples of 395 bp (1×: n = {sp[UNIT]:,})", 9.5, color=SUB)

    # ---------------- C: McapSat01 unit ----------------
    ax.plot([50, 2350], [815, 815], color="#d9d6cc", lw=2)
    tag(50, 875, "C")
    text(100, 875, "McapSat01: 2,523-bp unit with two diverged halves", 15, "bold")
    text(100, 915, f"self-homology between halves {AB_ID_SAT01}% · distributed divergence · "
                   "three Gypsy-homologous segments", 11.5, color=SUB)
    x0, x1, y_ax = 215, 2260, 1300
    scale = (x1 - x0) / L1
    X = lambda p: x0 + p * scale

    def curve(xs_, xe_, h):                     # cubic Bezier arch of height h
        u = np.linspace(0, 1, 60)
        x = (1 - u) ** 3 * xs_ + 3 * (1 - u) ** 2 * u * xs_ + 3 * (1 - u) * u ** 2 * xe_ + u ** 3 * xe_
        return list(zip(x, y_ax - 4 * h * (u * (1 - u))))

    def ribbon(hsp, outer, inner, fill, edge):  # joins the two matching segments of one alignment
        (q0, q1), (s0, s1), _ = hsp
        ax.add_patch(Polygon(curve(X(q0), X(s1), outer) + curve(X(s0), X(q1), inner), closed=True, fc=fill,
                             ec=edge, lw=0.9, alpha=0.45))

    def percent(hsp, y, color):
        (q0, q1), (s0, s1), identity = hsp
        text((X(q0) + X(q1) + X(s0) + X(s1)) / 4, y_ax - y, f"{identity:.0f}%", 10.5, "bold", "center", color=color)

    ribbon(HSP_HALVES, 250, 45, C_S1L, C_S1)    # monomer A against monomer B
    percent(HSP_HALVES, 205, C_S1)
    for hsp, h in zip(HSP_GYPSY, (310, 125, 125)):   # between pairs of Gypsy-homologous segments
        ribbon(hsp, h + 8, h - 8, "#B7C46A", C_GYP)
        percent(hsp, h + 22, C_GYP)

    def domain(span, color, label=None, bold=False):
        p0, p1 = span
        ax.add_patch(Rectangle((X(p0 - 1), y_ax), (p1 - p0 + 1) * scale, 54, fc=color, ec="none"))
        if label:
            text(X((p0 + p1) / 2), y_ax + 27, label, 12.5, "bold" if bold else "normal", "center", color="white")

    domain(DOM["flank"], C_NEUT)
    domain(DOM["A"], C_S1, f"Monomer A · {DOM['A'][1] - DOM['A'][0] + 1:,} bp", True)
    domain(DOM["link"], C_NEUT)
    domain(DOM["B"], C_S1L, f"Monomer B · {DOM['B'][1] - DOM['B'][0] + 1:,} bp")
    domain(DOM["tail"], C_NEUT)
    for t in range(0, L1 + 1, 250):
        ax.plot([X(t), X(t)], [y_ax + 54, y_ax + 62], color="#666", lw=1)
        text(X(t), y_ax + 78, f"{t:,}", 9.5, ha="center", color="#666")
    text(x1 + 42, y_ax + 78, "bp", 9.5, color="#666")
    text(X(54), y_ax + 112, "flank", 9.5, ha="center", color="#666")
    text(X(1340), y_ax + 112, "linker", 9.5, ha="center", color="#666")
    yg = y_ax + 142
    text(x0 - 12, yg + 15, "Gypsy1-I_Dmoj", 10, "bold", "right", color=C_GYP)
    for i, ((g0, g1), div) in enumerate(GYPSY):
        ax.add_patch(FancyBboxPatch((X(g0), yg), (g1 - g0) * scale, 30, boxstyle="round,pad=0,rounding_size=6",
                                    fc=C_GYP, ec="none"))
        label = f"{div:.0f}% divergence"
        if i == 0:                              # first segment sits at the left margin: label on its right
            text(X(g1) + 10, yg + 15, label, 10, color=C_GYP)
        else:
            text(X(g0) - 10, yg + 15, label, 10, ha="right", color=C_GYP)
    base, height = y_ax + 330, 110              # identity profile, 40 to 80%
    text(x0, base - height - 24, "A vs B identity (100-bp windows along monomer A, aligned to B with needle)",
         10, "bold", color=C_S1)
    yv = lambda v: base - (v - 40) / 40 * height
    for v in (40, 60, 80):
        ax.plot([x0, x1], [yv(v), yv(v)], color="#e4e1d8", lw=0.8)
        text(x0 - 8, yv(v), f"{v}%", 8.5, ha="right", color="#888")
    ax.plot([X(DOM["A"][0] - 1 + p) for p, _ in profile], [yv(v) for _, v in profile], color=C_S1, lw=2,
            marker="o", ms=5, mfc="white", mec=C_S1, zorder=3)

    fig.savefig(f"{prefix}.png", dpi=DPI, facecolor="white")
    fig.savefig(f"{prefix}.pdf", facecolor="white")
    fig.savefig(f"{prefix}.svg", facecolor="white")
    fig.savefig(f"{prefix}.tif", dpi=300, facecolor="white", pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--project", type=Path, required=True, help="M. capixaba project directory")
    ap.add_argument("--out", default="Figure2_satellites_Mcapixaba", help="output prefix")
    args = ap.parse_args()

    installed = {f.name for f in fm.fontManager.ttflist}
    plt.rcParams["font.family"] = next(f for f in ("Lato", "Noto Sans", "Carlito", "DejaVu Sans") if f in installed)
    plt.rcParams.update({"hatch.linewidth": 1.0, "pdf.fonttype": 42})

    comp = composition(args.project)
    cons, n_units, in_phase = conservation(args.project)
    sp = spacings(args.project)
    seq = read_fasta(args.project / SAT01_FASTA)[0]
    assert len(seq) == L1
    profile = identity_profile(seq[DOM["A"][0] - 1:DOM["A"][1]], seq[DOM["B"][0] - 1:DOM["B"][1]])
    draw(comp, cons, sp, profile, args.out)

    print({k: round(v, 2) for k, v in comp.items()})
    print(f"units {n_units}, already in phase {in_phase:.1f}%, mean conservation {cons.mean():.1f}% "
          f"(1-{B_END}: {cons[:B_END].mean():.1f}%, {B_END + 1}-{UNIT}: {cons[B_END:].mean():.1f}%)")
    print(f"spacing 395 bp: {sp[UNIT]:,}; A vs B profile: {[round(v) for _, v in profile]}")


if __name__ == "__main__":
    main()
