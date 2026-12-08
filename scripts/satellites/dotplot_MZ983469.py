#!/usr/bin/env python3
"""
Supplementary figure: tandem structure of MZ983469.1 and its homology with
McapSat01-2523.

Panel A: self-dotplot of MZ983469.1 (shows the tandem organization).
Panel B: MZ983469.1 x McapSat01-2523, with the Gypsy-homologous segments
          highlighted. The two panels share the x axis.

Usage:
  python3 dotplot_MZ983469.py

Outputs (JGG format): 600 dpi TIFF (LZW) + PDF for checking.

Check: the script prints the range covered on McapSat01. It should come out at
~1122-2389 bp, matching the BLAST result. If it appears at ~100-1300, the
reverse-strand coordinates are mirrored and there is a bug in the code.
"""

import os
import sys
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

# ----------------------------------------------------------------------------
# Configuration
# ----------------------------------------------------------------------------
WD = os.path.expanduser("~/projetos/asf/capixaba/satelites/teste_mscutellaris")
MZ = os.path.join(WD, "MZ983469.1.fasta")
SAT01 = os.path.expanduser(
    "~/projetos/asf/capixaba/satelites/McapSat01-2523.fasta")
OUTBASE = os.path.join(WD, "FigS_MZ983469_structure")

K = 11              # sensitivity suited to monomers with 80-88% identity
RUN_WIN = 60        # window of the diagonal filter (bp)
RUN_MIN = 4         # minimum matches in the window to keep the point
PT = 0.4            # point size (visible at 600 dpi)
FIG_W = 4.72        # 120 mm (narrow double column of JGG)

GYPSY = [(63, 162), (1096, 1314), (2286, 2520)]   # 1-based, on McapSat01

# Paul Tol muted (CVD-safe)
C_FWD = "#332288"      # indigo - matches on the same strand
C_REV = "#CC6677"      # rose   - matches on the opposite strand
C_GYPSY = "#DDCC77"    # sand   - Gypsy-homologous segments
C_GRID = "#DDDDDD"

matplotlib.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "Nimbus Roman", "DejaVu Serif"],
    "font.size": 8,
    "axes.labelsize": 8,
    "axes.titlesize": 8,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "legend.fontsize": 7,
    "axes.linewidth": 0.5,
    "xtick.major.width": 0.5,
    "ytick.major.width": 0.5,
})


# ----------------------------------------------------------------------------
# Functions
# ----------------------------------------------------------------------------
def read_fasta(path):
    if not os.path.isfile(path) or os.path.getsize(path) == 0:
        sys.exit(f"ERROR: file missing or empty: {path}")
    s = "".join(l.strip() for l in open(path) if not l.startswith(">")).upper()
    if not s:
        sys.exit(f"ERROR: no sequence read from {path}")
    return s


def revcomp(s):
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def diagonal_filter(pts, key):
    """Keeps only points within diagonal runs (removes noise)."""
    byd = defaultdict(list)
    for x, y in pts:
        byd[key(x, y)].append((x, y))
    keep = []
    for v in byd.values():
        v.sort()
        xs = [p[0] for p in v]
        n = len(v)
        lo = 0
        for i in range(n):
            while xs[i] - xs[lo] > RUN_WIN:
                lo += 1
            hi = i
            while hi + 1 < n and xs[hi + 1] - xs[i] <= RUN_WIN:
                hi += 1
            if (hi - lo + 1) >= RUN_MIN:
                keep.append(v[i])
    return keep


def dotplot_points(seq_x, seq_y, k):
    """1-based coordinates.

    Opposite-strand matches are plotted at the actual position occupied in seq_y, without
    mirroring: seq_y is indexed in the forward orientation and the search uses the
    reverse complement of the seq_x window.
    """
    index = defaultdict(list)
    for j in range(len(seq_y) - k + 1):
        index[seq_y[j:j + k]].append(j)

    fwd, rev = [], []
    for i in range(len(seq_x) - k + 1):
        w = seq_x[i:i + k]
        for j in index.get(w, ()):
            fwd.append((i + 1, j + 1))
        for j in index.get(revcomp(w), ()):
            rev.append((i + 1, j + 1))

    return (diagonal_filter(fwd, lambda x, y: x - y),
            diagonal_filter(rev, lambda x, y: x + y))


def style(ax, xlab, ylab, lx, ly):
    if xlab:
        ax.set_xlabel(xlab)
    ax.set_ylabel(ylab)
    ax.set_xlim(0, lx)
    ax.set_ylim(0, ly)
    ax.set_aspect("equal", adjustable="box")
    ax.grid(True, color=C_GRID, linewidth=0.3, alpha=0.6)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)


# ----------------------------------------------------------------------------
# Execution
# ----------------------------------------------------------------------------
mz = read_fasta(MZ)
s01 = read_fasta(SAT01)
print(f"MZ983469.1: {len(mz)} bp | McapSat01-2523: {len(s01)} bp")

fig, (axA, axB) = plt.subplots(
    2, 1,
    figsize=(FIG_W, FIG_W * (1 + len(s01) / len(mz)) * 0.95),
    sharex=True,
    gridspec_kw={"height_ratios": [len(mz), len(s01)], "hspace": 0.08},
)

# --- Panel A: auto-dotplot -------------------------------------------------
fwd, rev = dotplot_points(mz, mz, K)
print(f"Panel A: {len(fwd)} forward points, {len(rev)} inverted")
axA.scatter(*zip(*fwd), s=PT, c=C_FWD, marker=".", lw=0, rasterized=True)
if rev:
    axA.scatter(*zip(*rev), s=PT, c=C_REV, marker=".", lw=0, rasterized=True)
style(axA, "", "MZ983469.1 (bp)", len(mz), len(mz))
axA.set_title("A", loc="left", fontweight="bold")

# --- Panel B: MZ983469.1 x McapSat01 ---------------------------------------
for a, b in GYPSY:
    axB.add_patch(Rectangle((0, a), len(mz), b - a, facecolor=C_GYPSY,
                            alpha=0.55, edgecolor="none", zorder=0))

fwd, rev = dotplot_points(mz, s01, K)
print(f"Panel B: {len(fwd)} forward points, {len(rev)} inverted")
if fwd:
    axB.scatter(*zip(*fwd), s=PT, c=C_FWD, marker=".", lw=0,
                rasterized=True, zorder=2)
if rev:
    axB.scatter(*zip(*rev), s=PT, c=C_REV, marker=".", lw=0,
                rasterized=True, zorder=2)

allpts = fwd + rev
if allpts:
    ys = [y for _, y in allpts]
    print(f"  range covered on McapSat01: {min(ys)}-{max(ys)} bp"
          f"   (expected from BLAST: 1122-2389)")

style(axB, "MZ983469.1 (bp)", "McapSat01-2523 (bp)", len(mz), len(s01))
axB.set_title("B", loc="left", fontweight="bold")

# --- Legend and output ------------------------------------------------------
fig.legend(
    handles=[
        Line2D([], [], marker="o", ls="none", color=C_FWD, ms=3,
               label="Same strand"),
        Line2D([], [], marker="o", ls="none", color=C_REV, ms=3,
               label="Opposite strand"),
        Rectangle((0, 0), 1, 1, fc=C_GYPSY, alpha=0.55, ec="none",
                  label="Gypsy-homologous segment"),
    ],
    loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.01),
)

fig.tight_layout(rect=(0, 0.04, 1, 1))
fig.savefig(OUTBASE + ".tif", dpi=600, format="tiff",
            pil_kwargs={"compression": "tiff_lzw"}, bbox_inches="tight")
fig.savefig(OUTBASE + ".pdf", bbox_inches="tight")
print(f"Written: {OUTBASE}.tif and {OUTBASE}.pdf")
