#!/usr/bin/env python3
"""
Figura suplementar: estrutura em tandem de MZ983469.1 e sua homologia com
McapSat01-2523.

Painel A: auto-dotplot de MZ983469.1 (revela a organizacao em tandem).
Painel B: MZ983469.1 x McapSat01-2523, com os segmentos homologos a Gypsy
          destacados. Os dois paineis compartilham o eixo x.

Uso:
  python3 dotplot_MZ983469.py

Saidas (formato JGG): TIFF 600 dpi (LZW) + PDF de conferencia.

Verificacao: o script imprime a faixa ocupada no McapSat01. Ela deve sair em
~1122-2389 bp, coincidindo com o resultado do BLAST. Se sair em ~100-1300, as
coordenadas de fita reversa estao espelhadas e ha erro no codigo.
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
# Configuracao
# ----------------------------------------------------------------------------
WD = os.path.expanduser("~/projetos/asf/capixaba/satelites/teste_mscutellaris")
MZ = os.path.join(WD, "MZ983469.1.fasta")
SAT01 = os.path.expanduser(
    "~/projetos/asf/capixaba/satelites/McapSat01-2523.fasta")
OUTBASE = os.path.join(WD, "FigS_MZ983469_structure")

K = 11              # sensibilidade adequada a monomeros com 80-88% de identidade
RUN_WIN = 60        # janela do filtro de diagonal (bp)
RUN_MIN = 4         # minimo de matches na janela para reter o ponto
PT = 0.4            # tamanho do ponto (visivel a 600 dpi)
FIG_W = 4.72        # 120 mm (coluna dupla estreita da JGG)

GYPSY = [(63, 162), (1096, 1314), (2286, 2520)]   # 1-based, em McapSat01

# Paul Tol muted (CVD-safe)
C_FWD = "#332288"      # indigo - matches na mesma fita
C_REV = "#CC6677"      # rose   - matches na fita oposta
C_GYPSY = "#DDCC77"    # sand   - segmentos homologos a Gypsy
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
# Funcoes
# ----------------------------------------------------------------------------
def read_fasta(path):
    if not os.path.isfile(path) or os.path.getsize(path) == 0:
        sys.exit(f"ERRO: arquivo ausente ou vazio: {path}")
    s = "".join(l.strip() for l in open(path) if not l.startswith(">")).upper()
    if not s:
        sys.exit(f"ERRO: nenhuma sequencia lida de {path}")
    return s


def revcomp(s):
    return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def diagonal_filter(pts, key):
    """Retem apenas pontos inseridos em corridas diagonais (remove ruido)."""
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
    """Coordenadas 1-based.

    Matches de fita oposta sao plotados na posicao real ocupada em seq_y, sem
    espelhamento: seq_y e indexada na orientacao direta e a busca usa o
    reverso-complemento da janela de seq_x.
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
# Execucao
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

# --- Painel A: auto-dotplot -------------------------------------------------
fwd, rev = dotplot_points(mz, mz, K)
print(f"Painel A: {len(fwd)} pontos diretos, {len(rev)} invertidos")
axA.scatter(*zip(*fwd), s=PT, c=C_FWD, marker=".", lw=0, rasterized=True)
if rev:
    axA.scatter(*zip(*rev), s=PT, c=C_REV, marker=".", lw=0, rasterized=True)
style(axA, "", "MZ983469.1 (bp)", len(mz), len(mz))
axA.set_title("A", loc="left", fontweight="bold")

# --- Painel B: MZ983469.1 x McapSat01 ---------------------------------------
for a, b in GYPSY:
    axB.add_patch(Rectangle((0, a), len(mz), b - a, facecolor=C_GYPSY,
                            alpha=0.55, edgecolor="none", zorder=0))

fwd, rev = dotplot_points(mz, s01, K)
print(f"Painel B: {len(fwd)} pontos diretos, {len(rev)} invertidos")
if fwd:
    axB.scatter(*zip(*fwd), s=PT, c=C_FWD, marker=".", lw=0,
                rasterized=True, zorder=2)
if rev:
    axB.scatter(*zip(*rev), s=PT, c=C_REV, marker=".", lw=0,
                rasterized=True, zorder=2)

allpts = fwd + rev
if allpts:
    ys = [y for _, y in allpts]
    print(f"  faixa ocupada em McapSat01: {min(ys)}-{max(ys)} bp"
          f"   (esperado pelo BLAST: 1122-2389)")

style(axB, "MZ983469.1 (bp)", "McapSat01-2523 (bp)", len(mz), len(s01))
axB.set_title("B", loc="left", fontweight="bold")

# --- Legenda e saida --------------------------------------------------------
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
print(f"Escrito: {OUTBASE}.tif e {OUTBASE}.pdf")
