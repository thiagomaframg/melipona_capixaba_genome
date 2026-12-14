#!/usr/bin/env python3
"""
Macrosynteny plot with the species names above and below,
freeing horizontal space for the chromosomes.
"""
import argparse
import re
import bmc
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.path import Path

def read_fai(path):
    sizes = {}
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        sizes[f[0]] = int(f[1])
    return sizes

def read_anchors(path):
    blocks = []
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        qchr, qstart, qend, schr, sstart, send, orient = f
        blocks.append(dict(
            qchr=qchr, qstart=int(qstart), qend=int(qend),
            schr=schr, sstart=int(sstart), send=int(send), orient=orient
        ))
    return blocks

def build_offsets(order, sizes, gap_frac=0.012):
    total = sum(sizes[c] for c in order)
    gap = gap_frac
    usable = 1 - gap * (len(order) - 1)
    scale = usable / total
    offsets = {}
    x = 0.0
    for c in order:
        offsets[c] = x
        x += sizes[c] * scale + gap
    return offsets, scale

PALETTE = [
    "#CC6677", "#332288", "#DDCC77", "#117733", "#88CCEE",
    "#882255", "#44AA99", "#999933", "#AA4499",
]

def chr_label(c):
    m = re.search(r'(\d+)$', c)
    return f"Chr{int(m.group(1)):02d}" if m else c

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fai-top", required=True)
    ap.add_argument("--fai-bottom", required=True)
    ap.add_argument("--anchors", required=True)
    ap.add_argument("--order-top", required=True)
    ap.add_argument("--order-bottom", required=True)
    ap.add_argument("--label-top", default="Melipona capixaba")
    ap.add_argument("--label-bottom", default="M. quadrifasciata")
    ap.add_argument("--out-pdf", default="karyotype_final.pdf")
    ap.add_argument("--out-png", default="karyotype_final.png")
    args = ap.parse_args()

    order_top = args.order_top.split(",")
    order_bottom = args.order_bottom.split(",")
    sizes_top = read_fai(args.fai_top)
    sizes_bottom = read_fai(args.fai_bottom)
    blocks = read_anchors(args.anchors)

    off_top, scale_top = build_offsets(order_top, sizes_top)
    off_bottom, scale_bottom = build_offsets(order_bottom, sizes_bottom)
    color_of = {c: PALETTE[i % len(PALETTE)] for i, c in enumerate(order_top)}

    def build(w):
      fig = plt.figure(figsize=(w, w * 0.34)); ax = fig.add_axes([0, 0, 1, 1])
      Y_TOP, Y_BOT, BAR_H = 0.68, 0.32, 0.05

      for c in order_top:
          x0 = off_top[c]
          w = sizes_top[c] * scale_top
          ax.add_patch(mpatches.FancyBboxPatch(
              (x0, Y_TOP), w, BAR_H, boxstyle="round,pad=0,rounding_size=0.012",
              fc=color_of[c], ec="black", lw=0.5, zorder=3))
          ax.text(x0 + w / 2, Y_TOP + BAR_H + 0.02, chr_label(c), ha="center", va="bottom",
                  fontsize=7, fontweight="bold", color="black")

      for c in order_bottom:
          x0 = off_bottom[c]
          w = sizes_bottom[c] * scale_bottom
          ax.add_patch(mpatches.FancyBboxPatch(
              (x0, Y_BOT - BAR_H), w, BAR_H, boxstyle="round,pad=0,rounding_size=0.012",
              fc="#3a3a3a", ec="black", lw=0.5, zorder=3))
          ax.text(x0 + w / 2, Y_BOT - BAR_H - 0.02, chr_label(c), ha="center", va="top",
                  fontsize=7, fontweight="bold", color="black")

      for b in blocks:
          if b["qchr"] not in off_top or b["schr"] not in off_bottom:
              continue
          x_q0 = off_top[b["qchr"]] + b["qstart"] * scale_top
          x_q1 = off_top[b["qchr"]] + b["qend"] * scale_top
          x_s0 = off_bottom[b["schr"]] + b["sstart"] * scale_bottom
          x_s1 = off_bottom[b["schr"]] + b["send"] * scale_bottom
          if b["orient"] == "-":
              x_s0, x_s1 = x_s1, x_s0

          y0, y1 = Y_TOP, Y_BOT
          verts = [
              (x_q0, y0), (x_q0, (y0 + y1) / 2), (x_s0, (y0 + y1) / 2), (x_s0, y1),
              (x_s1, y1), (x_s1, (y0 + y1) / 2), (x_q1, (y0 + y1) / 2), (x_q1, y0),
              (x_q0, y0),
          ]
          codes = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4,
                   Path.LINETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.CLOSEPOLY]
          patch = mpatches.PathPatch(Path(verts, codes), fc=color_of[b["qchr"]],
                                      ec="none", alpha=0.45, zorder=1)
          ax.add_patch(patch)

      ax.text(0.5, Y_TOP + BAR_H + 0.11, args.label_top, ha="center", va="bottom",
              fontsize=8, style="italic")
      ax.text(0.5, Y_BOT - BAR_H - 0.11, args.label_bottom, ha="center", va="top",
              fontsize=8, style="italic")

      ax.set_xlim(-0.01, 1.01)
      ax.set_ylim(0.14, 0.86)
      ax.axis("off")
      return fig
    bmc.save(build, "Figure1")

if __name__ == "__main__":
    main()
