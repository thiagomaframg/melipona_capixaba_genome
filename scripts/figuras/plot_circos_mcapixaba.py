#!/usr/bin/env python3
r"""Circular overview of the nine Melipona capixaba pseudochromosomes (1 Mb windows).

Tracks, from outer to inner: protein-coding gene density, McapSat01 fraction,
McapSat02 fraction and GC content.

Inputs (tab separated):
  --windows  header: chrom start end gene_density sat01_frac sat02_frac
  --gc       no header: chrom start end gc_fraction

The GC table (G+C over A+C+G+T, so gaps are ignored) is obtained with:
  bedtools nuc -fi genome.fa -bed chr_win.bed |
    awk '!/^#/ {printf "%s\t%s\t%s\t%.6f\n", $1, $2, $3, ($7+$8)/($6+$7+$8+$9)}' > gc_windows.tsv

Requires: pycirclize, matplotlib, numpy
"""
import argparse
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch
from pycirclize import Circos

GENE, SAT01, SAT02, GC = "#117733", "#4477AA", "#EE7733", "#AA4499"
GENE_MAX = 60


def read_inputs(windows_path, gc_path):
    with open(windows_path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    with open(gc_path) as fh:
        gc = {(c, int(s), int(e)): float(v) for c, s, e, v in (line.split() for line in fh)}
    data = {}
    for r in rows:
        key = (r["chrom"], int(r["start"]), int(r["end"]))
        d = data.setdefault(r["chrom"], {k: [] for k in ("start", "end", "gene", "sat01", "sat02", "gc")})
        d["start"].append(key[1])
        d["end"].append(key[2])
        d["gene"].append(float(r["gene_density"]))
        d["sat01"].append(float(r["sat01_frac"]))
        d["sat02"].append(float(r["sat02_frac"]))
        d["gc"].append(gc[key])  # KeyError here means the two tables use different windows
    return {c: {k: np.array(v) for k, v in d.items()} for c, d in sorted(data.items())}


def plot(data, prefix):
    sizes = {c: int(d["end"][-1]) for c, d in data.items()}
    gc_all = np.concatenate([d["gc"] for d in data.values()])
    gc_min, gc_max = np.floor(gc_all.min() * 100) / 100, np.ceil(gc_all.max() * 100) / 100
    gc_mean = np.average(gc_all, weights=np.concatenate([d["end"] - d["start"] for d in data.values()]))

    # arc from 5.5 to 352 degrees: the opening at the top holds the track scale labels
    circos = Circos(sizes, space=3, start=5.5, end=352)

    for sector in circos.sectors:
        d = data[sector.name]
        mid = (d["start"] + d["end"]) / 2

        ideogram = sector.add_track((98.5, 100))
        ideogram.axis(fc="#4d4d4d")
        ideogram.xticks_by_interval(20_000_000, label_formatter=lambda v: f"{v / 1e6:.0f}",
                                    label_orientation="vertical", label_size=7)
        sector.text(sector.name.replace("Chr", "Chr "), r=110, size=12)

        genes = sector.add_track((84, 97), r_pad_ratio=0.04)
        genes.axis()
        genes.grid(y_grid_num=3, color="#dddddd", lw=0.5)
        genes.bar(mid, np.minimum(d["gene"], GENE_MAX), width=d["end"] - d["start"],
                  vmin=0, vmax=GENE_MAX, color=GENE)

        for radius, key, color in (((68.5, 82), "sat01", SAT01), ((53, 66.5), "sat02", SAT02)):
            track = sector.add_track(radius, r_pad_ratio=0.04)
            track.axis()
            track.fill_between(mid, d[key], vmin=0, vmax=1, color=color, alpha=0.85)

        gc_track = sector.add_track((38, 51), r_pad_ratio=0.04)
        gc_track.axis()
        gc_track.fill_between(mid, d["gc"], np.full(len(mid), gc_min), vmin=gc_min, vmax=gc_max,
                              color=GC, alpha=0.8)
        gc_track.line([0, sector.size], [gc_mean, gc_mean], vmin=gc_min, vmax=gc_max,
                      color="#333333", lw=0.7, ls="--")

    circos.text("Melipona capixaba", r=8, size=15, weight="bold", style="italic")
    fig = circos.plotfig()
    ax = circos.ax

    # scale limits of each track, written in the top gap
    for r, text, color in ((96.5, f"{GENE_MAX}+", GENE), (84.5, "0", GENE), (81.5, "1", SAT01), (69, "0", SAT01),
                           (66, "1", SAT02), (53.5, "0", SAT02), (50.5, f"{gc_max:.2f}", GC),
                           (38.5, f"{gc_min:.2f}", GC)):
        ax.text(0, r, text, ha="center", va="center", fontsize=8, color=color)

    labels = [f"Gene density (0–{GENE_MAX} genes/Mb)", "McapSat01 fraction (0–1)",
              "McapSat02 fraction (0–1)", f"GC content ({gc_min:.2f}–{gc_max:.2f})"]
    ax.legend(handles=[Patch(color=c, label=t) for c, t in zip((GENE, SAT01, SAT02, GC), labels)],
              loc="center", bbox_to_anchor=(0.5, 0.46), frameon=False, fontsize=9)

    fig.savefig(f"{prefix}.pdf", bbox_inches="tight")
    fig.savefig(f"{prefix}.png", dpi=200, bbox_inches="tight", facecolor="white")
    fig.savefig(f"{prefix}.tif", dpi=600, bbox_inches="tight", facecolor="white",
                pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    print(f"{len(data)} chromosomes, mean GC {gc_mean:.4f}; written {prefix}.pdf/.png/.tif")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--windows", required=True)
    ap.add_argument("--gc", required=True)
    ap.add_argument("--out", default="Mcapixaba_circos", help="output prefix")
    args = ap.parse_args()
    plt.rcParams.update({"pdf.fonttype": 42})
    plot(read_inputs(args.windows, args.gc), args.out)


if __name__ == "__main__":
    main()
