#!/usr/bin/env python3
import argparse
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.patches import ConnectionPatch

def read_fai(path):
    sizes = {}
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        sizes[f[0]] = int(f[1])
    return sizes

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fai", required=True)
    ap.add_argument("--chrom", default="Chr03")
    ap.add_argument("--gap-start", type=int, required=True)
    ap.add_argument("--gap-end", type=int, required=True)
    ap.add_argument("--density-tsv", required=True)
    ap.add_argument("--color", default="#DDCC77")
    ap.add_argument("--out", default="chr03_gap_browser.pdf")
    args = ap.parse_args()

    chr_len = read_fai(args.fai)[args.chrom]

    windows = []
    for line in open(args.density_tsv):
        f = line.rstrip("\n").split("\t")
        s, e, frac = int(f[1]), int(f[2]), float(f[-1])
        windows.append((s, e, frac))

    fig = plt.figure(figsize=(11, 6))
    gs = fig.add_gridspec(2, 1, height_ratios=[1, 3], hspace=0.55)
    ax_top = fig.add_subplot(gs[0])
    ax_bot = fig.add_subplot(gs[1])

    def tx(bp): return bp / chr_len
    ax_top.add_patch(mpatches.FancyBboxPatch(
        (0, 0.3), 1, 0.4, boxstyle="round,pad=0,rounding_size=0.01",
        fc="#e8e8e8", ec="black", lw=0.9, zorder=2))
    gx0, gx1 = tx(args.gap_start), tx(args.gap_end)
    ax_top.add_patch(mpatches.Rectangle(
        (gx0, 0.3), gx1 - gx0, 0.4, fc="none", ec="#CC6677", lw=1.8, zorder=4))
    ax_top.text(gx0 + (gx1 - gx0) / 2, 0.78,
                f"region without syntenic anchors ({(args.gap_end-args.gap_start)/1e6:.1f} Mb)",
                ha="center", fontsize=8.5, color="#CC6677")
    ax_top.text(0, 0.15, "0", ha="left", fontsize=8)
    ax_top.text(1, 0.15, f"{chr_len/1e6:.1f} Mb", ha="right", fontsize=8)
    ax_top.text(-0.02, 0.5, args.chrom, ha="right", va="center", fontsize=12, style="italic",
                transform=ax_top.transAxes)
    ax_top.set_xlim(-0.02, 1.02); ax_top.set_ylim(0, 1); ax_top.axis("off")

    con1 = ConnectionPatch(xyA=(gx0, 0.3), coordsA=ax_top.transData,
                            xyB=(0, 1), coordsB=ax_bot.transAxes,
                            color="#CC6677", lw=1.0, linestyle="--", alpha=0.7)
    con2 = ConnectionPatch(xyA=(gx1, 0.3), coordsA=ax_top.transData,
                            xyB=(1, 1), coordsB=ax_bot.transAxes,
                            color="#CC6677", lw=1.0, linestyle="--", alpha=0.7)
    fig.add_artist(con1); fig.add_artist(con2)

    g0, g1 = args.gap_start, args.gap_end
    for s, e, frac in windows:
        x0 = (s - g0) / (g1 - g0)
        x1 = (e - g0) / (g1 - g0)
        ax_bot.add_patch(mpatches.Rectangle((x0, 0), x1 - x0, frac, fc=args.color, ec="none"))

    mean_frac = sum(w[2] for w in windows) / len(windows)
    ax_bot.axhline(mean_frac, color="black", lw=1, linestyle="--", alpha=0.7)
    ax_bot.text(1.0, mean_frac, f"  mean: {mean_frac*100:.1f}%", va="center", fontsize=9)

    n_ticks = 6
    tick_positions = [i / (n_ticks - 1) for i in range(n_ticks)]
    tick_bp = [g0 + t * (g1 - g0) for t in tick_positions]
    ax_bot.set_xticks(tick_positions)
    ax_bot.set_xticklabels([f"{bp/1e6:.1f}" for bp in tick_bp], fontsize=9)
    ax_bot.set_xlabel(f"{args.chrom} (Mb)", fontsize=10)
    ax_bot.set_ylabel("Satellite fraction\nper window (200 kb)", fontsize=10)
    ax_bot.set_xlim(0, 1); ax_bot.set_ylim(0, 1)
    ax_bot.spines["top"].set_visible(False)
    ax_bot.spines["right"].set_visible(False)

    fig.savefig(args.out, dpi=300, bbox_inches="tight")
    print(f"Saved {args.out}")

if __name__ == "__main__":
    main()
