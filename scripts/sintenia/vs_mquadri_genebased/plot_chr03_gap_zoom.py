#!/usr/bin/env python3
import argparse
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--satellite-bed", required=True)
    ap.add_argument("--cap-chr", default="Chr03")
    ap.add_argument("--cap-left", type=int, required=True)
    ap.add_argument("--cap-right", type=int, required=True)
    ap.add_argument("--quad-chr", default="Mquad_scaffold_9")
    ap.add_argument("--quad-left", type=int, required=True)
    ap.add_argument("--quad-right", type=int, required=True)
    ap.add_argument("--color", default="#DDCC77")
    ap.add_argument("--out", default="chr03_gap_zoom.pdf")
    args = ap.parse_args()

    cap_span = args.cap_right - args.cap_left
    pad = cap_span * 0.02
    c0, c1 = args.cap_left - pad, args.cap_right + pad

    quad_span = args.quad_right - args.quad_left
    scale = 1.0 / (c1 - c0)
    quad_w = quad_span * scale

    sat_intervals = []
    total_sat = 0
    for line in open(args.satellite_bed):
        f = line.rstrip("\n").split("\t")
        s, e = int(f[1]), int(f[2])
        sat_intervals.append((s, e))
        total_sat += e - s
    pct_sat = 100 * total_sat / cap_span

    fig, ax = plt.subplots(figsize=(10, 3.6))
    Y_CAP, Y_QUAD, BAR_H = 0.72, 0.22, 0.09

    def cx(bp): return (bp - c0) / (c1 - c0)

    ax.add_patch(mpatches.FancyBboxPatch((0, Y_CAP), 1, BAR_H,
                 boxstyle="round,pad=0,rounding_size=0.006", fc="#e8e8e8", ec="black", lw=0.8, zorder=2))
    for s, e in sat_intervals:
        x0, x1 = cx(max(s, c0)), cx(min(e, c1))
        if x1 > x0:
            ax.add_patch(mpatches.Rectangle((x0, Y_CAP), x1 - x0, BAR_H,
                         fc=args.color, ec="none", alpha=0.9, zorder=3))

    x_quad0 = cx(args.cap_left)
    ax.add_patch(mpatches.FancyBboxPatch((x_quad0, Y_QUAD), max(quad_w, 0.002), BAR_H,
                 boxstyle="round,pad=0,rounding_size=0.006", fc="#3a3a3a", ec="black", lw=0.8, zorder=3))

    ax.plot([x_quad0, cx(args.cap_left)], [Y_QUAD, Y_CAP], color="black", lw=0.8, alpha=0.6, zorder=1)
    ax.plot([x_quad0 + quad_w, cx(args.cap_right)], [Y_QUAD, Y_CAP], color="black", lw=0.8, alpha=0.6, zorder=1)

    ax.text(-0.02, Y_CAP + BAR_H/2, "M. capixaba", ha="right", va="center", fontsize=11, style="italic")
    ax.text(-0.02, Y_QUAD + BAR_H/2, "M. quadrifasciata", ha="right", va="center", fontsize=11, style="italic")
    ax.text(0.5, Y_CAP + BAR_H + 0.05, f"{args.cap_chr}: {args.cap_left:,}-{args.cap_right:,} bp "
            f"({cap_span/1e6:.1f} Mb, {pct_sat:.1f}% satelite)", ha="center", fontsize=9)
    ax.text(0.5, 0.02, f"Expansao ~{cap_span/quad_span:.0f}x em M. capixaba", ha="center", fontsize=10,
            fontweight="bold")

    ax.set_xlim(-0.22, 1.05); ax.set_ylim(0, 1); ax.axis("off")

    # inset: zoom na barra de quadrifasciata em escala propria (resolve legibilidade)
    ax_inset = fig.add_axes([0.60, 0.32, 0.32, 0.14])
    ax_inset.add_patch(mpatches.FancyBboxPatch((0, 0.25), 1, 0.5,
                 boxstyle="round,pad=0,rounding_size=0.02", fc="#3a3a3a", ec="black", lw=0.8))
    ax_inset.set_xlim(0, 1); ax_inset.set_ylim(0, 1)
    ax_inset.axis("off")
    ax_inset.set_title(f"{args.quad_chr} (zoom): {quad_span/1e3:.0f} kb", fontsize=9)

    fig.savefig(args.out, dpi=300)
    print(f"Saved {args.out} | satelite: {pct_sat:.1f}% | expansao: {cap_span/quad_span:.1f}x")

if __name__ == "__main__":
    main()
