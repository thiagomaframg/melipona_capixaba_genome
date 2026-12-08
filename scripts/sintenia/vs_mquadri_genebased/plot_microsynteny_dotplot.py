#!/usr/bin/env python3
"""
Dot plot local de microssintenia: eixo X = posicao em M. quadrifasciata,
eixo Y = posicao em M. capixaba. Diagonal ascendente = colinear; descendente = invertido.
"""
import argparse
import statistics
import matplotlib.pyplot as plt
from collections import defaultdict

CHR_COLOR = {
    "Chr01": "#CC6677", "Chr02": "#332288", "Chr03": "#DDCC77",
    "Chr04": "#117733", "Chr05": "#88CCEE", "Chr06": "#882255",
    "Chr07": "#44AA99", "Chr08": "#999933", "Chr09": "#AA4499",
}

def load_bed(path):
    genes, by_id = [], {}
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        chrom, start, end, gid, score, strand = f[0], int(f[1]), int(f[2]), f[3], f[4], f[5]
        rec = dict(chrom=chrom, start=start, end=end, id=gid, strand=strand)
        genes.append(rec); by_id[gid] = rec
    return genes, by_id

def load_best_hits(path):
    raw = defaultdict(list)
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        q, s, bitscore = f[0], f[1], float(f[-1])
        raw[q].append((s, bitscore))
    return {q: max(hits, key=lambda x: x[1])[0] for q, hits in raw.items()}

def genes_in_region(genes, chrom, start, end):
    sel = [g for g in genes if g["chrom"] == chrom and g["start"] >= start and g["end"] <= end]
    sel.sort(key=lambda g: g["start"])
    return sel

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--qbed", required=True)
    ap.add_argument("--sbed", required=True)
    ap.add_argument("--blast", required=True)
    ap.add_argument("--blocks", required=True)
    ap.add_argument("--out", default="microsynteny_dotplot.pdf")
    args = ap.parse_args()

    mquad_all, _ = load_bed(args.qbed)
    _, mcap_by_id = load_bed(args.sbed)
    best_hit = load_best_hits(args.blast)

    blocks = []
    for line in open(args.blocks):
        f = line.rstrip("\n").split("\t")
        qchr, qstart, qend, schr, sstart, send, label = f
        blocks.append((qchr, int(qstart), int(qend), schr, int(sstart), int(send), label))

    n = len(blocks)
    fig, axes = plt.subplots(1, n, figsize=(5.5 * n, 5))
    if n == 1:
        axes = [axes]

    for ax, (qchr, qstart, qend, schr, sstart, send, label) in zip(axes, blocks):
        mquad_genes = genes_in_region(mquad_all, qchr, qstart, qend)
        color = CHR_COLOR.get(schr, "#4C72B0")

        xs, ys = [], []
        for g in mquad_genes:
            hit = best_hit.get(g["id"])
            if not hit or hit not in mcap_by_id:
                continue
            sg = mcap_by_id[hit]
            if sg["chrom"] != schr or not (sstart <= sg["start"] <= send):
                continue
            xs.append((g["start"] - qstart) / 1000)
            ys.append((sg["start"] - sstart) / 1000)

        ax.scatter(xs, ys, s=22, c=color, edgecolors="black", linewidths=0.3, alpha=0.85, zorder=3)
        ax.set_xlabel(f"{qchr} position (kb)", fontsize=10)
        ax.set_ylabel(f"{schr} position (kb)", fontsize=10)
        ax.set_title(label, fontsize=11, pad=10)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(alpha=0.25, linewidth=0.5, zorder=0)

        if len(xs) >= 2:
            mean_x, mean_y = statistics.mean(xs), statistics.mean(ys)
            cov = sum((x - mean_x) * (y - mean_y) for x, y in zip(xs, ys))
            trend = "inverted orientation" if cov < 0 else "collinear orientation"
            ax.text(0.03, 0.95, trend, transform=ax.transAxes, fontsize=9,
                    va="top", style="italic", color="#333333")

    fig.tight_layout()
    fig.savefig(args.out, dpi=300)
    print(f"Saved {args.out}")

if __name__ == "__main__":
    main()
