#!/usr/bin/env python3
"""
Painel suplementar de microssintenia (zoom em nivel de gene).
M. capixaba no topo (cor do cromossomo, igual ao plot principal), M. quadrifasciata embaixo.
"""
import argparse
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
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

def draw_gene_arrow(ax, x0, x1, y, strand, height=0.06, fc="#4C72B0"):
    w = x1 - x0
    head = min(w * 0.35, 0.006)
    if strand == "+":
        pts = [(x0, y - height/2), (x1 - head, y - height/2), (x1, y),
               (x1 - head, y + height/2), (x0, y + height/2)]
    else:
        pts = [(x1, y - height/2), (x0 + head, y - height/2), (x0, y),
               (x0 + head, y + height/2), (x1, y + height/2)]
    ax.add_patch(mpatches.Polygon(pts, closed=True, fc=fc, ec="black", lw=0.4, zorder=3))

def plot_block(ax, mquad_genes, mcap_by_id, best_hit, qchr, qstart, qend, schr, sstart, send, title):
    pad_q = (qend - qstart) * 0.04
    pad_s = (send - sstart) * 0.04
    q0, q1 = qstart - pad_q, qend + pad_q
    s0, s1 = sstart - pad_s, send + pad_s
    Y_CAP, Y_QUAD = 0.75, 0.25
    color = CHR_COLOR.get(schr, "#4C72B0")

    def qx(bp): return (bp - q0) / (q1 - q0)
    def sx(bp): return (bp - s0) / (s1 - s0)

    pairs = []
    for g in mquad_genes:
        draw_gene_arrow(ax, qx(g["start"]), qx(g["end"]), Y_QUAD, g["strand"], fc="#3a3a3a")
        hit = best_hit.get(g["id"])
        if hit and hit in mcap_by_id:
            sg = mcap_by_id[hit]
            if sg["chrom"] == schr and sstart <= sg["start"] <= send:
                pairs.append((g, sg))

    plotted = set()
    for g, sg in pairs:
        if sg["id"] not in plotted:
            draw_gene_arrow(ax, sx(sg["start"]), sx(sg["end"]), Y_CAP, sg["strand"], fc=color)
            plotted.add(sg["id"])

    for g, sg in pairs:
        x_q = (qx(g["start"]) + qx(g["end"])) / 2
        x_s = (sx(sg["start"]) + sx(sg["end"])) / 2
        crossing = (g["strand"] != sg["strand"])
        if crossing:
            ax.plot([x_s, x_q], [Y_CAP - 0.03, Y_QUAD + 0.03], color="black", lw=1.1,
                    linestyle="--", alpha=0.85, zorder=2)
        else:
            ax.plot([x_s, x_q], [Y_CAP - 0.03, Y_QUAD + 0.03], color=color, lw=0.8,
                    alpha=0.4, zorder=1)

    ax.set_xlim(-0.02, 1.02); ax.set_ylim(0, 1); ax.axis("off")
    ax.set_title(title, fontsize=11, pad=8)
    ax.text(-0.02, Y_CAP, "M. capixaba", ha="right", va="center", fontsize=9, style="italic")
    ax.text(-0.02, Y_QUAD, "M. quadrifasciata", ha="right", va="center", fontsize=9, style="italic")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--qbed", required=True)
    ap.add_argument("--sbed", required=True)
    ap.add_argument("--blast", required=True)
    ap.add_argument("--blocks", required=True)
    ap.add_argument("--out", default="microsynteny_supp.pdf")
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
    fig, axes = plt.subplots(n, 1, figsize=(8, 3.2 * n))
    if n == 1: axes = [axes]

    for ax, (qchr, qstart, qend, schr, sstart, send, label) in zip(axes, blocks):
        mquad_genes = genes_in_region(mquad_all, qchr, qstart, qend)
        plot_block(ax, mquad_genes, mcap_by_id, best_hit, qchr, qstart, qend, schr, sstart, send, label)

    fig.tight_layout()
    fig.savefig(args.out, dpi=300)
    print(f"Saved {args.out}")

if __name__ == "__main__":
    main()
