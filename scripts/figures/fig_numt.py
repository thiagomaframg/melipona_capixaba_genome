#!/usr/bin/env python3
"""Supplementary NUMT figure on the v3 assembly (BMC style). Based on 29_figura_numt.py: genome x mtDNA
alignments are converted to v3 with the trimming liftover, and loci and arrangements are recounted."""
import collections, re, sys
import bmc
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Polygon, Rectangle
C = "/home/thiagomafra/projetos/asf/capixaba"
V = f"{C}/versao_final"
sys.path.insert(0, f"{C}/anotacao/repeats/numt_revisao/scripts")
from lib_intervalos import merge, read_bed
SAT1, SAT2, DIR, INV = "#0072B2", "#CC79A7", "#D55E00", "#E69F00"
CHR = "Chr01"

ren = dict(l.rstrip("\n").split("\t") for l in open(f"{C}/assembly_renamed/rename_map.tsv"))
inv = {v: k for k, v in ren.items()}
lift = collections.defaultdict(list)
for l in open(f"{C}/avaliacao_duplicacoes/versao_aparada/liftover.tsv"):
    if l.startswith("seq_nova"):
        continue
    sn, ns, ne, so, os_, oe = l.rstrip("\n").split("\t")
    lift[so].append((int(os_), int(oe), ren.get(sn, sn), int(ns)))
fai = {l.split("\t")[0] for l in open(f"{V}/montagem/mcap_final_v3.fa.fai")}

hits = collections.defaultdict(list)          # (start, end, mt_c, mt_d, identity), v3, 0-based
for l in open(f"{C}/anotacao/repeats/numt_revisao/01_busca/genoma.vs_mito.tsv"):
    f = l.split("\t")
    if not f[1].startswith("Mcap") or float(f[2]) < 80 or int(f[3]) < 300:
        continue
    a, b, c, d = int(f[6]) - 1, int(f[7]), int(f[8]), int(f[9])
    for os_, oe, sn, ns in lift.get(inv.get(f[0], f[0]), []):
        x, y = max(a, os_), min(b, oe)
        if x < y and sn in fai:
            k = (d - c) / (b - a)
            hits[sn].append((ns + x - os_, ns + y - os_, round(c + (x - a) * k), round(d - (b - y) * k), float(f[2])))

loci = []                                     # loci >= 15 kb (same rule as 07_amplified_unit.py)
sig = collections.Counter(); ex = {}
for s, lst in hits.items():
    lst.sort(key=lambda x: (x[0], -x[1]))
    keep = []
    for x in lst:
        if keep and x[1] <= keep[-1][1] + 100:
            continue
        keep.append(x)
    hits[s] = keep
    gr = []
    for x in keep:
        if gr and x[0] - gr[-1][-1][1] <= 2000:
            gr[-1].append(x)
        else:
            gr.append([x])
    for lo in gr:
        if lo[-1][1] - lo[0][0] < 15000:
            continue
        loci.append((s, lo[0][0], lo[-1][1]))
        fwd = tuple(("+" if c <= d else "-", round(min(c, d) / 500) * 500, round(max(c, d) / 500) * 500)
                    for _, _, c, d, _ in lo)
        rev = tuple(("-" if st == "+" else "+", p, q) for st, p, q in reversed(fwd))
        key = min(fwd, rev)
        sig[key] += 1
        ex.setdefault(key, []).append((s, lo))
top, ntop = sig.most_common(1)[0]
print(f"loci >=15 kb: {len(loci)}; arranjo principal: {ntop} ({100 * ntop / len(loci):.1f}%) {top}")

# example: the Chr01 locus closest to the one used in the previous version, in v3 coordinates
ref = next(ns + 12_998_719 - os_ for os_, oe, sn, ns in lift[inv.get(CHR, CHR)] if os_ <= 12_998_719 < oe and sn == CHR)
lo = min((g for s, g in ex[top] if s == CHR), key=lambda g: abs(g[0][0] - ref))
assert len(lo) == 2
u = (lo[0][0] + 1, lo[-1][1])
desloc = u[0] - 12_998_719
print(f"unidade em B: {CHR}:{u[0]}-{u[1]}")

sat = {n: read_bed(f"{V}/numeros/v3final/{n}.bed") for n in ("sat01", "sat02")}


def janela(iv, a, b):
    return [(s, e) for s, e in iv if e > a and s < b]


def caixas(ax, feats, a, b, y, h, cor, esc):
    for s, e in feats:
        s, e = max(s, a), min(e, b)
        ax.add_patch(Rectangle(((s - a) / esc, y), (e - s) / esc, h, color=cor, lw=0))

def seta(ax, x0, x1, y, h, sentido, cor, ponta):
    p = min(ponta, abs(x1 - x0) * 0.5)
    if sentido > 0:
        v = [(x0, y), (x1 - p, y), (x1, y + h / 2), (x1 - p, y + h), (x0, y + h)]
    else:
        v = [(x0 + p, y), (x1, y), (x1, y + h), (x0 + p, y + h), (x0, y + h / 2)]
    ax.add_patch(Polygon(v, closed=True, fc=cor, ec="none"))


def limpa(ax):
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.set_yticks([])


def build(w):
    fig = plt.figure(figsize=(w, w * 0.86))
    axA = fig.add_axes([0.11, 0.80, 0.86, 0.14])
    axB = fig.add_axes([0.11, 0.10, 0.86, 0.60])

    # ---------- A ----------
    a, b = 12_940_000 + desloc, 13_600_000 + desloc
    unid = janela([(s, e) for c, s, e in loci if c == CHR], a, b)
    for y, feats, cor, rot in ((2, janela(sat["sat01"][CHR], a, b), SAT1, "McapSat01"),
                               (1, janela(sat["sat02"][CHR], a, b), SAT2, "McapSat02"),
                               (0, unid, DIR, "NUMT unit")):
        caixas(axA, feats, a, b, y + 0.12, 0.76, cor, 1e6)
        axA.text(-0.008, y + 0.5, rot, ha="right", va="center")
    axA.set_xlim(0, (b - a) / 1e6)
    axA.set_ylim(0, 3)
    limpa(axA)
    tiques = [t / 10 for t in range(int(a / 1e5) + 1, int(b / 1e5) + 1)]
    axA.set_xticks([t - a / 1e6 for t in tiques])
    axA.set_xticklabels([f"{t:.1f}" for t in tiques])
    axA.set_xlabel("Chr01 position (Mb)", labelpad=1)

    # ---------- B + C ----------
    za, zb = u[0] - 8_719, u[1] + 8_744
    W = zb - za


    def gx(p):  # genome -> 0..1
        return (p - za) / W


    MT = 18900
    m0, m1 = gx(u[0]) - 0.15, gx(u[1]) + 0.15


    def mx(p):  # mtDNA -> 0..1
        return m0 + (m1 - m0) * p / MT


    # genome
    yG, hG = 3.15, 0.32
    for n, cor in (("sat01", SAT1), ("sat02", SAT2)):
        for s, e in janela(sat[n][CHR], za, zb):
            s, e = max(s, za), min(e, zb)
            axB.add_patch(Rectangle((gx(s), yG), gx(e) - gx(s), hG, color=cor, lw=0))
    blocos = [(s + 1, e, "+" if c <= d else "-", {"mt_start": min(c, d), "mt_end": max(c, d), "identity": pid})
              for s, e, c, d, pid in lo]
    for i, (s, e, st, at) in enumerate(blocos):
        cor = DIR if st == "+" else INV
        seta(axB, gx(s), gx(e), yG, hG, 1 if st == "+" else -1, cor, 0.015)
        q0, q1 = int(at["mt_start"]), int(at["mt_end"])
        # ribbon: genome corner -> matching position on the mtDNA (twisted if inverted)
        de, ate = (q0, q1) if st == "+" else (q1, q0)
        axB.add_patch(Polygon([(gx(s), yG - 0.42), (gx(e), yG - 0.42), (mx(ate), 1.30), (mx(de), 1.30)],
                              closed=True, fc=cor, ec=cor, alpha=0.22, lw=0.5))
        lab = "direct" if st == "+" else "inverted"
        axB.text((gx(s) + gx(e)) / 2, yG + hG + 0.36,
                 f"{lab} block, {float(at['identity']):.1f}% identity\nmtDNA {q0/1000:.1f}–{q1/1000:.1f} kb",
                 ha="center", va="bottom")
        axB.plot([gx(s), gx(s), gx(e), gx(e)], [yG + hG + 0.26, yG + hG + 0.32, yG + hG + 0.32, yG + hG + 0.26],
                 color=cor, lw=0.8)

    CDS = {"cox1", "cox2", "cox3", "atp6", "atp8", "nad1", "nad2", "nad3", "nad4", "nad4L", "nad5", "nad6", "cytb"}
    # mitogenome
    genes, k = [], None
    for l in open(f"{C}/montagem/mitogenoma_organela_CQ947/final/Mcapixaba_CQ947_mitogenoma_v2.gb"):
        m = re.match(r"     (CDS|tRNA|rRNA)\s+\D*(\d+)\.\.(\d+)", l)
        if m:
            k = (m[1], int(m[2]), int(m[3]))
            continue
        m = re.match(r'\s+/(?:gene|product)="([^"]+)"', l)
        if m and k:
            genes.append((m[1],) + k)
            k = None


    def rotulo(x0, x1, y, n, cor):
        largo = (x1 - x0) * 0.86 * w          # inches
        if largo > 0.095:
            axB.text((x0 + x1) / 2, y, n, ha="center", va="center", fontsize=6, color=cor,
                     rotation=0 if largo > len(n) * 0.055 else 90)


    # gene fragments under the block (position interpolated within the alignment)
    for s, e, c, d, _ in lo:
        for n, tipo, g0, g1 in genes:
            x0, x1 = max(min(c, d), g0), min(max(c, d), g1)
            if tipo == "tRNA" or x1 - x0 + 1 < 30:
                continue
            p0, p1 = sorted(s + (x - c) / (d - c) * (e - s) for x in (x0, x1))
            cor = "#4D4D4D" if tipo == "rRNA" else "#BDBDBD"
            axB.add_patch(Rectangle((gx(p0), yG - 0.40), gx(p1) - gx(p0), 0.32, fc=cor, ec="white", lw=0.5))
            rotulo(gx(p0), gx(p1), yG - 0.24, n, "white" if tipo == "rRNA" else "black")

    axB.plot([m0, m1], [1.14, 1.14], color="black", lw=0.8, zorder=0)
    for n, tipo, g0, g1 in genes:
        if tipo == "tRNA":
            axB.add_patch(Rectangle((mx(g0), 1.02), mx(g1) - mx(g0), 0.24, fc="black", lw=0))
            continue
        cor = "#4D4D4D" if tipo == "rRNA" else "#BDBDBD"
        axB.add_patch(Rectangle((mx(g0), 0.98), mx(g1) - mx(g0), 0.32, fc=cor, ec="white", lw=0.5))
        rotulo(mx(g0), mx(g1), 1.14, n, "white" if tipo == "rRNA" else "black")
    for kb in (0, 5, 10, 15, 18.9):
        axB.plot([mx(kb * 1000)] * 2, [0.88, 0.95], color="black", lw=0.6)
        axB.text(mx(kb * 1000), 0.82, f"{kb:g}", ha="center", va="top")
    axB.text((m0 + m1) / 2, 0.52, "$\\it{M.\\ capixaba}$ mitogenome (CQ947, 18,900 bp; linearised) position (kb)",
             ha="center", va="top")
    axB.text(-0.008, yG + hG / 2, "Genome", ha="right", va="center")
    axB.text(-0.008, yG - 0.24, "mt genes", ha="right", va="center")
    axB.text(-0.008, 1.14, "mtDNA", ha="right", va="center")
    # genome scale
    axB.plot([gx(za + 500), gx(za + 5500)], [yG - 0.62] * 2, color="black", lw=1)
    axB.text(gx(za + 3000), yG - 0.68, "5 kb", ha="center", va="top")
    axB.set_xlim(0, 1)
    axB.set_ylim(0.2, 4.1)
    axB.axis("off")

    # region enlarged in B
    axA.add_patch(Rectangle(((za - a) / 1e6, 0.02), W / 1e6, 0.96, fill=False, ec="black", lw=0.8, clip_on=False))
    axA.text(((za + zb) / 2 - a) / 1e6, 3.05, "enlarged in B", ha="left", va="bottom")

    fig.text(0.01, 0.965, "A", fontsize=9, fontweight="bold")
    fig.text(0.01, 0.68, "B", fontsize=9, fontweight="bold")
    fig.text(0.01, 0.28, "C", fontsize=9, fontweight="bold")
    fig.legend(handles=[Patch(color=SAT1, label="McapSat01"), Patch(color=SAT2, label="McapSat02"),
                        Patch(color=DIR, label="NUMT unit / direct NUMT block"),
                        Patch(color=INV, label="inverted NUMT block"),
                        Patch(color="#BDBDBD", label="protein-coding"), Patch(color="#4D4D4D", label="rRNA"),
                        Patch(color="black", label="tRNA")],
               loc="lower center", ncol=4, frameon=False, fontsize=7)
    return fig


plt.rcParams.update({"font.size": 7})
bmc.save(build, "FigureS_NUMT")
