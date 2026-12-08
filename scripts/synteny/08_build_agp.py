#!/usr/bin/env python3
# 08_build_agp.py — builds the 9 pseudochromosomes by synteny
# v2: syntenic orientation overrides the block-derived one when n >= ORI_MIN_N
import pandas as pd, numpy as np

AGP_IN	  = "/home/thiagomafra/projetos/asf/capixaba/montagem/hic_scaffold/haphic_run/hifiasm9_correctedV2/04.build_out/01.cluster/corrected_asm.fa"
ATT       = "contig_atribuicao.tsv"
GAP       = 100          # gap size, HapHiC convention
TERM_CUT  = 5_000_000    # terminal blocks without BUSCO above this -> unplaced
MIN_N     = 5            # minimum BUSCOs to anchor a contig
ORI_MIN_N = 15           # minimum BUSCOs for the syntenic orientation to prevail

# --- read AGP (W components only) ---
rows = []
for line in open(AGP_IN):
    if line.startswith("#"): continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9 or f[4] in ("N","U"): continue
    rows.append(dict(obj=f[0], obeg=int(f[1]), cid=f[5],
                     cbeg=int(f[6]), cend=int(f[7]), ori=f[8],
                     ln=int(f[7])-int(f[6])+1))
agp = pd.DataFrame(rows).sort_values(["obj","obeg"])

att = pd.read_csv(ATT, sep="\t")
att = att[att.n >= MIN_N].set_index("contig")   # drop weak anchors

def anc(cid):
    return att.loc[cid] if cid in att.index else None

# --- split each object into monotonic blocks ---
def block_list(rws):
    out, cur, ch_cur, last, sign = [], [], None, None, None
    for r in rws:
        a = anc(r["cid"])
        if a is not None:
            new_one = ch_cur is not None and a.chr_ref != ch_cur
            if not new_one and last is not None:
                s = 1 if a.pos_med_ref > last else -1
                if sign is not None and s != sign: new_one = True
                sign = s
            if new_one:
                out.append((cur, ch_cur)); cur, sign = [], None
            cur.append(r); ch_cur, last = a.chr_ref, a.pos_med_ref
        else:
            cur.append(r)
    out.append((cur, ch_cur))
    return [(c, ch) for c, ch in out if c]

FLIP = {"+":"-", "-":"+", "?":"?", "na":"?", "0":"?"}
per_chr, unplaced, report_fh, fixed_ones = {}, [], [], []

for obj, sub in agp.groupby("obj"):
    for bl, ch in block_list(sub.to_dict("records")):
        if ch is None:
            unplaced.extend(bl); continue
        ancs = [(r, anc(r["cid"])) for r in bl if anc(r["cid"]) is not None]
        # block direction relative to the reference
        if len(ancs) >= 2:
            r_dir = np.corrcoef([r["obeg"] for r,_ in ancs],
                                [a.pos_med_ref for _,a in ancs])[0,1]
        else:
            r_dir = 1.0 if ancs[0][1].ori == ancs[0][0]["ori"] else -1.0
        if r_dir < 0:
            bl = [dict(r, ori=FLIP.get(r["ori"], "?")) for r in reversed(bl)]

        # --- PATCH: syntenic orientation prevails for robust anchors ---
        new_bl = []
        for r in bl:
            a = anc(r["cid"])
            if a is not None and a.n >= ORI_MIN_N and a.ori != r["ori"]:
                fixed_ones.append(f"  CORRECTED {r['cid']}: {r['ori']} -> {a.ori} (n={a.n})")
                r = dict(r, ori=a.ori)
            new_bl.append(r)
        bl = new_bl

        med = np.median([a.pos_med_ref for _, a in ancs])
        per_chr.setdefault(ch, []).append((med, bl, obj))
        # residual check: remaining disagreements (n < ORI_MIN_N)
        for r in bl:
            a = anc(r["cid"])
            if a is not None and a.ori != r["ori"]:
                report_fh.append(f"  ORIENTATION MISMATCH {r['cid']}: "
                                 f"AGP-derived={r['ori']} synteny={a.ori} (n={a.n})")

# --- build chromosomes, ordering blocks by syntenic position ---
NAMES = {f"Mquad_scaffold_{i}": f"Chr{i:02d}" for i in range(1, 10)}
outdir, summary_rows = [], []

for ch in sorted(per_chr, key=lambda x: int(x.split("_")[-1])):
    piece_list = sorted(per_chr[ch], key=lambda x: x[0])
    seq = [r for _, bl, _ in piece_list for r in bl]

    # trim terminal runs without BUSCO above the cutoff
    idx = [i for i, r in enumerate(seq) if anc(r["cid"]) is not None]
    start_pos, end_pos = idx[0], idx[-1]
    header_line, cau = seq[:start_pos], seq[end_pos+1:]
    was_cut = 0
    if sum(r["ln"] for r in header_line) > TERM_CUT:
        unplaced.extend(header_line); was_cut += sum(r["ln"] for r in header_line); seq = seq[start_pos:]
        end_pos -= start_pos
    if sum(r["ln"] for r in cau) > TERM_CUT:
        unplaced.extend(cau); was_cut += sum(r["ln"] for r in cau); seq = seq[:end_pos+1]

    nm, pos, i = NAMES[ch], 1, 0
    for k, r in enumerate(seq):
        if k:
            outdir.append(f"{nm}\t{pos}\t{pos+GAP-1}\t{i+1}\tU\t{GAP}\tscaffold\tyes\tproximity_ligation")
            pos += GAP; i += 1
        outdir.append(f"{nm}\t{pos}\t{pos+r['ln']-1}\t{i+1}\tW\t{r['cid']}\t{r['cbeg']}\t{r['cend']}\t{r['ori']}")
        pos += r["ln"]; i += 1
    summary_rows.append((nm, ch, len(seq), (pos-1)/1e6, was_cut/1e6))

# --- unplaced ---
for j, r in enumerate(unplaced, 1):
    outdir.append(f"unplaced_{j:05d}\t1\t{r['ln']}\t1\tW\t{r['cid']}\t{r['cbeg']}\t{r['cend']}\t{r['ori']}")

open("mcap_curated.agp", "w").write("\n".join(outdir) + "\n")

print(f"{'chromosome':12s} {'reference':22s} {'contigs':>8s} {'Mb':>8s} {'trimmed Mb':>11s}")
for n, ch, k, mb, ct in summary_rows:
    print(f"{n:12s} {ch:22s} {k:8d} {mb:8.2f} {ct:11.2f}")
tot = sum(x[3] for x in summary_rows)
up  = sum(r["ln"] for r in unplaced)/1e6
print(f"\nanchored: {tot:.1f} Mb in 9 chromosomes")
print(f"unplaced: {up:.1f} Mb in {len(unplaced)} pieces")
print(f"total: {tot+up:.1f} Mb  (expected 1361.84)")

if fixed_ones:
    print(f"\n{len(fixed_ones)} orientations corrected by synteny (n >= {ORI_MIN_N}):")
    print("\n".join(fixed_ones))
if report_fh:
    print(f"\n{len(report_fh)} residual mismatches (n < {ORI_MIN_N}, block orientation kept):")
    print("\n".join(report_fh[:20]))
else:
    print("\nno residual mismatch")
