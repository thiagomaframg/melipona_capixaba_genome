#!/usr/bin/env python3
# 08_build_agp.py — constroi os 9 pseudocromossomos por sintenia
# v2: orientacao sintenica sobrescreve a derivada do bloco quando n >= ORI_MIN_N
import pandas as pd, numpy as np

AGP_IN	  = "/home/thiagomafra/projetos/asf/capixaba/montagem/hic_scaffold/haphic_run/hifiasm9_correctedV2/04.build_out/01.cluster/corrected_asm.fa"
ATT       = "contig_atribuicao.tsv"
GAP       = 100          # tamanho do gap, convencao HapHiC
TERM_CUT  = 5_000_000    # blocos terminais sem BUSCO acima disso -> nao-colocado
MIN_N     = 5            # BUSCOs minimos para ancorar um contig
ORI_MIN_N = 15           # BUSCOs minimos para a orientacao sintenica prevalecer

# --- ler AGP (so componentes W) ---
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
att = att[att.n >= MIN_N].set_index("contig")   # descarta ancoras fracas

def anc(cid):
    return att.loc[cid] if cid in att.index else None

# --- decompor cada objeto em blocos monotonicos ---
def blocos(rws):
    out, cur, ch_cur, last, sinal = [], [], None, None, None
    for r in rws:
        a = anc(r["cid"])
        if a is not None:
            novo = ch_cur is not None and a.chr_ref != ch_cur
            if not novo and last is not None:
                s = 1 if a.pos_med_ref > last else -1
                if sinal is not None and s != sinal: novo = True
                sinal = s
            if novo:
                out.append((cur, ch_cur)); cur, sinal = [], None
            cur.append(r); ch_cur, last = a.chr_ref, a.pos_med_ref
        else:
            cur.append(r)
    out.append((cur, ch_cur))
    return [(c, ch) for c, ch in out if c]

FLIP = {"+":"-", "-":"+", "?":"?", "na":"?", "0":"?"}
por_chr, unplaced, relatorio, corrigidos = {}, [], [], []

for obj, sub in agp.groupby("obj"):
    for bl, ch in blocos(sub.to_dict("records")):
        if ch is None:
            unplaced.extend(bl); continue
        ancs = [(r, anc(r["cid"])) for r in bl if anc(r["cid"]) is not None]
        # direcao do bloco em relacao a referencia
        if len(ancs) >= 2:
            r_dir = np.corrcoef([r["obeg"] for r,_ in ancs],
                                [a.pos_med_ref for _,a in ancs])[0,1]
        else:
            r_dir = 1.0 if ancs[0][1].ori == ancs[0][0]["ori"] else -1.0
        if r_dir < 0:
            bl = [dict(r, ori=FLIP.get(r["ori"], "?")) for r in reversed(bl)]

        # --- PATCH: orientacao sintenica prevalece para ancoras robustas ---
        novo_bl = []
        for r in bl:
            a = anc(r["cid"])
            if a is not None and a.n >= ORI_MIN_N and a.ori != r["ori"]:
                corrigidos.append(f"  CORRIGIDO {r['cid']}: {r['ori']} -> {a.ori} (n={a.n})")
                r = dict(r, ori=a.ori)
            novo_bl.append(r)
        bl = novo_bl

        med = np.median([a.pos_med_ref for _, a in ancs])
        por_chr.setdefault(ch, []).append((med, bl, obj))
        # checagem residual: divergencias que sobraram (n < ORI_MIN_N)
        for r in bl:
            a = anc(r["cid"])
            if a is not None and a.ori != r["ori"]:
                relatorio.append(f"  DIVERGENCIA orientacao {r['cid']}: "
                                 f"AGP-derivada={r['ori']} sintenia={a.ori} (n={a.n})")

# --- montar cromossomos, ordenando blocos pela posicao sintenica ---
NOMES = {f"Mquad_scaffold_{i}": f"Chr{i:02d}" for i in range(1, 10)}
saida, resumo = [], []

for ch in sorted(por_chr, key=lambda x: int(x.split("_")[-1])):
    peças = sorted(por_chr[ch], key=lambda x: x[0])
    seq = [r for _, bl, _ in peças for r in bl]

    # aparar corridas terminais sem BUSCO acima do corte
    idx = [i for i, r in enumerate(seq) if anc(r["cid"]) is not None]
    ini, fim = idx[0], idx[-1]
    cab, cau = seq[:ini], seq[fim+1:]
    cortado = 0
    if sum(r["ln"] for r in cab) > TERM_CUT:
        unplaced.extend(cab); cortado += sum(r["ln"] for r in cab); seq = seq[ini:]
        fim -= ini
    if sum(r["ln"] for r in cau) > TERM_CUT:
        unplaced.extend(cau); cortado += sum(r["ln"] for r in cau); seq = seq[:fim+1]

    nome, pos, i = NOMES[ch], 1, 0
    for k, r in enumerate(seq):
        if k:
            saida.append(f"{nome}\t{pos}\t{pos+GAP-1}\t{i+1}\tU\t{GAP}\tscaffold\tyes\tproximity_ligation")
            pos += GAP; i += 1
        saida.append(f"{nome}\t{pos}\t{pos+r['ln']-1}\t{i+1}\tW\t{r['cid']}\t{r['cbeg']}\t{r['cend']}\t{r['ori']}")
        pos += r["ln"]; i += 1
    resumo.append((nome, ch, len(seq), (pos-1)/1e6, cortado/1e6))

# --- nao-colocados ---
for j, r in enumerate(unplaced, 1):
    saida.append(f"unplaced_{j:05d}\t1\t{r['ln']}\t1\tW\t{r['cid']}\t{r['cbeg']}\t{r['cend']}\t{r['ori']}")

open("mcap_curated.agp", "w").write("\n".join(saida) + "\n")

print(f"{'cromossomo':12s} {'referencia':22s} {'contigs':>8s} {'Mb':>8s} {'aparado Mb':>11s}")
for n, ch, k, mb, ct in resumo:
    print(f"{n:12s} {ch:22s} {k:8d} {mb:8.2f} {ct:11.2f}")
tot = sum(x[3] for x in resumo)
up  = sum(r["ln"] for r in unplaced)/1e6
print(f"\nancorado: {tot:.1f} Mb em 9 cromossomos")
print(f"nao-colocado: {up:.1f} Mb em {len(unplaced)} pecas")
print(f"total: {tot+up:.1f} Mb  (esperado 1361.84)")

if corrigidos:
    print(f"\n{len(corrigidos)} orientacoes corrigidas pela sintenia (n >= {ORI_MIN_N}):")
    print("\n".join(corrigidos))
if relatorio:
    print(f"\n{len(relatorio)} divergencias residuais (n < {ORI_MIN_N}, mantida a do bloco):")
    print("\n".join(relatorio[:20]))
else:
    print("\nnenhuma divergencia residual")
