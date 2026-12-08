"""Comparação gene a gene e da região codificadora inteira:
mitogenoma novo x curado antigo x M. scutellaris (KP202303).
Uso: 07_comparar.py novo.gb curado.gb KP202303.gb saida_prefixo
identidade = 100 * (1 - distância de edição / maior comprimento)."""
import re
import sys
import edlib
from Bio import SeqIO

CANON = {"nad1": "nad1", "nd1": "nad1", "nad2": "nad2", "nd2": "nad2", "nad3": "nad3", "nd3": "nad3",
         "nad4": "nad4", "nd4": "nad4", "nad4l": "nad4L", "nd4l": "nad4L", "nad5": "nad5", "nd5": "nad5",
         "nad6": "nad6", "nd6": "nad6", "cox1": "cox1", "cox2": "cox2", "cox3": "cox3", "atp6": "atp6",
         "atp8": "atp8", "cytb": "cytb", "cob": "cytb", "rrnl": "rrnL", "rrns": "rrnS",
         "16s ribosomal rna": "rrnL", "12s ribosomal rna": "rrnS",
         "l-rrna": "rrnL", "s-rrna": "rrnS"}
UM = dict(zip("Ala Arg Asn Asp Cys Gln Glu Gly His Ile Leu Lys Met Phe Pro Ser Thr Trp Tyr Val".split(), "ARNDCQEGHILKMFPSTWYV"))
RC = str.maketrans("ACGT", "TGCA")

def ident(a, b):
    return 100 * (1 - edlib.align(a, b, mode="NW", task="distance")["editDistance"] / max(len(a), len(b)))

def genes(path, molde=None):
    r = SeqIO.read(path, "genbank")
    G = {}
    for f in r.features:
        if f.type not in ("CDS", "tRNA", "rRNA"):
            continue
        q = f.qualifiers
        s = str(f.extract(r.seq)).upper()
        nomes = q.get("gene", []) + q.get("product", [])
        if f.type == "tRNA" and molde is None:          # o novo já usa trnL1/trnL2/trnS1/trnS2
            n = q["gene"][0]
        elif f.type == "tRNA":
            aa = next(m.group(1) for n in nomes[::-1] for m in [re.search(r"(?:tRNA-|trn)([A-Z][a-z]{2})", n)] if m) \
                if any(re.search(r"(?:tRNA-|trn)[A-Z][a-z]{2}", n) for n in nomes) else None
            if aa:
                n = "trn" + UM[aa]
            else:
                n = next(x for x in nomes if x.startswith("trn"))
            if n[:4] in ("trnL", "trnS") and molde:      # L1/L2 e S1/S2 pela maior identidade
                n = max((k for k in molde if k.startswith(n[:4])), key=lambda k: ident(s, molde[k][1]))
        else:
            n = next((CANON[x.lower()] for x in nomes if x.lower() in CANON), None)
            if n is None:
                p = q["product"][0].lower()
                m = re.search(r"(nadh|cytochrome c oxidase|atp synthase).*?(4l|[1-6]|iii|ii|i|8)$", p)
                if p == "cytochrome b": n = "cytb"
                elif m: n = {"nadh": "nad", "cytochrome c oxidase": "cox", "atp synthase": "atp"}[m.group(1)] + \
                    {"4l": "4L", "i": "1", "ii": "2", "iii": "3"}.get(m.group(2), m.group(2))
                else: raise SystemExit(f"gene não reconhecido: {nomes}")
        assert n not in G, (path, n)
        G[n] = (f.type, s, f)
    return r, G

new = genes(sys.argv[1])
old, ref = (genes(p, new[1]) for p in sys.argv[2:4])

def prot(s):
    from Bio.Seq import Seq
    s = s + "A" * (-len(s) % 3)
    return "M" + str(Seq(s).translate(table=5))[1:].rstrip("*")

with open(sys.argv[4] + ".genes.tsv", "w") as o:
    print("gene tipo nt_novo nt_curado nt_Mscut id_nt_novo_x_curado id_nt_novo_x_Mscut id_nt_curado_x_Mscut aa_novo aa_curado aa_Mscut paradas_internas_curado id_aa_novo_x_curado id_aa_novo_x_Mscut".replace(" ", "\t"), file=o)
    for g in sorted(new[1], key=lambda k: int(new[1][k][2].location.start)):
        a, b, c = (x[1].get(g) for x in (new, old, ref))
        row = [g, a[0]] + [len(x[1]) if x else "-" for x in (a, b, c)]
        row += [f"{ident(x[1], y[1]):.2f}" if x and y else "-" for x, y in ((a, b), (a, c), (b, c))]
        if a[0] == "CDS":
            P = [prot(x[1]) if x else None for x in (a, b, c)]
            row += [len(p) if p else "-" for p in P] + [P[1].count("*") if P[1] else "-"]
            row += [f"{ident(P[0], p):.2f}" if p else "-" for p in P[1:]]
        else:
            row += ["-"] * 6
        print(*row, sep="\t", file=o)
    print("sem par no novo: curado", sorted(set(old[1]) - set(new[1])), "Mscut", sorted(set(ref[1]) - set(new[1])))
with open(sys.argv[4] + ".ordem.tsv", "w") as o:
    for nome, (r, G) in zip(("novo", "curado", "Mscutellaris"), (new, old, ref)):
        L = sorted(G.items(), key=lambda kv: int(kv[1][2].location.start))
        if G["cox1"][2].location.strand == -1:      # mesma orientação do novo
            L = L[::-1]; flip = -1
        else:
            flip = 1
        s = [("-" if v[2].location.strand * flip == -1 else "") + k for k, v in L]
        i = s.index("trnI") if "trnI" in s else 0
        print(nome, len(r.seq), " ".join(s[i:] + s[:i]), sep="\t", file=o)

# região codificadora inteira (do início de trnI ao fim de trnQ/rrnS no novo)
ns = str(new[0].seq).upper()
with open(sys.argv[4] + ".regiao_codificadora.txt", "w") as o:
    for nome, (r, G) in (("curado", old), ("Mscutellaris", ref)):
        t = str(r.seq).upper()
        if G["cox1"][2].location.strand == -1:
            t = t.translate(RC)[::-1]
        t = t + t
        q = ns[100:14855]                 # trnI .. fim de rrnS
        res = edlib.align(q, t, mode="HW", task="path")
        c = re.findall(r"(\d+)([=XID])", res["cigar"])
        x = sum(int(n) for n, op in c if op == "X"); ins = [int(n) for n, op in c if op in "ID"]
        m = sum(int(n) for n, op in c if op == "=")
        print(f"novo 101..14855 x {nome}: colunas={m+x+sum(ins)} identidade={100*m/(m+x+sum(ins)):.2f}% substituições={x} eventos_indel={len(ins)} pb_em_indel={sum(ins)}", file=o)
