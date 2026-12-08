#!/usr/bin/env python3
"""Recalcula as estatísticas do projeto sem o contig mitocondrial ptg002539l_1.

Cada métrica é recalculada na montagem atual (para conferir contra o valor já
registrado no projeto) e na montagem sem o contig. Nenhum arquivo existente é
alterado. Saídas em contaminacao/montagem_sem_mito/estatisticas/.
Uso: python3 -I -B 10_estatisticas_sem_mito.py
"""
import gzip
import json
import math
import os
import re
import sys
from collections import defaultdict

P = os.path.abspath(os.path.dirname(os.path.abspath(__file__)) + "/../..")
E = f"{P}/contaminacao/montagem_sem_mito/estatisticas"
R = f"{P}/anotacao/repeats/Mcapixaba_repeat_annotation"
N = f"{P}/anotacao/repeats/numt_revisao"
Q = f"{P}/paqman_run/paqman_output_run1"
ALVO = "ptg002539l_1"
sys.path.insert(0, f"{N}/scripts")
from lib_intervalos import (MITO_FAMS, group, intersect, read_bed, read_rm_out,  # noqa: E402
                            subtract, total, union)

linhas = []


def reg(grupo, metrica, registrado, atual, novo, casas=0, fonte="", nota=""):
    """registrado = valor já escrito no projeto (None se não houver)."""
    def f(v):
        if v is None:
            return "-"
        return f"{v:.{casas}f}" if isinstance(v, float) else str(v)
    confere = "-" if registrado is None else ("sim" if f(registrado) == f(atual) else "NÃO")
    muda = "sim" if f(atual) != f(novo) else "não"
    dif = "-"
    if isinstance(atual, (int, float)) and isinstance(novo, (int, float)):
        dif = f"{novo - atual:+.{casas}f}" if casas else f"{novo - atual:+d}"
    linhas.append([grupo, metrica, f(registrado), f(atual), f(novo), dif, muda, confere, fonte, nota])


def ler(caminho):
    with open(caminho) as fh:
        return fh.read()


def fasta(caminho):
    nome, partes = None, []
    with open(caminho) as fh:
        for linha in fh:
            if linha.startswith(">"):
                if nome:
                    yield nome, "".join(partes)
                nome, partes = linha[1:].split()[0], []
            else:
                partes.append(linha.strip())
    yield nome, "".join(partes)


# ---------------- 1. montagem ----------------
seqs, contigs, corridas = {}, {}, []
for nome, s in fasta(f"{P}/sintenia/vs_mquadri/mcap_final_sorted.fa"):
    u = s.upper()
    seqs[nome] = (len(s), u.count("G") + u.count("C"), u.count("N"))
    contigs[nome] = [(len(p), p.count("G") + p.count("C")) for p in re.split("N+", u) if p]
    corridas += [(nome, len(m)) for m in re.findall("N+", u)]


def nx(comps, x):
    alvo, soma = sum(comps) * x / 100, 0
    for i, c in enumerate(sorted(comps, reverse=True), 1):
        soma += c
        if soma >= alvo:
            return c, i


def montagem(fora):
    s = [v for k, v in seqs.items() if k not in fora]
    c = [x for k, v in contigs.items() if k not in fora for x in v]
    n = [v for k, v in corridas if k not in fora]
    L, C = [v[0] for v in s], [v[0] for v in c]
    span, cspan = sum(L), sum(C)
    m = {"seq_num": len(L), "seq_span": span, "seq_min": min(L), "seq_media": span // len(L),
         "seq_max": max(L), "seq_N50": nx(L, 50)[0], "seq_L50": nx(L, 50)[1],
         "seq_N90": nx(L, 90)[0], "seq_L90": nx(L, 90)[1],
         "ctg_num": len(C), "ctg_span": cspan, "ctg_min": min(C), "ctg_media": cspan // len(C),
         "ctg_max": max(C), "ctg_N50": nx(C, 50)[0], "ctg_L50": nx(C, 50)[1],
         "ctg_N90": nx(C, 90)[0], "ctg_L90": nx(C, 90)[1],
         "ctg_auN": sum(x * x for x in C) / cspan,
         "GC_pct": 100 * sum(v[1] for v in c) / cspan,
         "N_corridas": len(n), "N_bp": sum(n),
         "unplaced_num": sum(1 for k in seqs if k not in fora and not k.startswith("Chr")),
         "unplaced_span": sum(v[0] for k, v in seqs.items() if k not in fora and not k.startswith("Chr")),
         "chr_span": sum(v[0] for k, v in seqs.items() if k.startswith("Chr"))}
    for t in (0, 1000, 5000, 10000, 25000, 50000):
        m[f"quast_ctg_ge{t}"] = sum(x >= t for x in C)
        m[f"quast_len_ge{t}"] = sum(x for x in C if x >= t)
    return m


A, B = montagem(set()), montagem({ALVO})
st = ler(f"{P}/sintenia/vs_mquadri/stats.txt").split("For contigs")
pub = {}
for pref, bloco in (("seq", st[0]), ("ctg", st[1].split("For runs")[0])):
    d = dict(re.findall(r"^(\w+)\t(\S+)$", bloco, re.M))
    pub.update({f"{pref}_num": int(d["Num"]), f"{pref}_span": int(d["Span"]),
                f"{pref}_min": int(d["Min"]), f"{pref}_media": int(d["Mean"]),
                f"{pref}_N50": int(d["N50"]), f"{pref}_L50": int(d["NumN50"]),
                f"{pref}_max": int(d["LongestScaffold" if pref == "seq" else "LongestContig"])
                if ("LongestScaffold" if pref == "seq" else "LongestContig") in d else None})
d = dict(re.findall(r"^(\w+)\t(\S+)$", st[1].split("For runs")[1], re.M))
pub.update({"N_corridas": int(d["Num"]), "N_bp": int(d["Span"])})
quast = dict(l.split("\t") for l in ler(f"{Q}/quast/report.tsv").splitlines())
pub.update({"ctg_N90": int(quast["N90"]), "ctg_L90": int(quast["L90"]),
            "ctg_auN": float(quast["auN"]), "GC_pct": float(quast["GC (%)"])})
for t in (0, 1000, 5000, 10000, 25000, 50000):
    pub[f"quast_ctg_ge{t}"] = int(quast[f"# contigs (>= {t} bp)"])
    pub[f"quast_len_ge{t}"] = int(quast[f"Total length (>= {t} bp)"])
portal = json.load(open(f"{P}/portal_mcapixaba_final/data/stats.json"))
pa = portal["assembly"]
pub.update({"unplaced_num": pa["n_unplaced"], "unplaced_span": pa["unplaced_span_bp"],
            "chr_span": pa["chr_span_bp"], "seq_max": pa["largest"]})
for k in A:
    casas = 1 if k == "ctg_auN" else 2 if k == "GC_pct" else 0
    reg("montagem", k, pub.get(k), A[k], B[k], casas, "stats.txt / QUAST / portal")

# ---------------- 2. qualidade (paqman) ----------------
def qv(fora):
    e = t = 0
    with open(f"{Q}/capixaba.merqury.mcap_final_sorted.qv") as fh:
        for l in fh:
            c = l.split("\t")
            if c[0].rsplit("_contig", 1)[0] not in fora:
                e, t = e + int(c[1]), t + int(c[2])
    return e, t, -10 * math.log10(1 - (1 - e / t) ** (1 / 18))


q = ler(f"{Q}/merqury/capixaba.merqury.qv").split()
(e0, t0, v0), (e1, t1, v1) = qv(set()), qv({ALVO})
reg("Merqury", "kmers_erro", int(q[1]), e0, e1, fonte="qv por sequência")
reg("Merqury", "kmers_total", int(q[2]), t0, t1, fonte="qv por sequência")
reg("Merqury", "QV", float(q[3]), v0, v1, 4, "qv por sequência")
c = ler(f"{Q}/merqury/capixaba.merqury.completeness.stats").split()
achados, solidos = int(c[2]), int(c[3])
excl = int(dict(l.split("\t") for l in ler(f"{E}/kmers_contig_removido.tsv").splitlines())
           ["kmers_exclusivos_do_contig"])
reg("Merqury", "completude_pct (limite inferior)", float(c[4]), 100 * achados / solidos,
    100 * (achados - excl) / solidos, 4, "meryl k=18",
    f"{excl} k-mers só existem no contig; queda máxima se todos forem sólidos nas leituras")

for rot, cam in (("BUSCO genoma (paqman)", f"{Q}/busco/run_hymenoptera_odb12"),
                 ("BUSCO genoma (busco_final)", f"{P}/sintenia/vs_mquadri/busco_final/run_hymenoptera_odb12")):
    no_alvo = sum(ALVO in l for l in open(f"{cam}/full_table.tsv"))
    assert no_alvo == 0, (rot, no_alvo)
    txt = ler(f"{cam}/short_summary.txt")
    for chave, nome in (("C", "Complete BUSCOs"), ("S", "Complete and single-copy"),
                        ("D", "Complete and duplicated"), ("F", "Fragmented"), ("M", "Missing")):
        v = int(re.search(rf"(\d+)\s+{nome}", txt).group(1))
        reg(rot, chave, v, v, v, fonte="full_table.tsv", nota="nenhum BUSCO no contig; não reexecutado")

tel = [l.rstrip("\n").split("\t") for l in open(f"{Q}/telomerality/telomeres.classification.tsv")]
n_tel = sum(r[4] == "telomeric" for r in tel)
n_alvo = [r for r in tel if r[0].startswith(ALVO)]
assert all(r[4] == "absent" for r in n_alvo)
resumo = [l.split("\t") for l in ler(f"{Q}/summary_stats.tsv").splitlines()]
resumo = dict(zip(*resumo))
reg("telômeros", "pontas_teloméricas", int(resumo["telomeric_ends"]), n_tel, n_tel, fonte="paqman")
reg("telômeros", "pct_paqman", float(resumo["telomeric_ends(%)"]), 100 * n_tel / len(tel),
    100 * n_tel / (len(tel) - len(n_alvo)), 4, "paqman",
    "o paqman divide pelo número de linhas, incluindo o cabeçalho")
reg("telômeros", "pct_sobre_pontas", None, 100 * n_tel / (len(tel) - 1),
    100 * n_tel / (len(tel) - 1 - len(n_alvo)), 4, "recalculado")


def cobertura(fora):
    v, cab = [], 0
    with open(f"{Q}/coverage/capixaba.30kbwindow_10kbsliding.minimap.coverage_normalised.tsv") as fh:
        for l in fh:
            c = l.split()
            if c[0] == "contig":
                cab += 1
            elif c[0].rsplit("_contig", 1)[0] not in fora:
                v.append(float(c[4]))
    # como no paqman.sh: o cabeçalho entra no desvio-padrão como 0 e conta como desvio
    todos = v + [0.0] * cab
    m = sum(todos) / len(todos)
    sd = math.sqrt(sum(x * x for x in todos) / len(todos) - m * m)
    fora_2sd = sum(x > 1 + 2 * sd or x < 1 - 2 * sd for x in v) + cab
    return 100 * (1 - fora_2sd / len(todos)), sd


(cv0, sd0), (cv1, sd1) = cobertura(set()), cobertura({ALVO})
reg("cobertura", "janelas_normais_pct", float(resumo["coverage_normal(%)"]), cv0, cv1, 4,
    "paqman, janelas de 30 kb",
    f"faixa normal = 1 +/- 2 DP; sem o contig de ~500x o DP cai de {sd0:.4f} para {sd1:.4f}")
for k, col in (("R-AQI", "CRAQ_R-AQI"), ("S-AQI", "CRAQ_S-AQI")):
    v = float(resumo[col])
    reg("CRAQ", k, v, v, v, 4, "paqman",
        "média genômica só usa contigs >= 1 Mb (padrão -m); não reexecutado")

# ---------------- 3. repetições ----------------
fai = {k: v[0] for k, v in seqs.items()}
G0 = sum(fai.values())
G1 = G0 - fai[ALVO]


def tbl_classe(k):
    if k.split("/")[0] in ("SINE", "LINE", "LTR"):
        return "Retroelements"
    if k.split("/")[0] == "DNA":
        return "DNA transposons"
    if k.split("/")[0] == "RC":
        return "Rolling-circles"
    return {"Unknown": "Unclassified", "Simple_repeat": "Simple repeats",
            "Low_complexity": "Low complexity"}.get(
        k, "Satellites" if k.startswith("Satellite") else
        "Small RNA" if re.search("RNA", k) else "outros")


def ocupado(linhas_out):
    """bp por categoria; base sobreposta fica com a anotação que começa antes."""
    por = defaultdict(list)
    for r in linhas_out:
        por[r[0]].append(r)
    bp, alvo = defaultdict(int), defaultdict(int)
    for s, lst in por.items():
        fim = 0
        for _, a, b, _, k in sorted(lst, key=lambda r: (r[1], r[2])):
            n = b - max(a, fim)
            if n > 0:
                cat = tbl_classe(k)
                bp[cat] += n
                if s == ALVO:
                    alvo[cat] += n
                fim = b
    return bp, alvo


def ler_tbl(caminho):
    d = {}
    for l in open(caminho):
        m = re.match(r"\s*([A-Za-z][A-Za-z -]*?):?\s+(?:\d+\*?\s+)?(\d+) bp", l)
        if m:
            d.setdefault(m.group(1).strip(), int(m.group(2)))
    return d


sat = read_rm_out(f"{R}/Mcapixaba.satellites.out")
inter = read_rm_out(f"{R}/Mcapixaba.interspersed.out")
passos = {}
for rot, rows, arq, cats in (
        ("1a rodada", sat, "Mcapixaba.satellites.tbl", ["Satellites", "Simple repeats", "Low complexity"]),
        ("2a rodada", inter, "Mcapixaba.interspersed.tbl",
         ["Retroelements", "DNA transposons", "Rolling-circles", "Unclassified", "Small RNA",
          "Simple repeats", "Low complexity"])):
    t = ler_tbl(f"{R}/{arq}")
    bp, alvo = ocupado(rows)
    passos[rot] = (t, alvo)
    for cat in cats:
        # o valor novo parte do .tbl e desconta o que é do contig
        reg(f"RepeatMasker {rot} (bp)", cat, t[cat], t[cat], t[cat] - alvo[cat], fonte=arq,
            nota=f"soma própria do .out no genoma: {bp[cat]} (diferença {bp[cat] - t[cat]:+d} do .tbl)")
        reg(f"RepeatMasker {rot} (%)", cat, None, 100 * t[cat] / G0, 100 * (t[cat] - alvo[cat]) / G1, 2, arq)

def elementos(caminho):
    ids, no_alvo = defaultdict(set), defaultdict(set)
    with open(caminho) as fh:
        for l in fh:
            c = l.split()
            if len(c) >= 15 and c[0].isdigit():
                cat = tbl_classe(c[10])
                ids[cat].add(c[14])
                if c[4] == ALVO:
                    no_alvo[cat].add(c[14])
    return ids, no_alvo


for rot, arq in (("1a rodada", "Mcapixaba.satellites"), ("2a rodada", "Mcapixaba.interspersed")):
    ids, no_alvo = elementos(f"{R}/{arq}.out")
    contagem = {}
    for l in open(f"{R}/{arq}.tbl"):
        m = re.match(r"\s*([A-Za-z][A-Za-z -]*?):?\s+(\d+)\*?\s+\d+ bp", l)
        if m:
            contagem.setdefault(m.group(1).strip(), int(m.group(2)))
    for cat in sorted(no_alvo):
        t = contagem[cat]
        reg(f"RepeatMasker {rot} (elementos)", cat, t, t, t - len(no_alvo[cat]), fonte=f"{arq}.tbl/.out",
            nota=f"IDs únicos no .out do genoma: {len(ids[cat])}")


masc0 = masc_alvo = 0
for nome, s in fasta(f"{R}/Mcapixaba.repeatmasked.final.fasta"):
    n = sum(map(str.islower, s))
    masc0 += n
    if nome == ALVO:
        masc_alvo = n
masc1 = masc0 - masc_alvo

gz = {"McapSat01": "satellites/Mcapixaba_McapSat01", "McapSat02": "satellites/Mcapixaba_McapSat02",
      "interspersed": "repeats/Mcapixaba_interspersed_repeats", "simple": "repeats/Mcapixaba_simple_repeats"}
portal_novo = {}
for chave, base in gz.items():
    rows = []
    with gzip.open(f"{P}/portal_mcapixaba_final/jbrowse/tracks/{base}.sorted.gff3.gz", "rt") as fh:
        for l in fh:
            c = l.split("\t")
            if len(c) > 4 and not l.startswith("#"):
                rows.append((c[0], int(c[3]) - 1, int(c[4])))
    d = group(rows)
    nomes = [x for x in (ALVO, "unplaced_02010") if x in d]
    assert nomes or chave.startswith("McapSat"), f"contig não encontrado na trilha {chave}"
    a = total(d)
    b = a - sum(total({x: d[x]}) for x in nomes)
    pr = portal["repeats"][chave]
    reg("portal repetições", f"{chave}_bp", pr["bp"], a, b, fonte="trilha do JBrowse")
    reg("portal repetições", f"{chave}_pct", pr["pct"], 100 * a / G0, 100 * b / G1, 2, "trilha do JBrowse")

# ---------------- 4. Tabela 2 do manuscrito e relatório NUMT ----------------
RECL = read_bed(f"{R}/trf_satellite_validation_final/13_reclassificacao_exata/reclassificar.merged.bed")
assert ALVO not in RECL
T15 = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1:]
       for l in open(f"{N}/03_tabelas/T15_Tabela2_antes_depois.tsv")}
(t1, a1), (t2, a2) = passos["1a rodada"], passos["2a rodada"]
recl = 20103215
NUMT = read_bed(f"{N}/01_busca/numt_categoria_manuscrito.bed")
numt0 = total(NUMT)
numt_alvo = total({ALVO: NUMT[ALVO]})
cats = ("Retroelements", "DNA transposons", "Unclassified")
valores = {
    "Satellite array space": (t1["Satellites"] + recl, a1["Satellites"]),
    "Interspersed repeats": (sum(t2[k] for k in cats) - recl, sum(a2[k] for k in cats)),
    "- retroelements": (t2["Retroelements"], a2["Retroelements"]),
    "- DNA transposons": (t2["DNA transposons"], a2["DNA transposons"]),
    "- unclassified": (t2["Unclassified"] - recl, a2["Unclassified"]),
    "Simple repeats and low complexity": (
        sum(t[k] for t in (t1, t2) for k in ("Simple repeats", "Low complexity")),
        sum(a[k] for a in (a1, a2) for k in ("Simple repeats", "Low complexity"))),
    "Total masked": (masc0, masc_alvo),
    "Unmasked": (G0 - masc0, fai[ALVO] - masc_alvo),
}
for nome, (v, d) in valores.items():
    reg("Tabela 2 publicada (bp)", nome, int(T15[nome][0]), v, v - d)
    reg("Tabela 2 publicada (%)", nome, float(T15[nome][1]), 100 * v / G0, 100 * (v - d) / G1, 2)
corr = dict(valores)
corr["Mitochondrial-derived (NUMT) sequence"] = (numt0, numt_alvo)
for k in ("Interspersed repeats", "- unclassified"):
    corr[k] = (valores[k][0] - numt0, valores[k][1] - numt_alvo)
for nome in ("Mitochondrial-derived (NUMT) sequence", "Interspersed repeats", "- unclassified",
             "- DNA transposons"):
    v, d = corr[nome]
    reg("Tabela 2 proposta com NUMT (bp)", nome, int(T15[nome][2]), v, v - d)
    reg("Tabela 2 proposta com NUMT (%)", nome, float(T15[nome][3]), 100 * v / G0, 100 * (v - d) / G1, 2)

SATU = union(group(sat, lambda r: r[4].startswith("Satellite")))
assert ALVO not in SATU
MITO = read_bed(f"{N}/01_busca/mito_regioes.bed")
F5 = group(inter, lambda r: r[3] in MITO_FAMS)
m0 = total(MITO)
m_alvo = total({ALVO: MITO[ALVO]})
reg("NUMT / mtDNA", "similar_ao_mtDNA_bp", 47831546, m0, m0 - m_alvo, fonte="mito_regioes.bed",
    nota="na montagem nova tudo o que resta é cópia nuclear ou candidato a cópia nuclear")
reg("NUMT / mtDNA", "similar_ao_mtDNA_pct", 3.50, 100 * m0 / G0, 100 * (m0 - m_alvo) / G1, 2)
un = sum(total({k: v}) for k, v in MITO.items() if not k.startswith("Chr"))
reg("NUMT / mtDNA", "similar_ao_mtDNA_nao_ancorado_Mb", 33.36, un / 1e6, (un - m_alvo) / 1e6, 2)
reg("NUMT / mtDNA", "sequencias_com_mtDNA", 1170, len(MITO), len(MITO) - 1)
f5, f5a = total(F5), total({ALVO: F5.get(ALVO, [])})
reg("NUMT / mtDNA", "pegada_7_familias_bp", 46411700, f5, f5 - f5a)
reg("NUMT / mtDNA", "pegada_7_familias_pct", 3.39, 100 * f5 / G0, 100 * (f5 - f5a) / G1, 2)

# denominadores (T16): interspersos / compartimento não satélite
alvo_nao_mascarado = fai[ALVO] - sum(a1.values())
int0, int_alvo = valores["Interspersed repeats"]
nonsat0, comp_sat0 = 331347809, G0 - valores["Satellite array space"][0]
for rot, v, d, den, dden, publicado in (
        ("publicado", int0, int_alvo, nonsat0, alvo_nao_mascarado, 32.23),
        ("A) NUMT fora; denominador publicado", int0 - numt0, int_alvo - numt_alvo, nonsat0,
         alvo_nao_mascarado, 18.23),
        ("C) montagem - espaço satélite", int0, int_alvo, comp_sat0, fai[ALVO], 30.85),
        ("D) como C, NUMT fora", int0 - numt0, int_alvo - numt_alvo, comp_sat0, fai[ALVO], 17.45)):
    reg("interspersos no não satélite (%)", rot, publicado, 100 * v / den, 100 * (v - d) / (den - dden), 2,
        "T16", f"denominador {den} -> {den - dden}")
reg("interspersos no não satélite", "denominador_publicado_bp", nonsat0, nonsat0,
    nonsat0 - alvo_nao_mascarado, nota="bases não N do FASTA com a 1a rodada mascarada")

# Tabela S3 (classes da 2a rodada)
T18 = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1:]
       for l in open(f"{N}/03_tabelas/T18_TabelaS3_classes.tsv")}
for k in sorted({r[4] for r in inter if r[0] == ALVO}):
    d = group(inter, lambda r: r[4] == k)
    a = total(d)
    al = total({ALVO: d[ALVO]})
    ri = total(intersect(d, RECL))
    rm = total(intersect(d, NUMT)) if k == "Unknown" else 0
    rm_al = total(intersect({ALVO: d[ALVO]}, NUMT)) if k == "Unknown" else 0
    reg("Tabela S3 antes (bp)", k, int(T18[k][0]), a, a - al)
    reg("Tabela S3 depois (bp)", k, int(T18[k][3]), a - ri - rm, a - ri - rm - (al - rm_al))
reg("Tabela S3 NUMT (bp)", "Unknown", int(T18["Unknown"][2]), numt0, numt0 - numt_alvo)

# por pseudocromossomo / não ancorados e densidade gênica (T19, T22)
nc = [k for k in fai if not k.startswith("Chr")]
L = sum(fai[k] for k in nc)
s = sum(total({k: SATU.get(k, [])}) for k in nc)
m = sum(total({k: NUMT.get(k, [])}) for k in nc)
for nome, publicado, v, w, casas in (
        ("comprimento", 873302340, L, L - fai[ALVO], 0),
        ("satelite_pct", 91.88, 100 * s / L, 100 * s / (L - fai[ALVO]), 2),
        ("backbone_nao_satelite_bp", 70901882, L - s, L - s - fai[ALVO], 0),
        ("NUMT_bp", 32228503, m, m - numt_alvo, 0),
        ("NUMT_pct", 3.69, 100 * m / L, 100 * (m - numt_alvo) / (L - fai[ALVO]), 2),
        ("backbone_sem_NUMT_bp", 38673379, L - s - m, L - s - m - (fai[ALVO] - numt_alvo), 0)):
    reg("T19 não ancorados", nome, publicado, v, w, casas)
comp0 = G0 - total(SATU)
comp1 = comp0 - fai[ALVO]
m_in = total(subtract(NUMT, SATU))
genes = 10592
reg("densidade gênica", "compartimento_nao_satelite_bp", 366284726, comp0, comp1, fonte="T22")
reg("densidade gênica", "genes_por_Mb", 28.9, genes / comp0 * 1e6, genes / comp1 * 1e6, 1, "T22",
    "nenhum gene no contig")
reg("densidade gênica", "compartimento_sem_NUMT_bp", 319885441, comp0 - m_in,
    comp1 - (m_in - numt_alvo), fonte="T22")
reg("densidade gênica", "genes_por_Mb_sem_NUMT", 33.1, genes / (comp0 - m_in) * 1e6,
    genes / (comp1 - (m_in - numt_alvo)) * 1e6, 1, "T22")

# ---------------- saídas ----------------
cab = ["grupo", "metrica", "registrado", "recalculado_atual", "sem_mitocondria", "diferenca",
       "muda", "recalculo_confere", "fonte", "nota"]
with open(f"{E}/estatisticas_antes_depois.tsv", "w") as fh:
    fh.write("\t".join(cab) + "\n")
    fh.writelines("\t".join(l) + "\n" for l in linhas)

portal_novo = json.loads(json.dumps(portal))
p = portal_novo["assembly"]
p.update({"total_bp": B["seq_span"], "n_seqs": B["seq_num"], "n_unplaced": B["unplaced_num"],
          "unplaced_span_bp": B["unplaced_span"], "scaffold_n50": B["seq_N50"],
          "largest": B["seq_max"], "smallest": B["seq_min"]})
for l in linhas:
    if l[0] == "portal repetições":
        chave, campo = l[1].rsplit("_", 1)
        portal_novo["repeats"][chave][campo] = float(l[4]) if campo == "pct" else int(l[4])
with open(f"{E}/portal_stats.sem_mito.json", "w") as fh:
    json.dump(portal_novo, fh, indent=1)

print(f"métricas: {len(linhas)}; mudam: {sum(l[6] == 'sim' for l in linhas)}; "
      f"recálculo diverge do registrado: {sum(l[7] == 'NÃO' for l in linhas)}")
print("\t".join(cab[:8]))
for l in linhas:
    if l[6] == "sim" or l[7] == "NÃO":
        print("\t".join(l[:8]))
print("--- notas de conferência do .tbl")
for l in linhas:
    if l[0].startswith("RepeatMasker") and l[9]:
        print(l[0], l[1], l[9], "| contig:", l[5])
