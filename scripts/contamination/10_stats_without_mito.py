#!/usr/bin/env python3
"""Recomputes the project statistics without the mitochondrial contig ptg002539l_1.

Each metric is recomputed on the current assembly (to check it against the value already
recorded in the project) and on the assembly without the contig. No existing file is
modified. Outputs in contaminacao/montagem_sem_mito/estatisticas/.
Usage: python3 -I -B 10_stats_without_mito.py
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
TARGET = "ptg002539l_1"
sys.path.insert(0, f"{N}/scripts")
from lib_intervals import (MITO_FAMS, group, intersect, read_bed, read_rm_out,  # noqa: E402
                            subtract, total, union)

row_lines = []


def reg(group_name, metric_fn, recorded, current, new_one, decimals=0, source_name="", note_text=""):
    """recorded = value already written in the project (None if there is none)."""
    def f(v):
        if v is None:
            return "-"
        return f"{v:.{decimals}f}" if isinstance(v, float) else str(v)
    matches_ok = "-" if recorded is None else ("yes" if f(recorded) == f(current) else "NO")
    changed = "yes" if f(current) != f(new_one) else "no"
    delta = "-"
    if isinstance(current, (int, float)) and isinstance(new_one, (int, float)):
        delta = f"{new_one - current:+.{decimals}f}" if decimals else f"{new_one - current:+d}"
    row_lines.append([group_name, metric_fn, f(recorded), f(current), f(new_one), delta, changed, matches_ok, source_name, note_text])


def load_file(file_path):
    with open(file_path) as fh:
        return fh.read()


def fasta(file_path):
    nm, part_list = None, []
    with open(file_path) as fh:
        for row_line in fh:
            if row_line.startswith(">"):
                if nm:
                    yield nm, "".join(part_list)
                nm, part_list = row_line[1:].split()[0], []
            else:
                part_list.append(row_line.strip())
    yield nm, "".join(part_list)


# ---------------- 1. assembly ----------------
seqs, contigs, runs = {}, {}, []
for nm, s in fasta(f"{P}/sintenia/vs_mquadri/mcap_final_sorted.fa"):
    u = s.upper()
    seqs[nm] = (len(s), u.count("G") + u.count("C"), u.count("N"))
    contigs[nm] = [(len(p), p.count("G") + p.count("C")) for p in re.split("N+", u) if p]
    runs += [(nm, len(m)) for m in re.findall("N+", u)]


def nx(comps, x):
    target, total_sum = sum(comps) * x / 100, 0
    for i, c in enumerate(sorted(comps, reverse=True), 1):
        total_sum += c
        if total_sum >= target:
            return c, i


def assembly_name(outside):
    s = [v for k, v in seqs.items() if k not in outside]
    c = [x for k, v in contigs.items() if k not in outside for x in v]
    n = [v for k, v in runs if k not in outside]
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
         "N_runs": len(n), "N_bp": sum(n),
         "unplaced_num": sum(1 for k in seqs if k not in outside and not k.startswith("Chr")),
         "unplaced_span": sum(v[0] for k, v in seqs.items() if k not in outside and not k.startswith("Chr")),
         "chr_span": sum(v[0] for k, v in seqs.items() if k.startswith("Chr"))}
    for t in (0, 1000, 5000, 10000, 25000, 50000):
        m[f"quast_ctg_ge{t}"] = sum(x >= t for x in C)
        m[f"quast_len_ge{t}"] = sum(x for x in C if x >= t)
    return m


A, B = assembly_name(set()), assembly_name({TARGET})
st = load_file(f"{P}/sintenia/vs_mquadri/stats.txt").split("For contigs")
pub = {}
for pref, block_id in (("seq", st[0]), ("ctg", st[1].split("For runs")[0])):
    d = dict(re.findall(r"^(\w+)\t(\S+)$", block_id, re.M))
    pub.update({f"{pref}_num": int(d["Num"]), f"{pref}_span": int(d["Span"]),
                f"{pref}_min": int(d["Min"]), f"{pref}_media": int(d["Mean"]),
                f"{pref}_N50": int(d["N50"]), f"{pref}_L50": int(d["NumN50"]),
                f"{pref}_max": int(d["LongestScaffold" if pref == "seq" else "LongestContig"])
                if ("LongestScaffold" if pref == "seq" else "LongestContig") in d else None})
d = dict(re.findall(r"^(\w+)\t(\S+)$", st[1].split("For runs")[1], re.M))
pub.update({"N_runs": int(d["Num"]), "N_bp": int(d["Span"])})
quast = dict(l.split("\t") for l in load_file(f"{Q}/quast/report.tsv").splitlines())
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
    decimals = 1 if k == "ctg_auN" else 2 if k == "GC_pct" else 0
    reg("assembly", k, pub.get(k), A[k], B[k], decimals, "stats.txt / QUAST / portal")

# ---------------- 2. quality (paqman) ----------------
def qv(outside):
    e = t = 0
    with open(f"{Q}/capixaba.merqury.mcap_final_sorted.qv") as fh:
        for l in fh:
            c = l.split("\t")
            if c[0].rsplit("_contig", 1)[0] not in outside:
                e, t = e + int(c[1]), t + int(c[2])
    return e, t, -10 * math.log10(1 - (1 - e / t) ** (1 / 18))


q = load_file(f"{Q}/merqury/capixaba.merqury.qv").split()
(e0, t0, v0), (e1, t1, v1) = qv(set()), qv({TARGET})
reg("Merqury", "error_kmers", int(q[1]), e0, e1, source_name="per-sequence qv")
reg("Merqury", "total_kmers", int(q[2]), t0, t1, source_name="per-sequence qv")
reg("Merqury", "QV", float(q[3]), v0, v1, 4, "per-sequence qv")
c = load_file(f"{Q}/merqury/capixaba.merqury.completeness.stats").split()
findings, solid = int(c[2]), int(c[3])
excl = int(dict(l.split("\t") for l in load_file(f"{E}/kmers_contig_removido.tsv").splitlines())
           ["contig_unique_kmers"])
reg("Merqury", "completeness_pct (lower bound)", float(c[4]), 100 * findings / solid,
    100 * (findings - excl) / solid, 4, "meryl k=18",
    f"{excl} k-mers exist only in the contig; maximum drop if all are solid in the reads")

for rot, cam in (("BUSCO genome (paqman)", f"{Q}/busco/run_hymenoptera_odb12"),
                 ("BUSCO genome (busco_final)", f"{P}/sintenia/vs_mquadri/busco_final/run_hymenoptera_odb12")):
    in_target = sum(TARGET in l for l in open(f"{cam}/full_table.tsv"))
    assert in_target == 0, (rot, in_target)
    txt = load_file(f"{cam}/short_summary.txt")
    for key_name, nm in (("C", "Complete BUSCOs"), ("S", "Complete and single-copy"),
                        ("D", "Complete and duplicated"), ("F", "Fragmented"), ("M", "Missing")):
        v = int(re.search(rf"(\d+)\s+{nm}", txt).group(1))
        reg(rot, key_name, v, v, v, source_name="full_table.tsv", note_text="no BUSCO in the contig; not rerun")

tel = [l.rstrip("\n").split("\t") for l in open(f"{Q}/telomerality/telomeres.classification.tsv")]
n_tel = sum(r[4] == "telomeric" for r in tel)
n_target = [r for r in tel if r[0].startswith(TARGET)]
assert all(r[4] == "absent" for r in n_target)
summary_rows = [l.split("\t") for l in load_file(f"{Q}/summary_stats.tsv").splitlines()]
summary_rows = dict(zip(*summary_rows))
reg("telomeres", "telomeric_ends", int(summary_rows["telomeric_ends"]), n_tel, n_tel, source_name="paqman")
reg("telomeres", "pct_paqman", float(summary_rows["telomeric_ends(%)"]), 100 * n_tel / len(tel),
    100 * n_tel / (len(tel) - len(n_target)), 4, "paqman",
    "paqman divides by the number of lines, header included")
reg("telomeres", "pct_of_ends", None, 100 * n_tel / (len(tel) - 1),
    100 * n_tel / (len(tel) - 1 - len(n_target)), 4, "recomputed_value")


def coverage(outside):
    v, header_line = [], 0
    with open(f"{Q}/coverage/capixaba.30kbwindow_10kbsliding.minimap.coverage_normalised.tsv") as fh:
        for l in fh:
            c = l.split()
            if c[0] == "contig":
                header_line += 1
            elif c[0].rsplit("_contig", 1)[0] not in outside:
                v.append(float(c[4]))
    # as in paqman.sh: the header enters the standard deviation as 0 and counts as a deviation
    all_items = v + [0.0] * header_line
    m = sum(all_items) / len(all_items)
    sd = math.sqrt(sum(x * x for x in all_items) / len(all_items) - m * m)
    outside_2sd = sum(x > 1 + 2 * sd or x < 1 - 2 * sd for x in v) + header_line
    return 100 * (1 - outside_2sd / len(all_items)), sd


(cv0, sd0), (cv1, sd1) = coverage(set()), coverage({TARGET})
reg("coverage", "normal_windows_pct", float(summary_rows["coverage_normal(%)"]), cv0, cv1, 4,
    "paqman, 30 kb windows",
    f"normal range = 1 +/- 2 SD; without the ~500x contig the SD drops from {sd0:.4f} to {sd1:.4f}")
for k, col in (("R-AQI", "CRAQ_R-AQI"), ("S-AQI", "CRAQ_S-AQI")):
    v = float(summary_rows[col])
    reg("CRAQ", k, v, v, v, 4, "paqman",
        "genome mean uses only contigs >= 1 Mb (default -m); not rerun")

# ---------------- 3. repeats ----------------
fai = {k: v[0] for k, v in seqs.items()}
G0 = sum(fai.values())
G1 = G0 - fai[TARGET]


def tbl_class(k):
    if k.split("/")[0] in ("SINE", "LINE", "LTR"):
        return "Retroelements"
    if k.split("/")[0] == "DNA":
        return "DNA transposons"
    if k.split("/")[0] == "RC":
        return "Rolling-circles"
    return {"Unknown": "Unclassified", "Simple_repeat": "Simple repeats",
            "Low_complexity": "Low complexity"}.get(
        k, "Satellites" if k.startswith("Satellite") else
        "Small RNA" if re.search("RNA", k) else "other")


def occupied(out_lines):
    """bp per category; an overlapping base goes to the annotation that starts first."""
    per = defaultdict(list)
    for r in out_lines:
        per[r[0]].append(r)
    bp, target = defaultdict(int), defaultdict(int)
    for s, lst in per.items():
        end_pos = 0
        for _, a, b, _, k in sorted(lst, key=lambda r: (r[1], r[2])):
            n = b - max(a, end_pos)
            if n > 0:
                cat = tbl_class(k)
                bp[cat] += n
                if s == TARGET:
                    target[cat] += n
                end_pos = b
    return bp, target


def load_tbl(file_path):
    d = {}
    for l in open(file_path):
        m = re.match(r"\s*([A-Za-z][A-Za-z -]*?):?\s+(?:\d+\*?\s+)?(\d+) bp", l)
        if m:
            d.setdefault(m.group(1).strip(), int(m.group(2)))
    return d


sat = read_rm_out(f"{R}/Mcapixaba.satellites.out")
inter = read_rm_out(f"{R}/Mcapixaba.interspersed.out")
steps = {}
for rot, rows, path_name, cats in (
        ("round 1", sat, "Mcapixaba.satellites.tbl", ["Satellites", "Simple repeats", "Low complexity"]),
        ("round 2", inter, "Mcapixaba.interspersed.tbl",
         ["Retroelements", "DNA transposons", "Rolling-circles", "Unclassified", "Small RNA",
          "Simple repeats", "Low complexity"])):
    t = load_tbl(f"{R}/{path_name}")
    bp, target = occupied(rows)
    steps[rot] = (t, target)
    for cat in cats:
        # the new value starts from the .tbl and subtracts what belongs to the contig
        reg(f"RepeatMasker {rot} (bp)", cat, t[cat], t[cat], t[cat] - target[cat], source_name=path_name,
            note_text=f"own sum of the genome .out: {bp[cat]} (difference {bp[cat] - t[cat]:+d} from the .tbl)")
        reg(f"RepeatMasker {rot} (%)", cat, None, 100 * t[cat] / G0, 100 * (t[cat] - target[cat]) / G1, 2, path_name)

def elements(file_path):
    ids, in_target = defaultdict(set), defaultdict(set)
    with open(file_path) as fh:
        for l in fh:
            c = l.split()
            if len(c) >= 15 and c[0].isdigit():
                cat = tbl_class(c[10])
                ids[cat].add(c[14])
                if c[4] == TARGET:
                    in_target[cat].add(c[14])
    return ids, in_target


for rot, path_name in (("round 1", "Mcapixaba.satellites"), ("round 2", "Mcapixaba.interspersed")):
    ids, in_target = elements(f"{R}/{path_name}.out")
    tally = {}
    for l in open(f"{R}/{path_name}.tbl"):
        m = re.match(r"\s*([A-Za-z][A-Za-z -]*?):?\s+(\d+)\*?\s+\d+ bp", l)
        if m:
            tally.setdefault(m.group(1).strip(), int(m.group(2)))
    for cat in sorted(in_target):
        t = tally[cat]
        reg(f"RepeatMasker {rot} (elements)", cat, t, t, t - len(in_target[cat]), source_name=f"{path_name}.tbl/.out",
            note_text=f"unique IDs in the genome .out: {len(ids[cat])}")


mask0 = mask_target = 0
for nm, s in fasta(f"{R}/Mcapixaba.repeatmasked.final.fasta"):
    n = sum(map(str.islower, s))
    mask0 += n
    if nm == TARGET:
        mask_target = n
mask1 = mask0 - mask_target

gz = {"McapSat01": "satellites/Mcapixaba_McapSat01", "McapSat02": "satellites/Mcapixaba_McapSat02",
      "interspersed": "repeats/Mcapixaba_interspersed_repeats", "simple": "repeats/Mcapixaba_simple_repeats"}
portal_new = {}
for key_name, base in gz.items():
    rows = []
    with gzip.open(f"{P}/portal_mcapixaba_final/jbrowse/tracks/{base}.sorted.gff3.gz", "rt") as fh:
        for l in fh:
            c = l.split("\t")
            if len(c) > 4 and not l.startswith("#"):
                rows.append((c[0], int(c[3]) - 1, int(c[4])))
    d = group(rows)
    name_list = [x for x in (TARGET, "unplaced_02010") if x in d]
    assert name_list or key_name.startswith("McapSat"), f"contig not found in track {key_name}"
    a = total(d)
    b = a - sum(total({x: d[x]}) for x in name_list)
    pr = portal["repeats"][key_name]
    reg("portal repeats", f"{key_name}_bp", pr["bp"], a, b, source_name="JBrowse track")
    reg("portal repeats", f"{key_name}_pct", pr["pct"], 100 * a / G0, 100 * b / G1, 2, "JBrowse track")

# ---------------- 4. Manuscript Table 2 and NUMT report ----------------
RECL = read_bed(f"{R}/trf_satellite_validation_final/13_reclassificacao_exata/reclassificar.merged.bed")
assert TARGET not in RECL
T15 = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1:]
       for l in open(f"{N}/03_tabelas/T15_Tabela2_antes_depois.tsv")}
(t1, a1), (t2, a2) = steps["round 1"], steps["round 2"]
recl = 20103215
NUMT = read_bed(f"{N}/01_busca/numt_categoria_manuscrito.bed")
numt0 = total(NUMT)
numt_target = total({TARGET: NUMT[TARGET]})
cats = ("Retroelements", "DNA transposons", "Unclassified")
vals = {
    "Satellite array space": (t1["Satellites"] + recl, a1["Satellites"]),
    "Interspersed repeats": (sum(t2[k] for k in cats) - recl, sum(a2[k] for k in cats)),
    "- retroelements": (t2["Retroelements"], a2["Retroelements"]),
    "- DNA transposons": (t2["DNA transposons"], a2["DNA transposons"]),
    "- unclassified": (t2["Unclassified"] - recl, a2["Unclassified"]),
    "Simple repeats and low complexity": (
        sum(t[k] for t in (t1, t2) for k in ("Simple repeats", "Low complexity")),
        sum(a[k] for a in (a1, a2) for k in ("Simple repeats", "Low complexity"))),
    "Total masked": (mask0, mask_target),
    "Unmasked": (G0 - mask0, fai[TARGET] - mask_target),
}
for nm, (v, d) in vals.items():
    reg("published Table 2 (bp)", nm, int(T15[nm][0]), v, v - d)
    reg("published Table 2 (%)", nm, float(T15[nm][1]), 100 * v / G0, 100 * (v - d) / G1, 2)
corr = dict(vals)
corr["Mitochondrial-derived (NUMT) sequence"] = (numt0, numt_target)
for k in ("Interspersed repeats", "- unclassified"):
    corr[k] = (vals[k][0] - numt0, vals[k][1] - numt_target)
for nm in ("Mitochondrial-derived (NUMT) sequence", "Interspersed repeats", "- unclassified",
             "- DNA transposons"):
    v, d = corr[nm]
    reg("proposed Table 2 with NUMT (bp)", nm, int(T15[nm][2]), v, v - d)
    reg("proposed Table 2 with NUMT (%)", nm, float(T15[nm][3]), 100 * v / G0, 100 * (v - d) / G1, 2)

SATU = union(group(sat, lambda r: r[4].startswith("Satellite")))
assert TARGET not in SATU
MITO = read_bed(f"{N}/01_busca/mito_regioes.bed")
F5 = group(inter, lambda r: r[3] in MITO_FAMS)
m0 = total(MITO)
m_target = total({TARGET: MITO[TARGET]})
reg("NUMT / mtDNA", "mtDNA_similar_bp", 47831546, m0, m0 - m_target, source_name="mito_regioes.bed",
    note_text="in the new assembly everything left is a nuclear copy or a candidate nuclear copy")
reg("NUMT / mtDNA", "mtDNA_similar_pct", 3.50, 100 * m0 / G0, 100 * (m0 - m_target) / G1, 2)
un = sum(total({k: v}) for k, v in MITO.items() if not k.startswith("Chr"))
reg("NUMT / mtDNA", "mtDNA_similar_unanchored_Mb", 33.36, un / 1e6, (un - m_target) / 1e6, 2)
reg("NUMT / mtDNA", "sequences_with_mtDNA", 1170, len(MITO), len(MITO) - 1)
f5, f5a = total(F5), total({TARGET: F5.get(TARGET, [])})
reg("NUMT / mtDNA", "footprint_7_families_bp", 46411700, f5, f5 - f5a)
reg("NUMT / mtDNA", "footprint_7_families_pct", 3.39, 100 * f5 / G0, 100 * (f5 - f5a) / G1, 2)

# denominators (T16): interspersed / non-satellite compartment
target_unmasked = fai[TARGET] - sum(a1.values())
int0, int_target = vals["Interspersed repeats"]
nonsat0, comp_sat0 = 331347809, G0 - vals["Satellite array space"][0]
for rot, v, d, den, dden, published in (
        ("published", int0, int_target, nonsat0, target_unmasked, 32.23),
        ("A) NUMT excluded; published denominator", int0 - numt0, int_target - numt_target, nonsat0,
         target_unmasked, 18.23),
        ("C) assembly - satellite space", int0, int_target, comp_sat0, fai[TARGET], 30.85),
        ("D) as C, NUMT out", int0 - numt0, int_target - numt_target, comp_sat0, fai[TARGET], 17.45)):
    reg("interspersed in non-satellite (%)", rot, published, 100 * v / den, 100 * (v - d) / (den - dden), 2,
        "T16", f"denominator {den} -> {den - dden}")
reg("interspersed in non-satellite", "published_denominator_bp", nonsat0, nonsat0,
    nonsat0 - target_unmasked, note_text="non-N bases of the FASTA with the 1st round masked")

# Table S3 (2nd round classes)
T18 = {l.split("\t")[0]: l.rstrip("\n").split("\t")[1:]
       for l in open(f"{N}/03_tabelas/T18_TabelaS3_classes.tsv")}
for k in sorted({r[4] for r in inter if r[0] == TARGET}):
    d = group(inter, lambda r: r[4] == k)
    a = total(d)
    al = total({TARGET: d[TARGET]})
    ri = total(intersect(d, RECL))
    rm = total(intersect(d, NUMT)) if k == "Unknown" else 0
    rm_al = total(intersect({TARGET: d[TARGET]}, NUMT)) if k == "Unknown" else 0
    reg("Table S3 before (bp)", k, int(T18[k][0]), a, a - al)
    reg("Table S3 after (bp)", k, int(T18[k][3]), a - ri - rm, a - ri - rm - (al - rm_al))
reg("Table S3 NUMT (bp)", "Unknown", int(T18["Unknown"][2]), numt0, numt0 - numt_target)

# per pseudochromosome / unplaced and gene density (T19, T22)
nc = [k for k in fai if not k.startswith("Chr")]
L = sum(fai[k] for k in nc)
s = sum(total({k: SATU.get(k, [])}) for k in nc)
m = sum(total({k: NUMT.get(k, [])}) for k in nc)
for nm, published, v, w, decimals in (
        ("length", 873302340, L, L - fai[TARGET], 0),
        ("satellite_pct", 91.88, 100 * s / L, 100 * s / (L - fai[TARGET]), 2),
        ("non_satellite_backbone_bp", 70901882, L - s, L - s - fai[TARGET], 0),
        ("NUMT_bp", 32228503, m, m - numt_target, 0),
        ("NUMT_pct", 3.69, 100 * m / L, 100 * (m - numt_target) / (L - fai[TARGET]), 2),
        ("backbone_without_NUMT_bp", 38673379, L - s - m, L - s - m - (fai[TARGET] - numt_target), 0)):
    reg("T19 unplaced", nm, published, v, w, decimals)
comp0 = G0 - total(SATU)
comp1 = comp0 - fai[TARGET]
m_in = total(subtract(NUMT, SATU))
genes = 10592
reg("gene density", "non_satellite_compartment_bp", 366284726, comp0, comp1, source_name="T22")
reg("gene density", "genes_per_Mb", 28.9, genes / comp0 * 1e6, genes / comp1 * 1e6, 1, "T22",
    "no gene in the contig")
reg("gene density", "compartment_without_NUMT_bp", 319885441, comp0 - m_in,
    comp1 - (m_in - numt_target), source_name="T22")
reg("gene density", "genes_per_Mb_without_NUMT", 33.1, genes / (comp0 - m_in) * 1e6,
    genes / (comp1 - (m_in - numt_target)) * 1e6, 1, "T22")

# ---------------- outputs ----------------
header_line = ["group", "metric", "recorded", "recomputed_current", "without_mitochondrion", "difference",
       "changes", "recomputation_matches", "source", "note"]
with open(f"{E}/estatisticas_antes_depois.tsv", "w") as fh:
    fh.write("\t".join(header_line) + "\n")
    fh.writelines("\t".join(l) + "\n" for l in row_lines)

portal_new = json.loads(json.dumps(portal))
p = portal_new["assembly"]
p.update({"total_bp": B["seq_span"], "n_seqs": B["seq_num"], "n_unplaced": B["unplaced_num"],
          "unplaced_span_bp": B["unplaced_span"], "scaffold_n50": B["seq_N50"],
          "largest": B["seq_max"], "smallest": B["seq_min"]})
for l in row_lines:
    if l[0] == "portal repeats":
        key_name, field_name = l[1].rsplit("_", 1)
        portal_new["repeats"][key_name][field_name] = float(l[4]) if field_name == "pct" else int(l[4])
with open(f"{E}/portal_stats.sem_mito.json", "w") as fh:
    json.dump(portal_new, fh, indent=1)

print(f"metrics: {len(row_lines)}; changed: {sum(l[6] == 'yes' for l in row_lines)}; "
      f"recomputation differs from the recorded value: {sum(l[7] == 'NO' for l in row_lines)}")
print("\t".join(header_line[:8]))
for l in row_lines:
    if l[6] == "yes" or l[7] == "NO":
        print("\t".join(l[:8]))
print("--- .tbl check notes")
for l in row_lines:
    if l[0].startswith("RepeatMasker") and l[9]:
        print(l[0], l[1], l[9], "| contig:", l[5])
