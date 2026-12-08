#!/usr/bin/env python3
"""Corroborates the regions whose best hit is outside Hymenoptera.

For each region of analise/regioes_nao_himenopteros.tsv: HiFi depth,
primary reads spanning it with FLANK_LEN bp on each side (all and MAPQ>=20)
and fraction covered by interspersed repeats of the genome itself.
Output: analise/corroboracao_regioes.tsv
"""
import csv
import os
import re
import subprocess

P = os.path.dirname(os.path.abspath(__file__)) + "/../.."
A = f"{P}/contaminacao/blastn_core_nt/analise"
S = "/opt/apps/GeneMark-ETP/tools/samtools"
BAM = f"{P}/blobtools/hifi_vs_mcap_final.sorted.bam"
FLANK_LEN = 1000


def tab(file_path):
    with open(file_path) as fh:
        return list(csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE))


def sam(*args):
    return subprocess.run([S, *args], capture_output=True, text=True, check=True).stdout.splitlines()


orig = {r["final_name"]: r["original_name"]
        for r in tab(f"{P}/assembly_renamed/sequence_correspondence.tsv")}
rep = {}
with open(f"{P}/assembly_renamed/Mcapixaba.interspersed.renamed.gff") as fh:
    for row_line in fh:
        if not row_line.startswith("#"):
            c = row_line.rstrip("\n").split("\t")
            rep.setdefault(c[0], []).append((int(c[3]), int(c[4])))
avg = {}

field_list = ["sequence", "start", "end", "group", "assigned_bp", "identity", "species",
          "chunk_depth", "sequence_depth", "spanning_reads", "spanning_reads_mapq20",
          "pct_repeat", "title"]
with open(f"{A}/corroboracao_regioes.tsv", "w") as out:
    out.write("\t".join(field_list) + "\n")
    for r in tab(f"{A}/regioes_nao_himenopteros.tsv"):
        s, a, b, n = r["sequence"], int(r["start"]), int(r["end"]), int(r["length"])
        o = orig.get(s, s)
        if s not in avg:
            avg[s] = sam("coverage", "-r", o, BAM)[1].split("\t")[6]
        prof = sam("coverage", "-r", f"{o}:{a}-{b}", BAM)[1].split("\t")[6]
        left_side, dir_ = max(1, a - FLANK_LEN), min(n, b + FLANK_LEN)
        all_items = good = 0
        for row_line in sam("view", "-F", "0x904", BAM, f"{o}:{a}-{b}"):
            c = row_line.split("\t", 6)
            start_pos = int(c[3])
            end_pos = start_pos - 1 + sum(int(x) for x, op in re.findall(r"(\d+)([MIDNSHP=X])", c[5])
                                if op in "MDN=X")
            if start_pos <= left_side and end_pos >= dir_:
                all_items += 1
                good += int(c[4]) >= 20
        cov_value, p = 0, a
        for x, y in sorted(rep.get(s, [])):
            x, y = max(x, p), min(y, b)
            if y >= x:
                cov_value += y - x + 1
                p = y + 1
        out.write("\t".join(map(str, [s, a, b, r["group"], r["assigned_bp"], r["identity"],
                  r["species"], prof, avg[s], all_items, good, round(100 * cov_value / (b - a + 1)),
                  r["title"]])) + "\n")
