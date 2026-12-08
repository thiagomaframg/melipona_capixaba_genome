#!/usr/bin/env python3
"""Classifies the BLASTn hits taxonomically and flags possible contaminants.

Each position of a stretch is assigned to the group of the highest-bitscore hit that
covers it (uncovered pieces shorter than MIN_PIECE are ignored). Only finished
batches are considered, so it can be run during the search.
Usage: 06_analyze_taxonomy.py [blastn_dir] [taxdb_dir]
"""
import os
import sqlite3
import sys
from collections import Counter, defaultdict

ROOT = os.path.dirname(os.path.abspath(__file__)) + "/.."
BLAST = sys.argv[1] if len(sys.argv) > 1 else f"{ROOT}/blastn_core_nt"
TAXDB = sys.argv[2] if len(sys.argv) > 2 else "/data/databases/core_nt_2026-11-21"
MIN_PIECE, MERGE_GAP = 50, 1000

# from the most specific to the most general: the first ancestor found counts
KEYS = {7399: "Hymenoptera", 50557: "other_insects", 6656: "other_arthropods",
          40674: "mammals", 33208: "other_animals", 4751: "fungi",
          33090: "plants", 2759: "other_eukaryotes", 2: "bacteria",
          2157: "archaea", 10239: "virus"}
GROUPS = list(KEYS.values()) + ["no_taxonomy"]
ARTHROPODS = {"Hymenoptera", "other_insects", "other_arthropods"}

db = sqlite3.connect(f"file:{TAXDB}/taxonomy4blast.sqlite3?mode=ro&immutable=1", uri=True)
cache = {}


def group_name(taxid):
    if taxid not in cache:
        t, seen_set = taxid, set()
        while t not in KEYS and t not in seen_set:
            seen_set.add(t)
            row_line = db.execute("select parent from TaxidInfo where taxid=?", (t,)).fetchone()
            if not row_line:
                break
            t = row_line[0]
        cache[taxid] = KEYS.get(t, "no_taxonomy")
    return cache[taxid]


def uncovered(a, b, covered_set):
    """Parts of [a, b] (inclusive) outside the intervals already covered."""
    p = a
    for x, y in sorted(covered_set):
        if y < p or x > b:
            continue
        if x > p:
            yield p, x - 1
        p = y + 1
    if p <= b:
        yield p, b


def overlap_bp(a, b, ivals):
    total, p = 0, a
    for x, y in sorted(ivals):
        x, y = max(x, p), min(y, b)
        if y >= x:
            total += y - x + 1
            p = y + 1
    return total


def read_table(file_path):
    with open(file_path) as fh:
        header_line = fh.readline().rstrip("\n").split("\t")
        for row_line in fh:
            yield dict(zip(header_line, row_line.rstrip("\n").split("\t")))


done_set = {f[:-4] for f in os.listdir(f"{BLAST}/hits") if f.endswith(".tsv")}
chunks_by_seq = defaultdict(list)
for r in read_table(f"{BLAST}/trechos.tsv"):
    chunks_by_seq[r["sequence"]].append(r)
seqs = {r["sequence"]: r for r in read_table(f"{BLAST}/sequencias.tsv")}

hits = defaultdict(list)
for batch in sorted(done_set):
    with open(f"{BLAST}/hits/{batch}.tsv") as fh:
        for row_line in fh:
            c = row_line.rstrip("\n").split("\t")
            tax = int(c[1].split(";")[0]) if c[1].split(";")[0].isdigit() else 0
            a, b = sorted((int(c[4]), int(c[5])))
            hits[c[0]].append(dict(bit=float(c[2]), a=a, b=b, g=group_name(tax), pid=c[8],
                                   aln=c[9], acc=c[11], sp=c[13], tit=c[14]))

bp = defaultdict(Counter)
species_set = defaultdict(Counter)
mito = Counter()
pieces = defaultdict(list)
for q, listing in hits.items():
    seq, coord = q.rsplit(":", 1)
    shift = int(coord.split("-")[0]) - 1
    hym = [(h["a"], h["b"]) for h in listing if h["g"] == "Hymenoptera"]
    covered_set = []
    for h in sorted(listing, key=lambda h: -h["bit"]):
        for a, b in list(uncovered(h["a"], h["b"], covered_set)):
            n = b - a + 1
            if n < MIN_PIECE:
                continue
            covered_set.append((a, b))
            bp[seq][h["g"]] += n
            species_set[seq][h["sp"]] += n
            if "mitochondri" in h["tit"].lower():
                mito[seq] += n
            if h["g"] != "Hymenoptera":
                pieces[(seq, h["g"])].append((a + shift, b + shift,
                                               overlap_bp(a, b, hym), h))

outdir = f"{BLAST}/analise"
os.makedirs(outdir, exist_ok=True)
summary_rows, grand_totals, state_name = [], Counter(), Counter()
for seq, info in seqs.items():
    part_list = chunks_by_seq.get(seq, [])
    if not part_list:
        class_name = "not_tested_no_chunk"
    elif any(p["batch"] not in done_set for p in part_list):
        class_name = "pending"
    else:
        c = bp[seq]
        with_hit = sum(c.values())
        outside = with_hit - sum(c[g] for g in ARTHROPODS)
        if with_hit == 0:
            class_name = "no_hit"
        elif outside > with_hit - outside and outside >= 500:
            class_name = "contaminant_candidate"
        elif with_hit - c["Hymenoptera"] >= 1000:
            class_name = "check"
        else:
            class_name = "no_evidence"
    state_name[class_name] += 1
    if class_name in ("pending", "not_tested_no_chunk"):
        continue
    c = bp[seq]
    grand_totals.update(c)
    top = "; ".join(f"{s} ({n})" for s, n in species_set[seq].most_common(3))
    summary_rows.append([seq, info["length"], info["searched_bp"], sum(c.values()),
                   class_name, mito[seq]] + [c[g] for g in GROUPS] + [top])

with open(f"{outdir}/resumo_por_sequencia.tsv", "w") as fh:
    fh.write("\t".join(["sequence", "length", "searched_bp", "bp_with_hit", "class",
                        "mitochondrial_hit_bp"] + GROUPS + ["main_species_bp"]) + "\n")
    sort_order = {"contaminant_candidate": 0, "check": 1, "no_hit": 2, "no_evidence": 3}
    for r in sorted(summary_rows, key=lambda r: (sort_order[r[4]], r[0])):
        fh.write("\t".join(map(str, r)) + "\n")

region_list = []
for (seq, g), listing in pieces.items():
    current = None
    for a, b, over_hym, h in sorted(listing, key=lambda x: x[:2]):
        if current and a - current["end_pos"] <= MERGE_GAP:
            current["end_pos"] = max(current["end_pos"], b)
        else:
            current = dict(seq=seq, g=g, start_pos=a, end_pos=b, bp=0, hym=0, h=h)
            region_list.append(current)
        current["bp"] += b - a + 1
        current["hym"] += over_hym
        if h["bit"] > current["h"]["bit"]:
            current["h"] = h
with open(f"{outdir}/regioes_nao_himenopteros.tsv", "w") as fh:
    fh.write("sequence\tlength\tstart\tend\tgroup\tassigned_bp\tbp_also_with_hit_"
             "hymenoptera\tbest_bitscore\tidentity\talignment_bp\tspecies\taccession\ttitle\n")
    for r in sorted(region_list, key=lambda r: (r["g"] in ARTHROPODS, -r["bp"])):
        h = r["h"]
        fh.write("\t".join(map(str, [r["seq"], seqs[r["seq"]]["length"], r["start_pos"], r["end_pos"],
                 r["g"], r["bp"], r["hym"], h["bit"], h["pid"], h["aln"], h["sp"], h["acc"],
                 h["tit"]])) + "\n")

print(f"finished batches: {len(done_set)}")
print("sequences:", dict(state_name))
print("assigned bp (complete sequences):",
      {g: n for g, n in grand_totals.most_common()})
