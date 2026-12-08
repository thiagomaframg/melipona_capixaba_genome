#!/usr/bin/env python3
"""Writes copies of the GFFs without the mitochondrial contig and with corrected headers.

Starting from the GFFs in assembly_renamed/ (not modified): removes the records and the
##sequence-region line of the removed contig and replaces, only in the
##sequence-region lines, the old ptg* names with the new ones from
sequence_correspondence.tsv. All other lines are copied unchanged.
Output: contaminacao/montagem_sem_mito/<name>.sem_mito.gff
"""
import csv
import os

P = os.path.dirname(os.path.abspath(__file__)) + "/../.."
ORIG = f"{P}/assembly_renamed"
OUTPUT = f"{P}/contaminacao/montagem_sem_mito"
TO_REMOVE = "unplaced_02010"
GFFS = ["Mcapixaba.interspersed.renamed", "Mcapixaba.satellites.renamed",
        "complete.genomic.renamed"]

with open(f"{ORIG}/sequence_correspondence.tsv") as fh:
    new_name = {r["original_name"]: r["final_name"] for r in csv.DictReader(fh, delimiter="\t")}

for base in GFFS:
    dest = f"{OUTPUT}/{base}.sem_mito.gff"
    n_records = header_outside = renamed = 0
    with open(f"{ORIG}/{base}.gff", "rb") as ent, open(dest + ".partial", "wb") as leaves:
        for row_line in ent:
            if row_line.startswith(b"##sequence-region"):
                old_one = row_line.split()[1]
                new_one = new_name.get(old_one.decode(), old_one.decode())
                if new_one == TO_REMOVE:
                    header_outside += 1
                    continue
                if new_one.encode() != old_one:
                    row_line = row_line.replace(old_one, new_one.encode(), 1)
                    renamed += 1
            elif row_line.split(b"\t", 1)[0] == TO_REMOVE.encode():
                n_records += 1
                continue
            leaves.write(row_line)
    os.replace(dest + ".partial", dest)
    print(f"{base}: records removed={n_records} headers removed={header_outside} "
          f"headers renamed={renamed}")
