#!/usr/bin/env python3
"""
Reorders the blocks of an AGP into Chr01..Chr09 (increasing) order,
keeping the unplaced_* scaffolds in the original order in which they appear in the file.

Usage:
    python reorder_agp.py mcap_renamed.agp > mcap_renamed_reordered.agp
"""
import sys
from collections import OrderedDict

agp_path = sys.argv[1]

blocks = OrderedDict()  # object_id -> list of lines (preserving original order within block)
with open(agp_path) as f:
    for line in f:
        if not line.strip():
            continue
        obj_id = line.split("\t")[0]
        blocks.setdefault(obj_id, []).append(line)

chrom_ids = sorted(
    [k for k in blocks if k.startswith("Chr")],
    key=lambda x: int(x.replace("Chr", ""))
)
unplaced_ids = [k for k in blocks if not k.startswith("Chr")]  # keeps the original order of appearance

ordered_ids = chrom_ids + unplaced_ids

with sys.stdout as out:
    for obj_id in ordered_ids:
        out.writelines(blocks[obj_id])
