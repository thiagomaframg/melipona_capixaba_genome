#!/usr/bin/env python3

import sys
from pathlib import Path

if len(sys.argv) != 2:
    sys.exit(f"Uso: {sys.argv[0]} arquivo.dat")

dat = Path(sys.argv[1])

if not dat.is_file():
    sys.exit(f"Arquivo não encontrado: {dat}")

header = [
    "seqid",
    "start",
    "end",
    "period",
    "copies",
    "consensus_size",
    "percent_matches",
    "percent_indels",
    "score",
    "A",
    "C",
    "G",
    "T",
    "entropy",
    "motif",
]

print("\t".join(header))

seqid = None

with dat.open() as handle:
    for raw_line in handle:
        line = raw_line.strip()

        if line.startswith("Sequence:"):
            seqid = line.replace("Sequence:", "", 1).strip().split()[0]
            continue

        if (
            not line
            or seqid is None
            or line.startswith("@")
            or line.startswith("Parameters:")
        ):
            continue

        fields = line.split()

        if len(fields) < 14:
            continue

        if not fields[0].isdigit() or not fields[1].isdigit():
            continue

        print(
            seqid,
            fields[0],   # start
            fields[1],   # end
            fields[2],   # period
            fields[3],   # copies
            fields[4],   # consensus size
            fields[5],   # % matches
            fields[6],   # % indels
            fields[7],   # score
            fields[8],   # A
            fields[9],   # C
            fields[10],  # G
            fields[11],  # T
            fields[12],  # entropy
            fields[13],  # motif
            sep="\t",
        )
