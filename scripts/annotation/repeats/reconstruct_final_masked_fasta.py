#!/usr/bin/env python3
"""
Rebuilds the final softmasked fasta: starts from the fasta with interspersed
repeats softmasked (satellites still N), and restores the satellite regions
using the coordinates of the Step 1 .out, taking the original sequence
and converting it to lowercase (softmask).

Does not touch any region outside the coordinates listed in the satellite
.out - pre-existing scaffolding gaps (N) remain untouched.
"""

import argparse
import sys


def read_fasta(path):
    seqs = {}
    order = []
    name = None
    chunks = []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks)
                name = line[1:].split()[0]
                order.append(name)
                chunks = []
            else:
                chunks.append(line)
        if name is not None:
            seqs[name] = "".join(chunks)
    return seqs, order


def parse_satellite_out(path):
    # RepeatMasker .out format: 3 header lines, then data.
    # Column 5 = query sequence (0-indexed), column 6 = query begin,
    # column 7 = query end (1-based, inclusive).
    intervals = {}
    with open(path) as fh:
        lines = fh.readlines()
    for line in lines[3:]:
        fields = line.split()
        if len(fields) < 7:
            continue
        seqid = fields[4]
        start = int(fields[5]) - 1  # 0-based
        end = int(fields[6])        # exclusive in a python slice
        intervals.setdefault(seqid, []).append((start, end))
    return intervals


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--original", required=True)
    ap.add_argument("--interspersed-masked", required=True)
    ap.add_argument("--satellite-out", required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    original, order = read_fasta(args.original)
    interspersed, _ = read_fasta(args.interspersed_masked)
    sat_intervals = parse_satellite_out(args.satellite_out)

    if set(original.keys()) != set(interspersed.keys()):
        sys.exit(
            "ERROR: set of sequences differs between the original fasta "
            "and the interspersed softmasked fasta. Aborting."
        )

    for seqid in order:
        if len(original[seqid]) != len(interspersed[seqid]):
            sys.exit(
                f"ERROR: different length for {seqid} between the original "
                f"original ({len(original[seqid])} bp) e fasta softmasked "
                f"and the interspersed fasta ({len(interspersed[seqid])} bp). "
                "Aborting - the reconstruction cannot proceed at the risk "
                "of corrupting coordinates."
            )

    with open(args.output, "w") as out:
        for seqid in order:
            orig_seq = original[seqid]
            final_seq = list(interspersed[seqid])
            for start, end in sat_intervals.get(seqid, []):
                if end > len(orig_seq) or start < 0 or start >= end:
                    sys.exit(
                        f"ERROR: invalid coordinate in {seqid}: "
                        f"{start}-{end} (sequence length: "
                        f"{len(orig_seq)})."
                    )
                restored = orig_seq[start:end].lower()
                final_seq[start:end] = list(restored)
            out.write(f">{seqid}\n")
            seq_str = "".join(final_seq)
            for i in range(0, len(seq_str), 60):
                out.write(seq_str[i:i + 60] + "\n")

    print(f"Reconstruction finished: {args.output}")


if __name__ == "__main__":
    main()
