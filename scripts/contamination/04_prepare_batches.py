#!/usr/bin/env python3
"""Extracts the unmasked stretches of the assembly and groups them into BLASTn batches.

Stretches are separated by runs of >= MIN_GAP N bases (shorter runs stay inside
the stretch), cut into at most MAX_CHUNK bp and discarded if they have
fewer than MIN_BP unmasked bases. IDs: sequence:start-end (1-based).
Shorter sequences go into the first batches. The 1st batch is smaller, to validate
the run and estimate the time.
Usage: 04_prepare_batches.py <masked_assembly.fa> <out_dir>
"""
import os
import re
import sys

MIN_GAP, MIN_BP, MAX_CHUNK = 100, 100, 50_000
FIRST_BATCH, BATCH_BP = 10_000_000, 40_000_000

fasta, outdir = sys.argv[1:3]


def n_records(file_path):
    nm, part_list = None, []
    with open(file_path) as fh:
        for row_line in fh:
            if row_line.startswith(">"):
                if nm:
                    yield nm, "".join(part_list)
                nm, part_list = row_line[1:].split()[0], []
            else:
                part_list.append(row_line.strip())
    if nm:
        yield nm, "".join(part_list)


def chunk_list(seq):
    """Intervals [a, b) separated by long runs of N, with no N at the ends."""
    start_pos = 0
    cut_list = [m.span() for m in re.finditer("[Nn]{%d,}" % MIN_GAP, seq)]
    for a, b in cut_list + [(len(seq), len(seq))]:
        s = seq[start_pos:a]
        left_side = start_pos + len(s) - len(s.lstrip("Nn"))
        dir_ = start_pos + len(s.rstrip("Nn"))
        for p in range(left_side, dir_, MAX_CHUNK):
            yield p, min(p + MAX_CHUNK, dir_)
        start_pos = b


seqs = sorted(n_records(fasta), key=lambda r: (len(r[1]), r[0]))

os.makedirs(f"{outdir}/lotes", exist_ok=True)
n_batch, cumulative, cutoff, out = 0, 0, 0, None
total_bp, n_chunks, no_chunk = 0, 0, 0
with open(f"{outdir}/trechos.tsv", "w") as tab, open(f"{outdir}/sequencias.tsv", "w") as res:
    tab.write("chunk\tsequence\tchunk_length\tunmasked_bp\tbatch\n")
    res.write("sequence\tlength\tunmasked_bp\tsearched_bp\tchunks\n")
    for nm, seq in seqs:
        searched, n_seq = 0, 0
        for a, b in chunk_list(seq):
            s = seq[a:b]
            usable_bp = len(s) - s.count("N") - s.count("n")
            if usable_bp < MIN_BP:
                continue
            if cumulative >= cutoff:
                if out:
                    out.close()
                n_batch, cumulative = n_batch + 1, 0
                cutoff = FIRST_BATCH if n_batch == 1 else BATCH_BP
                out = open(f"{outdir}/lotes/lote_{n_batch:03d}.fa", "w")
            ident = f"{nm}:{a + 1}-{b}"
            out.write(f">{ident}\n")
            out.writelines(s[i:i + 80] + "\n" for i in range(0, len(s), 80))
            cumulative += len(s)
            searched += usable_bp
            n_seq += 1
            tab.write(f"{ident}\t{nm}\t{len(s)}\t{usable_bp}\tlote_{n_batch:03d}\n")
        unmasked_n = len(seq) - seq.count("N") - seq.count("n")
        res.write(f"{nm}\t{len(seq)}\t{unmasked_n}\t{searched}\t{n_seq}\n")
        total_bp += searched
        n_chunks += n_seq
        no_chunk += n_seq == 0
if out:
    out.close()

print(f"batches={n_batch} chunks={n_chunks} unmasked_bp_searched={total_bp}")
print(f"sequences with no searchable stretch: {no_chunk}/{len(seqs)}")
