#!/usr/bin/env python3

from pathlib import Path

dat_files = list(Path(".").glob("*.dat"))

print("seqid\tstart\tend\tperiod\tcopies\tconsensus_size\tpercent_matches\tpercent_indels\tscore\tA\tC\tG\tT\tentropy\tmotif")

for dat in dat_files:
    seqid = None

    with dat.open() as f:
        for line in f:
            line = line.strip()

            if line.startswith("Sequence:"):
                # O TRF preservou o cabeçalho completo:
                # Sequence: contig_14574_np11 38012
                # Aqui mantemos apenas o ID real do contig.
                seqid = line.replace("Sequence:", "", 1).strip().split()[0]
                continue

            if not line:
                continue

            if line.startswith("@") or line.startswith("Parameters:"):
                continue

            fields = line.split()

            if seqid is None:
                continue

            if len(fields) >= 14 and fields[0].isdigit() and fields[1].isdigit():
                start = fields[0]
                end = fields[1]
                period = fields[2]
                copies = fields[3]
                consensus_size = fields[4]
                percent_matches = fields[5]
                percent_indels = fields[6]
                score = fields[7]
                A = fields[8]
                C = fields[9]
                G = fields[10]
                T = fields[11]
                entropy = fields[12]
                motif = fields[13]

                print(
                    seqid, start, end, period, copies, consensus_size,
                    percent_matches, percent_indels, score,
                    A, C, G, T, entropy, motif,
                    sep="\t"
                )
