#!/usr/bin/env python3
"""
Reconstroi o fasta final softmasked: parte do fasta com interspersos
softmasked (satelites ainda em N), e restaura as regioes de satelite
usando as coordenadas do .out da Etapa 1, pegando a sequencia original
e convertendo para minusculo (softmask).

Nao mexe em nenhuma regiao fora das coordenadas listadas no .out de
satelites - gaps de scaffolding pre-existentes (N) permanecem intocados.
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
    # Formato .out do RepeatMasker: 3 linhas de cabecalho, depois dados.
    # Coluna 5 = query sequence (0-indexed), coluna 6 = query begin,
    # coluna 7 = query end (1-based, inclusive).
    intervals = {}
    with open(path) as fh:
        lines = fh.readlines()
    for line in lines[3:]:
        fields = line.split()
        if len(fields) < 7:
            continue
        seqid = fields[4]
        start = int(fields[5]) - 1  # 0-based
        end = int(fields[6])        # exclusivo em slice python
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
            "ERRO: conjunto de sequencias diferente entre fasta original "
            "e fasta softmasked de interspersos. Abortando."
        )

    for seqid in order:
        if len(original[seqid]) != len(interspersed[seqid]):
            sys.exit(
                f"ERRO: comprimento diferente para {seqid} entre fasta "
                f"original ({len(original[seqid])} bp) e fasta softmasked "
                f"de interspersos ({len(interspersed[seqid])} bp). "
                "Abortando - reconstrucao nao pode prosseguir com risco "
                "de corromper coordenadas."
            )

    with open(args.output, "w") as out:
        for seqid in order:
            orig_seq = original[seqid]
            final_seq = list(interspersed[seqid])
            for start, end in sat_intervals.get(seqid, []):
                if end > len(orig_seq) or start < 0 or start >= end:
                    sys.exit(
                        f"ERRO: coordenada invalida em {seqid}: "
                        f"{start}-{end} (comprimento da sequencia: "
                        f"{len(orig_seq)})."
                    )
                restored = orig_seq[start:end].lower()
                final_seq[start:end] = list(restored)
            out.write(f">{seqid}\n")
            seq_str = "".join(final_seq)
            for i in range(0, len(seq_str), 60):
                out.write(seq_str[i:i + 60] + "\n")

    print(f"Reconstrucao concluida: {args.output}")


if __name__ == "__main__":
    main()
