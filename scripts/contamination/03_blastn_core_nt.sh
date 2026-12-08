#!/usr/bin/env bash
# megablast of the unmasked stretches of the assembly (McapSat01/02 and simple
# repeats masked with N) against core_nt.
# Usage: 03_blastn_core_nt.sh <query.fa> <output.tsv>
set -euo pipefail

BIN=${BIN:-/home/thiagomafra/bin/anaconda3/envs/busco/bin}       # BLAST+ 2.17.0
export BLASTDB=${BLASTDB_DIR:-/data/databases/core_nt_2026-11-21}
THREADS=${THREADS:-48}
# Each query batch must be solved in ONE pass over the database. The megablast
# defaults (5 Mb) split the query and reread core_nt for each chunk.
export BATCH_SIZE=100000000
export CHUNK_SIZE=100000000
query=$(readlink -f "$1")
out=$(readlink -f -m "$2")

"$BIN/blastn" -task megablast -db core_nt -query "$query" \
  -evalue 1e-25 -max_target_seqs 25 -max_hsps 10 \
  -dust yes -soft_masking true \
  -num_threads "$THREADS" \
  -outfmt '6 qseqid staxids bitscore qlen qstart qend sstart send pident length evalue saccver sskingdoms sscinames stitle' \
  -out "$out.parcial"
mv "$out.parcial" "$out"
