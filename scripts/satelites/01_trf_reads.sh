#!/usr/bin/env bash
# TRF nas reads HiFi amostradas + BLAST das reads contra os satélites conhecidos.
# Amostra (já gerada): seqtk sample -s 42 <capixaba_trimmed.fastq.gz> 0.0348
set -euo pipefail

BASE=/home/thiagomafra/projetos/asf/capixaba/satelites
D=$BASE/descoberta_reads
P=${P:-12}

mkdir -p "$D/02_trf/dat" "$D/02_trf/known"

# períodos de até 2000 bp (limite do TRF 4.09)
ls "$D"/01_amostra/chunks/*.fa | xargs -P "$P" -I{} bash -c '
  f="$1"; D="$2"; n=$(basename "$f" .fa)
  # trf retorna código diferente de zero mesmo quando termina bem
  nice trf "$f" 2 7 7 80 10 50 2000 -h -ngs > "$D/02_trf/dat/$n.dat" || true
' _ {} "$D"
echo "[$(date '+%F %T')] TRF concluído"

# satélites conhecidos, em dímero para não perder hits na junção das unidades
awk '/^>/{if(s){print h"\n"s s}; split($1,a,"#"); h=a[1]; s=""; next}{s=s $0}END{print h"\n"s s}' \
  "$BASE/McapSats.fasta" > "$D/02_trf/known/known_dimer.fa"
makeblastdb -in "$D/02_trf/known/known_dimer.fa" -dbtype nucl > /dev/null

ls "$D"/01_amostra/chunks/*.fa | xargs -P "$P" -I{} bash -c '
  f="$1"; D="$2"; n=$(basename "$f" .fa)
  nice blastn -task blastn -query "$f" -db "$D/02_trf/known/known_dimer.fa" \
    -evalue 1e-8 -dust no -soft_masking false -max_hsps 100000 \
    -outfmt "6 qseqid sseqid pident length qstart qend bitscore" > "$D/02_trf/known/$n.tsv"
' _ {} "$D"
echo "[$(date '+%F %T')] BLAST contra satélites conhecidos concluído"
