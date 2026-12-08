#!/usr/bin/env bash
# Busca de adaptadores/vetores no assembly final de M. capixaba.
#   (1) VecScreen: blastn contra UniVec com os parâmetros publicados pelo NCBI
#   (2) adaptadores de leituras longas (PacBio SMRTbell e ONT)
set -euo pipefail
cd "$(dirname "$0")/.."

BIN=${BIN:-/home/thiagomafra/bin/anaconda3/envs/busco/bin}   # BLAST+ 2.17.0
UNIVEC=${UNIVEC:-/data/databases/fungi/references/univec/UniVec.fasta}
FASTA=entrada/mcap_final.renamed.fa
OUT=adaptadores
JOBS=${JOBS:-40}

mkdir -p "$OUT/db" "$OUT/partes" "$OUT/hits"

"$BIN/makeblastdb" -in "$UNIVEC" -dbtype nucl -out "$OUT/db/univec" -title UniVec > "$OUT/db/makeblastdb.log"

# SMRTbell e controle interno: sequências usadas pelo HiFiAdapterFilt.
# ONT: adaptador do kit de ligação (fitas superior e inferior).
cat > "$OUT/db/long_read_adapters.fa" <<'EOF'
>PacBio_SMRTbell_blunt_adapter
ATCTCTCTCAACAACAACAACGGAGGAGGAGGAAAAGAGAGAGAT
>PacBio_C2_primer_internal_control
ATCTCTCTCTTTTCCTCCTCCTCCGTTGTTGTTGTTGAGAGAGAT
>ONT_ligation_adapter_top
AATGTACTTCGTTCAGTTACGTATTGCT
>ONT_ligation_adapter_bottom
GCAATACGTAACTGAACGAAGT
EOF
"$BIN/makeblastdb" -in "$OUT/db/long_read_adapters.fa" -dbtype nucl -out "$OUT/db/longread" >> "$OUT/db/makeblastdb.log"

seqkit split2 -f -p "$JOBS" -O "$OUT/partes" "$FASTA" 2> "$OUT/partes/split.log"

# (1) VecScreen. Mantém apenas: score >= 24 em qualquer posição, ou score >= 16
# a até 25 pb de uma extremidade (os demais não entram em nenhuma categoria útil).
vecscreen_part() {
  local q=$1 b; b=$(basename "$q" .fa)
  "$BIN/blastn" -task blastn -reward 1 -penalty -5 -gapopen 3 -gapextend 3 \
    -dust yes -soft_masking true -evalue 700 -searchsp 1750000000000 \
    -max_target_seqs 10000 -db "$OUT/db/univec" -query "$q" \
    -outfmt '6 qseqid qlen qstart qend sseqid sstart send score pident length evalue stitle' |
  awk -F'\t' '$8>=24 || ($8>=16 && ($3<=26 || $2-$4<=25))' > "$OUT/hits/$b.univec.tsv"
}
# (2) adaptadores de leituras longas
longread_part() {
  local q=$1 b; b=$(basename "$q" .fa)
  "$BIN/blastn" -task blastn-short -dust no -evalue 1 -max_target_seqs 100 \
    -db "$OUT/db/longread" -query "$q" \
    -outfmt '6 qseqid qlen qstart qend sseqid sstart send score pident length evalue' |
  awk -F'\t' '$9>=90 && $10>=20' > "$OUT/hits/$b.longread.tsv"
}
export -f vecscreen_part longread_part
export BIN OUT

parallel --halt now,fail=1 -j "$JOBS" vecscreen_part ::: "$OUT"/partes/*.fa
parallel --halt now,fail=1 -j "$JOBS" longread_part ::: "$OUT"/partes/*.fa

HDR='qseqid\tqlen\tqstart\tqend\tsseqid\tsstart\tsend\tscore\tpident\tlength\tevalue'
{ printf "$HDR\tstitle\n"; cat "$OUT"/hits/*.univec.tsv; } > "$OUT/univec_hits.tsv"
{ printf "$HDR\n"; cat "$OUT"/hits/*.longread.tsv; } > "$OUT/longread_hits.tsv"

python3 scripts/02_classifica_vecscreen.py "$OUT/univec_hits.tsv" "$OUT"
echo "Hits de adaptadores de leituras longas: $(($(wc -l < "$OUT/longread_hits.tsv") - 1))"
