#!/usr/bin/env bash
# run_vs_mscut.sh — repete a analise de sintenia usando M. scutellaris
set -euo pipefail

BASE="/home/thiagomafra/projetos/asf/capixaba/sintenia"
OUT="$BASE/vs_mscut"
REF_RAW="$BASE/ref/Mscut_v1.0.masked.renamed.fasta"
REF="$OUT/Mscut_wrapped.fa"
TAB_CAP="$BASE/vs_mquadri/busco_mcap/run_hymenoptera_odb12/full_table.tsv"            # <<< PREENCHER com o full_table.tsv do busco_mcap (find acima)
AGP="/home/thiagomafra/projetos/asf/capixaba/montagem/hic_scaffold/haphic_run/hifiasm9_correctedV2/04.build_out/04.build/scaffolds.raw.agp"
LIN="hymenoptera"
THREADS=64

[[ -s "$REF_RAW" ]] || { echo "ERRO: referencia nao encontrada"; exit 1; }
[[ -n "$TAB_CAP" && -s "$TAB_CAP" ]] || { echo "ERRO: preencha TAB_CAP"; exit 1; }
mkdir -p "$OUT"; cd "$OUT"

set +u
source "$(conda info --base)/etc/profile.d/conda.sh"
set -u

# (0) quebrar linhas — evita o OutOfMemory do stats.sh/BBTools
conda activate busco
seqkit seq -w 60 "$REF_RAW" > "$REF"
seqkit stats "$REF"
seqkit fx2tab -nl "$REF" | sort -k2,2nr | head -12 | awk '{print $1"\t"$2/1e6" Mb"}'
seqkit fx2tab -nl "$REF" | sort -k2,2nr | head -9 | awk '{s+=$2} END {print "9 maiores:", s/1e6, "Mb"}'

# (1) BUSCO so na nova referencia
busco -i "$REF" -l "$LIN" -m geno -c "$THREADS" --offline \
      --download_path /data/busco_downloads/ -o busco_mscut -f 2>&1 | tee busco_mscut.log

TAB_REF=$(find busco_mscut -name full_table.tsv | head -1)

# (2) matriz de sintenia
python3 ../02_oxford_plot.py "$TAB_CAP" "$TAB_REF" sintenia

# (3) atribuicao contig-a-contig
python3 ../04_contig_level.py "$AGP" "$TAB_CAP" "$TAB_REF" | tee contig_level.txt

# (4) blocos monotonicos (diagnostico)
python3 ../05_blocos.py > blocos.txt

# (5) construir AGP + FASTA + renumerar
python3 ../08_build_agp.py | tee build_agp.txt
python3 ../09_agp_to_fasta.py
seqkit stats -a mcap_curated.fa
python3 ../10_renumerar.py | tee renumerar.txt

seqkit replace -p '^(\S+)$' -r '{kv}' -k mapa_renomeacao.txt --keep-key \
  mcap_curated.fa > mcap_renamed.fa

cat mcap_renamed.fa \
  /home/thiagomafra/projetos/asf/capixaba/montagem/hic_scaffold/haphic_run/hifiasm9_correctedV2/contig_corrected.removed_lt50000.fa \
  > mcap_final.fa
seqkit sort -l -r mcap_final.fa > mcap_final_sorted.fa
seqkit stats -a mcap_final_sorted.fa

# (6) validacao
busco -i mcap_final_sorted.fa -l "$LIN" -m geno -c "$THREADS" --offline \
      --download_path /data/busco_downloads/ -o busco_final -f 2>&1 | tee busco_final.log

awk -F'\t' '$2=="Complete"{if($3 ~ /^Chr[0-9]/) g++; else u++} END {
  printf "nos 9 cromossomos: %d\nnao-colocados: %d\nancoragem: %.2f%%\n", g,u,100*g/(g+u)}' \
  busco_final/run_*/full_table.tsv | tee ancoragem.txt
