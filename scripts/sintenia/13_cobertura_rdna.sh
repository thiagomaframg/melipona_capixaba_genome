#!/usr/bin/env bash
# 13_cobertura_rdna.sh — estima colapso do array de rDNA pela cobertura HiFi
set -euo pipefail

ASM="/home/thiagomafra/projetos/asf/capixaba/sintenia/vs_mquadri/mcap_final_sorted.fa"
HIFI="/data/reads/asf/capixaba/pacbio/run2/CQ947-S01-001P0001/cell/capixaba_trimmed.fastq.gz"                 # <<< PREENCHER: fastq/bam dos reads HiFi
BAM="hifi_vs_curated.bam"
THREADS=64

set +u; source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate yahs; set -u

if [[ ! -s "$BAM" ]]; then
  [[ -n "$HIFI" ]] || { echo "ERRO: preencha HIFI"; exit 1; }
  minimap2 -ax map-hifi -t "$THREADS" "$ASM" "$HIFI" \
    | samtools sort -@ 48 -m 4G -o "$BAM" -
  samtools index -@ 48 "$BAM"
fi

med () { sort -n | awk '{a[NR]=$1} END {print a[int(NR/2)]}'; }

echo -n "mediana global:        "
samtools depth -a -@ 48 "$BAM" | awk 'NR%997==0 {print $3}' | med

echo -n "mediana no array 45S:  "
samtools depth -r Chr02:67917000-69111000 -@ 48 "$BAM" | cut -f3 | med

echo -n "mediana flanco (ctrl): "
samtools depth -r Chr02:66000000-67500000 -@ 48 "$BAM" | cut -f3 | med
