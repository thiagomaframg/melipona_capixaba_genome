#!/usr/bin/env bash
# Control region: selects reads by identity in the coding region, extracts the stretch between
# 14850 and 100 (unique flanks) and compares the stretches with each other and with the assembly.
set -euo pipefail
source "$(dirname "$0")/00_config.sh"
cd "$D/03_regiao_controle"
awk 'NR>1 && $4>=500 && $5<=0.02{print $1}' $D/02_validacao/entrada.por_read.tsv > candidatos.ids
seqkit grep -f candidatos.ids $D/01_reads/CQ947.recrutados.fa > candidatos.fa
seqkit grep -j 8 -f candidatos.ids "$READS_CQ" -o candidatos.fastq.gz 2> seqkit.log   # original qualities
$PY $D/scripts/04_control_region.py candidatos.fa "$ASM" $D/02_validacao/entrada.por_read.tsv entrada 14850 100 | tee entrada.resumo.txt
$PY $D/scripts/04b_compare_segments.py entrada "$ASM" | tee entrada.comparacao.txt
