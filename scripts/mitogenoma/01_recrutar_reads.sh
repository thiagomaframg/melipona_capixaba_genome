#!/usr/bin/env bash
# Recruta, do total de reads HiFi CQ947, todo read com >=500 pb alinhados à montagem da
# organela (círculo em dobro). Parâmetros map-ont, tolerantes, para incluir NUMT e reads só
# de região controle (o recrutamento anterior usava KP202303 e exigia cobertura de nad2).
set -euo pipefail
source "$(dirname "$0")/00_config.sh"
cd "$D/01_reads"
seqkit seq -w0 "$ASM" | awk '/^>/{print ">circ_x2"; next}{print $0 $0}' > circ_x2.fa
minimap2 -t $T -x map-ont -K 200M --secondary=no circ_x2.fa "$READS_CQ" 2> minimap2.log \
  | awk '$11>=500' > CQ947.recrutamento.paf
cut -f1 CQ947.recrutamento.paf | sort -u > CQ947.ids.txt
seqkit grep -j 4 -f CQ947.ids.txt "$READS_CQ" 2> seqkit.log | seqkit fq2fa > CQ947.recrutados.fa
seqkit stats -T CQ947.recrutados.fa > CQ947.recrutados.stats.tsv
echo OK
