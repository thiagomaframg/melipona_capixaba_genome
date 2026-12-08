#!/usr/bin/env bash
# Região controle: seleciona reads com identidade na região codificadora, extrai o trecho entre
# 14850 e 100 (flancos únicos) e compara os trechos entre si e com a montagem.
set -euo pipefail
source "$(dirname "$0")/00_config.sh"
cd "$D/03_regiao_controle"
awk 'NR>1 && $4>=500 && $5<=0.02{print $1}' $D/02_validacao/entrada.por_read.tsv > candidatos.ids
seqkit grep -f candidatos.ids $D/01_reads/CQ947.recrutados.fa > candidatos.fa
seqkit grep -j 8 -f candidatos.ids "$READS_CQ" -o candidatos.fastq.gz 2> seqkit.log   # qualidades originais
$PY $D/scripts/04_regiao_controle.py candidatos.fa "$ASM" $D/02_validacao/entrada.por_read.tsv entrada 14850 100 | tee entrada.resumo.txt
$PY $D/scripts/04b_comparar_segmentos.py entrada "$ASM" | tee entrada.comparacao.txt
