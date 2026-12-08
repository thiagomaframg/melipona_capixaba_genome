#!/usr/bin/env bash
# 01_busco_sintenia.sh — BUSCO no assembly HapHiC e na referencia de sintenia
set -euo pipefail

# ---------- CONFIGURAR ----------
ASM_HAPHIC="/home/thiagomafra/projetos/asf/capixaba/montagem/hic_scaffold/haphic_run/hifiasm9_correctedV2/04.build_out/04.build/scaffolds.fa"
REF="/home/thiagomafra/projetos/asf/capixaba/sintenia/ref/Mquad_v1.0.wrapped.fa"
LINHAGEM="hymenoptera"          # resolve para hymenoptera_odb12
DOWNLOAD_PATH="/data/busco_downloads/"
OUTDIR="/home/thiagomafra/projetos/asf/capixaba/sintenia"
PREFIXO_REF="busco_mquad"       # trocar para busco_mscut quando usar M. scutellaris
THREADS=64
# --------------------------------

[[ -s "$ASM_HAPHIC" ]] || { echo "ERRO: assembly HapHiC nao encontrado: $ASM_HAPHIC"; exit 1; }
[[ -s "$REF" ]]        || { echo "ERRO: referencia nao encontrada: $REF"; exit 1; }

mkdir -p "$OUTDIR"; cd "$OUTDIR"

set +u
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate busco
set -u

# BUSCO no assembly do M. capixaba
busco -i "$ASM_HAPHIC" -l "$LINHAGEM" -m geno -c "$THREADS" --offline \
      --download_path "$DOWNLOAD_PATH" -o busco_mcap -f 2>&1 | tee busco_mcap.log

# BUSCO na referencia
busco -i "$REF" -l "$LINHAGEM" -m geno -c "$THREADS" --offline \
      --download_path "$DOWNLOAD_PATH" -o "$PREFIXO_REF" -f 2>&1 | tee "${PREFIXO_REF}.log"

echo
echo "Tabelas geradas:"
find busco_mcap "$PREFIXO_REF" -name full_table.tsv
