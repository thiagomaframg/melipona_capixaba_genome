#!/usr/bin/env bash
# 01_busco_synteny.sh — BUSCO on the HapHiC assembly and on the synteny reference
set -euo pipefail

# ---------- CONFIGURE ----------
ASM_HAPHIC="/home/thiagomafra/projetos/asf/capixaba/montagem/hic_scaffold/haphic_run/hifiasm9_correctedV2/04.build_out/04.build/scaffolds.fa"
REF="/home/thiagomafra/projetos/asf/capixaba/sintenia/ref/Mquad_v1.0.wrapped.fa"
LINEAGE="hymenoptera"          # resolves to hymenoptera_odb12
DOWNLOAD_PATH="/data/busco_downloads/"
OUTDIR="/home/thiagomafra/projetos/asf/capixaba/sintenia"
REF_PREFIX="busco_mquad"       # change to busco_mscut when using M. scutellaris
THREADS=64
# --------------------------------

[[ -s "$ASM_HAPHIC" ]] || { echo "ERROR: HapHiC assembly not found: $ASM_HAPHIC"; exit 1; }
[[ -s "$REF" ]]        || { echo "ERROR: reference not found: $REF"; exit 1; }

mkdir -p "$OUTDIR"; cd "$OUTDIR"

set +u
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate busco
set -u

# BUSCO no assembly do M. capixaba
busco -i "$ASM_HAPHIC" -l "$LINEAGE" -m geno -c "$THREADS" --offline \
      --download_path "$DOWNLOAD_PATH" -o busco_mcap -f 2>&1 | tee busco_mcap.log

# BUSCO on the reference
busco -i "$REF" -l "$LINEAGE" -m geno -c "$THREADS" --offline \
      --download_path "$DOWNLOAD_PATH" -o "$REF_PREFIX" -f 2>&1 | tee "${REF_PREFIX}.log"

echo
echo "Tables generated:"
find busco_mcap "$REF_PREFIX" -name full_table.tsv
