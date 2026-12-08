#!/usr/bin/env bash
# 01_busco_sintenia.sh
set -euo pipefail

ASM_HAPHIC="/home/thiagomafra/projetos/asf/capixaba/montagem/hic_scaffold/haphic_run/hifiasm9_correctedV2/04.build_out/04.build/scaffolds.fa"
REF_MQUAD="/home/thiagomafra/projetos/asf/Mscutellaris_colab/Mquad_v1.0.fasta.masked.renamed.fasta"
LINHAGEM="hymenoptera_odb12"
OUTDIR="/home/thiagomafra/projetos/asf/capixaba/sintenia"
THREADS=60

[[ -s "$ASM_HAPHIC" ]] || { echo "ERRO: assembly HapHiC nao encontrado"; exit 1; }
[[ -s "$REF_MQUAD"  ]] || { echo "ERRO: referencia nao encontrada"; exit 1; }

mkdir -p "$OUTDIR"; cd "$OUTDIR"

#set +u; source ~/miniconda3/etc/profile.d/conda.sh; conda activate busco; set -u

busco -i "$ASM_HAPHIC" -l "$LINHAGEM" -m genome -c "$THREADS" --download_path /data/busco_downloads \
      -o busco_mcap --offline 2>&1 | tee busco_mcap.log

busco -i "$REF_MQUAD" -l "$LINHAGEM" -m genome -c "$THREADS" --download_path /data/busco_downloads \
      -o busco_mquad --offline 2>&1 | tee busco_mquad.log
