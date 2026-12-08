#!/usr/bin/env bash
# 03_dotplot.sh — alinhamento genoma-genoma filtrado (confirmacao de sintenia)
set -euo pipefail

# ---------- CONFIGURAR ----------
ASM="/home/thiagomafra/projetos/asf/capixaba/sintenia/mcap_final_sorted.fa"
REF="/home/thiagomafra/projetos/asf/capixaba/sintenia/ref/Mquad_v1.0.wrapped.fa"
OUT="/home/thiagomafra/projetos/asf/capixaba/sintenia/mcap_vs_mquad.paf"
THREADS=60
MIN_LEN=10000      # comprimento minimo do alinhamento
MIN_MAPQ=30        # qualidade minima
# --------------------------------

[[ -s "$ASM" ]] || { echo "ERRO: assembly nao encontrado: $ASM"; exit 1; }
[[ -s "$REF" ]] || { echo "ERRO: referencia nao encontrada: $REF"; exit 1; }

set +u
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate yahs
set -u

minimap2 -x asm20 -t "$THREADS" --secondary=no "$REF" "$ASM" > "$OUT"

# filtro anti-satelite: sem ele o dotplot vira nuvem num genoma 73% repetitivo
awk -v l="$MIN_LEN" -v q="$MIN_MAPQ" '$11 >= l && $12 >= q' "$OUT" > "${OUT%.paf}.filt.paf"

echo
wc -l "$OUT" "${OUT%.paf}.filt.paf"
echo "Suba o .filt.paf no D-GENIES (https://dgenies.toulouse.inra.fr) para visualizar."
