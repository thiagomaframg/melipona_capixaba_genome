#!/usr/bin/env bash
# 03_dotplot.sh — filtered genome-genome alignment (synteny confirmation)
set -euo pipefail

# ---------- CONFIGURE ----------
ASM="/home/thiagomafra/projetos/asf/capixaba/sintenia/mcap_final_sorted.fa"
REF="/home/thiagomafra/projetos/asf/capixaba/sintenia/ref/Mquad_v1.0.wrapped.fa"
OUT="/home/thiagomafra/projetos/asf/capixaba/sintenia/mcap_vs_mquad.paf"
THREADS=60
MIN_LEN=10000      # minimum alignment length
MIN_MAPQ=30        # minimum quality
# --------------------------------

[[ -s "$ASM" ]] || { echo "ERROR: assembly not found: $ASM"; exit 1; }
[[ -s "$REF" ]] || { echo "ERROR: reference not found: $REF"; exit 1; }

set +u
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate yahs
set -u

minimap2 -x asm20 -t "$THREADS" --secondary=no "$REF" "$ASM" > "$OUT"

# anti-satellite filter: without it the dotplot becomes a cloud in a 73% repetitive genome
awk -v l="$MIN_LEN" -v q="$MIN_MAPQ" '$11 >= l && $12 >= q' "$OUT" > "${OUT%.paf}.filt.paf"

echo
wc -l "$OUT" "${OUT%.paf}.filt.paf"
echo "Upload the .filt.paf to D-GENIES (https://dgenies.toulouse.inra.fr) to view it."
