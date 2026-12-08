#!/usr/bin/env bash
# 10_find_figures.sh — READ-ONLY.
# (A) shows the two canonical BUSCO results (genome and annotation) to fix the right values.
# (B) lists candidate figures (pdf/png/svg/tif) in the analysis directories, with size,
#     to choose which ones go to the assembly/annotation/repeats pages.
set -uo pipefail
PROJ="$HOME/projetos/asf/capixaba"
EGAPX="$PROJ/anotacao/egapx/out_Mcapixaba_final_egapx_rnaseq"

echo "===================== canonical BUSCO ====================="
echo "[genome] (busco_final):"
find "$PROJ" -path '*busco_final*' -name 'short_summary*.txt' 2>/dev/null | head -1 | while read -r f; do
  echo "  $f"; grep -E 'C:[0-9]' "$f" | head -1 | sed 's/^/    /'
done
echo "[annotation] (out_Mcapixaba_final_egapx_rnaseq/busco_prot):"
find "$EGAPX/busco_prot" -name 'short_summary*.txt' 2>/dev/null | while read -r f; do
  echo "  $f"; grep -E 'C:[0-9]' "$f" | head -1 | sed 's/^/    /'
done

echo
echo "===================== Candidate figures ====================="
# most likely analysis directories + manuscript/figure folders, if present
DIRS=(sintenia satelites blobtools montagem telomere_analysis gene_families anotacao \
      manuscrito figuras figures)
for d in "${DIRS[@]}"; do
  base="$PROJ/$d"
  [[ -d "$base" ]] || continue
  # figures up to 4 levels deep; skips huge data files
  found=$(find "$base" -maxdepth 4 -type f \
            \( -iname '*.pdf' -o -iname '*.png' -o -iname '*.svg' -o -iname '*.tif' -o -iname '*.tiff' \) \
            2>/dev/null)
  [[ -z "$found" ]] && continue
  echo "----- $d/"
  echo "$found" | while read -r f; do
    printf "  %6s  %s\n" "$(du -h "$f" 2>/dev/null | cut -f1)" "${f#$PROJ/}"
  done | sort -k2
done

echo
echo "Hint: key names to search for -> karyotype/synteny, circos, snail/blob, contact/hic,"
echo "      chr03/gap, satellite, telomere, repeat_landscape."
echo "Say which figures to use and on which page (assembly / annotation / repeats), with a caption."
