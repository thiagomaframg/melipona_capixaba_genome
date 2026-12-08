#!/usr/bin/env bash
# 10_find_figures.sh — READ-ONLY.
# (A) mostra os dois BUSCO canonicos (genoma e anotacao) para fixar os valores certos.
# (B) lista figuras candidatas (pdf/png/svg/tif) nos diretorios de analise, com tamanho,
#     para escolhermos quais vao para as paginas assembly/annotation/repeats.
set -uo pipefail
PROJ="$HOME/projetos/asf/capixaba"
EGAPX="$PROJ/anotacao/egapx/out_Mcapixaba_final_egapx_rnaseq"

echo "===================== BUSCO canonicos ====================="
echo "[genoma] (busco_final):"
find "$PROJ" -path '*busco_final*' -name 'short_summary*.txt' 2>/dev/null | head -1 | while read -r f; do
  echo "  $f"; grep -E 'C:[0-9]' "$f" | head -1 | sed 's/^/    /'
done
echo "[anotacao] (out_Mcapixaba_final_egapx_rnaseq/busco_prot):"
find "$EGAPX/busco_prot" -name 'short_summary*.txt' 2>/dev/null | while read -r f; do
  echo "  $f"; grep -E 'C:[0-9]' "$f" | head -1 | sed 's/^/    /'
done

echo
echo "===================== Figuras candidatas ====================="
# diretorios de analise mais provaveis + pastas de manuscrito/figuras, se existirem
DIRS=(sintenia satelites blobtools montagem telomere_analysis gene_families anotacao \
      manuscrito figuras figures)
for d in "${DIRS[@]}"; do
  base="$PROJ/$d"
  [[ -d "$base" ]] || continue
  # figuras ate 4 niveis; ignora arquivos gigantes de dados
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
echo "Dica: nomes-chave a procurar -> karyotype/synteny, circos, snail/blob, contact/hic,"
echo "      chr03/gap, satellite, telomere, repeat_landscape."
echo "Me diga quais figuras usar e em qual pagina (assembly / annotation / repeats), com legenda."
