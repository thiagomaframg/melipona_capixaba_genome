#!/usr/bin/env bash
set -euo pipefail
export PATH="/home/thiagomafra/bin/anaconda3/envs/busco/bin:$PATH"

ROOT=~/projetos/asf/capixaba
ASM="$ROOT/sintenia/vs_mquadri/mcap_final_sorted.fa"
BAM="$ROOT/telomere_analysis/hifi_vs_final.bam"
SATGFF="$ROOT/anotacao/repeats/Mcapixaba_repeat_annotation/Mcapixaba.satellites.gff"
GENEGFF="$ROOT/anotacao/egapx/out_Mcapixaba_final_egapx_rnaseq/complete.genomic.gff"
OUT="$ROOT/circulares"; mkdir -p "$OUT"

CIRC=(ptg000831c_1 ptg001783c_1)

# PREENCHER: FASTA do mitogenoma (o .gb anotado tambem serve, converto depois)
MITO=""

for f in "$ASM" "$BAM" "$SATGFF" "$GENEGFF"; do
  [[ -s "$f" ]] || { echo "ERRO: ausente -> $f"; exit 1; }
done
[[ -s "$ASM.fai" ]] || samtools faidx "$ASM"

printf "%s\n" "${CIRC[@]}" > "$OUT/circ_ids.txt"
seqkit grep -f "$OUT/circ_ids.txt" "$ASM" > "$OUT/circ.fa"
n=$(grep -c '^>' "$OUT/circ.fa")
(( n == ${#CIRC[@]} )) || { echo "ERRO: esperados ${#CIRC[@]}, extraidos $n"; exit 1; }

echo "== comprimento e GC =="
echo "  (GC do assembly retido ~31.8%; haplotigos removidos ~38.3%)"
seqkit fx2tab -nlg "$OUT/circ.fa" | awk -F'\t' '{printf "  %s\tlen=%s\tGC=%.2f%%\n",$1,$2,$3}'

echo; echo "== cobertura HiFi (mediana) =="
GW=$(cat "$ROOT/telomere_analysis/genomewide_median.txt" 2>/dev/null || echo "n/a")
echo "  mediana genomewide: $GW"
for c in "${CIRC[@]}"; do
  med=$(samtools depth -a -r "$c" "$BAM" | awk '{print $3}' | sort -n \
        | awk '{a[NR]=$1} END{if(NR)print (NR%2? a[(NR+1)/2] : (a[NR/2]+a[NR/2+1])/2); else print 0}')
  echo -e "  ${c}\tmediana=${med}"
done

echo; echo "== fracao satelite =="
for c in "${CIRC[@]}"; do
  L=$(awk -F'\t' -v c="$c" '$1==c{print $2}' "$ASM.fai")
  S=$(awk -F'\t' -v c="$c" '!/^#/ && $1==c {s+=$5-$4+1} END{print s+0}' "$SATGFF")
  awk -v c="$c" -v s="$S" -v l="$L" 'BEGIN{printf "  %s\tsat=%d bp (%.1f%%)\n",c,s,(l?100*s/l:0)}'
done

echo; echo "== genes anotados (EGAPx) =="
for c in "${CIRC[@]}"; do
  echo -e "  ${c}\tgenes=$(awk -F'\t' -v c="$c" '!/^#/ && $1==c && $3=="gene"' "$GENEGFF" | wc -l)"
done

echo; echo "== homologia contra o mitogenoma =="
if [[ -n "$MITO" && -s "$MITO" ]]; then
  minimap2 -x asm20 -t 8 "$MITO" "$OUT/circ.fa" > "$OUT/vs_mito.paf" 2>/dev/null
  if [[ -s "$OUT/vs_mito.paf" ]]; then
    awk -F'\t' '{printf "  %s len=%d  aln=%d (%.1f%% do contig)  ident=%.1f%%  alvo=%s\n",
                 $1,$2,$11,100*$11/$2,100*$10/$11,$6}' "$OUT/vs_mito.paf"
  else
    echo "  nenhum hit -> nenhum dos dois e mitocondrial"
  fi
else
  echo "  PULADO: defina MITO. Procure com:"
  echo "    find ~ -iname '*mitogenome*' -o -iname '*mitocond*' | grep -i capixaba"
fi
