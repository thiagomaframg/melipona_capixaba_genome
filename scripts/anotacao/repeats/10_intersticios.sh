#!/usr/bin/env bash
set -uo pipefail

RMDIR="$HOME/projetos/asf/capixaba/anotacao/repeats/Mcapixaba_repeat_annotation"
ANALYSIS="${RMDIR}/trf_satellite_validation_final"
REV="${ANALYSIS}/07_revisao"
PREV="${ANALYSIS}/09_arrays_nao_atribuidos"
OUT="${ANALYSIS}/10_intersticios"
mkdir -p "$OUT"

P395="${REV}/period395.merged.bed"
SATU="${PREV}/sat_union.merged.bed"
GENOME="${RMDIR}/Mcapixaba.fasta"
INTERBED="${ANALYSIS}/04_repeatmasker_bed/Mcapixaba.interspersed.sorted.bed"

for f in "$P395" "$SATU" "$GENOME" "$INTERBED"; do
    [[ -s "$f" ]] || { echo "ERRO: ausente: $f"; exit 1; }
done
command -v bedtools >/dev/null || { echo "ERRO: bedtools ausente."; exit 1; }

echo "### 1. Extraindo intersticios (arrays 395 menos satelite anotado) ###"
bedtools subtract -a "$P395" -b "$SATU" 2>/dev/null \
    | sort -k1,1 -k2,2n > "${OUT}/intersticios.bed"

N=$(wc -l < "${OUT}/intersticios.bed")
BP=$(awk '{s+=$3-$2} END{print s+0}' "${OUT}/intersticios.bed")
echo "  intervalos: ${N}"
echo "  bp totais:  ${BP}"
awk -v b="$BP" 'BEGIN{printf "  esperado ~21.226.000 bp -> diferenca: %d\n", b-21225950}'
[[ "$N" -eq 0 ]] && exit 0

echo
echo "### 2. Distribuicao de comprimento ###"
awk '{print $3-$2}' "${OUT}/intersticios.bed" | sort -n > "${OUT}/lens.txt"
awk '{a[NR]=$1} END{
    printf "  n=%d  min=%d  Q1=%d  mediana=%d  Q3=%d  max=%d\n", \
           NR, a[1], a[int(NR*0.25)+1], a[int(NR*0.5)+1], a[int(NR*0.75)+1], a[NR]
}' "${OUT}/lens.txt"
echo "  histograma:"
awk '{
    L=$1
    if(L<50)b="<50"; else if(L<200)b="50-200"; else if(L<500)b="200-500";
    else if(L<1000)b="500-1k"; else if(L<5000)b="1k-5k"; else if(L<20000)b="5k-20k"; else b=">20k"
    n[b]++; s[b]+=L
} END{
    split("<50 50-200 200-500 500-1k 1k-5k 5k-20k >20k", o, " ")
    for(i=1;i<=7;i++){k=o[i]; if(n[k]) printf "    %-10s n=%-8d bp=%d\n", k, n[k], s[k]}
}' "${OUT}/lens.txt"

echo
echo "### 3. Borda de array vs interno ###"
bedtools intersect -a "${OUT}/intersticios.bed" -b "$P395" -wa -wb 2>/dev/null \
    > "${OUT}/intersticios_com_array.tsv"
awk -F'\t' '{
    rs=$2; re=$3; as=$5; ae=$6
    if(rs==as || re==ae){ e++; ebp+=re-rs } else { i++; ibp+=re-rs }
} END{
    t=e+i; tbp=ebp+ibp
    printf "  borda:   %d intervalos (%.1f%%), %d bp (%.1f%%)\n", e, e*100/t, ebp, ebp*100/tbp
    printf "  interno: %d intervalos (%.1f%%), %d bp (%.1f%%)\n", i, i*100/t, ibp, ibp*100/tbp
}' "${OUT}/intersticios_com_array.tsv"

echo
echo "### 4. GC e conteudo de N ###"
bedtools nuc -fi "$GENOME" -bed "${OUT}/intersticios.bed" 2>/dev/null \
    > "${OUT}/intersticios.nuc.tsv"
awk -F'\t' 'NR>1 {
    gc+=$8+$9; at+=$6+$10; nn+=$11; tot+=$13
} END{
    if(gc+at>0) printf "  GC medio: %.2f%%\n", gc*100/(gc+at)
    printf "  N totais: %d (%.3f%% dos intersticios)\n", nn, nn*100/tot
}' "${OUT}/intersticios.nuc.tsv"
echo "  referencia: McapSat02 GC=38,58%  |  genoma global GC=31,82%"

echo
echo "### 5. Sobreposicao com repetitivos interspersos ###"
bedtools intersect -a "${OUT}/intersticios.bed" -b "$INTERBED" -wo 2>/dev/null \
    > "${OUT}/intersticios_vs_interspersed.tsv"
if [[ -s "${OUT}/intersticios_vs_interspersed.tsv" ]]; then
    OVBP=$(awk -F'\t' '{s+=$NF} END{print s+0}' "${OUT}/intersticios_vs_interspersed.tsv")
    awk -v o="$OVBP" -v b="$BP" 'BEGIN{printf "  %d bp (%.1f%% dos intersticios) anotados como interspersos\n", o, o*100/b}'
    echo "  top 15 familias:"
    awk -F'\t' '{bp[$7]+=$NF} END{for(k in bp) printf "    %-45s %d bp\n", k, bp[k]}' \
        "${OUT}/intersticios_vs_interspersed.tsv" | sort -k2,2nr | head -15
else
    echo "  nenhuma sobreposicao com interspersos"
    echo "  -> intersticios NAO mascarados por nenhuma biblioteca"
fi

echo
echo "### 6. Arrays que mais concentram intersticio ###"
awk -F'\t' '{k=$4":"$5"-"$6; bp[k]+=$3-$2; alen[k]=$6-$5}
END{for(k in bp) printf "  %-35s %8d bp de %8d (%.1f%%)\n", k, bp[k], alen[k], bp[k]*100/alen[k]}' \
    "${OUT}/intersticios_com_array.tsv" | sort -k2,2nr | head -15

echo
echo "Saidas em: ${OUT}"
