#!/usr/bin/env bash
set -uo pipefail

RMDIR="$HOME/projetos/asf/capixaba/anotacao/repeats/Mcapixaba_repeat_annotation"
ANALYSIS="${RMDIR}/trf_satellite_validation_final"
OUT="${ANALYSIS}/13_reclassificacao_exata"
mkdir -p "$OUT"

INTEROUT="${RMDIR}/Mcapixaba.interspersed.out"
INTERBED="${ANALYSIS}/04_repeatmasker_bed/Mcapixaba.interspersed.sorted.bed"
INTERSTICIOS="${ANALYSIS}/10_intersticios/intersticios.bed"
HITS="${ANALYSIS}/10_intersticios/intersticios_vs_interspersed.tsv"
GENOME_BP=1367608389

for f in "$INTEROUT" "$INTERBED" "$INTERSTICIOS" "$HITS"; do
    [[ -s "$f" ]] || { echo "ERRO: ausente: $f"; exit 1; }
done
command -v bedtools >/dev/null || { echo "ERRO: bedtools ausente."; exit 1; }

sort -k1,1 -k2,2n "$INTERSTICIOS" > "${OUT}/intersticios.sorted.bed"

echo "### 1. Mapa familia -> classe ###"
awk 'FNR>3 && NF>=11 {print $10"\t"$11}' "$INTEROUT" | sort -u > "${OUT}/fam2class.tsv"
echo "  familias com classe: $(wc -l < "${OUT}/fam2class.tsv")"

echo
echo "### 2. Total merged de interspersos (validacao vs .tbl = 126.897.960) ###"
sort -k1,1 -k2,2n "$INTERBED" | bedtools merge > "${OUT}/interspersed.merged.bed"
TOT_INTER=$(awk '{s+=$3-$2} END{print s+0}' "${OUT}/interspersed.merged.bed")
awk -v t="$TOT_INTER" 'BEGIN{printf "  merged: %d bp   (diferenca vs .tbl: %d)\n", t, t-126897960}'

echo
echo "### 3. Confinamento por familia (merged, exato) ###"
cut -f7 "$HITS" | sort -u > "${OUT}/fams_int.txt"
echo "  familias presentes nos intersticios: $(wc -l < "${OUT}/fams_int.txt")"

: > "${OUT}/confinamento.tsv"
while read -r fam; do
    awk -F'\t' -v f="$fam" '$4==f' "$INTERBED" | sort -k1,1 -k2,2n \
        | bedtools merge > "${OUT}/.tmp_fam.bed" 2>/dev/null
    TOT=$(awk '{s+=$3-$2} END{print s+0}' "${OUT}/.tmp_fam.bed")
    [[ "$TOT" -eq 0 ]] && continue
    IN=$(bedtools intersect -a "${OUT}/.tmp_fam.bed" -b "${OUT}/intersticios.sorted.bed" 2>/dev/null \
         | sort -k1,1 -k2,2n | bedtools merge | awk '{s+=$3-$2} END{print s+0}')
    awk -v f="$fam" -v t="$TOT" -v i="$IN" 'BEGIN{printf "%s\t%d\t%d\t%.2f\n", f, t, i, i*100/t}' \
        >> "${OUT}/confinamento.tsv"
done < "${OUT}/fams_int.txt"
rm -f "${OUT}/.tmp_fam.bed"

sort -k4,4nr "${OUT}/confinamento.tsv" > "${OUT}/confinamento.sorted.tsv"
echo "  familia                    total_bp   int_bp  confin%"
head -20 "${OUT}/confinamento.sorted.tsv" | awk -F'\t' '{printf "  %-25s %9d %8d %7.1f%%\n",$1,$2,$3,$4}'

echo
echo "### 4. Familias >=90% confinadas ###"
awk -F'\t' '$4>=90 {print $1}' "${OUT}/confinamento.tsv" | sort -u > "${OUT}/fams_confinadas.txt"
echo "  n = $(wc -l < "${OUT}/fams_confinadas.txt")"

awk -F'\t' 'NR==FNR{k[$1]=1; next} ($4 in k)' \
    "${OUT}/fams_confinadas.txt" "$INTERBED" | sort -k1,1 -k2,2n > "${OUT}/confinadas.bed"

bedtools intersect -a "${OUT}/confinadas.bed" -b "${OUT}/intersticios.sorted.bed" 2>/dev/null \
    | sort -k1,1 -k2,2n | bedtools merge > "${OUT}/reclassificar.merged.bed"
RECLASS=$(awk '{s+=$3-$2} END{print s+0}' "${OUT}/reclassificar.merged.bed")
awk -v r="$RECLASS" -v G="$GENOME_BP" 'BEGIN{
    printf "  bp a reclassificar (MERGED, exato): %d  (%.4f%% do genoma)\n", r, r*100/G
    printf "  estimativa bruta anterior:          20144177  (diferenca: %d)\n", 20144177-r
}'

echo
echo "### 5. Totais merged por classe ###"
cut -f4 "$INTERBED" | sort -u > "${OUT}/all_fams.txt"
awk -F'\t' 'NR==FNR{c[$1]=$2; next} {cls=($1 in c ? c[$1] : "(sem classe)"); print cls"\t"$1}' \
    "${OUT}/fam2class.tsv" "${OUT}/all_fams.txt" | sort -u > "${OUT}/class_fam.tsv"

printf "  %-22s %14s %14s %14s\n" classe antes reclassificado depois
cut -f1 "${OUT}/class_fam.tsv" | sort -u | while read -r cls; do
    awk -F'\t' -v c="$cls" '$1==c {print $2}' "${OUT}/class_fam.tsv" | sort -u > "${OUT}/.tmp_cf.txt"
    awk -F'\t' 'NR==FNR{k[$1]=1; next} ($4 in k)' "${OUT}/.tmp_cf.txt" "$INTERBED" \
        | sort -k1,1 -k2,2n | bedtools merge > "${OUT}/.tmp_cls.bed" 2>/dev/null
    A=$(awk '{s+=$3-$2} END{print s+0}' "${OUT}/.tmp_cls.bed")
    [[ "$A" -eq 0 ]] && continue
    R=$(bedtools intersect -a "${OUT}/.tmp_cls.bed" -b "${OUT}/reclassificar.merged.bed" 2>/dev/null \
        | sort -k1,1 -k2,2n | bedtools merge | awk '{s+=$3-$2} END{print s+0}')
    awk -v c="$cls" -v a="$A" -v r="$R" 'BEGIN{printf "  %-22s %14d %14d %14d\n", c, a, r, a-r}'
done | sort -k2,2nr
rm -f "${OUT}/.tmp_cf.txt" "${OUT}/.tmp_cls.bed"

echo
echo "### 6. Numeros finais ###"
awk -v t="$TOT_INTER" -v r="$RECLASS" -v G="$GENOME_BP" 'BEGIN{
    sat=1001323622
    printf "  interspersos antes:        %12d  (%.2f%%)\n", t, t*100/G
    printf "  reclassificado:            %12d  (%.2f%%)\n", r, r*100/G
    printf "  interspersos depois:       %12d  (%.2f%%)\n", t-r, (t-r)*100/G
    printf "  array satelital antes:     %12d  (%.2f%%)\n", sat, sat*100/G
    printf "  array satelital depois:    %12d  (%.2f%%)\n", sat+r, (sat+r)*100/G
    printf "  fracao nao-satelite:       %12d\n", 351451024-r
    printf "  interspersos / nao-sat:    %.2f%%\n", (t-r)*100/(351451024-r)
}'

echo
echo "Saidas em: ${OUT}"
