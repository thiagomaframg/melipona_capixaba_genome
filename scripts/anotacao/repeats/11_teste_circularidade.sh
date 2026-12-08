#!/usr/bin/env bash
set -uo pipefail

RMDIR="$HOME/projetos/asf/capixaba/anotacao/repeats/Mcapixaba_repeat_annotation"
ANALYSIS="${RMDIR}/trf_satellite_validation_final"
PREV09="${ANALYSIS}/09_arrays_nao_atribuidos"
PREV10="${ANALYSIS}/10_intersticios"
OUT="${ANALYSIS}/11_circularidade"
mkdir -p "$OUT"

RMLIB="${RMDIR}/Mcapixaba.repeatmodeler.consensi.fa.classified"
SATFA="${RMDIR}/Mcapixaba.known_satellites.fa"
GENOME="${RMDIR}/Mcapixaba.fasta"
INTERBED="${ANALYSIS}/04_repeatmasker_bed/Mcapixaba.interspersed.sorted.bed"
SATU="${PREV09}/sat_union.merged.bed"
INTERSTICIOS="${PREV10}/intersticios.bed"
HITSTSV="${PREV10}/intersticios_vs_interspersed.tsv"

for f in "$RMLIB" "$SATFA" "$GENOME" "$INTERBED" "$SATU" "$INTERSTICIOS" "$HITSTSV"; do
    [[ -s "$f" ]] || { echo "ERRO: ausente: $f"; exit 1; }
done
for p in bedtools blastn makeblastdb; do
    command -v "$p" >/dev/null || { echo "ERRO: $p ausente."; exit 1; }
done

TOPN=15

echo "############ 1. Familias que mais ocupam intersticios ############"
awk -F'\t' '{bp[$7]+=$NF} END{for(k in bp) print k"\t"bp[k]}' "$HITSTSV" \
    | sort -k2,2nr | head -"$TOPN" > "${OUT}/top_families.tsv"
cat "${OUT}/top_families.tsv"

echo
echo "############ 2. Extraindo consensos dessas familias ############"
cut -f1 "${OUT}/top_families.tsv" > "${OUT}/top_family_names.txt"
awk 'NR==FNR { want[$1]=1; next }
/^>/ {
    hdr=substr($0,2); split(hdr,a,"#"); nm=a[1]
    keep = (nm in want)
    if (keep) print ">"nm
    next
}
keep { print }' "${OUT}/top_family_names.txt" "$RMLIB" > "${OUT}/top_families.fa"
echo "  consensos extraidos: $(grep -c '^>' "${OUT}/top_families.fa")"
echo "  (se menor que ${TOPN}, alguma familia nao esta na biblioteca)"

echo
echo "############ 3. TESTE A: consensos das familias vs satelites ############"
makeblastdb -in "$SATFA" -dbtype nucl -out "${OUT}/sat_db" \
    > "${OUT}/makeblastdb.sat.log" 2>&1
blastn -query "${OUT}/top_families.fa" -db "${OUT}/sat_db" \
    -task blastn -dust no -soft_masking false -evalue 1e-3 -word_size 7 \
    -outfmt '6 qseqid sseqid pident length qlen slen qcovs evalue bitscore' \
    -max_target_seqs 10 > "${OUT}/families_vs_satellites.tsv" 2>/dev/null

if [[ -s "${OUT}/families_vs_satellites.tsv" ]]; then
    printf "  %-22s %-28s %7s %7s %7s %7s\n" familia satelite ident aln_len qlen qcov
    sort -k1,1 -k9,9nr "${OUT}/families_vs_satellites.tsv" \
      | awk -F'\t' '!seen[$1]++ {printf "  %-22s %-28s %6.1f%% %7d %7d %6d%%\n", $1,$2,$3,$4,$5,$7}'
else
    echo "  NENHUM hit -> familias NAO sao satelite-derivadas (circularidade descartada)"
fi

echo
echo "############ 4. TESTE B: onde estao as copias, dentro ou fora do satelite ############"
printf "  %-22s %12s %12s %8s %12s %8s\n" familia total_bp dentro_bp pct_dentro fora_bp pct_fora
while read -r fam _; do
    awk -F'\t' -v f="$fam" '$4==f' "$INTERBED" | sort -k1,1 -k2,2n \
        | bedtools merge > "${OUT}/fam_${fam}.merged.bed" 2>/dev/null
    TOT=$(awk '{s+=$3-$2} END{print s+0}' "${OUT}/fam_${fam}.merged.bed")
    [[ "$TOT" -eq 0 ]] && { printf "  %-22s (sem copias no BED de interspersos)\n" "$fam"; continue; }
    IN=$(bedtools intersect -a "${OUT}/fam_${fam}.merged.bed" -b "$SATU" 2>/dev/null \
         | awk '{s+=$3-$2} END{print s+0}')
    awk -v f="$fam" -v t="$TOT" -v i="$IN" 'BEGIN{
        printf "  %-22s %12d %12d %7.1f%% %12d %7.1f%%\n", f, t, i, i*100/t, t-i, (t-i)*100/t
    }'
done < "${OUT}/top_families.tsv"
echo
echo "  LEITURA: pct_dentro > 90% -> familia existe quase so dentro de arrays de"
echo "  satelite -> satelite-derivada. pct_fora alto -> TE genuino que compartilha"
echo "  segmento curto com o satelite."

echo
echo "############ 5. TESTE C: sequencia dos intersticios vs McapSat02 ############"
awk '$3-$2 >= 40' "$INTERSTICIOS" | shuf -n 5000 --random-source=<(yes) \
    | sort -k1,1 -k2,2n > "${OUT}/intersticios.sample.bed"
echo "  amostra: $(wc -l < "${OUT}/intersticios.sample.bed") intervalos (>=40 bp)"

bedtools getfasta -fi "$GENOME" -bed "${OUT}/intersticios.sample.bed" \
    -fo "${OUT}/intersticios.sample.fa" 2>/dev/null

blastn -query "${OUT}/intersticios.sample.fa" -db "${OUT}/sat_db" \
    -task blastn -dust no -soft_masking false -evalue 1e-3 -word_size 7 \
    -outfmt '6 qseqid sseqid pident length qlen qcovs evalue' \
    -max_target_seqs 5 > "${OUT}/intersticios_vs_satellites.tsv" 2>/dev/null

NQ=$(grep -c '^>' "${OUT}/intersticios.sample.fa")
NH=$(cut -f1 "${OUT}/intersticios_vs_satellites.tsv" | sort -u | wc -l)
awk -v q="$NQ" -v h="$NH" 'BEGIN{printf "  com hit em satelite: %d/%d (%.1f%%)\n", h, q, h*100/q}'
echo "  por satelite:"
awk -F'\t' '!seen[$1]++ {n[$2]++} END{for(k in n) printf "    %-30s %d\n", k, n[k]}' \
    "${OUT}/intersticios_vs_satellites.tsv"
echo "  identidade (melhor hit por intersticio):"
sort -k1,1 -k7,7g "${OUT}/intersticios_vs_satellites.tsv" \
  | awk -F'\t' '!s[$1]++ {b=int($3/5)*5; c[b]++} END{for(k in c) printf "    %d-%d%%: %d\n", k, k+5, c[k]}' \
  | sort -n

echo
echo "############ 6. TESTE D: fase dos intersticios no array ############"
awk -F'\t' 'BEGIN{OFS="\t"}
{
    if ($1==prev_seq) { d=$2-prev_start; if (d>0 && d<5000) print d }
    prev_seq=$1; prev_start=$2
}' "$INTERSTICIOS" > "${OUT}/spacings.txt"

echo "  n espacamentos (<5 kb, mesmo seqid): $(wc -l < "${OUT}/spacings.txt")"
sort -n "${OUT}/spacings.txt" | awk '{a[NR]=$1} END{
    printf "  mediana=%d  Q1=%d  Q3=%d\n", a[int(NR*0.5)+1], a[int(NR*0.25)+1], a[int(NR*0.75)+1]
}'
echo "  20 espacamentos exatos mais frequentes:"
sort -n "${OUT}/spacings.txt" | uniq -c | sort -k1,1nr | head -20 \
    | awk '{printf "    %6d bp   n=%-8d  /197=%.2f  /395=%.2f\n", $2, $1, $2/197, $2/395}'

echo
echo "  distribuicao modulo 197 (uniforme = sem fase; picos = fase travada):"
awk '{print $1%197}' "${OUT}/spacings.txt" | sort -n | uniq -c | sort -k1,1nr | head -10 \
    | awk '{printf "    resto=%-4d n=%d\n", $2, $1}'
echo "  distribuicao modulo 395:"
awk '{print $1%395}' "${OUT}/spacings.txt" | sort -n | uniq -c | sort -k1,1nr | head -10 \
    | awk '{printf "    resto=%-4d n=%d\n", $2, $1}'

echo
echo "Saidas em: ${OUT}"
