#!/usr/bin/env bash
set -euo pipefail

RMDIR="$HOME/projetos/asf/capixaba/anotacao/repeats/Mcapixaba_repeat_annotation"
ANALYSIS="${RMDIR}/trf_satellite_validation_final"
OUT="${ANALYSIS}/07_revisao"
GENOME_BP=1367608389

mkdir -p "$OUT"

PERIOD_SUMMARY="${ANALYSIS}/06_summaries/Mcapixaba.TRF.period_summary.tsv"
BED_395="${ANALYSIS}/01_trf/Mcapixaba.TRF.period_395.bed"
BED_SAT02="${ANALYSIS}/04_repeatmasker_bed/Mcapixaba.McapSat02.sorted.bed"
SAT_OUT="${RMDIR}/Mcapixaba.satellites.out"
FAI="${RMDIR}/Mcapixaba.fasta.fai"

BED_SAT01="${OUT}/Mcapixaba.McapSat01.sorted.bed"   # gerado abaixo (nao existia)

for f in "$PERIOD_SUMMARY" "$BED_395" "$BED_SAT02" "$SAT_OUT" "$FAI"; do
    if [[ ! -s "$f" ]]; then
        echo "ERRO: nao encontrado ou vazio: $f"
        echo "Conteudo do diretorio pai:"
        ls -1 "$(dirname "$f")" 2>/dev/null || echo "  (diretorio inexistente)"
        exit 1
    fi
done

command -v bedtools >/dev/null || { echo "ERRO: bedtools nao encontrado."; exit 1; }

echo "############ 0. GERANDO BED DE McapSat01 (ausente na analise original) ############"
echo "Fonte: ${SAT_OUT}"
echo "Motivo: 04_repeatmasker_bed/ contem apenas o BED de McapSat02. As analises"
echo "de McapSat01 no manual usaram o BED do BLAST, evidencia mais fraca."
awk 'NR>3 && NF>=11 && $10 ~ /McapSat01/ {
    strand = ($9=="C") ? "-" : "+"
    printf "%s\t%d\t%d\t%s\t%s\t%s\n", $5, $6-1, $7, $10, $1, strand
}' "$SAT_OUT" | sort -k1,1 -k2,2n > "$BED_SAT01"

N01=$(wc -l < "$BED_SAT01")
BP01=$(awk '{s+=$3-$2} END{print s+0}' "$BED_SAT01")
echo "  hits: ${N01}   bp bruto: ${BP01}"
awk -v b="$BP01" 'BEGIN{
    ref=707916910
    printf "  referencia confirmada: %d bp   diferenca: %d bp\n", ref, b-ref
    if (b<ref*0.99 || b>ref*1.01) print "  *** AVISO: divergencia >1%, verificar antes de prosseguir ***"
}'

BP02_CHK=$(awk '{s+=$3-$2} END{print s+0}' "$BED_SAT02")
echo "  checagem do BED preexistente de McapSat02: ${BP02_CHK} bp"
awk -v b="$BP02_CHK" 'BEGIN{
    ref=293484363
    printf "  referencia confirmada: %d bp   diferenca: %d bp\n", ref, b-ref
    if (b<ref*0.99 || b>ref*1.01) print "  *** AVISO: BED de McapSat02 nao bate com o .out; convencoes podem diferir ***"
}'
echo

echo "############ 1. DIAGNOSTICO DE COLUNAS (Etapa 16) ############"
for f in "${ANALYSIS}"/02_blast_genome/*_vs_genome.filtered.bed \
         "${ANALYSIS}"/04_repeatmasker_bed/Mcapixaba.interspersed.sorted.bed; do
    [[ -s "$f" ]] || continue
    printf "%-60s %s colunas\n" "$(basename "$f")" \
        "$(head -1 "$f" | awk -F'\t' '{print NF}')"
done
echo "-> Se o BED do BLAST tiver 9 colunas, os indices \$13/\$14 da Etapa 16 estao CORRETOS."
echo

echo "############ 2. PERIODOS DOMINANTES (top 25) ############"
head -1 "$PERIOD_SUMMARY"
tail -n +2 "$PERIOD_SUMMARY" | sort -t$'\t' -k3,3nr | head -25
echo

echo "############ 3. PERIODOS DIAGNOSTICOS DE HOR ############"
echo "(197=monomero, 394/395=dimero, 591/592=trimero, 788/789=tetramero)"
head -1 "$PERIOD_SUMMARY"
awk -F'\t' 'NR>1 && ($1==196||$1==197||$1==198||$1==394||$1==395||$1==591||$1==592||$1==788||$1==789||$1==985||$1==986)' \
    "$PERIOD_SUMMARY" | sort -t$'\t' -k1,1n
echo

echo "############ 4. TOTAL DE BASES DOS ARRAYS DE 395 bp ############"
awk -F'\t' -v G="$GENOME_BP" 'NR>1 && $1==395 {
    printf "period=%s  n_arrays=%s  total_array_bp=%s  (%.2f%% do genoma)\n", $1,$2,$3,$3*100/G
}' "$PERIOD_SUMMARY"
BP395_MERGED=$(bedtools merge -i <(sort -k1,1 -k2,2n "$BED_395") | awk '{s+=$3-$2} END{print s+0}')
echo "total merged (nao redundante): ${BP395_MERGED} bp"
awk -v b="$BP395_MERGED" -v G="$GENOME_BP" 'BEGIN{printf "  = %.2f%% do genoma\n", b*100/G}'
echo

echo "############ 5. SOBREPOSICOES DEDUPLICADAS ############"
bedtools merge -i <(sort -k1,1 -k2,2n "$BED_395")   > "${OUT}/period395.merged.bed"
bedtools merge -i <(sort -k1,1 -k2,2n "$BED_SAT01") > "${OUT}/McapSat01.merged.bed"
bedtools merge -i <(sort -k1,1 -k2,2n "$BED_SAT02") > "${OUT}/McapSat02.merged.bed"

for sat in McapSat01 McapSat02; do
    TOT=$(awk '{s+=$3-$2} END{print s+0}' "${OUT}/${sat}.merged.bed")
    OV=$(bedtools intersect -a "${OUT}/${sat}.merged.bed" \
                            -b "${OUT}/period395.merged.bed" \
         | awk '{s+=$3-$2} END{print s+0}')
    awk -v s="$sat" -v t="$TOT" -v o="$OV" -v b="$BP395_MERGED" -v G="$GENOME_BP" 'BEGIN{
        printf "%s:\n", s
        printf "  total merged:              %d bp (%.2f%% do genoma)\n", t, t*100/G
        printf "  dentro de arrays 395 bp:   %d bp\n", o
        printf "  -> %.2f%% de %s esta em arrays de 395 bp   [DIRECAO CHAVE]\n", (t>0? o*100/t : 0), s
        printf "  -> %.2f%% dos arrays de 395 bp e %s\n", (b>0? o*100/b : 0), s
    }'
    echo
done

echo "############ 6. DISTRIBUICAO CROMOSSOMICA ############"
sort -k2,2nr "$FAI" | head -9 | cut -f1,2 > "${OUT}/top9_seqs.tsv"
echo "9 maiores sequencias (pseudocromossomos presumidos):"
cat "${OUT}/top9_seqs.tsv"
echo

{
printf "seqid\tseq_len\tMcapSat01_bp\tMcapSat01_pct\tMcapSat02_bp\tMcapSat02_pct\n"
while IFS=$'\t' read -r seqid seqlen; do
    s1=$(awk -v s="$seqid" '$1==s {t+=$3-$2} END{print t+0}' "${OUT}/McapSat01.merged.bed")
    s2=$(awk -v s="$seqid" '$1==s {t+=$3-$2} END{print t+0}' "${OUT}/McapSat02.merged.bed")
    awk -v a="$seqid" -v L="$seqlen" -v x="$s1" -v y="$s2" 'BEGIN{
        printf "%s\t%d\t%d\t%.2f\t%d\t%.2f\n", a, L, x, x*100/L, y, y*100/L
    }'
done < "${OUT}/top9_seqs.tsv"
} | tee "${OUT}/satellite_distribution_by_chromosome.tsv"
echo

cut -f1 "${OUT}/top9_seqs.tsv" | sort -u > "${OUT}/top9_ids.txt"
for sat in McapSat01 McapSat02; do
    IN=$(awk 'NR==FNR{k[$1]=1; next} ($1 in k){t+=$3-$2} END{print t+0}' \
         "${OUT}/top9_ids.txt" "${OUT}/${sat}.merged.bed")
    TOT=$(awk '{s+=$3-$2} END{print s+0}' "${OUT}/${sat}.merged.bed")
    awk -v s="$sat" -v i="$IN" -v t="$TOT" 'BEGIN{
        printf "%s: %.1f%% nos 9 pseudocromossomos, %.1f%% em contigs nao ancorados\n", \
               s, i*100/t, (t-i)*100/t
    }'
done

echo
echo "Saidas em: ${OUT}"
