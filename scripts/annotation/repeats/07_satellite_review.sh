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

BED_SAT01="${OUT}/Mcapixaba.McapSat01.sorted.bed"   # generated below (did not exist)

for f in "$PERIOD_SUMMARY" "$BED_395" "$BED_SAT02" "$SAT_OUT" "$FAI"; do
    if [[ ! -s "$f" ]]; then
        echo "ERROR: not found or empty: $f"
        echo "Contents of the parent directory:"
        ls -1 "$(dirname "$f")" 2>/dev/null || echo "  (directory does not exist)"
        exit 1
    fi
done

command -v bedtools >/dev/null || { echo "ERROR: bedtools not found."; exit 1; }

echo "############ 0. BUILDING McapSat01 BED (missing from the original analysis) ############"
echo "Source: ${SAT_OUT}"
echo "Reason: 04_repeatmasker_bed/ holds only the McapSat02 BED. The McapSat01"
echo "analyses in the manual used the BLAST BED, weaker evidence."
awk 'NR>3 && NF>=11 && $10 ~ /McapSat01/ {
    strand = ($9=="C") ? "-" : "+"
    printf "%s\t%d\t%d\t%s\t%s\t%s\n", $5, $6-1, $7, $10, $1, strand
}' "$SAT_OUT" | sort -k1,1 -k2,2n > "$BED_SAT01"

N01=$(wc -l < "$BED_SAT01")
BP01=$(awk '{s+=$3-$2} END{print s+0}' "$BED_SAT01")
echo "  hits: ${N01}   raw bp: ${BP01}"
awk -v b="$BP01" 'BEGIN{
    ref=707916910
    printf "  confirmed reference: %d bp   difference: %d bp\n", ref, b-ref
    if (b<ref*0.99 || b>ref*1.01) print "  *** WARNING: divergence >1%, check before proceeding ***"
}'

BP02_CHK=$(awk '{s+=$3-$2} END{print s+0}' "$BED_SAT02")
echo "  check of the pre-existing McapSat02 BED: ${BP02_CHK} bp"
awk -v b="$BP02_CHK" 'BEGIN{
    ref=293484363
    printf "  confirmed reference: %d bp   difference: %d bp\n", ref, b-ref
    if (b<ref*0.99 || b>ref*1.01) print "  *** WARNING: McapSat02 BED does not match the .out; conventions may differ ***"
}'
echo

echo "############ 1. COLUMN DIAGNOSTICS (Step 16) ############"
for f in "${ANALYSIS}"/02_blast_genome/*_vs_genome.filtered.bed \
         "${ANALYSIS}"/04_repeatmasker_bed/Mcapixaba.interspersed.sorted.bed; do
    [[ -s "$f" ]] || continue
    printf "%-60s %s columns\n" "$(basename "$f")" \
        "$(head -1 "$f" | awk -F'\t' '{print NF}')"
done
echo "-> If the BLAST BED has 9 columns, indices \$13/\$14 of Step 16 are CORRECT."
echo

echo "############ 2. DOMINANT PERIODS (top 25) ############"
head -1 "$PERIOD_SUMMARY"
tail -n +2 "$PERIOD_SUMMARY" | sort -t$'\t' -k3,3nr | head -25
echo

echo "############ 3. DIAGNOSTIC HOR PERIODS ############"
echo "(197=monomer, 394/395=dimer, 591/592=trimer, 788/789=tetramer)"
head -1 "$PERIOD_SUMMARY"
awk -F'\t' 'NR>1 && ($1==196||$1==197||$1==198||$1==394||$1==395||$1==591||$1==592||$1==788||$1==789||$1==985||$1==986)' \
    "$PERIOD_SUMMARY" | sort -t$'\t' -k1,1n
echo

echo "############ 4. TOTAL BASES OF THE 395 bp ARRAYS ############"
awk -F'\t' -v G="$GENOME_BP" 'NR>1 && $1==395 {
    printf "period=%s  n_arrays=%s  total_array_bp=%s  (%.2f%% of the genome)\n", $1,$2,$3,$3*100/G
}' "$PERIOD_SUMMARY"
BP395_MERGED=$(bedtools merge -i <(sort -k1,1 -k2,2n "$BED_395") | awk '{s+=$3-$2} END{print s+0}')
echo "total merged (non-redundant): ${BP395_MERGED} bp"
awk -v b="$BP395_MERGED" -v G="$GENOME_BP" 'BEGIN{printf "  = %.2f%% of the genome\n", b*100/G}'
echo

echo "############ 5. DEDUPLICATED OVERLAPS ############"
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
        printf "  total merged:              %d bp (%.2f%% of the genome)\n", t, t*100/G
        printf "  inside 395 bp arrays:      %d bp\n", o
        printf "  -> %.2f%% of %s is in 395 bp arrays   [KEY DIRECTION]\n", (t>0? o*100/t : 0), s
        printf "  -> %.2f%% of the 395 bp arrays is %s\n", (b>0? o*100/b : 0), s
    }'
    echo
done

echo "############ 6. CHROMOSOMAL DISTRIBUTION ############"
sort -k2,2nr "$FAI" | head -9 | cut -f1,2 > "${OUT}/top9_seqs.tsv"
echo "9 largest sequences (presumed pseudochromosomes):"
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
        printf "%s: %.1f%% in the 9 pseudochromosomes, %.1f%% in unplaced contigs\n", \
               s, i*100/t, (t-i)*100/t
    }'
done

echo
echo "Outputs in: ${OUT}"
