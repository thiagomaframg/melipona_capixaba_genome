#!/usr/bin/env bash
set -uo pipefail

RMDIR="$HOME/projetos/asf/capixaba/anotacao/repeats/Mcapixaba_repeat_annotation"
ANALYSIS="${RMDIR}/trf_satellite_validation_final"
REV="${ANALYSIS}/07_revisao"
OUT="${ANALYSIS}/09_arrays_nao_atribuidos"
mkdir -p "$OUT"

TSV395="${ANALYSIS}/01_trf/Mcapixaba.TRF.period_395.tsv"
BED01="${REV}/McapSat01.merged.bed"
BED02="${REV}/McapSat02.merged.bed"
SAT02FA="${ANALYSIS}/02_blast_genome/McapSat02-197.fa"
RMLIB="${RMDIR}/Mcapixaba.repeatmodeler.consensi.fa.classified"
INTERBED="${ANALYSIS}/04_repeatmasker_bed/Mcapixaba.interspersed.sorted.bed"

for f in "$TSV395" "$BED01" "$BED02" "$SAT02FA" "$RMLIB" "$INTERBED"; do
    [[ -s "$f" ]] || { echo "ERROR: missing: $f"; exit 1; }
done
command -v bedtools >/dev/null || { echo "ERROR: bedtools missing."; exit 1; }
command -v blastn    >/dev/null || { echo "ERROR: blastn missing."; exit 1; }
command -v makeblastdb >/dev/null || { echo "ERROR: makeblastdb missing."; exit 1; }

echo "### 1. BED per array, with ID and GC ###"
awk -F'\t' -v OFS='\t' '
NR==1 {
    for (i=1;i<=NF;i++){
        if($i=="seqid")si=i; if($i=="start")st=i; if($i=="end")en=i
        if($i=="motif")mo=i; if($i=="C")ci=i;    if($i=="G")gi=i
    }
    if(!si||!st||!en||!mo||!ci||!gi){print "ERROR: missing columns" > "/dev/stderr"; exit 1}
    next
}
{
    id = sprintf("arr%06d", NR-1)
    printf "%s\t%d\t%d\t%s\t%.2f\t%s\n", $si, $st-1, $en, id, $ci+$gi, $mo
}' "$TSV395" | sort -k1,1 -k2,2n > "${OUT}/arrays395.full.tsv"

cut -f1-5 "${OUT}/arrays395.full.tsv" > "${OUT}/arrays395.bed"
echo "  arrays: $(wc -l < "${OUT}/arrays395.bed")"

echo
echo "### 2. Fraction of each array covered by a known satellite ###"
cat "$BED01" "$BED02" | sort -k1,1 -k2,2n | bedtools merge > "${OUT}/sat_union.merged.bed"
bedtools coverage -a "${OUT}/arrays395.bed" -b "${OUT}/sat_union.merged.bed" \
    > "${OUT}/arrays395.satcoverage.tsv" 2>/dev/null

awk -F'\t' '{
    f=$NF
    if(f>=0.9) a++; else if(f>=0.5) b++; else if(f>=0.1) c++; else d++
    bp[(f<0.5)?"low":"high"] += $3-$2
} END {
    printf "  coverage >=0.90 : %6d arrays\n", a
    printf "  coverage 0.50-0.90: %6d arrays\n", b
    printf "  coverage 0.10-0.50: %6d arrays\n", c
    printf "  coverage <0.10  : %6d arrays\n", d
    printf "  bp in arrays with coverage <0.5: %d\n", bp["low"]
}' "${OUT}/arrays395.satcoverage.tsv"

echo
echo "### 3. Unassigned arrays (coverage < 0.5) ###"
awk -F'\t' '$NF<0.5' "${OUT}/arrays395.satcoverage.tsv" \
    | cut -f1-5 | sort -k1,1 -k2,2n > "${OUT}/arrays395.unattributed.bed"
NUN=$(wc -l < "${OUT}/arrays395.unattributed.bed")
echo "  n = ${NUN}"
[[ "$NUN" -eq 0 ]] && { echo "  no unassigned array; nothing to do."; exit 0; }

echo "  GC (unassigned vs assigned):"
awk -F'\t' '{s+=$5; n++} END{printf "    unassigned: %.2f%% (n=%d)\n", s/n, n}' \
    "${OUT}/arrays395.unattributed.bed"
awk -F'\t' 'NR==FNR{u[$4]=1; next} !($4 in u){s+=$5; n++} END{printf "    assigned:       %.2f%% (n=%d)\n", s/n, n}' \
    "${OUT}/arrays395.unattributed.bed" "${OUT}/arrays395.bed"
echo "  reference: McapSat02 GC=38.58%, McapSat01 GC=24.61%"

echo
echo "### 4. FASTA of the unassigned consensi ###"
awk -F'\t' 'NR==FNR{u[$4]=1; next} ($4 in u){print ">"$4"_"$1"_"$2"-"$3"\n"$6}' \
    "${OUT}/arrays395.unattributed.bed" "${OUT}/arrays395.full.tsv" \
    > "${OUT}/unattributed_consensus.fa"
echo "  sequences: $(grep -c '^>' "${OUT}/unattributed_consensus.fa")"

echo
echo "### 5. BLASTN of the consensi vs McapSat02-197 ###"
makeblastdb -in "$SAT02FA" -dbtype nucl -out "${OUT}/sat02_db" > "${OUT}/makeblastdb.sat02.log" 2>&1
blastn -query "${OUT}/unattributed_consensus.fa" -db "${OUT}/sat02_db" \
    -task blastn -dust no -soft_masking false -evalue 1e-5 \
    -outfmt '6 qseqid sseqid pident length qlen slen qcovs evalue bitscore' \
    -max_target_seqs 5 > "${OUT}/unattributed_vs_McapSat02.tsv" 2>/dev/null

NHIT=$(cut -f1 "${OUT}/unattributed_vs_McapSat02.tsv" | sort -u | wc -l)
awk -v t="$NUN" -v h="$NHIT" 'BEGIN{printf "  consensi with a McapSat02 hit: %d/%d (%.1f%%)\n", h, t, h*100/t}'
echo "  identity distribution:"
awk -F'\t' '{b=int($3/5)*5; c[b]++} END{for(k in c) printf "    %d-%d%%: %d\n", k, k+5, c[k]}' \
    "${OUT}/unattributed_vs_McapSat02.tsv" | sort -n

echo
echo "### 6. BLASTN of the consensi vs the RepeatModeler library ###"
makeblastdb -in "$RMLIB" -dbtype nucl -out "${OUT}/rmlib_db" > "${OUT}/makeblastdb.rmlib.log" 2>&1
blastn -query "${OUT}/unattributed_consensus.fa" -db "${OUT}/rmlib_db" \
    -task blastn -dust no -soft_masking false -evalue 1e-5 \
    -outfmt '6 qseqid sseqid pident length qlen slen qcovs evalue bitscore' \
    -max_target_seqs 5 > "${OUT}/unattributed_vs_RepeatModeler.tsv" 2>/dev/null

echo "  top 15 RepeatModeler families hit:"
awk -F'\t' '{n[$2]++; if($3>best[$2]) best[$2]=$3}
END{for(f in n) printf "    %-45s n=%-6d best_ident=%.1f%%\n", f, n[f], best[f]}' \
    "${OUT}/unattributed_vs_RepeatModeler.tsv" | sort -k2,2 -t= -nr | head -15

echo
echo "### 7. Are the unassigned intervals annotated as interspersed? ###"
bedtools intersect -a "${OUT}/arrays395.unattributed.bed" -b "$INTERBED" -wo 2>/dev/null \
    > "${OUT}/unattributed_vs_interspersed.tsv"
if [[ -s "${OUT}/unattributed_vs_interspersed.tsv" ]]; then
    NC=$(head -1 "${OUT}/unattributed_vs_interspersed.tsv" | awk -F'\t' '{print NF}')
    echo "  columns: ${NC}  (repeat name in \$9, overlap in \$NF)"
    awk -F'\t' '{bp[$9]+=$NF} END{for(k in bp) printf "    %-40s %d bp\n", k, bp[k]}' \
        "${OUT}/unattributed_vs_interspersed.tsv" | sort -k2,2nr | head -15
else
    echo "  no overlap with interspersed annotation"
    echo "  -> region NOT masked by any library"
fi

echo
echo "### 8. Distribution per sequence ###"
awk -F'\t' '{bp[$1]+=$3-$2; n[$1]++} END{for(k in bp) printf "  %-20s %10d bp  (%d arrays)\n", k, bp[k], n[k]}' \
    "${OUT}/arrays395.unattributed.bed" | sort -k2,2nr | head -15

echo
echo "Outputs in: ${OUT}"
