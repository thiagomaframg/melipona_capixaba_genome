#!/usr/bin/env bash
set -uo pipefail   # sem -e: evita morte por SIGPIPE

RMDIR="$HOME/projetos/asf/capixaba/anotacao/repeats/Mcapixaba_repeat_annotation"
ANALYSIS="${RMDIR}/trf_satellite_validation_final"
OUT="${ANALYSIS}/07_revisao"
FAI="${RMDIR}/Mcapixaba.fasta.fai"

BED01="${OUT}/McapSat01.merged.bed"
BED02="${OUT}/McapSat02.merged.bed"
BED395="${OUT}/period395.merged.bed"

for f in "$FAI" "$BED01" "$BED02" "$BED395"; do
    [[ -s "$f" ]] || { echo "ERRO: ausente: $f"; exit 1; }
done

# top 9 sem 'head', para nao disparar SIGPIPE sob pipefail
sort -k2,2nr "$FAI" | awk -F'\t' 'NR<=9 {print $1"\t"$2}' > "${OUT}/top9_seqs.tsv"

echo "=== 9 maiores sequencias (pseudocromossomos presumidos) ==="
cat "${OUT}/top9_seqs.tsv"
echo
echo "-> CONFIRA: os comprimentos devem ir de ~71,6 Mb a ~27,7 Mb."
echo "   Se a 9a sequencia for muito menor, o corte em 9 nao corresponde"
echo "   aos pseudocromossomos e a tabela abaixo fica invalida."
echo

awk -F'\t' '
FNR==NR { len[$1]=$2; order[++n]=$1; next }
FILENAME ~ /McapSat01/ { s1[$1] += $3-$2; next }
FILENAME ~ /McapSat02/ { s2[$1] += $3-$2; next }
FILENAME ~ /period395/ { p3[$1] += $3-$2; next }
END {
    print "seqid\tseq_len\tSat01_bp\tSat01_pct\tSat02_bp\tSat02_pct\tsat_total_pct\tp395_bp\tp395_pct"
    for (i=1; i<=n; i++) {
        k=order[i]; L=len[k]
        a=s1[k]+0; b=s2[k]+0; c=p3[k]+0
        printf "%s\t%d\t%d\t%.2f\t%d\t%.2f\t%.2f\t%d\t%.2f\n", \
               k, L, a, a*100/L, b, b*100/L, (a+b)*100/L, c, c*100/L
    }
}' "${OUT}/top9_seqs.tsv" "$BED01" "$BED02" "$BED395" \
  | tee "${OUT}/satellite_distribution_by_chromosome.tsv"

echo
echo "=== Ancorado vs nao ancorado ==="
cut -f1 "${OUT}/top9_seqs.tsv" | sort -u > "${OUT}/top9_ids.txt"
for pair in "McapSat01:$BED01" "McapSat02:$BED02" "period395:$BED395"; do
    lbl="${pair%%:*}"; bed="${pair#*:}"
    awk -v s="$lbl" '
    NR==FNR { k[$1]=1; next }
    { tot += $3-$2; if ($1 in k) anc += $3-$2 }
    END {
        printf "%-10s  total=%d bp   nos 9 maiores=%.1f%%   nao ancorado=%.1f%%\n", \
               s, tot, anc*100/tot, (tot-anc)*100/tot
    }' "${OUT}/top9_ids.txt" "$bed"
done

echo
echo "Saidas em: ${OUT}"
