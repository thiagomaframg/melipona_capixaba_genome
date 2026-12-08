#!/usr/bin/env bash
set -euo pipefail

GFF="${1:-/home/thiagomafra/projetos/asf/capixaba/sintenia/vs_mquadri/rrna/rrna.gff}"
[[ -s "$GFF" ]] || { echo "GFF nao encontrado ou vazio: $GFF" >&2; exit 1; }
command -v bedtools >/dev/null || { echo "bedtools nao encontrado no PATH" >&2; exit 1; }

D45=100000    # merge de features 45S dentro de um array (bp)
D5S=20000     # merge de features 5S dentro de um cluster (bp)
MIN5S=3       # n minimo de monomeros para chamar de cluster tandem

printf "tipo\tseq\tstart\tend\tspan_kb\tn_features\tsubunidades\n"

# 45S: 18S + 5.8S + 28S
awk 'BEGIN{OFS="\t"} !/^#/ && $9 ~ /Name=(18S|5_8S|28S)/ {
       match($9,/Name=[^;]+/); n=substr($9,RSTART+5,RLENGTH-5);
       print $1,$4-1,$5,n }' "$GFF" \
 | sort -k1,1 -k2,2n \
 | bedtools merge -d $D45 -c 4,4 -o count,distinct \
 | awk 'BEGIN{OFS="\t"}{printf "45S\t%s\t%d\t%d\t%.2f\t%s\t%s\n",$1,$2+1,$3,($3-$2)/1000,$4,$5}'

# 5S: separa cluster tandem de monomero disperso
awk 'BEGIN{OFS="\t"} !/^#/ && $9 ~ /Name=5S/ {print $1,$4-1,$5}' "$GFF" \
 | sort -k1,1 -k2,2n \
 | bedtools merge -d $D5S -c 1 -o count \
 | awk -v m=$MIN5S 'BEGIN{OFS="\t"}
     {t=($4>=m)?"5S_cluster":"5S_disperso";
      printf "%s\t%s\t%d\t%d\t%.2f\t%s\t-\n",t,$1,$2+1,$3,($3-$2)/1000,$4}'
