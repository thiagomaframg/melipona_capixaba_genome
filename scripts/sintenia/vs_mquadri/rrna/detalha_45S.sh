#!/usr/bin/env bash
set -euo pipefail
GFF="${1:-rrna.gff}"
[[ -s "$GFF" ]] || { echo "GFF nao encontrado: $GFF" >&2; exit 1; }
D45="${2:-100000}"

awk 'BEGIN{OFS="\t"} !/^#/ && $9 ~ /Name=(18S|5_8S|28S)/ {
       match($9,/Name=[^;]+/); n=substr($9,RSTART+5,RLENGTH-5);
       print $1,$4-1,$5,n }' "$GFF" | sort -k1,1 -k2,2n > /tmp/f45.bed

printf "seq\tstart\tend\tspan_kb\tn18S\tn5_8S\tn28S\tgap_max_kb\n"
bedtools merge -d "$D45" -i /tmp/f45.bed | while read -r c s e; do
  awk -v c="$c" -v s="$s" -v e="$e" 'BEGIN{OFS="\t"; a=0;b=0;d=0;prev=-1;mx=0}
    $1==c && $2>=s && $3<=e {
      if($4~/^18S/)a++; else if($4~/^5_8S/)b++; else if($4~/^28S/)d++;
      if(prev>=0){g=$2-prev; if(g>mx)mx=g} prev=$3 }
    END{printf "%s\t%d\t%d\t%.2f\t%d\t%d\t%d\t%.2f\n",c,s+1,e,(e-s)/1000,a,b,d,mx/1000}' /tmp/f45.bed
done
