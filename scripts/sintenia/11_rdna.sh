#!/usr/bin/env bash
# 12_rdna.sh — localizar arrays de rRNA no assembly curado
set -euo pipefail

ASM="/home/thiagomafra/projetos/asf/capixaba/sintenia/vs_mquadri/mcap_final_sorted.fa"
OUT="/home/thiagomafra/projetos/asf/capixaba/sintenia/vs_mquadri/rrna"
THREADS=60

[[ -s "$ASM" ]] || { echo "ERRO: assembly nao encontrado: $ASM"; exit 1; }
mkdir -p "$OUT"; cd "$OUT"

set +u
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate barrnap
set -u

barrnap --kingdom euk --threads "$THREADS" "$ASM" > rrna.gff 2> barrnap.log

echo "=== contagem por sequencia e tipo ==="
awk -F'\t' '!/^#/ {split($9,a,";"); sub(/^Name=/,"",a[1]); print $1"\t"a[1]}' rrna.gff \
  | sort | uniq -c | sort -rn | head -30

echo
echo "=== unidades 45S (18S / 5.8S / 28S), com coordenadas ==="
awk -F'\t' '!/^#/ && $9 ~ /18S|5_8S|28S/ {split($9,a,";"); sub(/^Name=/,"",a[1]);
  printf "%s\t%d\t%d\t%s\t%s\n", $1,$4,$5,$7,a[1]}' rrna.gff | sort -k1,1 -k2,2n | head -60

echo
echo "=== 5S (locus geralmente distinto do 45S) ==="
awk -F'\t' '!/^#/ && $9 ~ /Name=5S/ {print $1}' rrna.gff | sort | uniq -c | sort -rn | head -20

echo
echo "=== extensao do array por sequencia (min-max das unidades 45S) ==="
awk -F'\t' '!/^#/ && $9 ~ /18S|5_8S|28S/ {
    if (!(($1) in mn) || $4 < mn[$1]) mn[$1]=$4
    if ($5 > mx[$1]) mx[$1]=$5
    n[$1]++ }
  END { for (s in n) printf "%s\tn=%d\t%.2f-%.2f Mb\tspan=%.2f Mb\n",
        s, n[s], mn[s]/1e6, mx[s]/1e6, (mx[s]-mn[s])/1e6 }' rrna.gff | sort -k2,2 -t$'\t'
