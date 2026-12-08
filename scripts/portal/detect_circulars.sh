#!/usr/bin/env bash
set -euo pipefail
export PATH="/home/thiagomafra/bin/anaconda3/envs/busco/bin:$PATH"

ROOT=~/projetos/asf/capixaba
ASM="$ROOT/sintenia/vs_mquadri/mcap_final_sorted.fa"
OUT="$ROOT/circulares"; mkdir -p "$OUT"
W=20000   # window at each end

command -v minimap2 >/dev/null || { echo "ERROR: minimap2 missing"; exit 1; }
[[ -s "$ASM.fai" ]] || samtools faidx "$ASM"

# only contigs >= 2*W that are not pseudochromosomes
awk -v w=$((2*W)) '$2>=w && $1 !~ /^Chr/ {print $1"\t"$2}' "$ASM.fai" > "$OUT/cand.tsv"
echo "candidate contigs: $(wc -l < "$OUT/cand.tsv")"

: > "$OUT/heads.fa"; : > "$OUT/tails.fa"
while IFS=$'\t' read -r c len; do
  samtools faidx "$ASM" "${c}:1-${W}"            | sed "1s/.*/>${c}_head/" >> "$OUT/heads.fa"
  samtools faidx "$ASM" "${c}:$((len-W+1))-${len}" | sed "1s/.*/>${c}_tail/" >> "$OUT/tails.fa"
done < "$OUT/cand.tsv"

minimap2 -x asm10 -t 16 "$OUT/heads.fa" "$OUT/tails.fa" > "$OUT/head_vs_tail.paf" 2>/dev/null

echo; echo "contig<TAB>aligned_bp<TAB>identity%"
awk -F'\t' '{
  q=$1; sub(/_tail$/,"",q); t=$6; sub(/_head$/,"",t);
  if (q==t && $10>=1000) printf "%s\t%d\t%.1f\n", q, $10, 100*$10/$11
}' "$OUT/head_vs_tail.paf" | sort -k2,2nr | tee "$OUT/circular_candidates.tsv"

echo; echo "(overlap >= 1 kb with high identity = candidate circular contig)"
