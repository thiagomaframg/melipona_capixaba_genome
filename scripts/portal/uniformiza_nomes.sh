#!/usr/bin/env bash
set -euo pipefail
export PATH="/home/thiagomafra/bin/anaconda3/envs/busco/bin:$PATH"

# ---- TRAVA: libere so apos decidir sobre os circulares ----
LIBERADO=1
REMOVER=()      # ex: REMOVER=(ptg000831c_1)  -- vazio = nao remove nada

(( LIBERADO == 1 )) || { echo "TRAVADO. Defina LIBERADO=1 e REMOVER=() antes de rodar."; exit 1; }

ROOT=~/projetos/asf/capixaba
ASM="$ROOT/sintenia/vs_mquadri/mcap_final_sorted.fa"
RP="$ROOT/anotacao/repeats/Mcapixaba_repeat_annotation"
EG="$ROOT/anotacao/egapx/out_Mcapixaba_final_egapx_rnaseq"
OUT="$ROOT/assembly_renamed"; mkdir -p "$OUT"

[[ -s "$ASM.fai" ]] || samtools faidx "$ASM"

# 1. tabela de correspondencia
awk -F'\t' '$1 ~ /^unplaced_/ {n=$1; sub(/^unplaced_/,"",n); if (n+0>m) m=n+0}
            END{print m}' "$ASM.fai" > "$OUT/.maxn"
MAX=$(cat "$OUT/.maxn"); echo "maior unplaced existente: $MAX"

awk -F'\t' -v start="$MAX" '
  $1 ~ /^ptg/ {print $1"\t"$2}' "$ASM.fai" | sort -k2,2nr \
| awk -v start="$MAX" 'BEGIN{i=start} {i++; printf "%s\tunplaced_%05d\n",$1,i}' \
> "$OUT/rename_map.tsv"
echo "ptg renomeados: $(wc -l < "$OUT/rename_map.tsv")"

# 2. remocao (se houver)
if (( ${#REMOVER[@]} > 0 )); then
  printf "%s\n" "${REMOVER[@]}" > "$OUT/removidos.txt"
  grep -vwFf "$OUT/removidos.txt" "$OUT/rename_map.tsv" > "$OUT/.tmp" && mv "$OUT/.tmp" "$OUT/rename_map.tsv"
  cut -f1 "$ASM.fai" | grep -vwFf "$OUT/removidos.txt" > "$OUT/keep_ids.txt"
else
  : > "$OUT/removidos.txt"
  cut -f1 "$ASM.fai" > "$OUT/keep_ids.txt"
fi

# 3. FASTA
seqkit grep -f "$OUT/keep_ids.txt" "$ASM" \
  | seqkit replace -p '^(\S+)' -r '{kv}' -k "$OUT/rename_map.tsv" --keep-key \
  | seqkit seq -w 60 > "$OUT/mcap_final_renamed.fa"
samtools faidx "$OUT/mcap_final_renamed.fa"

# 4. GFFs / BEDs
apply () {   # apply <arquivo_entrada> <arquivo_saida>
  local IN="$1" O="$2"
  [[ -s "$IN" ]] || { echo "  (ausente) $IN"; return; }
  awk -F'\t' -v OFS='\t' '
    NR==FNR { map[$1]=$2; next }
    FNR==NR { }
    /^#/ { print; next }
    NF<3  { print; next }
    { if ($1 in map) $1=map[$1]
      if (($1 in drop)) next
      print }' "$OUT/rename_map.tsv" "$IN" \
  | { if [[ -s "$OUT/removidos.txt" ]]; then grep -vwFf "$OUT/removidos.txt"; else cat; fi; } > "$O"
  echo "  ok: $(basename "$O")  ($(grep -vc '^#' "$O") linhas)"
}
apply "$EG/complete.genomic.gff"        "$OUT/complete.genomic.renamed.gff"
apply "$RP/Mcapixaba.satellites.gff"    "$OUT/Mcapixaba.satellites.renamed.gff"
apply "$RP/Mcapixaba.interspersed.gff"  "$OUT/Mcapixaba.interspersed.renamed.gff"
apply "$ROOT/sintenia/vs_mquadri/rrna/rrna.gff" "$OUT/rrna.renamed.gff"
apply "$RP/Mcapixaba_satellites_regions.bed"    "$OUT/satellite_regions.renamed.bed"

# 5. verificacoes
echo; echo "== VERIFICACAO =="
echo "sequencias no FASTA novo: $(wc -l < "$OUT/mcap_final_renamed.fa.fai")"
echo "nomes ptg remanescentes:  $(cut -f1 "$OUT/mcap_final_renamed.fa.fai" | grep -c '^ptg' || true)  (esperado 0)"
echo "IDs duplicados:           $(cut -f1 "$OUT/mcap_final_renamed.fa.fai" | sort | uniq -d | wc -l)  (esperado 0)"
cut -f1 "$OUT/mcap_final_renamed.fa.fai" | sort -u > "$OUT/.asmids"
for g in "$OUT"/*.renamed.gff; do
  orf=$(awk -F'\t' '!/^#/ && NF>3{print $1}' "$g" | sort -u | comm -23 - "$OUT/.asmids" | wc -l)
  echo "IDs orfaos em $(basename "$g"): $orf  (esperado 0)"
done
echo "span total: $(awk '{s+=$2} END{print s}' "$OUT/mcap_final_renamed.fa.fai") bp"
echo "  (referencia atual: 1367571689 bp)"
