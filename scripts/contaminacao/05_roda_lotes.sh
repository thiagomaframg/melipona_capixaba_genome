#!/usr/bin/env bash
# Roda o 03_blastn_core_nt.sh em todos os lotes. Pode ser relançado: lotes já
# concluídos (hits/<lote>.tsv) são pulados.
set -euo pipefail
cd "$(dirname "$0")/../blastn_core_nt"
mkdir -p hits logs

JOBS=${JOBS:-1}
export THREADS=${THREADS:-48}

roda() {
  local q=$1 n; n=$(basename "$q" .fa)
  if [[ -f hits/$n.tsv ]]; then return 0; fi
  echo "$(date '+%F %T') inicio $n"
  if ! bash ../scripts/03_blastn_core_nt.sh "$q" "hits/$n.tsv" > "logs/$n.log" 2>&1; then
    echo "$(date '+%F %T') ERRO $n (ver logs/$n.log)"; return 1
  fi
  echo "$(date '+%F %T') fim $n"
}
export -f roda

shopt -s nullglob
lotes=(lotes/lote_*.fa)
if (( ${#lotes[@]} == 0 )); then echo "ERRO: nenhum lote em blastn_core_nt/lotes"; exit 1; fi

parallel --line-buffer -j "$JOBS" --halt soon,fail=3 --joblog joblog.tsv roda ::: "${lotes[@]}"
echo "$(date '+%F %T') TODOS OS LOTES CONCLUIDOS"
