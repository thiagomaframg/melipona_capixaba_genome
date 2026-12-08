#!/usr/bin/env bash
# Runs 03_blastn_core_nt.sh on all batches. It can be relaunched: finished batches
# (hits/<batch>.tsv) are skipped.
set -euo pipefail
cd "$(dirname "$0")/../blastn_core_nt"
mkdir -p hits logs

JOBS=${JOBS:-1}
export THREADS=${THREADS:-48}

run_batch() {
  local q=$1 n; n=$(basename "$q" .fa)
  if [[ -f hits/$n.tsv ]]; then return 0; fi
  echo "$(date '+%F %T') start $n"
  if ! bash ../scripts/03_blastn_core_nt.sh "$q" "hits/$n.tsv" > "logs/$n.log" 2>&1; then
    echo "$(date '+%F %T') ERROR $n (see logs/$n.log)"; return 1
  fi
  echo "$(date '+%F %T') end $n"
}
export -f run_batch

shopt -s nullglob
batches=(lotes/lote_*.fa)
if (( ${#batches[@]} == 0 )); then echo "ERROR: no batch in blastn_core_nt/lotes"; exit 1; fi

parallel --line-buffer -j "$JOBS" --halt soon,fail=3 --joblog joblog.tsv run_batch ::: "${batches[@]}"
echo "$(date '+%F %T') ALL BATCHES FINISHED"
