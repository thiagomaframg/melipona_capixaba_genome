#!/usr/bin/env bash
set -euo pipefail

############################################
# CONFIG
############################################
MERYL_DB="/home/thiagomafra/projetos/asf/capixaba/montagem/hifiasm_run9/CQ947.meryl"
ASM="/home/thiagomafra/projetos/asf/capixaba/montagem/hifiasm_run9/purge_dups_run_v2/inspector-correct_run/contig_corrected.fa"
OUTDIR="/home/thiagomafra/projetos/asf/capixaba/montagem/hifiasm_run9/purge_dups_run_v2/inspector-correct_run"
PREFIX="merqury_contig_corrected.fa"

CONDA_ENV="merqury"

############################################
log(){ echo "[$(date '+%F %T')] $*"; }

if command -v conda &>/dev/null; then
  set +u
  eval "$(conda shell.bash hook)"
  conda activate "$CONDA_ENV"
  set -u
else
  echo "ERROR: conda not found in PATH"; exit 1
fi

command -v merqury.sh &>/dev/null || { echo "ERROR: merqury.sh not found in PATH (is env $CONDA_ENV active?)"; exit 1; }

for f in "$MERYL_DB" "$ASM"; do
  [[ -e "$f" ]] || { echo "ERROR: input not found: $f"; exit 1; }
done

mkdir -p "$OUTDIR"; cd "$OUTDIR"

log "Running merqury.sh on $ASM"
merqury.sh "$MERYL_DB" "$ASM" "$PREFIX"

log "Finished. See: ${PREFIX}.completeness.stats and ${PREFIX}.qv"
