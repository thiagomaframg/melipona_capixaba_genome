#!/usr/bin/env bash
set -euo pipefail

############################################
# CONFIG
############################################
MERYL_DB="/home/thiagomafra/projetos/asf/capixaba/montagem/hifiasm_run9/CQ947.meryl"
ASM="/home/thiagomafra/projetos/asf/capixaba/montagem/hifiasm_run9/purge_dups_run_v2/purged_v2.fa"
OUTDIR="/home/thiagomafra/projetos/asf/capixaba/montagem/hifiasm_run9/purge_dups_run_v2"
PREFIX="merqury_purged_v2"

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

command -v merqury.sh &>/dev/null || { echo "ERROR: merqury.sh não encontrado no PATH (env $CONDA_ENV ativo?)"; exit 1; }

for f in "$MERYL_DB" "$ASM"; do
  [[ -e "$f" ]] || { echo "ERROR: input não encontrado: $f"; exit 1; }
done

mkdir -p "$OUTDIR"; cd "$OUTDIR"

log "Rodando merqury.sh em $ASM"
merqury.sh "$MERYL_DB" "$ASM" "$PREFIX"

log "Concluído. Ver: ${PREFIX}.completeness.stats e ${PREFIX}.qv"
