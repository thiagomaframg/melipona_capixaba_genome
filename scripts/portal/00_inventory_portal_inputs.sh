#!/usr/bin/env bash
# 00_inventory_portal_inputs.sh
# READ-ONLY. Confirms that all portal inputs derive from the final assembly
# (mcap_final_sorted.fa) and the final EGAPx run, and that the seqids match across
# FASTA, gene GFF, satellite/repeat GFF and functional annotation.
# Nothing is modified (at most a standard .fai index is created, harmless).
#
# Usage:  bash 00_inventory_portal_inputs.sh
# Run in an env that has samtools (e.g. conda activate busco). seqkit is optional.

set -uo pipefail

PROJ="$HOME/projetos/asf/capixaba"
ASM="$PROJ/sintenia/vs_mquadri/mcap_final_sorted.fa"
LOG="$PROJ/portal_inventory_$(date +%Y%m%d_%H%M%S).log"

log(){ echo -e "$*" | tee -a "$LOG"; }
hr(){  log "------------------------------------------------------------"; }

# ---------- guards ----------
for t in samtools awk comm sort grep find sed; do
  command -v "$t" >/dev/null 2>&1 || { echo "MISSING tool: $t (activate the right env)"; exit 1; }
done
[[ -f "$ASM" ]] || { echo "NOT FOUND, final assembly: $ASM"; exit 1; }

log "Inventory of portal inputs — $(date)"
log "Reference assembly: $ASM"
log "(read-only; log saved at the end)"
hr

# ---------- 1. final assembly: stats + seqids ----------
log "[1] FINAL ASSEMBLY"
if command -v seqkit >/dev/null 2>&1; then
  seqkit stats -a "$ASM" | tee -a "$LOG"
else
  [[ -f "$ASM.fai" ]] || samtools faidx "$ASM"
  awk '{n++; s+=$2; if($2>mx)mx=$2} END{printf "  seqs=%d  total_bp=%d  largest=%d\n", n, s, mx}' "$ASM.fai" | tee -a "$LOG"
fi
grep '^>' "$ASM" | sed 's/^>//; s/[[:space:]].*//' | sort > /tmp/ref.seqids
NREF=$(wc -l < /tmp/ref.seqids)
NCHR=$(grep -ciE '^Chr' /tmp/ref.seqids || true)
NUNP=$(grep -civE '^Chr' /tmp/ref.seqids || true)
log "  total seqids: $NREF  | Chr*: $NCHR  | non-Chr (unplaced): $NUNP"
log "  first seqids:";     head /tmp/ref.seqids     | sed 's/^/    /' | tee -a "$LOG"
log "  sample of non-Chr:";   grep -vE '^Chr' /tmp/ref.seqids | head | sed 's/^/    /' | tee -a "$LOG"
hr

# helper: compares seqids in col1 of a tabular/GFF file with the reference
check_seqids () {
  local f="$1" label="$2"
  awk '$0!~/^#/ && NF>=1 {print $1}' "$f" | sort -u > /tmp/ds.seqids
  local nds shared only_ds
  nds=$(wc -l < /tmp/ds.seqids)
  shared=$(comm -12 /tmp/ref.seqids /tmp/ds.seqids | wc -l)
  only_ds=$(comm -13 /tmp/ref.seqids /tmp/ds.seqids | wc -l)
  log "$label"
  log "    file: $f"
  log "    seqids in dataset: $nds | matching the ref: $shared | only in dataset (NOT matching): $only_ds"
  if [[ "$only_ds" -gt 0 ]]; then
    log "    >>> ATTENTION: $only_ds seqids do not match. Sample:"
    comm -13 /tmp/ref.seqids /tmp/ds.seqids | head | sed 's/^/        /' | tee -a "$LOG"
  fi
}

# ---------- 2. final EGAPx run: GFF + proteome ----------
log "[2] EGAPx FINAL (out_Mcapixaba_final_egapx_rnaseq)"
EGAPX_DIR=$(find "$PROJ" -type d -name 'out_Mcapixaba_final_egapx_rnaseq' 2>/dev/null | head -1)
if [[ -z "$EGAPX_DIR" ]]; then
  log "  >>> NOT FOUND: directory out_Mcapixaba_final_egapx_rnaseq under $PROJ"
else
  log "  dir: $EGAPX_DIR"
  EGFF=$(find "$EGAPX_DIR" -maxdepth 3 -type f \( -name 'complete.genomic.gff' -o -name 'complete.genomic.gff3' -o -name '*.genomic.gff*' \) 2>/dev/null | head -1)
  EPROT=$(find "$EGAPX_DIR" -maxdepth 3 -type f \( -name 'complete.proteins.faa' -o -iname '*protein*.fa*' -o -name '*.faa' \) 2>/dev/null | head -1)
  if [[ -n "${EGFF:-}" ]]; then
    log "  Gene GFF: $EGFF"
    log "  features by type (col 3):"
    awk '$0!~/^#/ {print $3}' "$EGFF" | sort | uniq -c | sort -rn | sed 's/^/    /' | tee -a "$LOG"
    check_seqids "$EGFF" "  [seqid check] EGAPx GFF x reference:"
  else
    log "  >>> NOT FOUND: gene GFF inside $EGAPX_DIR"
  fi
  if [[ -n "${EPROT:-}" ]]; then
    NP=$(grep -c '^>' "$EPROT")
    log "  proteome: $EPROT ($NP sequences)"
    grep '^>' "$EPROT" | head -3 | sed 's/^/    header ex: /' | tee -a "$LOG"
    grep '^>' "$EPROT" | sed 's/^>//; s/[[:space:]].*//' | sort -u > /tmp/prot.ids
  else
    log "  >>> NOT FOUND: proteome inside $EGAPX_DIR"
    : > /tmp/prot.ids
  fi
fi
hr

# ---------- 3. functional annotation: does it match the final proteome? ----------
log "[3] FUNCTIONAL ANNOTATION (the test tells whether it can be reused or must be redone)"
mapfile -t EGGNOG < <(find "$PROJ" -type f -name '*emapper.annotations' 2>/dev/null | head -5)
if [[ ${#EGGNOG[@]} -eq 0 ]]; then
  log "  eggNOG: no .emapper.annotations found"
else
  for f in "${EGGNOG[@]}"; do log "  eggNOG: $f ($(grep -vc '^#' "$f") lines)"; done
fi
mapfile -t IPS < <(find "$PROJ" -type f \( -iname '*interproscan*.tsv' -o -iname '*interpro*.tsv' \) 2>/dev/null | head -5)
if [[ ${#IPS[@]} -eq 0 ]]; then
  log "  InterProScan: no *interproscan*.tsv found -> probably NOT run on the final proteome"
else
  for f in "${IPS[@]}"; do log "  InterProScan: $f ($(wc -l < "$f") lines)"; done
fi
# key test: functional annotation IDs x final proteome IDs
if [[ -s /tmp/prot.ids && ${#EGGNOG[@]} -gt 0 ]]; then
  cut -f1 "${EGGNOG[0]}" | grep -v '^#' | sort -u > /tmp/egg.ids
  inter=$(comm -12 /tmp/prot.ids /tmp/egg.ids | wc -l)
  log "  [TEST] eggNOG IDs matching the final proteome: $inter (of $(wc -l < /tmp/egg.ids) in eggNOG)"
  log "          -> ~0 means the functional annotation comes from ANOTHER run; redo on the final proteome."
fi
hr

# ---------- 4. repeats / satellites on the final assembly ----------
log "[4] REPEATS / SATELLITES (must be in final assembly coordinates)"
SAT=$(find "$PROJ" -type f -name 'Mcapixaba.satellites.gff' 2>/dev/null | head -1)
if [[ -n "${SAT:-}" ]]; then check_seqids "$SAT" "  Satellite GFF:"; else log "  Satellite GFF (Mcapixaba.satellites.gff): not found"; fi
log "  RepeatMasker .out.gff files matching the reference:"
find "$PROJ" -type f -name '*.out.gff' 2>/dev/null | head -20 | while read -r f; do
  s=$(awk '$0!~/^#/{print $1}' "$f" | sort -u | comm -12 /tmp/ref.seqids - | wc -l)
  log "    [$s seqids match] $f"
done
hr

# ---------- 5. BUSCO ----------
log "[5] BUSCO"
BUSCO=$(find "$PROJ" -type f -path '*run_hymenoptera_odb12*' -name 'full_table.tsv' 2>/dev/null | head -1)
[[ -n "${BUSCO:-}" ]] && log "  full_table: $BUSCO ($(grep -vc '^#' "$BUSCO") lines)" || log "  full_table.tsv not found"
hr

log "DONE. Log: $LOG"
log "Send this log (or paste its contents) so the track preparation scripts can be written."
