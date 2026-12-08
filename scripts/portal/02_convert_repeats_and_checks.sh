#!/usr/bin/env bash
# 02_convert_repeats_and_checks.sh
# - Converts the interspersed repeat .out.gff (GFF2 attribute -> GFF3) and indexes it (tabix).
# - Checks the satellite GFF attributes (are McapSat01/McapSat02 named?).
# - Checks node/npm/npx (defines whether JBrowse is built by CLI or a hand-written config.json).
# Does not touch source files; only writes inside the portal.

set -uo pipefail
PROJ="$HOME/projetos/asf/capixaba"
PORTAL="$PROJ/portal_mcapixaba_final"
JB="$PORTAL/jbrowse"
INT_OUTGFF="$PROJ/anotacao/repeats/Mcapixaba_repeat_annotation/repeatmasker_interspersed/Mcapixaba.satellite_hardmasked.fasta.out.gff"
SAT_TRACK="$JB/tracks/satellites/Mcapixaba_satellites.sorted.gff3.gz"
LOG="$PORTAL/02_repeats_$(date +%Y%m%d_%H%M%S).log"
log(){ echo -e "$*" | tee -a "$LOG"; }
hr(){  log "------------------------------------------------------------"; }

for t in bgzip tabix sort awk grep zcat; do
  command -v "$t" >/dev/null 2>&1 || { echo "MISSING: $t (activate an env with htslib)"; exit 1; }
done
[[ -f "$INT_OUTGFF" ]] || { echo "NOT FOUND: $INT_OUTGFF"; exit 1; }
mkdir -p "$JB/tracks/repeats"

# ---------- 1. convert interspersed repeats GFF2-attr -> GFF3 ----------
log "[1] Interspersed repeats: GFF2-attr -> GFF3 + tabix"
RAW="$JB/tracks/repeats/Mcapixaba_interspersed_repeats.raw.gff3"
awk 'BEGIN{FS=OFS="\t"}
  /^#/{next}                              # drop the original headers (##gff-version, ##sequence-region)
  NF<9{next}
  {
    attr=$9
    motif=attr; sub(/.*Target "Motif:/,"",motif); sub(/".*/,"",motif)   # family name
    te=attr;    sub(/.*" /,"",te)                                       # coords do target -> "start end"
    n++
    $9="ID=rmint_" n ";Name=" motif ";Target=" motif " " te
    print
  }' "$INT_OUTGFF" > "$RAW"
log "  features converted: $(wc -l < "$RAW")"
log "  sample:"; head -3 "$RAW" | sed 's/^/    /' | tee -a "$LOG"

SORTED="$JB/tracks/repeats/Mcapixaba_interspersed_repeats.sorted.gff3"
{ echo "##gff-version 3"; sort -k1,1 -k4,4n -k5,5n "$RAW"; } > "$SORTED"
bgzip -f "$SORTED"
tabix -f -p gff "${SORTED}.gz"
rm -f "$RAW"
log "  track: ${SORTED}.gz (+ .tbi)"
log "  tabix test Chr01:1-5000:"
tabix "${SORTED}.gz" Chr01:1-5000 | head -3 | sed 's/^/    /' | tee -a "$LOG" || true
hr

# ---------- 2. check satellite naming ----------
log "[2] Satellites: attributes and families"
if [[ -f "$SAT_TRACK" ]]; then
  log "  col3 x col9 (sample):"
  zcat "$SAT_TRACK" | grep -v '^#' | head -3 | cut -f3,9 | sed 's/^/    /' | tee -a "$LOG"
  log "  types (col3):"
  zcat "$SAT_TRACK" | awk '$0!~/^#/{print $3}' | sort | uniq -c | sed 's/^/    /' | tee -a "$LOG"
  log "  McapSat families detected:"
  zcat "$SAT_TRACK" | grep -oE 'McapSat[0-9]+' | sort | uniq -c | sed 's/^/    /' | tee -a "$LOG" || log "    (no McapSatNN string found — report it so the script can be adapted)"
else
  log "  satellite track not found — run script 01 first."
fi
hr

# ---------- 3. node/npm for JBrowse ----------
log "[3] JBrowse environment (node/npm/npx)"
for c in node npm npx; do
  if command -v "$c" >/dev/null 2>&1; then log "  $c: $($c --version 2>/dev/null)"; else log "  $c: NOT found"; fi
done
hr
log "DONE. Log: $LOG"
log "Send the log: [2] confirms the satellite colouring and [3] is used to write script 03 (JBrowse assembly)."
