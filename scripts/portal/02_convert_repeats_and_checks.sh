#!/usr/bin/env bash
# 02_convert_repeats_and_checks.sh
# - Converte o .out.gff dos repeats interspersos (atributo GFF2 -> GFF3) e indexa (tabix).
# - Confere os atributos do GFF de satelites (McapSat01/McapSat02 nomeados?).
# - Checa node/npm/npx (define se o JBrowse vai por CLI ou config.json na mao).
# Nao toca em arquivos de origem; so escreve dentro do portal.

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
  command -v "$t" >/dev/null 2>&1 || { echo "FALTA: $t (ative env com htslib)"; exit 1; }
done
[[ -f "$INT_OUTGFF" ]] || { echo "NAO ENCONTREI: $INT_OUTGFF"; exit 1; }
mkdir -p "$JB/tracks/repeats"

# ---------- 1. converte repeats interspersos GFF2-attr -> GFF3 ----------
log "[1] Repeats interspersos: GFF2-attr -> GFF3 + tabix"
RAW="$JB/tracks/repeats/Mcapixaba_interspersed_repeats.raw.gff3"
awk 'BEGIN{FS=OFS="\t"}
  /^#/{next}                              # descarta cabecalhos originais (##gff-version, ##sequence-region)
  NF<9{next}
  {
    attr=$9
    motif=attr; sub(/.*Target "Motif:/,"",motif); sub(/".*/,"",motif)   # nome da familia
    te=attr;    sub(/.*" /,"",te)                                       # coords do target -> "start end"
    n++
    $9="ID=rmint_" n ";Name=" motif ";Target=" motif " " te
    print
  }' "$INT_OUTGFF" > "$RAW"
log "  features convertidas: $(wc -l < "$RAW")"
log "  amostra:"; head -3 "$RAW" | sed 's/^/    /' | tee -a "$LOG"

SORTED="$JB/tracks/repeats/Mcapixaba_interspersed_repeats.sorted.gff3"
{ echo "##gff-version 3"; sort -k1,1 -k4,4n -k5,5n "$RAW"; } > "$SORTED"
bgzip -f "$SORTED"
tabix -f -p gff "${SORTED}.gz"
rm -f "$RAW"
log "  track: ${SORTED}.gz (+ .tbi)"
log "  teste tabix Chr01:1-5000:"
tabix "${SORTED}.gz" Chr01:1-5000 | head -3 | sed 's/^/    /' | tee -a "$LOG" || true
hr

# ---------- 2. confere naming dos satelites ----------
log "[2] Satelites: atributos e familias"
if [[ -f "$SAT_TRACK" ]]; then
  log "  col3 x col9 (amostra):"
  zcat "$SAT_TRACK" | grep -v '^#' | head -3 | cut -f3,9 | sed 's/^/    /' | tee -a "$LOG"
  log "  tipos (col3):"
  zcat "$SAT_TRACK" | awk '$0!~/^#/{print $3}' | sort | uniq -c | sed 's/^/    /' | tee -a "$LOG"
  log "  familias McapSat detectadas:"
  zcat "$SAT_TRACK" | grep -oE 'McapSat[0-9]+' | sort | uniq -c | sed 's/^/    /' | tee -a "$LOG" || log "    (nenhuma string McapSatNN encontrada — me avisa que adapto)"
else
  log "  track de satelites nao encontrada — rode o 01 antes."
fi
hr

# ---------- 3. node/npm para o JBrowse ----------
log "[3] Ambiente JBrowse (node/npm/npx)"
for c in node npm npx; do
  if command -v "$c" >/dev/null 2>&1; then log "  $c: $($c --version 2>/dev/null)"; else log "  $c: NAO encontrado"; fi
done
hr
log "FIM. Log: $LOG"
log "Manda o log: com [2] confirmo a coloracao dos satelites e com [3] escrevo o 03 (montagem do JBrowse)."
