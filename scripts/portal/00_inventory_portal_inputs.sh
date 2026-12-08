#!/usr/bin/env bash
# 00_inventory_portal_inputs.sh
# READ-ONLY. Confirma que todos os inputs do portal derivam da montagem final
# (mcap_final_sorted.fa) e do run EGAPx final, e que os seqids batem entre
# FASTA, GFF de genes, GFF de satelites/repeats e anotacao funcional.
# Nada e' modificado (no maximo cria um indice .fai padrao, benigno).
#
# Uso:  bash 00_inventory_portal_inputs.sh
# Rode num env que tenha samtools (ex.: conda activate busco). seqkit e' opcional.

set -uo pipefail

PROJ="$HOME/projetos/asf/capixaba"
ASM="$PROJ/sintenia/vs_mquadri/mcap_final_sorted.fa"
LOG="$PROJ/portal_inventory_$(date +%Y%m%d_%H%M%S).log"

log(){ echo -e "$*" | tee -a "$LOG"; }
hr(){  log "------------------------------------------------------------"; }

# ---------- guardas ----------
for t in samtools awk comm sort grep find sed; do
  command -v "$t" >/dev/null 2>&1 || { echo "FALTA a ferramenta: $t (ative o env certo)"; exit 1; }
done
[[ -f "$ASM" ]] || { echo "NAO ENCONTREI a montagem final: $ASM"; exit 1; }

log "Inventario de inputs do portal — $(date)"
log "Assembly de referencia: $ASM"
log "(read-only; log salvo ao final)"
hr

# ---------- 1. montagem final: stats + seqids ----------
log "[1] MONTAGEM FINAL"
if command -v seqkit >/dev/null 2>&1; then
  seqkit stats -a "$ASM" | tee -a "$LOG"
else
  [[ -f "$ASM.fai" ]] || samtools faidx "$ASM"
  awk '{n++; s+=$2; if($2>mx)mx=$2} END{printf "  seqs=%d  total_bp=%d  maior=%d\n", n, s, mx}' "$ASM.fai" | tee -a "$LOG"
fi
grep '^>' "$ASM" | sed 's/^>//; s/[[:space:]].*//' | sort > /tmp/ref.seqids
NREF=$(wc -l < /tmp/ref.seqids)
NCHR=$(grep -ciE '^Chr' /tmp/ref.seqids || true)
NUNP=$(grep -civE '^Chr' /tmp/ref.seqids || true)
log "  seqids totais: $NREF  | Chr*: $NCHR  | nao-Chr (unplaced): $NUNP"
log "  primeiros seqids:";     head /tmp/ref.seqids     | sed 's/^/    /' | tee -a "$LOG"
log "  amostra de nao-Chr:";   grep -vE '^Chr' /tmp/ref.seqids | head | sed 's/^/    /' | tee -a "$LOG"
hr

# helper: compara seqids da col1 de um arquivo tabular/GFF com a referencia
check_seqids () {
  local f="$1" label="$2"
  awk '$0!~/^#/ && NF>=1 {print $1}' "$f" | sort -u > /tmp/ds.seqids
  local nds shared only_ds
  nds=$(wc -l < /tmp/ds.seqids)
  shared=$(comm -12 /tmp/ref.seqids /tmp/ds.seqids | wc -l)
  only_ds=$(comm -13 /tmp/ref.seqids /tmp/ds.seqids | wc -l)
  log "$label"
  log "    arquivo: $f"
  log "    seqids no dataset: $nds | batem com a ref: $shared | so no dataset (NAO batem): $only_ds"
  if [[ "$only_ds" -gt 0 ]]; then
    log "    >>> ATENCAO: $only_ds seqids nao batem. Amostra:"
    comm -13 /tmp/ref.seqids /tmp/ds.seqids | head | sed 's/^/        /' | tee -a "$LOG"
  fi
}

# ---------- 2. run EGAPx final: GFF + proteoma ----------
log "[2] EGAPx FINAL (out_Mcapixaba_final_egapx_rnaseq)"
EGAPX_DIR=$(find "$PROJ" -type d -name 'out_Mcapixaba_final_egapx_rnaseq' 2>/dev/null | head -1)
if [[ -z "$EGAPX_DIR" ]]; then
  log "  >>> NAO ENCONTREI o diretorio out_Mcapixaba_final_egapx_rnaseq sob $PROJ"
else
  log "  dir: $EGAPX_DIR"
  EGFF=$(find "$EGAPX_DIR" -maxdepth 3 -type f \( -name 'complete.genomic.gff' -o -name 'complete.genomic.gff3' -o -name '*.genomic.gff*' \) 2>/dev/null | head -1)
  EPROT=$(find "$EGAPX_DIR" -maxdepth 3 -type f \( -name 'complete.proteins.faa' -o -iname '*protein*.fa*' -o -name '*.faa' \) 2>/dev/null | head -1)
  if [[ -n "${EGFF:-}" ]]; then
    log "  GFF de genes: $EGFF"
    log "  features por tipo (col 3):"
    awk '$0!~/^#/ {print $3}' "$EGFF" | sort | uniq -c | sort -rn | sed 's/^/    /' | tee -a "$LOG"
    check_seqids "$EGFF" "  [seqid check] EGAPx GFF x referencia:"
  else
    log "  >>> NAO ENCONTREI o GFF de genes dentro de $EGAPX_DIR"
  fi
  if [[ -n "${EPROT:-}" ]]; then
    NP=$(grep -c '^>' "$EPROT")
    log "  proteoma: $EPROT ($NP sequencias)"
    grep '^>' "$EPROT" | head -3 | sed 's/^/    header ex: /' | tee -a "$LOG"
    grep '^>' "$EPROT" | sed 's/^>//; s/[[:space:]].*//' | sort -u > /tmp/prot.ids
  else
    log "  >>> NAO ENCONTREI o proteoma dentro de $EGAPX_DIR"
    : > /tmp/prot.ids
  fi
fi
hr

# ---------- 3. anotacao funcional: batem com o proteoma final? ----------
log "[3] ANOTACAO FUNCIONAL (o teste diz se e' reaproveitavel ou precisa refazer)"
mapfile -t EGGNOG < <(find "$PROJ" -type f -name '*emapper.annotations' 2>/dev/null | head -5)
if [[ ${#EGGNOG[@]} -eq 0 ]]; then
  log "  eggNOG: nenhum .emapper.annotations encontrado"
else
  for f in "${EGGNOG[@]}"; do log "  eggNOG: $f ($(grep -vc '^#' "$f") linhas)"; done
fi
mapfile -t IPS < <(find "$PROJ" -type f \( -iname '*interproscan*.tsv' -o -iname '*interpro*.tsv' \) 2>/dev/null | head -5)
if [[ ${#IPS[@]} -eq 0 ]]; then
  log "  InterProScan: nenhum *interproscan*.tsv encontrado -> provavelmente NAO rodado no proteoma final"
else
  for f in "${IPS[@]}"; do log "  InterProScan: $f ($(wc -l < "$f") linhas)"; done
fi
# teste-chave: IDs da anotacao funcional x IDs do proteoma final
if [[ -s /tmp/prot.ids && ${#EGGNOG[@]} -gt 0 ]]; then
  cut -f1 "${EGGNOG[0]}" | grep -v '^#' | sort -u > /tmp/egg.ids
  inter=$(comm -12 /tmp/prot.ids /tmp/egg.ids | wc -l)
  log "  [TESTE] IDs eggNOG que batem com o proteoma final: $inter (de $(wc -l < /tmp/egg.ids) no eggNOG)"
  log "          -> ~0 significa que a anotacao funcional e' de OUTRO run; refazer no proteoma final."
fi
hr

# ---------- 4. repeats / satelites na montagem final ----------
log "[4] REPEATS / SATELITES (tem que estar em coordenadas da montagem final)"
SAT=$(find "$PROJ" -type f -name 'Mcapixaba.satellites.gff' 2>/dev/null | head -1)
if [[ -n "${SAT:-}" ]]; then check_seqids "$SAT" "  Satellite GFF:"; else log "  Satellite GFF (Mcapixaba.satellites.gff): nao encontrado"; fi
log "  .out.gff de RepeatMasker que batem com a referencia:"
find "$PROJ" -type f -name '*.out.gff' 2>/dev/null | head -20 | while read -r f; do
  s=$(awk '$0!~/^#/{print $1}' "$f" | sort -u | comm -12 /tmp/ref.seqids - | wc -l)
  log "    [$s seqids batem] $f"
done
hr

# ---------- 5. BUSCO ----------
log "[5] BUSCO"
BUSCO=$(find "$PROJ" -type f -path '*run_hymenoptera_odb12*' -name 'full_table.tsv' 2>/dev/null | head -1)
[[ -n "${BUSCO:-}" ]] && log "  full_table: $BUSCO ($(grep -vc '^#' "$BUSCO") linhas)" || log "  full_table.tsv nao encontrado"
hr

log "FIM. Log: $LOG"
log "Me mande este log (ou cole o conteudo) para eu escrever os scripts de preparo das tracks."
