#!/usr/bin/env bash
# 01_prepare_tracks_and_probe.sh
# 1) Prepara as tracks 100% determinadas para o JBrowse (referencia, GFF de genes,
#    GFF de satelites) no diretorio novo portal_mcapixaba_final/.
# 2) Inspeciona os dois pontos ainda em aberto SEM decidir nada:
#    - formato do .out.gff do RepeatMasker (para saber se precisa conversao antes do tabix);
#    - IDs reais do eggNOG e conteudo de functional_annotation/ (para resolver o remap x rerun).
# Nao toca em nenhum arquivo de origem. So cria arquivos novos dentro do portal.
#
# Uso: rode num env com bgzip, tabix, samtools (ex.: conda activate haphic  ou o que tiver htslib).

set -uo pipefail

# ---------- caminhos (confirmados pelo inventario) ----------
PROJ="$HOME/projetos/asf/capixaba"
ASM="$PROJ/sintenia/vs_mquadri/mcap_final_sorted.fa"
GENE_GFF="$PROJ/anotacao/egapx/out_Mcapixaba_final_egapx_rnaseq/complete.genomic.gff"
SAT_GFF="$PROJ/anotacao/repeats/Mcapixaba_repeat_annotation/Mcapixaba.satellites.gff"
INT_OUTGFF="$PROJ/anotacao/repeats/Mcapixaba_repeat_annotation/repeatmasker_interspersed/Mcapixaba.satellite_hardmasked.fasta.out.gff"
SATRM_OUTGFF="$PROJ/anotacao/repeats/Mcapixaba_repeat_annotation/repeatmasker_satellites/Mcapixaba.fasta.out.gff"
FA_DIR="$PROJ/anotacao/egapx/out_Mcapixaba_final_egapx_rnaseq/functional_annotation"
EGGNOG="$FA_DIR/eggnog_mapper_run/full_eukaryota/Mcapixaba_EGAPx_eggnog_eukaryota.emapper.annotations"
PROT="$PROJ/anotacao/egapx/out_Mcapixaba_final_egapx_rnaseq/mcap_proteins_longest.faa"

PORTAL="$PROJ/portal_mcapixaba_final"
JB="$PORTAL/jbrowse"
LOG="$PORTAL/01_prepare_$(date +%Y%m%d_%H%M%S).log"

log(){ echo -e "$*" | tee -a "$LOG"; }
hr(){  log "------------------------------------------------------------"; }

# ---------- guardas ----------
for t in bgzip tabix samtools sort awk grep sed; do
  command -v "$t" >/dev/null 2>&1 || { echo "FALTA: $t (ative um env com htslib/samtools)"; exit 1; }
done
for f in "$ASM" "$GENE_GFF" "$SAT_GFF"; do
  [[ -f "$f" ]] || { echo "NAO ENCONTREI: $f"; exit 1; }
done

mkdir -p "$JB/tracks/genes" "$JB/tracks/satellites" "$JB/tracks/repeats" "$PORTAL/logs"
log "Portal: $PORTAL"
log "Inicio: $(date)"
hr

# ---------- A. referencia bgzip + faidx + gzi ----------
log "[A] Referencia -> bgzip + faidx + gzi"
REF_GZ="$JB/Mcapixaba_final_genome.fasta.gz"
if [[ -f "$REF_GZ" ]]; then
  log "  ja existe: $REF_GZ (pulando bgzip)"
else
  bgzip -c "$ASM" > "$REF_GZ"
fi
samtools faidx "$REF_GZ"   # gera .fai e .gzi
log "  criados: $REF_GZ , .fai , .gzi"
log "  seqs no indice: $(wc -l < "${REF_GZ}.fai")"
hr

# helper: ordena um GFF3 (comentarios no topo) -> bgzip -> tabix
sort_bgzip_tabix () {
  local in="$1" out="$2" name="$3"
  { grep '^#' "$in" || true; grep -v '^#' "$in" | sort -k1,1 -k4,4n -k5,5n; } > "${out%.gz}"
  bgzip -f "${out%.gz}"
  tabix -f -p gff "$out"
  log "  [$name] -> $out (+ .tbi)"
  log "    features: $(zcat "$out" | grep -vc '^#')"
}

# ---------- B. GFF de genes (EGAPx) ----------
log "[B] GFF de genes (EGAPx) -> sorted + bgzip + tabix"
sort_bgzip_tabix "$GENE_GFF" "$JB/tracks/genes/Mcapixaba_EGAPx_genes.sorted.gff3.gz" "genes EGAPx"
# teste rapido: consulta tabix numa regiao conhecida (Chr02, array 45S ~67.9 Mb)
log "  teste tabix Chr02:67900000-67920000:"
tabix "$JB/tracks/genes/Mcapixaba_EGAPx_genes.sorted.gff3.gz" Chr02:67900000-67920000 | head -3 | sed 's/^/    /' | tee -a "$LOG" || true
hr

# ---------- C. GFF de satelites ----------
log "[C] GFF de satelites -> sorted + bgzip + tabix"
sort_bgzip_tabix "$SAT_GFF" "$JB/tracks/satellites/Mcapixaba_satellites.sorted.gff3.gz" "satelites"
hr

# ---------- D. INSPECAO: formato dos .out.gff do RepeatMasker (NAO converte) ----------
log "[D] INSPECAO — formato RepeatMasker .out.gff (para decidir conversao)"
for f in "$INT_OUTGFF" "$SATRM_OUTGFF"; do
  log "  --- $f"
  if [[ -f "$f" ]]; then
    log "    versao/gff-version e 8 primeiras linhas:"
    head -8 "$f" | sed 's/^/      /' | tee -a "$LOG"
    log "    valores unicos da col3 (tipo de feature):"
    awk '$0!~/^#/{print $3}' "$f" | sort | uniq -c | sort -rn | head | sed 's/^/      /' | tee -a "$LOG"
  else
    log "    NAO ENCONTRADO"
  fi
done
hr

# ---------- E. INSPECAO: anotacao funcional (remap x rerun) ----------
log "[E] INSPECAO — anotacao funcional"
log "  conteudo de functional_annotation/:"
find "$FA_DIR" -maxdepth 3 -type f 2>/dev/null | sed 's/^/    /' | tee -a "$LOG"
log "  proteomas disponiveis no run:"
find "$(dirname "$PROT")" -maxdepth 1 -type f \( -name '*.faa' -o -iname '*protein*.fa*' \) 2>/dev/null \
  | while read -r p; do log "    $p ($(grep -c '^>' "$p") seqs; ex: $(grep -m1 '^>' "$p"))"; done
if [[ -f "$EGGNOG" ]]; then
  log "  eggNOG head (estrutura de comentarios + header):"
  head -6 "$EGGNOG" | sed 's/^/    /' | tee -a "$LOG"
  log "  eggNOG — amostra de query IDs (col1, sem comentarios):"
  grep -v '^#' "$EGGNOG" | cut -f1 | head -5 | sed 's/^/    /' | tee -a "$LOG"
  log "  eggNOG — linhas de dados (sem #): $(grep -vc '^#' "$EGGNOG")"
fi
log "  amostra de IDs de mRNA no GFF (Parent/orig_protein_id) para entender o mapeamento:"
awk -F'\t' '$3=="mRNA"{print $9}' "$GENE_GFF" | head -3 | sed 's/^/    /' | tee -a "$LOG"
hr

# ---------- F. ferramentas para o build ----------
log "[F] Ferramentas para o build do JBrowse"
if command -v jbrowse >/dev/null 2>&1; then
  log "  jbrowse CLI: $(jbrowse --version 2>/dev/null | head -1)"
else
  log "  jbrowse CLI: NAO instalado (posso montar config.json na mao, ou instalar via: npm i -g @jbrowse/cli)"
fi
hr

log "FIM. Tracks base prontas em: $JB/tracks/"
log "Me manda este log. Com o bloco [D] escrevo a conversao das repeats; com [E] decido remap x rerun do eggNOG/InterProScan."
