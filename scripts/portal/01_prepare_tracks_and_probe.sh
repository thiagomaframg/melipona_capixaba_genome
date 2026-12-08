#!/usr/bin/env bash
# 01_prepare_tracks_and_probe.sh
# 1) Prepares the fully determined JBrowse tracks (reference, gene GFF,
#    satellite GFF) in the new directory portal_mcapixaba_final/.
# 2) Inspects the two open points WITHOUT deciding anything:
#    - format of the RepeatMasker .out.gff (to know whether it needs conversion before tabix);
#    - actual eggNOG IDs and contents of functional_annotation/ (to settle remap x rerun).
# Does not touch any source file. Only creates new files inside the portal.
#
# Usage: run in an env with bgzip, tabix, samtools (e.g. conda activate haphic, or any with htslib).

set -uo pipefail

# ---------- paths (confirmed by the inventory) ----------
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

# ---------- guards ----------
for t in bgzip tabix samtools sort awk grep sed; do
  command -v "$t" >/dev/null 2>&1 || { echo "MISSING: $t (activate an env with htslib/samtools)"; exit 1; }
done
for f in "$ASM" "$GENE_GFF" "$SAT_GFF"; do
  [[ -f "$f" ]] || { echo "NOT FOUND: $f"; exit 1; }
done

mkdir -p "$JB/tracks/genes" "$JB/tracks/satellites" "$JB/tracks/repeats" "$PORTAL/logs"
log "Portal: $PORTAL"
log "Start: $(date)"
hr

# ---------- A. reference bgzip + faidx + gzi ----------
log "[A] Reference -> bgzip + faidx + gzi"
REF_GZ="$JB/Mcapixaba_final_genome.fasta.gz"
if [[ -f "$REF_GZ" ]]; then
  log "  already exists: $REF_GZ (skipping bgzip)"
else
  bgzip -c "$ASM" > "$REF_GZ"
fi
samtools faidx "$REF_GZ"   # writes .fai and .gzi
log "  created: $REF_GZ , .fai , .gzi"
log "  seqs in the index: $(wc -l < "${REF_GZ}.fai")"
hr

# helper: sorts a GFF3 (comments on top) -> bgzip -> tabix
sort_bgzip_tabix () {
  local in="$1" out="$2" name="$3"
  { grep '^#' "$in" || true; grep -v '^#' "$in" | sort -k1,1 -k4,4n -k5,5n; } > "${out%.gz}"
  bgzip -f "${out%.gz}"
  tabix -f -p gff "$out"
  log "  [$name] -> $out (+ .tbi)"
  log "    features: $(zcat "$out" | grep -vc '^#')"
}

# ---------- B. gene GFF (EGAPx) ----------
log "[B] Gene GFF (EGAPx) -> sorted + bgzip + tabix"
sort_bgzip_tabix "$GENE_GFF" "$JB/tracks/genes/Mcapixaba_EGAPx_genes.sorted.gff3.gz" "genes EGAPx"
# quick test: tabix query on a known region (Chr02, 45S array ~67.9 Mb)
log "  tabix test Chr02:67900000-67920000:"
tabix "$JB/tracks/genes/Mcapixaba_EGAPx_genes.sorted.gff3.gz" Chr02:67900000-67920000 | head -3 | sed 's/^/    /' | tee -a "$LOG" || true
hr

# ---------- C. satellite GFF ----------
log "[C] Satellite GFF -> sorted + bgzip + tabix"
sort_bgzip_tabix "$SAT_GFF" "$JB/tracks/satellites/Mcapixaba_satellites.sorted.gff3.gz" "satellites"
hr

# ---------- D. INSPECTION: format of the RepeatMasker .out.gff (does NOT convert) ----------
log "[D] INSPECTION — RepeatMasker .out.gff format (to decide on conversion)"
for f in "$INT_OUTGFF" "$SATRM_OUTGFF"; do
  log "  --- $f"
  if [[ -f "$f" ]]; then
    log "    version/gff-version and first 8 lines:"
    head -8 "$f" | sed 's/^/      /' | tee -a "$LOG"
    log "    unique values of col3 (feature type):"
    awk '$0!~/^#/{print $3}' "$f" | sort | uniq -c | sort -rn | head | sed 's/^/      /' | tee -a "$LOG"
  else
    log "    NOT FOUND"
  fi
done
hr

# ---------- E. INSPECTION: functional annotation (remap x rerun) ----------
log "[E] INSPECTION — functional annotation"
log "  contents of functional_annotation/:"
find "$FA_DIR" -maxdepth 3 -type f 2>/dev/null | sed 's/^/    /' | tee -a "$LOG"
log "  proteomes available in the run:"
find "$(dirname "$PROT")" -maxdepth 1 -type f \( -name '*.faa' -o -iname '*protein*.fa*' \) 2>/dev/null \
  | while read -r p; do log "    $p ($(grep -c '^>' "$p") seqs; ex: $(grep -m1 '^>' "$p"))"; done
if [[ -f "$EGGNOG" ]]; then
  log "  eggNOG head (comment structure + header):"
  head -6 "$EGGNOG" | sed 's/^/    /' | tee -a "$LOG"
  log "  eggNOG — sample of query IDs (col1, without comments):"
  grep -v '^#' "$EGGNOG" | cut -f1 | head -5 | sed 's/^/    /' | tee -a "$LOG"
  log "  eggNOG — data lines (without #): $(grep -vc '^#' "$EGGNOG")"
fi
log "  sample of mRNA IDs in the GFF (Parent/orig_protein_id) to understand the mapping:"
awk -F'\t' '$3=="mRNA"{print $9}' "$GENE_GFF" | head -3 | sed 's/^/    /' | tee -a "$LOG"
hr

# ---------- F. tools for the build ----------
log "[F] Tools for the JBrowse build"
if command -v jbrowse >/dev/null 2>&1; then
  log "  jbrowse CLI: $(jbrowse --version 2>/dev/null | head -1)"
else
  log "  jbrowse CLI: NOT installed (config.json can be written by hand, or install with: npm i -g @jbrowse/cli)"
fi
hr

log "DONE. Base tracks ready in: $JB/tracks/"
log "Send this log. Block [D] is used to write the repeat conversion; [E] to decide remap x rerun of eggNOG/InterProScan."
