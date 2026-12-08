#!/usr/bin/env bash
set -euo pipefail

###############################################################################
# Make Juicebox files from FASTA/FAI + BAM (NO AGP REQUIRED)
# Outputs:
#   - OUT_PREFIX.chrom.sizes
#   - OUT_PREFIX.scaffolds.bed        (1 interval per scaffold)
#   - OUT_PREFIX.alignments           (temporary; kept)
#   - OUT_PREFIX.hic                  (Juicebox)
###############################################################################

JUICER_TOOLS="${JUICER_TOOLS:-juicer_tools}"

SCAFF_FA="capixaba_flyePurgeNP_round2.yahs_scaffolds_final.fa"
SCAFF_FAI="${SCAFF_FA}.fai"
BAM="capixaba_run1_flye.map2scaff.sorted.bam"

OUT_PREFIX="capixaba_yahs_flye"

MAPQ="${MAPQ:-0}"      # try 0 first; later 1/10 for stricter
TMPDIR="./tmp"
SORT_MEM="${SORT_MEM:-2G}"

ts(){ date +"[%Y-%m-%d %H:%M:%S]"; }
log(){ echo "$(ts) $*"; }
die(){ echo "$(ts) ERROR: $*" >&2; exit 1; }
need(){ command -v "$1" >/dev/null 2>&1 || die "Missing command: $1"; }

LOGF="juicebox_${OUT_PREFIX}.log"
ERRF="juicebox_${OUT_PREFIX}.err"
exec > >(tee -a "$LOGF") 2> >(tee -a "$ERRF" >&2)

mkdir -p "$TMPDIR"

need awk
need sort
need samtools
need "$JUICER_TOOLS"

[[ -s "$SCAFF_FA" ]] || die "Missing/empty: $SCAFF_FA"
if [[ ! -s "$SCAFF_FAI" ]]; then
  log "FAI missing -> generating: samtools faidx $SCAFF_FA"
  samtools faidx "$SCAFF_FA"
fi
[[ -s "$BAM" ]] || die "Missing/empty: $BAM"
if [[ ! -s "${BAM}.bai" ]]; then
  log "BAM index missing -> samtools index $BAM"
  samtools index "$BAM"
fi

log "=== START: make Juicebox files (v6 - FASTA+BA M only) ==="
log "PWD: $(pwd)"
log "SCAFF_FA:   $SCAFF_FA"
log "SCAFF_FAI:  $SCAFF_FAI"
log "BAM:        $BAM"
log "OUT_PREFIX: $OUT_PREFIX"
log "MAPQ:       $MAPQ"
log "LOG: $LOGF | ERR: $ERRF"

# ----------------------------------------------------------------------
# 1) chrom.sizes
# ----------------------------------------------------------------------
log "Step 1/3: chrom.sizes -> ${OUT_PREFIX}.chrom.sizes"
awk '{print $1"\t"$2}' "$SCAFF_FAI" > "${OUT_PREFIX}.chrom.sizes"
log "  Wrote: ${OUT_PREFIX}.chrom.sizes ($(wc -l < ${OUT_PREFIX}.chrom.sizes) seqs)"

# ----------------------------------------------------------------------
# 2) simple BED track (one interval per scaffold)
# ----------------------------------------------------------------------
log "Step 2/3: scaffolds BED -> ${OUT_PREFIX}.scaffolds.bed"
awk 'BEGIN{OFS="\t"} {print $1, 0, $2, $1}' "$SCAFF_FAI" \
  | sort -k1,1 -k2,2n > "${OUT_PREFIX}.scaffolds.bed"
log "  Wrote: ${OUT_PREFIX}.scaffolds.bed ($(wc -l < ${OUT_PREFIX}.scaffolds.bed) lines)"

# ----------------------------------------------------------------------
# 3) BAM -> alignments -> hic
# ----------------------------------------------------------------------
log "Step 3/3: BAM -> alignments -> ${OUT_PREFIX}.hic"
SO=$(samtools view -H "$BAM" | awk -F'\t' '$1=="@HD"{for(i=1;i<=NF;i++) if($i ~ /^SO:/){print $i}}' | head -n1 | cut -d: -f2)
log "  BAM sort order: ${SO:-unknown}"

make_alignments() {
  awk -v OFS="\t" -v MQ="$MAPQ" '
    function strand(flag){ return and(flag,16) ? "-" : "+" }
    BEGIN{ FS="\t" }
    $0 ~ /^@/ {next}
    {
      q=$1; flag=$2; r=$3; p=$4; mapq=$5
      if (r=="*" || mapq < MQ) next
      s=strand(flag)
      if (!(q in seen)) {
        seen[q]=1; chr1[q]=r; pos1[q]=p; str1[q]=s
      } else {
        print q, chr1[q], pos1[q], str1[q], r, p, s
        delete seen[q]; delete chr1[q]; delete pos1[q]; delete str1[q]
      }
    }
  '
}

ALIGN="${OUT_PREFIX}.alignments"
: > "$ALIGN"

if [[ "${SO:-}" == "queryname" ]]; then
  samtools view "$BAM" | make_alignments > "$ALIGN"
else
  log "  BAM not queryname-sorted -> name-sorting first (temp in $TMPDIR)"
  samtools sort -n -m "$SORT_MEM" -T "$TMPDIR/${OUT_PREFIX}.ns" -o "$TMPDIR/${OUT_PREFIX}.namesort.bam" "$BAM"
  samtools view "$TMPDIR/${OUT_PREFIX}.namesort.bam" | make_alignments > "$ALIGN"
  rm -f "$TMPDIR/${OUT_PREFIX}.namesort.bam"
fi

N_ALIGN=$(wc -l < "$ALIGN" | awk '{print $1}')
log "  Alignments lines: $N_ALIGN"
[[ "$N_ALIGN" -gt 0 ]] || die "No alignments produced. Try MAPQ=0 (already) and verify BAM maps to this FASTA."

log "  Sorting alignments for juicer_tools pre"
sort -T "$TMPDIR" -k2,2d -k6,6d -k3,3n -k7,7n "$ALIGN" > "${ALIGN}.sorted"
mv -f "${ALIGN}.sorted" "$ALIGN"

log "  Running: juicer_tools pre -n $ALIGN ${OUT_PREFIX}.hic ${OUT_PREFIX}.chrom.sizes"
"$JUICER_TOOLS" pre -n "$ALIGN" "${OUT_PREFIX}.hic" "${OUT_PREFIX}.chrom.sizes"

log "=== DONE ==="
log "Outputs:"
log "  - ${OUT_PREFIX}.hic"
log "  - ${OUT_PREFIX}.chrom.sizes"
log "  - ${OUT_PREFIX}.scaffolds.bed"
log "  - ${OUT_PREFIX}.alignments"
log "Logs: $LOGF | $ERRF"

