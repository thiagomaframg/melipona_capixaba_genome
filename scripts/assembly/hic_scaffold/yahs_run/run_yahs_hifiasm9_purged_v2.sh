#!/usr/bin/env bash
set -euo pipefail

##############################################################################
# YaHS Hi-C scaffolding — Melipona capixaba (hifiasm9, purge_dups v2, corrected)
#
# Improvements over the previous run (yahs_runHifiasm9):
#   0. ASM updated to the assembly after purge_dups v2 + inspector-correct
#      (small-scale errors corrected; the 26 structural errors were NOT corrected —
#      known bug of inspector-correct.py with Flye local assembly — left to be
#      resolved in manual curation)
#   1. Hi-C dedup with samblaster (name-grouped input -> NO coord-sort)
#   2. SAM filter -F 3340 (removes unmapped/mate-unmapped/secondary/dup/supp)
#   3. YaHS with restriction enzyme (-e GATC) and explicit MAPQ (-q 20)
#   4. Two YaHS runs for comparison: with vs without contig error-correction
#   5. JBAT contact map (.hic) for diagnosis + manual curation in Juicebox
#   6. (OPTIONAL) extra run with Sat02 hard-masked, for comparison
#
# The genome is repeat-rich (~73%); Sat01 (~52%) has NO GATC site (DpnII blind
# zone) and Sat02 (~21%) has 1 GATC/monomer (source of multimapping).
# Hence: dedup + MAPQ + (optionally) mask ONLY Sat02. NEVER mask Sat01.
#
# DIRECT CONSEQUENCE: do NOT expect ~9 pseudochromosomes of similar size.
# The Sat01-rich arms are invisible to Hi-C -> size imbalance is the
# EXPECTED result, not a processing artefact.
##############################################################################

############################# CONFIG #########################################
ASM="/home/thiagomafra/projetos/asf/capixaba/montagem/hifiasm_run9/purge_dups_run_v2/inspector-correct_run/contig_corrected.fa"

OUTDIR="/home/thiagomafra/projetos/asf/capixaba/montagem/hic_scaffold/yahs_run/yahs_run_correctedV2"
PREFIX="mcap_correctedv2"

R1="/data/reads/asf/capixaba/hic/Data/capixaba_HiC_R1.fq.gz"
R2="/data/reads/asf/capixaba/hic/Data/capixaba_HiC_R2.fq.gz"

THREADS=48
MINLEN=50000          # minimum contig length kept in scaffolding
ENZYME="GATC"         # DpnII
MAPQ=30               # YaHS read filter (default is 10; more conservative here).
                      # Raise to 30 if the map still has satellite multimapping noise.

# Saves contigs < MINLEN to a separate FASTA, to re-attach them as 'unplaced'
# AFTER curation (juicer post). Avoids losing genomic content from the final assembly.
REATTACH_REMOVED="true"

# juicer_tools jar (Aiden lab) — needed ONLY to generate the .hic
JUICER_TOOLS="/home/thiagomafra/bin/juicer_tools.jar"
JUICER_XMX="48G"      # RAM for juicer_tools pre; large genome -> do not set it low

# ---- optional run with Sat02 hard-masked (comparison) ----
RUN_SAT02_MASKED="false"     # set to "true" to enable
SAT02_FA="/home/thiagomafra/projetos/asf/capixaba/satellites/McapSat02-197.fasta"

CONDA_ENV="yahs"
##############################################################################

log(){ echo "[$(date '+%F %T')] $*"; }

mkdir -p "$OUTDIR"; cd "$OUTDIR"

# ---- conda ----
# set +u around activate: conda scripts reference unset variables
# (e.g. PS1) and break under 'set -u'.
if command -v conda &>/dev/null; then
  set +u
  eval "$(conda shell.bash hook)"
  conda activate "$CONDA_ENV"
  set -u
else
  echo "ERROR: conda not found in PATH"; exit 1
fi

# ---- check of required tools ----
for t in bwa-mem2 samtools samblaster yahs seqkit; do
  command -v "$t" &>/dev/null || { echo "ERROR: tool not found: $t"; exit 1; }
done

# ---- check of input files (fail early, with a clear message) ----
for f in "$ASM" "$R1" "$R2"; do
  [[ -f "$f" ]] || { echo "ERROR: input not found: $f"; exit 1; }
done

# optional (.hic)
HAVE_JUICER=1
command -v juicer &>/dev/null || { log "WARN: 'juicer' (YaHS tool) missing — .hic will be skipped"; HAVE_JUICER=0; }
[[ -f "$JUICER_TOOLS" ]] || { log "WARN: juicer_tools.jar not found at $JUICER_TOOLS — .hic will be skipped"; HAVE_JUICER=0; }

##############################################################################
# Reusable functions
##############################################################################

# Maps Hi-C -> dedup (samblaster) -> filters -F 3340 -> name-grouped BAM.
# Does NOT sort by coordinate (YaHS pairs reads by name; samblaster requires name grouping).
map_hic(){
  local ref="$1" obam="$2"
  log "Mapping Hi-C -> $(basename "$obam")"
  bwa-mem2 mem -5SP -T0 -t "$THREADS" "$ref" "$R1" "$R2" 2> "${obam%.bam}.bwa.err" \
    | samblaster 2> "${obam%.bam}.samblaster.err" \
    | samtools view -@ 8 -bh -F 3340 -o "$obam"
  samtools quickcheck -v "$obam" || { echo "ERROR: $obam failed quickcheck"; exit 1; }
}

# Runs YaHS in its own subdirectory. $4 = extra flags (e.g. "--no-contig-ec").
run_yahs(){
  local ref="$1" bam="$2" rdir="$3" extra="${4:-}"
  mkdir -p "$rdir"
  local out="$rdir/${PREFIX}.yahs"
  log "YaHS -> $rdir   (extra='$extra')"
  yahs -e "$ENZYME" -q "$MAPQ" $extra -o "$out" "$ref" "$bam" \
    1> "${out}.log" 2> "${out}.err"
  [[ -s "${out}_scaffolds_final.fa" ]] || { echo "ERROR: YaHS produced no scaffolds in $rdir (see ${out}.err)"; exit 1; }
  log "Stats $rdir:"
  seqkit stats -a "${out}_scaffolds_final.fa" | tee "${out}.seqkit_stats.txt"
  # top scaffolds (expected: ~9 pseudochromosomes; UNEQUAL sizes are
  # expected — Sat01-rich arms are blind to DpnII).
  # NB: write to a file before head. 'head' would close the pipe early and the
  # SIGPIPE in sort/seqkit (exit 141) would kill the script under 'set -o pipefail'.
  seqkit fx2tab -n -l "${out}_scaffolds_final.fa" | sort -k2,2nr > "${out}.all_scaffolds.txt"
  head -n 15 "${out}.all_scaffolds.txt" | tee "${out}.top_scaffolds.txt"
}

# Generates the JBAT map (.hic) for Juicebox: diagnosis + manual curation.
# Uses the YaHS .bin + the .agp + the contig .fai (NO remapping needed).
# NB: 'juicer pre' writes the PRE_C_SIZE line to STDERR -> captured with 2>.
make_jbat(){
  local ref="$1" rdir="$2"
  local out="$rdir/${PREFIX}.yahs"
  if [[ "$HAVE_JUICER" -ne 1 ]]; then log "skip .hic ($rdir)"; return 0; fi
  log "JBAT .hic -> $rdir"
  ( juicer pre -a -o "${out}_JBAT" "${out}.bin" "${out}_scaffolds_final.agp" "${ref}.fai" ) \
      2> "${out}_JBAT.pre.log"
  java -Xmx"$JUICER_XMX" -jar "$JUICER_TOOLS" pre \
      "${out}_JBAT.txt" "${out}_JBAT.hic.part" \
      <(grep PRE_C_SIZE "${out}_JBAT.pre.log" | awk '{print $2" "$3}') \
    && mv "${out}_JBAT.hic.part" "${out}_JBAT.hic"
  log ".hic ready: ${out}_JBAT.hic"
  log "  -> open it in Juicebox, curate, and export '${PREFIX}.yahs_JBAT.review.assembly'"
}

##############################################################################
# 1) Length filter
#    NOTE: contigs < MINLEN are REMOVED from the scaffolding input (many are
#    satellite fragments). This cleans the map. With REATTACH_REMOVED=true they
#    are saved to a separate FASTA to be re-attached as 'unplaced' AFTER curation
#    -> no genomic content is lost from the final assembly.
##############################################################################
REF="${OUTDIR}/${PREFIX}.min${MINLEN}.fa"
REMOVED="${OUTDIR}/${PREFIX}.removed_lt${MINLEN}.fa"
log "Filtering contigs >= ${MINLEN} bp"
seqkit seq -m "$MINLEN" "$ASM" > "$REF"
if [[ "$REATTACH_REMOVED" == "true" ]]; then
  seqkit seq -M "$((MINLEN-1))" "$ASM" > "$REMOVED"
  log "Contigs < ${MINLEN} bp saved to: $REMOVED (re-attach as 'unplaced' after juicer post)"
fi
seqkit stats -a "$ASM" "$REF" ${REATTACH_REMOVED:+$([[ "$REATTACH_REMOVED" == "true" ]] && echo "$REMOVED")} \
  | tee "${OUTDIR}/${PREFIX}.input_stats.txt"

##############################################################################
# 2) Index
##############################################################################
log "Indexing FASTA (faidx + bwa-mem2 index)"
samtools faidx "$REF"
bwa-mem2 index "$REF" 2> "${REF}.bwa_index.err"

##############################################################################
# 3) Hi-C mapping (shared by both YaHS runs)
##############################################################################
BAM="${OUTDIR}/${PREFIX}.hic.bam"
map_hic "$REF" "$BAM"

##############################################################################
# 4) YaHS run A — with contig error-correction (default)
#    Kept only as control/comparison. In a repeat-rich genome EC tends to
#    over-fragment good contigs -> the expected keeper is run B (noec).
##############################################################################
run_yahs "$REF" "$BAM" "${OUTDIR}/ec"
make_jbat "$REF" "${OUTDIR}/ec"

##############################################################################
# 5) YaHS run B — WITHOUT contig error-correction (--no-contig-ec)  [KEEPER]
##############################################################################
run_yahs "$REF" "$BAM" "${OUTDIR}/noec" "--no-contig-ec"
make_jbat "$REF" "${OUTDIR}/noec"

##############################################################################
# 6) (OPTIONAL) Run with Sat02 hard-masked
#    Masks ONLY Sat02 (small satellite cut by DpnII); maps against the
#    masked reference, but SCAFFOLDS the UNMASKED contigs
#    (same coordinates/names/lengths -> the BAM is valid for both).
#    Sat01 is never masked (would lose ~52% of the genome with no gain).
##############################################################################
if [[ "$RUN_SAT02_MASKED" == "true" ]]; then
  for t in RepeatMasker bedtools; do
    command -v "$t" &>/dev/null || { echo "ERROR: need $t for Sat02-masked run"; exit 1; }
  done
  [[ -f "$SAT02_FA" ]] || { echo "ERROR: SAT02_FA not found: $SAT02_FA"; exit 1; }

  log "=== Optional run: Sat02 hard-masked ==="
  SMDIR="${OUTDIR}/sat02mask"; mkdir -p "$SMDIR/rm"
  RepeatMasker -pa $(( THREADS/4 > 0 ? THREADS/4 : 1 )) -lib "$SAT02_FA" \
    -no_is -nolow -dir "$SMDIR/rm" "$REF"
  awk 'NR>3 && NF>0 {print $5"\t"$6-1"\t"$7}' "$SMDIR/rm/$(basename "$REF").out" \
    | sort -k1,1 -k2,2n | bedtools merge > "$SMDIR/sat02.bed"
  log "Sat02 BED: $(wc -l < "$SMDIR/sat02.bed") intervals; $(awk '{s+=$3-$2}END{print s}' "$SMDIR/sat02.bed") bp masked"

  MASKEDREF="${SMDIR}/$(basename "${REF%.fa}").sat02masked.fa"
  bedtools maskfasta -fi "$REF" -bed "$SMDIR/sat02.bed" -fo "$MASKEDREF"
  samtools faidx "$MASKEDREF"
  bwa-mem2 index "$MASKEDREF" 2> "${MASKEDREF}.bwa_index.err"

  MBAM="${SMDIR}/${PREFIX}.hic.sat02masked.bam"
  map_hic "$MASKEDREF" "$MBAM"

  # scaffold the UNMASKED contigs using the contacts of the masked mapping
  run_yahs "$REF" "$MBAM" "${SMDIR}/noec" "--no-contig-ec"
  make_jbat "$REF" "${SMDIR}/noec"
fi

##############################################################################
# Summary
##############################################################################
log "DONE."
echo
echo "Compare the sets of stats. Expect ~9 pseudochromosomes, but of UNEQUAL"
echo "sizes (Sat01 ~52% is blind to DpnII -> heterochromatic arms do not anchor):"
echo "  EC      : ${OUTDIR}/ec/${PREFIX}.yahs.seqkit_stats.txt"
echo "  no-EC   : ${OUTDIR}/noec/${PREFIX}.yahs.seqkit_stats.txt   [expected keeper]"
[[ "$RUN_SAT02_MASKED" == "true" ]] && echo "  Sat02mask: ${OUTDIR}/sat02mask/noec/${PREFIX}.yahs.seqkit_stats.txt"
echo
echo "Maps for Juicebox (diagnosis + curation):"
echo "  ${OUTDIR}/ec/${PREFIX}.yahs_JBAT.hic"
echo "  ${OUTDIR}/noec/${PREFIX}.yahs_JBAT.hic"
[[ "$REATTACH_REMOVED" == "true" ]] && echo && echo "Contigs < ${MINLEN} bp kept to be reattached: $REMOVED"
echo
cat <<EOF
### After curation (after editing in Juicebox and exporting *.review.assembly): ###
#   juicer post -o ${PREFIX}.yahs_JBAT_curated \\
#       ${PREFIX}.yahs_JBAT.review.assembly \\
#       ${PREFIX}.yahs_JBAT.liftover.agp \\
#       ${REF}
#   -> generates the curated FASTA + AGP (9 reviewed pseudochromosomes).
#
# Re-attach the short contigs as 'unplaced' (if REATTACH_REMOVED=true):
#   cat ${PREFIX}.yahs_JBAT_curated.FA ${REMOVED} > ${PREFIX}.final_with_unplaced.fa
EOF
