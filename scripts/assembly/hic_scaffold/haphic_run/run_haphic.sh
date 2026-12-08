#!/usr/bin/env bash
set -euo pipefail

############################################
# CONFIG
############################################
HAPHIC="$HOME/bin/HapHiC"
ASM="/home/thiagomafra/projetos/asf/capixaba/montagem/hifiasm_run9/purge_dups_run_v2/inspector-correct_run/contig_corrected.fa"
OUTDIR="/home/thiagomafra/projetos/asf/capixaba/montagem/hic_scaffold/haphic_run/hifiasm9_correctedV2"
NCHRS=9        # 2n=18 -> 9 chromosomes (guides the MCL clustering, not a hard limit)

MINLEN=50000   # same cutoff as the YaHS branch -- ensures both scaffolders
               # receive the SAME set of input contigs (fair comparison).
               # 182 contigs / 0.42% of the genome are left out; saved to be re-attached.

R1="/data/reads/asf/capixaba/hic/Data/capixaba_HiC_R1.fq.gz"
R2="/data/reads/asf/capixaba/hic/Data/capixaba_HiC_R2.fq.gz"

# Running SIMULTANEOUSLY with the YaHS script (THREADS=48 there) -> 48+28=76 of 80 cores,
# 4 left for the OS/session. Adjust both scripts together for another ratio.
THREADS=28
PROCESSES=16    # haphic sort parallelism; does not need to equal THREADS

CORRECT_NROUNDS=2   # enabled: 26 structural errors from inspector-correct remained
                    # not corrected (Flye local assembly bug) -- gives HapHiC the
                    # chance to resolve them from Hi-C evidence. Official doc: "two
                    # rounds are typically enough".

CONDA_ENV="haphic"

############################################
log(){ echo "[$(date '+%F %T')] $*"; }

mkdir -p "$OUTDIR"; cd "$OUTDIR"

# ---- conda ----
if command -v conda &>/dev/null; then
  set +u
  eval "$(conda shell.bash hook)"
  conda activate "$CONDA_ENV"
  set -u
else
  echo "ERROR: conda not found in PATH"; exit 1
fi

for t in bwa-mem2 samtools samblaster seqkit; do
  command -v "$t" &>/dev/null || { echo "ERROR: tool not found: $t"; exit 1; }
done
[[ -x "$HAPHIC/haphic" ]] || { echo "ERROR: haphic not found in $HAPHIC"; exit 1; }
[[ -x "$HAPHIC/utils/filter_bam" ]] || { echo "ERROR: filter_bam not found in $HAPHIC/utils/"; exit 1; }

for f in "$ASM" "$R1" "$R2"; do
  [[ -f "$f" ]] || { echo "ERROR: input not found: $f"; exit 1; }
done

############################################
# 1) Minimum length filter (same cutoff as the YaHS branch, for a fair
#    comparison between the two scaffolders). Short contigs saved to be re-attached
#    as 'unplaced' after curation.
############################################
REF="${OUTDIR}/$(basename "${ASM%.fa}").min${MINLEN}.fa"
REMOVED="${OUTDIR}/$(basename "${ASM%.fa}").removed_lt${MINLEN}.fa"
log "Filtering contigs >= ${MINLEN} bp"
seqkit seq -m "$MINLEN" "$ASM" > "$REF"
seqkit seq -M "$((MINLEN-1))" "$ASM" > "$REMOVED"
seqkit stats -a "$ASM" "$REF" "$REMOVED" | tee "${OUTDIR}/input_stats.txt"

############################################
# 2) Index + Hi-C mapping (official HapHiC recommendation)
############################################
log "Indexing $REF"
samtools faidx "$REF"
bwa-mem2 index "$REF" 2> bwa_index.err

log "Mapping Hi-C -> HiC.bam (PCR dedup via samblaster, no coordinate sort)"
bwa-mem2 mem -5SP -t "$THREADS" "$REF" "$R1" "$R2" 2> bwa_mem.err \
  | samblaster 2> samblaster.err \
  | samtools view -@ 14 -S -h -b -F 3340 -o HiC.bam
samtools quickcheck -v HiC.bam || { echo "ERROR: HiC.bam failed quickcheck"; exit 1; }

############################################
# 3) Filter MAPQ>=1, NM<3 (HapHiC's own utility, official default)
############################################
log "Filtering HiC.bam (MAPQ 1, NM 3)"
"$HAPHIC/utils/filter_bam" HiC.bam 1 --nm 3 --threads 14 \
  | samtools view - -b -@ 14 -o HiC.filtered.bam
samtools quickcheck -v HiC.filtered.bam || { echo "ERROR: HiC.filtered.bam failed quickcheck"; exit 1; }

############################################
# 4) Pipeline HapHiC (one-line command)
# --RE GATC = DpnII, default and correct for this Hi-C
# --correct_nrounds 2 = correction of chimeric contigs from Hi-C evidence
############################################
log "Running haphic pipeline (nchrs=$NCHRS, correct_nrounds=$CORRECT_NROUNDS)"
"$HAPHIC/haphic" pipeline "$REF" HiC.filtered.bam "$NCHRS" \
  --RE GATC \
  --threads "$THREADS" \
  --processes "$PROCESSES" \
  --correct_nrounds "$CORRECT_NROUNDS" \
  --outdir "$OUTDIR/04.build_out"

log "Finished. Check:"
log "  $OUTDIR/04.build_out/01.cluster/corrected_asm.fa  (contigs after correction)"
log "  $OUTDIR/04.build_out/04.build/scaffolds.fa          (final scaffolds)"
log "  $OUTDIR/04.build_out/04.build/scaffolds.agp          (coords in corrected_asm.fa)"
log "  $OUTDIR/04.build_out/04.build/scaffolds.raw.agp      (coords in contig_corrected.fa original)"
log "For manual curation: bash $OUTDIR/04.build_out/04.build/juicebox.sh"
log "Contigs < ${MINLEN} bp to re-attach as 'unplaced' after curation: $REMOVED"
