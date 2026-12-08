#!/usr/bin/env bash
set -euo pipefail

############################################
# CONFIG
############################################
HAPHIC="$HOME/bin/HapHiC"
ASM="/home/thiagomafra/projetos/asf/capixaba/montagem/hifiasm_run9/purge_dups_run_v2/purged_v2.fa"
OUTDIR="/home/thiagomafra/projetos/asf/capixaba/montagem/hic_scaffold/haphic_run/hifiasm9_purged_v2"
NCHRS=9        # 2n=18 -> 9 chromosomes

R1="/data/reads/asf/capixaba/hic/Data/capixaba_HiC_R1.fq.gz"
R2="/data/reads/asf/capixaba/hic/Data/capixaba_HiC_R2.fq.gz"

THREADS=32
PROCESSES=16    # haphic sort parallelism; does not need to equal THREADS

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

for t in bwa-mem2 samtools samblaster; do
  command -v "$t" &>/dev/null || { echo "ERROR: tool not found: $t"; exit 1; }
done
[[ -x "$HAPHIC/haphic" ]] || { echo "ERROR: haphic not found in $HAPHIC"; exit 1; }

for f in "$ASM" "$R1" "$R2"; do
  [[ -f "$f" ]] || { echo "ERROR: input not found: $f"; exit 1; }
done

############################################
# 1) Index + Hi-C mapping (official HapHiC recommendation)
############################################
log "Indexing $ASM"
bwa-mem2 index "$ASM" 2> bwa_index.err

log "Mapping Hi-C -> HiC.bam (PCR dedup via samblaster, no coordinate sort)"
bwa-mem2 mem -5SP -t "$THREADS" "$ASM" "$R1" "$R2" 2> bwa_mem.err \
  | samblaster 2> samblaster.err \
  | samtools view -@ 14 -S -h -b -F 3340 -o HiC.bam
samtools quickcheck -v HiC.bam || { echo "ERROR: HiC.bam failed quickcheck"; exit 1; }

############################################
# 2) Filter MAPQ>=1, NM<3 (HapHiC's own utility, Puzzler default)
############################################
log "Filtering HiC.bam (MAPQ 1, NM 3)"
"$HAPHIC/utils/filter_bam" HiC.bam 1 --nm 3 --threads 14 \
  | samtools view - -b -@ 14 -o HiC.filtered.bam
samtools quickcheck -v HiC.filtered.bam || { echo "ERROR: HiC.filtered.bam failed quickcheck"; exit 1; }

############################################
# 3) Pipeline HapHiC (one-line command)
# --RE GATC = DpnII, default and correct for this Hi-C
# no --correct_nrounds: HiFi hifiasm rarely produces misjoins;
#   manual correction in Juicebox is preferable to automatic correction
############################################
log "Running haphic pipeline (nchrs=$NCHRS)"
"$HAPHIC/haphic" pipeline "$ASM" HiC.filtered.bam "$NCHRS" \
  --RE GATC \
  --threads "$THREADS" \
  --processes "$PROCESSES" \
  --outdir "$OUTDIR/04.build_out"

log "Finished. Check: $OUTDIR/04.build_out/04.build/scaffolds.fa and scaffolds.raw.agp"
log "For manual curation: bash $OUTDIR/04.build_out/04.build/juicebox.sh"
