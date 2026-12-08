#!/usr/bin/env bash
set -euo pipefail

###############################################################################
# ALLHiC pipeline - Hi-C mapping -> prune -> partition -> rescue -> optimize -> build -> QC -> BUSCO
# Adds RUN_PREFIX to organize runs per assembly
###############################################################################

# ----------------------------- Config ----------------------------------------
RUN_PREFIX="Hifiasm"   # e.g. Canu | Flye | Hifiasm | Flye_YAHS | etc.

DRAFT="draft.fa"
R1="../reads/capixaba_HiC_R1.fq.gz"
R2="../reads/capixaba_HiC_R2.fq.gz"

THREADS_BWA=64
THREADS_VIEW=16
THREADS_SORT=32

ENZYME="GATC"   # DpnII
K=9             # n=9 (chromosome groups)

TMPDIR="./tmp"

# BUSCO
BUSCO_ENV="busco"                  # conda env name
BUSCO_LINEAGE="hymenoptera"
BUSCO_CORES=64
BUSCO_DL="/data/busco_downloads"
BUSCO_OUT="busco_run"
BUSCO_EXTRA="--skip_bbtools"       # requested

# --------------------------- Helpers ------------------------------------------
ts() { date +"[%Y-%m-%d %H:%M:%S]"; }
log() { echo "$(ts) $*"; }
die() { echo "$(ts) ERROR: $*" >&2; exit 1; }
need_cmd() { command -v "$1" >/dev/null 2>&1 || die "Command not found: $1"; }

# -------------------------- Run directory -------------------------------------
RUN_DIR="run_${RUN_PREFIX}"
mkdir -p "$RUN_DIR"
cd "$RUN_DIR"

LOG="pipeline_${RUN_PREFIX}.log"
ERR="pipeline_${RUN_PREFIX}.err"

# -------------------------- Logging redirection -------------------------------
exec > >(tee -a "$LOG") 2> >(tee -a "$ERR" >&2)

# ------------------------------ Start -----------------------------------------
log "=== ALLHiC pipeline START ==="
log "RUN_PREFIX: $RUN_PREFIX"
log "Working dir: $(pwd)"
log "Draft: $DRAFT"
log "R1:    $R1"
log "R2:    $R2"
log "Enzyme: $ENZYME | K: $K"
log "Threads: bwa=$THREADS_BWA view=$THREADS_VIEW sort=$THREADS_SORT"
log "TMPDIR: $TMPDIR"
log "LOG: $LOG | ERR: $ERR"

mkdir -p "$TMPDIR"

# --------------------------- Sanity checks ------------------------------------
need_cmd bwa
need_cmd samtools
need_cmd allhic
need_cmd ALLHiC_prune
need_cmd ALLHiC_partition
need_cmd ALLHiC_rescue
need_cmd ALLHiC_build
need_cmd scaffold_stats.pl
need_cmd fastalength
need_cmd conda

[[ -s "$DRAFT" ]] || die "Missing or empty $DRAFT (tip: create a symlink draft.fa in $(pwd))"
[[ -s "$R1" ]]    || die "Missing or empty $R1"
[[ -s "$R2" ]]    || die "Missing or empty $R2"

# Allele table: if you don't have one, keep an empty file (as you did)
if [[ ! -f "Allele.ctg.table" ]]; then
  log "Allele.ctg.table not found -> creating empty file (OK for many non-polyploid genomes)"
  : > Allele.ctg.table
fi

# --------------------------- Step 1: Index draft ------------------------------
log "Step 1/11: bwa index $DRAFT"
bwa index "$DRAFT"

log "Step 2/11: samtools faidx $DRAFT"
samtools faidx "$DRAFT"

# ----------------------- Step 2: Map Hi-C and sort BAM ------------------------
log "Step 3/11: Mapping Hi-C reads and sorting BAM -> hic.sorted.bam"
log "CMD: bwa mem -5SP -t $THREADS_BWA $DRAFT $R1 $R2 | samtools view -@ $THREADS_VIEW -b | samtools sort -@ $THREADS_SORT -T $TMPDIR/hic.tmp -o hic.sorted.bam"

bwa mem -5SP -t "$THREADS_BWA" "$DRAFT" "$R1" "$R2" \
  | samtools view -@ "$THREADS_VIEW" -b \
  | samtools sort -@ "$THREADS_SORT" -T "$TMPDIR/hic.tmp" -o hic.sorted.bam

log "Step 4/11: samtools index hic.sorted.bam"
samtools index hic.sorted.bam

# --------------------------- Step 3: Prune -----------------------------------
log "Step 5/11: ALLHiC_prune"
log "CMD: ALLHiC_prune -r $DRAFT -b hic.sorted.bam -i Allele.ctg.table"
ALLHiC_prune -r "$DRAFT" -b hic.sorted.bam -i Allele.ctg.table

# Delete SAM after BAM exists and looks OK
if [[ -s "prunning.bam" ]]; then
  if samtools quickcheck -v prunning.bam >/dev/null 2>&1; then
    die "prunning.bam failed samtools quickcheck (won't delete prunning.sam)"
  fi
  if [[ -f "prunning.sam" ]]; then
    log "prunning.bam OK -> removing prunning.sam to save space"
    rm -f prunning.sam
  else
    log "prunning.sam not found (OK)"
  fi
else
  die "prunning.bam missing/empty after ALLHiC_prune"
fi

# -------------------------- Step 4: Partition --------------------------------
log "Step 6/11: ALLHiC_partition"
log "CMD: ALLHiC_partition -r $DRAFT -b prunning.bam -e $ENZYME -k $K"
ALLHiC_partition -r "$DRAFT" -b prunning.bam -e "$ENZYME" -k "$K"

[[ -s "prunning.clusters.txt" ]] || die "Missing prunning.clusters.txt (partition failed?)"
[[ -s "prunning.pairs.txt" ]]    || die "Missing prunning.pairs.txt (partition failed?)"
[[ -s "prunning.counts_${ENZYME}.txt" ]] || die "Missing prunning.counts_${ENZYME}.txt (partition failed?)"

# -------------------------- Step 5: Rescue -----------------------------------
log "Step 7/11: ALLHiC_rescue (must be BEFORE optimize)"
log "CMD: ALLHiC_rescue -r $DRAFT -b hic.sorted.bam -c prunning.clusters.txt -i prunning.counts_${ENZYME}.txt"
ALLHiC_rescue -r "$DRAFT" -b hic.sorted.bam -c prunning.clusters.txt -i "prunning.counts_${ENZYME}.txt"

[[ -s "prunning.clm" ]] || die "Missing prunning.clm after rescue"

# -------------------------- Step 6: Ensure group*.txt --------------------------
log "Step 8/11: Ensuring group1..group$K.txt exist"
missing=0
for i in $(seq 1 "$K"); do
  [[ -s "group${i}.txt" ]] || missing=$((missing+1))
done

if [[ "$missing" -gt 0 ]]; then
  log "group*.txt missing/empty -> generating from prunning.clusters.txt"
  rm -f group*.txt

  # Robust parse: accepts either "cluster<TAB>contig" or "contig<TAB>cluster"
  awk -v K="$K" '
  BEGIN{FS=OFS="\t"}
  NF<2{next}
  {
    if ($1 ~ /^[0-9]+$/ && $2 !~ /^[0-9]+$/) {cl=$1; ct=$2}
    else if ($2 ~ /^[0-9]+$/ && $1 !~ /^[0-9]+$/) {cl=$2; ct=$1}
    else {next}
    if (cl>=1 && cl<=K) print ct >> ("group" cl ".txt")
  }
  END{
    for(i=1;i<=K;i++){
      fn="group" i ".txt"
      system("test -s " fn " || touch " fn)
    }
  }' prunning.clusters.txt

  for i in $(seq 1 "$K"); do
    log "  group${i}.txt lines: $(wc -l < group${i}.txt)"
  done
else
  log "group*.txt already present."
fi

# -------------------------- Step 7: Optimize ---------------------------------
log "Step 9/11: allhic optimize per group (1..$K)"
for i in $(seq 1 "$K"); do
  if [[ ! -s "group${i}.txt" ]]; then
    log "  WARNING: group${i}.txt is empty -> skipping optimize"
    continue
  fi
  log "  - Optimizing group${i}: allhic optimize group${i}.txt prunning.clm"
  allhic optimize "group${i}.txt" prunning.clm
done

# -------------------------- Step 8: Build ------------------------------------
log "Step 10/11: ALLHiC_build"
log "CMD: ALLHiC_build $DRAFT"
ALLHiC_build "$DRAFT"

[[ -s "groups.asm.fasta" ]] || die "groups.asm.fasta missing/empty after ALLHiC_build"

# -------------------------- Stats / QC ----------------------------------------
log "QC: scaffold_stats.pl + fastalength"
log "CMD: scaffold_stats.pl -f $DRAFT groups.asm.fasta -N 1000 | tee stats.txt"
scaffold_stats.pl -f "$DRAFT" groups.asm.fasta -N 1000 | tee stats.txt

log "CMD: fastalength groups.asm.fasta | tee groups.asm.fasta.lengths.txt"
fastalength groups.asm.fasta | tee groups.asm.fasta.lengths.txt

# -------------------------- BUSCO ---------------------------------------------
log "BUSCO: running on groups.asm.fasta (skip bbtools)"
log "CMD: conda run -n $BUSCO_ENV busco -l $BUSCO_LINEAGE -m geno -c $BUSCO_CORES --offline --download_path $BUSCO_DL -o $BUSCO_OUT -i groups.asm.fasta -f $BUSCO_EXTRA"
conda run -n "$BUSCO_ENV" \
  busco -l "$BUSCO_LINEAGE" -m geno -c "$BUSCO_CORES" \
  --offline --download_path "$BUSCO_DL" \
  -o "$BUSCO_OUT" -i groups.asm.fasta -f $BUSCO_EXTRA

log "=== ALLHiC pipeline END (SUCCESS) ==="
log "Run dir: $(pwd)"
log "Logs: $LOG (stdout), $ERR (stderr)"

