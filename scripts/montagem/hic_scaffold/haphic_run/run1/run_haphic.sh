#!/usr/bin/env bash
set -euo pipefail

############################################
# CONFIG
############################################
HAPHIC="$HOME/bin/HapHiC"
ASM="/home/thiagomafra/projetos/asf/capixaba/montagem/hifiasm_run9/purge_dups_run_v2/purged_v2.fa"
OUTDIR="/home/thiagomafra/projetos/asf/capixaba/montagem/hic_scaffold/haphic_run/hifiasm9_purged_v2"
NCHRS=9        # 2n=18 -> 9 cromossomos

R1="/data/reads/asf/capixaba/hic/Data/capixaba_HiC_R1.fq.gz"
R2="/data/reads/asf/capixaba/hic/Data/capixaba_HiC_R2.fq.gz"

THREADS=32
PROCESSES=16    # paralelismo do haphic sort; não precisa ser = THREADS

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
[[ -x "$HAPHIC/haphic" ]] || { echo "ERROR: haphic não encontrado em $HAPHIC"; exit 1; }

for f in "$ASM" "$R1" "$R2"; do
  [[ -f "$f" ]] || { echo "ERROR: input não encontrado: $f"; exit 1; }
done

############################################
# 1) Index + mapeamento Hi-C (recomendação oficial do HapHiC)
############################################
log "Indexando $ASM"
bwa-mem2 index "$ASM" 2> bwa_index.err

log "Mapeando Hi-C -> HiC.bam (dedup PCR via samblaster, sem coordinate sort)"
bwa-mem2 mem -5SP -t "$THREADS" "$ASM" "$R1" "$R2" 2> bwa_mem.err \
  | samblaster 2> samblaster.err \
  | samtools view -@ 14 -S -h -b -F 3340 -o HiC.bam
samtools quickcheck -v HiC.bam || { echo "ERROR: HiC.bam falhou no quickcheck"; exit 1; }

############################################
# 2) Filtro MAPQ>=1, NM<3 (utilitário do próprio HapHiC, default do Puzzler)
############################################
log "Filtrando HiC.bam (MAPQ 1, NM 3)"
"$HAPHIC/utils/filter_bam" HiC.bam 1 --nm 3 --threads 14 \
  | samtools view - -b -@ 14 -o HiC.filtered.bam
samtools quickcheck -v HiC.filtered.bam || { echo "ERROR: HiC.filtered.bam falhou no quickcheck"; exit 1; }

############################################
# 3) Pipeline HapHiC (one-line command)
# --RE GATC = DpnII, default e correto pro seu Hi-C
# sem --correct_nrounds: hifiasm HiFi raramente produz misjoin;
#   correção manual no Juicebox é preferível a correção automática
############################################
log "Rodando haphic pipeline (nchrs=$NCHRS)"
"$HAPHIC/haphic" pipeline "$ASM" HiC.filtered.bam "$NCHRS" \
  --RE GATC \
  --threads "$THREADS" \
  --processes "$PROCESSES" \
  --outdir "$OUTDIR/04.build_out"

log "Concluído. Verificar: $OUTDIR/04.build_out/04.build/scaffolds.fa e scaffolds.raw.agp"
log "Para curadoria manual: bash $OUTDIR/04.build_out/04.build/juicebox.sh"
