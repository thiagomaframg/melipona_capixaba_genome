#!/usr/bin/env bash
set -euo pipefail

############################################
# CONFIG
############################################
HAPHIC="$HOME/bin/HapHiC"
ASM="/home/thiagomafra/projetos/asf/capixaba/montagem/hifiasm_run9/purge_dups_run_v2/inspector-correct_run/contig_corrected.fa"
OUTDIR="/home/thiagomafra/projetos/asf/capixaba/montagem/hic_scaffold/haphic_run/hifiasm9_correctedV2"
NCHRS=9        # 2n=18 -> 9 cromossomos (guia para o clustering MCL, não é trava rígida)

MINLEN=50000   # mesmo corte usado no branch YaHS -- garante que os dois scaffolders
               # recebam o MESMO conjunto de contigs de entrada (comparação justa).
               # 182 contigs / 0,42% do genoma ficam de fora; salvos para reanexar.

R1="/data/reads/asf/capixaba/hic/Data/capixaba_HiC_R1.fq.gz"
R2="/data/reads/asf/capixaba/hic/Data/capixaba_HiC_R2.fq.gz"

# Rodando SIMULTÂNEO ao script do YaHS (THREADS=48 lá) -> 48+28=76 de 80 núcleos,
# sobra 4 p/ SO/sessão. Ajuste os dois scripts juntos se quiser outra proporção.
THREADS=28
PROCESSES=16    # paralelismo do haphic sort; não precisa ser = THREADS

CORRECT_NROUNDS=2   # habilitado: 26 erros estruturais do inspector-correct ficaram
                    # sem correção (bug do Flye local assembly) -- dá ao HapHiC a
                    # chance de resolver via evidência Hi-C. Doc oficial: "two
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
[[ -x "$HAPHIC/haphic" ]] || { echo "ERROR: haphic não encontrado em $HAPHIC"; exit 1; }
[[ -x "$HAPHIC/utils/filter_bam" ]] || { echo "ERROR: filter_bam não encontrado em $HAPHIC/utils/"; exit 1; }

for f in "$ASM" "$R1" "$R2"; do
  [[ -f "$f" ]] || { echo "ERROR: input não encontrado: $f"; exit 1; }
done

############################################
# 1) Filtro de comprimento mínimo (mesmo corte do branch YaHS, p/ comparação
#    justa entre os dois scaffolders). Contigs curtos salvos para reanexar
#    como 'unplaced' depois da curadoria.
############################################
REF="${OUTDIR}/$(basename "${ASM%.fa}").min${MINLEN}.fa"
REMOVED="${OUTDIR}/$(basename "${ASM%.fa}").removed_lt${MINLEN}.fa"
log "Filtrando contigs >= ${MINLEN} bp"
seqkit seq -m "$MINLEN" "$ASM" > "$REF"
seqkit seq -M "$((MINLEN-1))" "$ASM" > "$REMOVED"
seqkit stats -a "$ASM" "$REF" "$REMOVED" | tee "${OUTDIR}/input_stats.txt"

############################################
# 2) Index + mapeamento Hi-C (recomendação oficial do HapHiC)
############################################
log "Indexando $REF"
samtools faidx "$REF"
bwa-mem2 index "$REF" 2> bwa_index.err

log "Mapeando Hi-C -> HiC.bam (dedup PCR via samblaster, sem coordinate sort)"
bwa-mem2 mem -5SP -t "$THREADS" "$REF" "$R1" "$R2" 2> bwa_mem.err \
  | samblaster 2> samblaster.err \
  | samtools view -@ 14 -S -h -b -F 3340 -o HiC.bam
samtools quickcheck -v HiC.bam || { echo "ERROR: HiC.bam falhou no quickcheck"; exit 1; }

############################################
# 3) Filtro MAPQ>=1, NM<3 (utilitário do próprio HapHiC, default oficial)
############################################
log "Filtrando HiC.bam (MAPQ 1, NM 3)"
"$HAPHIC/utils/filter_bam" HiC.bam 1 --nm 3 --threads 14 \
  | samtools view - -b -@ 14 -o HiC.filtered.bam
samtools quickcheck -v HiC.filtered.bam || { echo "ERROR: HiC.filtered.bam falhou no quickcheck"; exit 1; }

############################################
# 4) Pipeline HapHiC (one-line command)
# --RE GATC = DpnII, default e correto pro seu Hi-C
# --correct_nrounds 2 = correção de contigs quiméricos via evidência Hi-C
############################################
log "Rodando haphic pipeline (nchrs=$NCHRS, correct_nrounds=$CORRECT_NROUNDS)"
"$HAPHIC/haphic" pipeline "$REF" HiC.filtered.bam "$NCHRS" \
  --RE GATC \
  --threads "$THREADS" \
  --processes "$PROCESSES" \
  --correct_nrounds "$CORRECT_NROUNDS" \
  --outdir "$OUTDIR/04.build_out"

log "Concluído. Verificar:"
log "  $OUTDIR/04.build_out/01.cluster/corrected_asm.fa  (contigs pós-correção)"
log "  $OUTDIR/04.build_out/04.build/scaffolds.fa          (scaffolds finais)"
log "  $OUTDIR/04.build_out/04.build/scaffolds.agp          (coords em corrected_asm.fa)"
log "  $OUTDIR/04.build_out/04.build/scaffolds.raw.agp      (coords em contig_corrected.fa original)"
log "Para curadoria manual: bash $OUTDIR/04.build_out/04.build/juicebox.sh"
log "Contigs < ${MINLEN} bp p/ reanexar como 'unplaced' após curadoria: $REMOVED"
