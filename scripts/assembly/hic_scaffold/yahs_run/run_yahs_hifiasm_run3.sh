#!/usr/bin/env bash
set -euo pipefail

############################################
# CONFIG (filled)
############################################
ASM="/home/thiagomafra/projetos/asf/capixaba/montagem/hifiasm_run2/purge_dups_run/nextpolish_run/round2/genome.nextpolish.fasta"
OUTDIR="/home/thiagomafra/projetos/asf/capixaba/montagem/hic_scaffold/yahs_run3"
PREFIX="capixaba_hifiasmPurgeNP_round2"

############################################
# Hi-C reads
############################################
R1="/data/reads/asf/capixaba/hic/Data/capixaba_HiC_R1.fq.gz"
R2="/data/reads/asf/capixaba/hic/Data/capixaba_HiC_R2.fq.gz"

############################################
# Resources / parameters
############################################
THREADS=72
MINLEN=10000   # 10 kb

############################################
# Conda env
############################################
CONDA_ENV="yahs"

echo "[`date`] Starting YaHS Hi-C scaffolding (run3: hifiasm purged+NP)"
echo "ASM     = $ASM"
echo "OUTDIR  = $OUTDIR"
echo "PREFIX  = $PREFIX"
echo "THREADS = $THREADS"
echo "MINLEN  = $MINLEN"

mkdir -p "$OUTDIR"
cd "$OUTDIR"

# Activate conda env
if command -v conda &>/dev/null; then
  eval "$(conda shell.bash hook)"
  conda activate "$CONDA_ENV"
else
  echo "ERROR: conda not found in PATH"
  exit 1
fi

# Check tools
for t in bwa-mem2 samtools yahs seqkit; do
  command -v $t &>/dev/null || { echo "ERROR: tool not found: $t"; exit 1; }
done

############################################
# 1) Filter contigs by length (>=10 kb)
############################################
echo "[`date`] Filtering contigs >= ${MINLEN} bp"
awk -v min="$MINLEN" '
  /^>/{
    if(seqlen>=min && NR>1){print seq}
    header=$0; seq=header"\n"; seqlen=0; next
  }
  {seqlen+=length($0); seq=seq$0"\n"}
  END{if(seqlen>=min){print seq}}
' "$ASM" > "${PREFIX}.min${MINLEN}.fa"

############################################
# 2) Index fasta for samtools & bwa
############################################
echo "[`date`] Indexing FASTA (samtools faidx + bwa-mem2 index)"
samtools faidx "${PREFIX}.min${MINLEN}.fa"
bwa-mem2 index "${PREFIX}.min${MINLEN}.fa" 2> "${PREFIX}.bwa_index.err"

############################################
# 3) Map Hi-C reads and build sorted BAM
############################################
echo "[`date`] Mapping Hi-C and sorting BAM"
bwa-mem2 mem -t "$THREADS" -5SP "${PREFIX}.min${MINLEN}.fa" "$R1" "$R2" \
  2> "${PREFIX}.bwa.err" \
| samtools view -bh -@ 8 \
| samtools sort -@ 16 -m 2G -o "${PREFIX}.hic.sorted.bam" \
  2> "${PREFIX}.sort.err"

samtools index "${PREFIX}.hic.sorted.bam"

echo "[`date`] Checking BAM integrity"
samtools quickcheck -v "${PREFIX}.hic.sorted.bam" || { echo "ERROR: BAM failed quickcheck"; exit 1; }

############################################
# 4) Run YaHS
############################################
echo "[`date`] Running YaHS"
yahs -o "${PREFIX}.yahs" "${PREFIX}.min${MINLEN}.fa" "${PREFIX}.hic.sorted.bam" \
  1> "${PREFIX}.yahs.log" 2> "${PREFIX}.yahs.err"

############################################
# 5) Stats + summary counts
############################################
echo "[`date`] Computing assembly stats"
seqkit stats -a "${PREFIX}.yahs_scaffolds_final.fa" | tee "${PREFIX}.yahs_scaffolds_final.seqkit_stats.txt"

echo "[`date`] Counting large scaffolds"
seqkit fx2tab -n -l "${PREFIX}.yahs_scaffolds_final.fa" \
  | sort -k2,2nr \
  | awk 'BEGIN{c10=0;c20=0} {if($2>=10000000)c10++; if($2>=20000000)c20++} END{print "scaffolds >=10Mb:",c10,"\nscaffolds >=20Mb:",c20}' \
  | tee "${PREFIX}.large_scaffold_counts.txt"

echo "[`date`] Done."
echo "Final FASTA: ${OUTDIR}/${PREFIX}.yahs_scaffolds_final.fa"

