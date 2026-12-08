#!/bin/bash
set -euo pipefail

MERYL=/home/thiagomafra/bin/redundans/bin/meryl
READS=/data/reads/asf/capixaba/pacbio/run2/CQ947-S01-001P0001/cell/capixaba_trimmed.fastq.gz
OUTDIR=/home/thiagomafra/projetos/asf/capixaba/montagem/size_estimation/dado_run2
K=21
THREADS=32

mkdir -p "$OUTDIR"
cd "$OUTDIR"

# 1. Contagem de k-mers
"$MERYL" count k=$K threads=$THREADS memory=64 \
  output "${OUTDIR}/kmers_k${K}.meryl" "$READS"

# 2. Histograma de frequência
"$MERYL" histogram "${OUTDIR}/kmers_k${K}.meryl" > "${OUTDIR}/kmers_k${K}.hist"

# 3. GenomeScope2
source /home/thiagomafra/bin/anaconda3/etc/profile.d/conda.sh
conda activate gs2

genomescope2 \
  -i "${OUTDIR}/kmers_k${K}.hist" \
  -o "${OUTDIR}/genomescope_k${K}" \
  -k $K \
  -p 2
