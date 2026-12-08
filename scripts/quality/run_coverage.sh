#!/bin/bash
set -euo pipefail

#set +u
#conda activate blobtoolkit
#set -u

THREADS=64
ASSEMBLY="$HOME/projetos/asf/capixaba/sintenia/vs_mquadri/mcap_final_sorted.fa"
HIFI_READS="/data/reads/asf/capixaba/pacbio/run2/CQ947-S01-001P0001/cell/capixaba_trimmed.fastq.gz"
OUTDIR="$HOME/projetos/asf/capixaba/blobtools"
BAM="$OUTDIR/hifi_vs_mcap_final.sorted.bam"
BLOBDIR="$OUTDIR/blobdir_capixaba"

mkdir -p "$OUTDIR"

# validation guards
[[ -f "$ASSEMBLY" ]] || { echo "ERROR: FASTA not found: $ASSEMBLY"; exit 1; }
[[ -f "$HIFI_READS" ]] || { echo "ERROR: HiFi reads not found: $HIFI_READS"; exit 1; }
[[ -d "$BLOBDIR" ]] || { echo "ERROR: BlobDir not found: $BLOBDIR"; exit 1; }
command -v minimap2 >/dev/null || { echo "ERROR: minimap2 not found in the PATH/active env"; exit 1; }
command -v samtools >/dev/null || { echo "ERROR: samtools not found in the PATH/active env"; exit 1; }

minimap2 -t "$THREADS" -ax map-hifi "$ASSEMBLY" "$HIFI_READS" \
    | samtools sort -@ "$THREADS" -o "$BAM" -
samtools index -@ "$THREADS" "$BAM"

blobtools add \
    --cov "$BAM" \
    --threads "$THREADS" \
    "$BLOBDIR"

blobtools view \
    --plot \
    --view blob \
    --out "$OUTDIR/" \
    "$BLOBDIR"

echo "Done. BAM: $BAM"
echo "Done. blob.png in $OUTDIR"
