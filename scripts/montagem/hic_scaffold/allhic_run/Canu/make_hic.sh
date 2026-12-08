#!/usr/bin/env bash
set -euo pipefail

# ------------------------------------------------------------
# Make .hic for Juicebox from an ALLHiC run directory
# Assumes these files exist in the CURRENT directory:
#   hic.sorted.bam
#   groups.agp
#   draft.fa.fai
#   groups.asm.fasta
#
# Requires:
#   juicer      (the YaHS "juicer" helper executable)
#   juicer_tools (from your conda env "juicebox")
#   samtools
# ------------------------------------------------------------

# ---- user-tunable ----
JAVA_MEM_GB=128          # Java heap for juicer_tools
SORT_TMPDIR="."          # temp dir for sort (use a fast local scratch if you have)
MAPQ_FILTER=""           # leave empty = no -q; or set e.g. MAPQ_FILTER="-q 1"
NO_NORM="-n"             # keep as -n for fast visualization; remove to compute norms later (slower)

# ---- auto-naming ----
RUN_NAME="$(basename "$PWD")"   # e.g. Canu / Flye / Hifiasm
OUT_HIC="${RUN_NAME}_allhic.hic"

# ---- sanity checks ----
for f in hic.sorted.bam groups.agp draft.fa.fai groups.asm.fasta; do
  [[ -s "$f" ]] || { echo "ERROR: missing/empty file: $f" >&2; exit 1; }
done

command -v samtools >/dev/null || { echo "ERROR: samtools not found in PATH" >&2; exit 1; }
command -v juicer >/dev/null || { echo "ERROR: 'juicer' not found in PATH (YaHS helper). Activate yahs env or install yahs." >&2; exit 1; }
command -v juicer_tools >/dev/null || { echo "ERROR: 'juicer_tools' not found in PATH. Activate juicebox conda env." >&2; exit 1; }

echo "[INFO] RUN_NAME=${RUN_NAME}"
echo "[INFO] Output .hic: ${OUT_HIC}"

# ---- 1) chrom sizes from pseudocromossomos ----
echo "[INFO] Generating chrom.sizes from groups.asm.fasta"
samtools faidx groups.asm.fasta
cut -f1,2 groups.asm.fasta.fai > chrom.sizes

# ---- 2) BAM(contigs) + AGP -> alignments (scaffold coords) ----
# This uses the YaHS helper "juicer pre" which lifts contig coords to scaffold coords via AGP.
echo "[INFO] Generating alignments_sorted.txt (this can take a while)"
juicer pre hic.sorted.bam groups.agp draft.fa.fai \
  | sort -T "${SORT_TMPDIR}" -k2,2d -k6,6d -k3,3n -k7,7n \
  > alignments_sorted.txt
# quick sanity check
echo "[INFO] alignments_sorted.txt lines: $(wc -l < alignments_sorted.txt)"
echo "[INFO] Example line:"
head -n 1 alignments_sorted.txt || true

# ---- 3) alignments -> .hic ----
echo "[INFO] Building .hic with juicer_tools (JAVA heap ${JAVA_MEM_GB}G)"
export _JAVA_OPTIONS="-Xmx${JAVA_MEM_GB}g"

# shellcheck disable=SC2086
conda deactivate
conda activate juicebox
juicer_tools pre ${NO_NORM} ${MAPQ_FILTER} alignments_sorted.txt "${OUT_HIC}" chrom.sizes

echo "[INFO] Validating .hic"
juicer_tools validate "${OUT_HIC}"

echo "[DONE] ${OUT_HIC} ready for Juicebox"

