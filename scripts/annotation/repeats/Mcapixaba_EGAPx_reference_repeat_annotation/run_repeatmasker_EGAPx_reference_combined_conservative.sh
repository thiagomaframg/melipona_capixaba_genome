#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# RepeatMasker - Melipona capixaba EGAPx reference
# General repeat annotation using conservative combined library
# ============================================================

THREADS=40

RUNDIR="/home/thiagomafra/projetos/asf/capixaba/anotacao/repeats/Mcapixaba_EGAPx_reference_repeat_annotation"

GENOME="${RUNDIR}/input/Mcapixaba_EGAPx_complete.genomic.fna"
LIBRARY="${RUNDIR}/input/Mcapixaba_repeatmodeler_plus_cytogenetic_satellites.conservative.fa"
OUTDIR="${RUNDIR}/repeatmasker_combined_conservative"

mkdir -p "${OUTDIR}" "${RUNDIR}/logs"

echo "Started: $(date)"
echo "Genome: ${GENOME}"
echo "Library: ${LIBRARY}"
echo "Output: ${OUTDIR}"
echo "Threads: ${THREADS}"

RepeatMasker \
  -pa "${THREADS}" \
  -xsmall \
  -gff \
  -a \
  -html \
  -lib "${LIBRARY}" \
  -dir "${OUTDIR}" \
  "${GENOME}"

echo "Finished: $(date)"
