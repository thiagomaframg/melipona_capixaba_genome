#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# RepeatMasker - Melipona capixaba EGAPx reference
# Cytogenetically validated satellites: McapSat01 and McapSat02
# ============================================================

THREADS=40

RUNDIR="/home/thiagomafra/projetos/asf/capixaba/anotacao/repeats/Mcapixaba_EGAPx_reference_repeat_annotation"

GENOME="${RUNDIR}/input/Mcapixaba_EGAPx_complete.genomic.fna"
LIBRARY="${RUNDIR}/input/Mcap_cytogenetic_satellites.repeatmasker_named.fasta"
OUTDIR="${RUNDIR}/repeatmasker_cytogenetic_satellites"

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
