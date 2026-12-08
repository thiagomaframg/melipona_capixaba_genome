#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# InterProScan 6 - functional annotation of Melipona capixaba
# Nextflow + Apptainer
# ============================================================

# ---- MAIN SETTINGS ----

SPECIES="Mcapixaba"

# Set this path to the final protein FASTA of your annotation
PROTEINS="/PATH/TO/proteins.faa"

# InterProScan 6 database already downloaded during testing
DATADIR="/home/thiagomafra/projetos/interproscan6_test/data"

# Output directory
OUTDIR="/home/thiagomafra/projetos/asf/capixaba/anotacao/interproscan6/${SPECIES}_interproscan6_out"

# Nextflow work directory
WORKDIR="/home/thiagomafra/projetos/asf/capixaba/anotacao/interproscan6/${SPECIES}_work"

# Run directory
RUNDIR="/home/thiagomafra/projetos/asf/capixaba/anotacao/interproscan6"

# Workflow version
IPS_VERSION="6.0.0"

# Execution profile
PROFILE="apptainer"

# Maximum number of CPUs Nextflow may use locally
MAX_CPUS=64

# Maximum total memory allowed for Nextflow processes
MAX_MEMORY="220.GB"

# ---- SETUP ----

mkdir -p "${RUNDIR}" "${OUTDIR}" "${WORKDIR}"
cd "${RUNDIR}"

echo "============================================================"
echo "InterProScan 6 - ${SPECIES}"
echo "Data: $(date)"
echo "Host: $(hostname)"
echo "User: $(whoami)"
echo "============================================================"
echo
echo "Proteins: ${PROTEINS}"
echo "Datadir:   ${DATADIR}"
echo "Outdir:    ${OUTDIR}"
echo "Workdir:   ${WORKDIR}"
echo

# ---- CHECAGENS ----

if [[ ! -s "${PROTEINS}" ]]; then
    echo "ERROR: protein file not found or empty:"
    echo "${PROTEINS}"
    exit 1
fi

if [[ ! -d "${DATADIR}" ]]; then
    echo "ERROR: InterProScan database directory not found:"
    echo "${DATADIR}"
    exit 1
fi

if ! command -v nextflow >/dev/null 2>&1; then
    echo "ERROR: nextflow not found in PATH."
    exit 1
fi

if ! command -v apptainer >/dev/null 2>&1; then
    echo "ERROR: apptainer not found in PATH."
    exit 1
fi

echo "Nextflow version:"
nextflow -version
echo

echo "Apptainer:"
apptainer --version
echo

echo "Number of protein sequences:"
grep -c "^>" "${PROTEINS}"
echo

# ---- CONFIG LOCAL DO NEXTFLOW ----
# Limit resources so Nextflow does not try to use the whole server.

cat > nextflow.config <<EOF
process {
    executor = 'local'
}

params {
    max_cpus = ${MAX_CPUS}
    max_memory = '${MAX_MEMORY}'
}

executor {
    queueSize = 8
}
EOF

# ---- RUN ----

echo "Starting InterProScan 6..."
echo

nextflow run ebi-pf-team/interproscan6 \
    -r "${IPS_VERSION}" \
    -profile "${PROFILE}" \
    -work-dir "${WORKDIR}" \
    -resume \
    --input "${PROTEINS}" \
    --outdir "${OUTDIR}" \
    --datadir "${DATADIR}"

echo
echo "============================================================"
echo "InterProScan finished"
echo "Results in:"
echo "${OUTDIR}"
echo "============================================================"

echo
echo "Files generated:"
ls -lh "${OUTDIR}" || true

echo
echo "Lines in the TSV:"
if ls "${OUTDIR}"/*.tsv >/dev/null 2>&1; then
    wc -l "${OUTDIR}"/*.tsv
else
    echo "No TSV found."
fi
