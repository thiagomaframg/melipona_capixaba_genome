#!/usr/bin/env bash
set -euo pipefail

###############################################################################
# EGAPx annotation for Melipona capixaba using Illumina RNA-seq short reads
# Host: chapolin
###############################################################################

THREADS=64
TAXID=596970

###############################################################################
# Directories
###############################################################################

BASE="/home/thiagomafra/projetos/asf/capixaba/anotacao/egapx"
RUN_NAME="Mcapixaba_final_egapx_rnaseq"

WORKDIR="${BASE}/work_${RUN_NAME}"
OUTDIR="${BASE}/out_${RUN_NAME}"
LOCAL_CACHE="${BASE}/local_cache"
LOGDIR="${BASE}/logs"

mkdir -p "${BASE}" "${WORKDIR}" "${OUTDIR}" "${LOCAL_CACHE}" "${LOGDIR}"

###############################################################################
# EGAPx already installed
###############################################################################

EGAPX_DIR="/home/thiagomafra/bin/egapx"
EGAPX="${EGAPX_DIR}/ui/egapx.py"

if [[ ! -s "${EGAPX}" ]]; then
    echo "[ERROR] EGAPx not found at:"
    echo "       ${EGAPX}"
    exit 1
fi

###############################################################################
# Official genome
#
# Preference: final genome scaffolded with YaHS.
# EGAPx masks internally, so the unmasked FASTA is used.
###############################################################################

GENOME="/home/thiagomafra/projetos/asf/capixaba/sintenia/vs_mquadri/mcap_final_sorted.fa"

if [[ ! -s "${GENOME}" ]]; then
    echo "[ERROR] Genome not found at:"
    echo "       ${GENOME}"
    exit 1
fi

echo "[INFO] Selected genome:"
echo "       ${GENOME}"

###############################################################################
# RNA-seq Illumina short reads
#
# RNA-Seq only:
# adult T0001 and pupa T0002
###############################################################################

READ_SEARCH_ROOT="/data/reads/asf/capixaba/rnaseq"
READLIST="${BASE}/${RUN_NAME}_short_reads.txt"

if [[ ! -d "${READ_SEARCH_ROOT}" ]]; then
    echo "[ERROR] RNA-seq directory not found:"
    echo "       ${READ_SEARCH_ROOT}"
    exit 1
fi

R1_FILES=$(find "${READ_SEARCH_ROOT}" -type f \( -name "*_good_1.fq.gz" -o -name "*_good_1.fastq.gz" \) | sort || true)

if [[ -z "${R1_FILES}" ]]; then
    echo "[ERROR] No R1 reads matching *_good_1.fq.gz or *_good_1.fastq.gz found in:"
    echo "       ${READ_SEARCH_ROOT}"
    exit 1
fi

: > "${READLIST}"

while read -r R1; do
    [[ -z "${R1}" ]] && continue

    R2="${R1/_good_1.fq.gz/_good_2.fq.gz}"
    R2="${R2/_good_1.fastq.gz/_good_2.fastq.gz}"

    if [[ ! -s "${R2}" ]]; then
        echo "[WARNING] R2 mate not found for:"
        echo "        ${R1}"
        echo "        Skipping this set."
        continue
    fi

    SAMPLE=$(basename "${R1}")
    SAMPLE="${SAMPLE%%_good_1.fq.gz}"
    SAMPLE="${SAMPLE%%_good_1.fastq.gz}"
    SAMPLE=$(echo "${SAMPLE}" | sed 's/[^A-Za-z0-9_.-]/_/g')

    echo -e "${SAMPLE}\t${R1}" >> "${READLIST}"
    echo -e "${SAMPLE}\t${R2}" >> "${READLIST}"

done <<< "${R1_FILES}"

if [[ ! -s "${READLIST}" ]]; then
    echo "[ERROR] No valid read pair was written to:"
    echo "       ${READLIST}"
    exit 1
fi

echo "[INFO] Readlist EGAPx:"
column -t "${READLIST}" || cat "${READLIST}"

###############################################################################
# Minimal environment check
###############################################################################

if ! command -v python >/dev/null 2>&1; then
    echo "[ERROR] python not found in the current environment."
    echo "Activate the EGAPx environment before running:"
    echo "source /home/thiagomafra/bin/egapx/venv/bin/activate"
    exit 1
fi

if ! command -v nextflow >/dev/null 2>&1; then
    echo "[ERROR] nextflow not found in PATH."
    echo "Activate/load the correct environment before running."
    exit 1
fi

if command -v apptainer >/dev/null 2>&1; then
    CONTAINER_ENGINE="apptainer"
elif command -v singularity >/dev/null 2>&1; then
    CONTAINER_ENGINE="singularity"
else
    echo "[ERROR] apptainer/singularity not found in PATH."
    exit 1
fi

echo "[INFO] Python:"
which python
python --version || true

echo "[INFO] EGAPx:"
echo "       ${EGAPX}"

echo "[INFO] Container engine detected:"
echo "       ${CONTAINER_ENGINE}"

echo "[INFO] Nextflow:"
nextflow -version | head -n 1 || true

###############################################################################
# Input YAML do EGAPx
###############################################################################

INPUT_YAML="${BASE}/${RUN_NAME}.yaml"

cat > "${INPUT_YAML}" <<EOF
genome: ${GENOME}
taxid: ${TAXID}
short_reads: ${READLIST}
busco_lineage: hymenoptera_odb12
trnascan:
  enabled: true
cmsearch:
  enabled: true
protein_aligner_name: miniprot
proteins_best_n_orgs: 10
EOF

echo "[INFO] YAML created at:"
echo "       ${INPUT_YAML}"
cat "${INPUT_YAML}"

###############################################################################
# EGAPx run
#
# To run:
# source /home/thiagomafra/bin/egapx/venv/bin/activate
# ./run_egapx_mcapixaba.sh
#
# To resume, if EGAPx generates a resume script:
# bash ${OUTDIR}/nextflow/resume.sh
###############################################################################

echo "[INFO] Starting EGAPx..."

python "${EGAPX}" "${INPUT_YAML}" \
    -e singularity \
    -w "${WORKDIR}" \
    -o "${OUTDIR}" \
    -lc "${LOCAL_CACHE}" \
    2>&1 | tee "${LOGDIR}/${RUN_NAME}_egapx.$(date +%Y%m%d_%H%M%S).log"

echo "[INFO] EGAPx finished."
echo "[INFO] Output:"
echo "       ${OUTDIR}"

echo "[INFO] Check the main files in:"
echo "       ${OUTDIR}"
