#!/usr/bin/env bash
set -euo pipefail

###############################################################################
# EGAPx annotation for Melipona capixaba using Illumina RNA-seq short reads
# Host: chapolin
###############################################################################

THREADS=64
TAXID=596970

###############################################################################
# Diretórios
###############################################################################

BASE="/home/thiagomafra/projetos/asf/capixaba/anotacao/egapx"
RUN_NAME="Mcapixaba_final_egapx_rnaseq"

WORKDIR="${BASE}/work_${RUN_NAME}"
OUTDIR="${BASE}/out_${RUN_NAME}"
LOCAL_CACHE="${BASE}/local_cache"
LOGDIR="${BASE}/logs"

mkdir -p "${BASE}" "${WORKDIR}" "${OUTDIR}" "${LOCAL_CACHE}" "${LOGDIR}"

###############################################################################
# EGAPx já instalado
###############################################################################

EGAPX_DIR="/home/thiagomafra/bin/egapx"
EGAPX="${EGAPX_DIR}/ui/egapx.py"

if [[ ! -s "${EGAPX}" ]]; then
    echo "[ERRO] Não encontrei o EGAPx em:"
    echo "       ${EGAPX}"
    exit 1
fi

###############################################################################
# Genoma oficial
#
# Preferência: genoma final scaffoldado com YaHS.
# O EGAPx faz mascaramento internamente, então usamos o FASTA não mascarado.
###############################################################################

GENOME="/home/thiagomafra/projetos/asf/capixaba/sintenia/vs_mquadri/mcap_final_sorted.fa"

if [[ ! -s "${GENOME}" ]]; then
    echo "[ERRO] Não encontrei o genoma em:"
    echo "       ${GENOME}"
    exit 1
fi

echo "[INFO] Genoma selecionado:"
echo "       ${GENOME}"

###############################################################################
# RNA-seq Illumina short reads
#
# Apenas RNA-Seq:
# adulto T0001 e pupa T0002
###############################################################################

READ_SEARCH_ROOT="/data/reads/asf/capixaba/rnaseq"
READLIST="${BASE}/${RUN_NAME}_short_reads.txt"

if [[ ! -d "${READ_SEARCH_ROOT}" ]]; then
    echo "[ERRO] Diretório de RNA-seq não encontrado:"
    echo "       ${READ_SEARCH_ROOT}"
    exit 1
fi

R1_FILES=$(find "${READ_SEARCH_ROOT}" -type f \( -name "*_good_1.fq.gz" -o -name "*_good_1.fastq.gz" \) | sort || true)

if [[ -z "${R1_FILES}" ]]; then
    echo "[ERRO] Não encontrei reads R1 com padrão *_good_1.fq.gz ou *_good_1.fastq.gz em:"
    echo "       ${READ_SEARCH_ROOT}"
    exit 1
fi

: > "${READLIST}"

while read -r R1; do
    [[ -z "${R1}" ]] && continue

    R2="${R1/_good_1.fq.gz/_good_2.fq.gz}"
    R2="${R2/_good_1.fastq.gz/_good_2.fastq.gz}"

    if [[ ! -s "${R2}" ]]; then
        echo "[AVISO] Não encontrei o par R2 para:"
        echo "        ${R1}"
        echo "        Pulando este conjunto."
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
    echo "[ERRO] Nenhum par de reads válido foi escrito em:"
    echo "       ${READLIST}"
    exit 1
fi

echo "[INFO] Readlist EGAPx:"
column -t "${READLIST}" || cat "${READLIST}"

###############################################################################
# Checagem mínima do ambiente
###############################################################################

if ! command -v python >/dev/null 2>&1; then
    echo "[ERRO] python não encontrado no ambiente atual."
    echo "Ative o ambiente do EGAPx antes de rodar:"
    echo "source /home/thiagomafra/bin/egapx/venv/bin/activate"
    exit 1
fi

if ! command -v nextflow >/dev/null 2>&1; then
    echo "[ERRO] nextflow não encontrado no PATH."
    echo "Ative/carregue o ambiente correto antes de rodar."
    exit 1
fi

if command -v apptainer >/dev/null 2>&1; then
    CONTAINER_ENGINE="apptainer"
elif command -v singularity >/dev/null 2>&1; then
    CONTAINER_ENGINE="singularity"
else
    echo "[ERRO] apptainer/singularity não encontrado no PATH."
    exit 1
fi

echo "[INFO] Python:"
which python
python --version || true

echo "[INFO] EGAPx:"
echo "       ${EGAPX}"

echo "[INFO] Container engine detectado:"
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

echo "[INFO] YAML criado em:"
echo "       ${INPUT_YAML}"
cat "${INPUT_YAML}"

###############################################################################
# Execução EGAPx
#
# Para rodar:
# source /home/thiagomafra/bin/egapx/venv/bin/activate
# ./run_egapx_mcapixaba.sh
#
# Para retomar, caso o EGAPx gere script de resume:
# bash ${OUTDIR}/nextflow/resume.sh
###############################################################################

echo "[INFO] Iniciando EGAPx..."

python "${EGAPX}" "${INPUT_YAML}" \
    -e singularity \
    -w "${WORKDIR}" \
    -o "${OUTDIR}" \
    -lc "${LOCAL_CACHE}" \
    2>&1 | tee "${LOGDIR}/${RUN_NAME}_egapx.$(date +%Y%m%d_%H%M%S).log"

echo "[INFO] EGAPx finalizado."
echo "[INFO] Saída:"
echo "       ${OUTDIR}"

echo "[INFO] Verifique os principais arquivos em:"
echo "       ${OUTDIR}"
