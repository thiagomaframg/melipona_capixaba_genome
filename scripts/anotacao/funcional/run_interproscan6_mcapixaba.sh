#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# InterProScan 6 - anotação funcional de Melipona capixaba
# Nextflow + Apptainer
# ============================================================

# ---- CONFIGURAÇÕES PRINCIPAIS ----

SPECIES="Mcapixaba"

# Ajuste este caminho para o FASTA de proteínas final da sua anotação
PROTEINS="/CAMINHO/PARA/proteins.faa"

# Banco InterProScan 6 já baixado no teste
DATADIR="/home/thiagomafra/projetos/interproscan6_test/data"

# Diretório de saída
OUTDIR="/home/thiagomafra/projetos/asf/capixaba/anotacao/interproscan6/${SPECIES}_interproscan6_out"

# Diretório de trabalho do Nextflow
WORKDIR="/home/thiagomafra/projetos/asf/capixaba/anotacao/interproscan6/${SPECIES}_work"

# Diretório de execução
RUNDIR="/home/thiagomafra/projetos/asf/capixaba/anotacao/interproscan6"

# Versão do workflow
IPS_VERSION="6.0.0"

# Perfil de execução
PROFILE="apptainer"

# Número máximo de CPUs para o Nextflow usar localmente
MAX_CPUS=64

# Memória máxima total permitida para processos do Nextflow
MAX_MEMORY="220.GB"

# ---- PREPARAÇÃO ----

mkdir -p "${RUNDIR}" "${OUTDIR}" "${WORKDIR}"
cd "${RUNDIR}"

echo "============================================================"
echo "InterProScan 6 - ${SPECIES}"
echo "Data: $(date)"
echo "Host: $(hostname)"
echo "Usuário: $(whoami)"
echo "============================================================"
echo
echo "Proteínas: ${PROTEINS}"
echo "Datadir:   ${DATADIR}"
echo "Outdir:    ${OUTDIR}"
echo "Workdir:   ${WORKDIR}"
echo

# ---- CHECAGENS ----

if [[ ! -s "${PROTEINS}" ]]; then
    echo "ERRO: arquivo de proteínas não encontrado ou vazio:"
    echo "${PROTEINS}"
    exit 1
fi

if [[ ! -d "${DATADIR}" ]]; then
    echo "ERRO: diretório de bancos do InterProScan não encontrado:"
    echo "${DATADIR}"
    exit 1
fi

if ! command -v nextflow >/dev/null 2>&1; then
    echo "ERRO: nextflow não encontrado no PATH."
    exit 1
fi

if ! command -v apptainer >/dev/null 2>&1; then
    echo "ERRO: apptainer não encontrado no PATH."
    exit 1
fi

echo "Versão do Nextflow:"
nextflow -version
echo

echo "Apptainer:"
apptainer --version
echo

echo "Número de sequências proteicas:"
grep -c "^>" "${PROTEINS}"
echo

# ---- CONFIG LOCAL DO NEXTFLOW ----
# Limita recursos para evitar que o Nextflow tente usar o servidor inteiro.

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

# ---- EXECUÇÃO ----

echo "Iniciando InterProScan 6..."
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
echo "InterProScan finalizado"
echo "Resultados em:"
echo "${OUTDIR}"
echo "============================================================"

echo
echo "Arquivos gerados:"
ls -lh "${OUTDIR}" || true

echo
echo "Linhas no TSV:"
if ls "${OUTDIR}"/*.tsv >/dev/null 2>&1; then
    wc -l "${OUTDIR}"/*.tsv
else
    echo "Nenhum TSV encontrado."
fi
