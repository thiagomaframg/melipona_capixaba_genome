#!/usr/bin/env bash

set -euo pipefail

# ============================================================
# Repeat annotation - Melipona capixaba
# RepeatModeler -> RepeatMasker
# ============================================================

WORKDIR="/home/thiagomafra/projetos/asf/capixaba/anotacao/repeats"
INPUT_FASTA="${WORKDIR}/mcap_genome_final.fasta"
SATELLITE_FASTA="/home/thiagomafra/projetos/asf/capixaba/satelites/McapSats.fasta"

SAMPLE="Mcapixaba"
OUTDIR="${WORKDIR}/${SAMPLE}_repeat_annotation"

# Threads/processos
REPEATMODELER_THREADS=64
CDHIT_THREADS=64

# RepeatMasker: com RMBlast, -pa 16 costuma usar aproximadamente 64 cores.
REPEATMASKER_PA=16

# ============================================================
# Caminhos dos programas
# ============================================================

BUILDDATABASE="/opt/apps/RepeatModeler-2.0.3/BuildDatabase"
REPEATMODELER="/usr/local/bin/RepeatModeler"
REPEATMASKER="/data/RepeatMasker/RepeatMasker"

SAMTOOLS="$(command -v samtools || true)"
SEQKIT="$(command -v seqkit || true)"
BUILDSUMMARY="$(command -v buildSummary.pl || true)"
CDHIT_EST="$(command -v cd-hit-est || true)"

# ============================================================
# Checagem dos programas
# ============================================================

echo "Checando programas..."

if [[ ! -x "$BUILDDATABASE" ]]; then
    echo "ERRO: BuildDatabase não executável ou não encontrado: $BUILDDATABASE"
    exit 1
fi

if [[ ! -x "$REPEATMODELER" ]]; then
    echo "ERRO: RepeatModeler não executável ou não encontrado: $REPEATMODELER"
    exit 1
fi

if [[ ! -x "$REPEATMASKER" ]]; then
    echo "ERRO: RepeatMasker não executável ou não encontrado: $REPEATMASKER"
    exit 1
fi

if [[ -z "$SAMTOOLS" ]]; then
    echo "ERRO: samtools não encontrado no PATH."
    exit 1
fi

if [[ -z "$SEQKIT" ]]; then
    echo "ERRO: seqkit não encontrado no PATH."
    exit 1
fi

if [[ -z "$CDHIT_EST" ]]; then
    echo "ERRO: cd-hit-est não encontrado no PATH (necessário para combinar biblioteca de satélites com a do RepeatModeler)."
    exit 1
fi

echo "BuildDatabase:   $BUILDDATABASE"
echo "RepeatModeler:   $REPEATMODELER"
echo "RepeatMasker:    $REPEATMASKER"
echo "samtools:        $SAMTOOLS"
echo "seqkit:          $SEQKIT"
echo "cd-hit-est:      $CDHIT_EST"

if [[ -n "$BUILDSUMMARY" ]]; then
    echo "buildSummary.pl: $BUILDSUMMARY"
else
    echo "Aviso: buildSummary.pl não encontrado. O resumo via buildSummary.pl será pulado."
fi

# ============================================================
# Preparação
# ============================================================

if [[ ! -s "$INPUT_FASTA" ]]; then
    echo "ERRO: FASTA de entrada não encontrado ou vazio:"
    echo "$INPUT_FASTA"
    exit 1
fi

if [[ ! -s "$SATELLITE_FASTA" ]]; then
    echo "ERRO: FASTA de satélites não encontrado ou vazio:"
    echo "$SATELLITE_FASTA"
    exit 1
fi

mkdir -p "$OUTDIR"
cd "$OUTDIR"

echo
echo "Diretório de trabalho original: $WORKDIR"
echo "FASTA de entrada:              $INPUT_FASTA"
echo "Biblioteca de satélites:       $SATELLITE_FASTA"
echo "Diretório de saída:            $OUTDIR"
echo "Amostra:                       $SAMPLE"
echo

cp -v "$INPUT_FASTA" "${SAMPLE}.fasta"

"$SAMTOOLS" faidx "${SAMPLE}.fasta"
"$SEQKIT" stats "${SAMPLE}.fasta" > "${SAMPLE}.seqkit_stats.tsv"

# ============================================================
# 1. BuildDatabase
# ============================================================

echo
echo "============================================================"
echo "Etapa 1: BuildDatabase"
echo "============================================================"

"$BUILDDATABASE" \
    -name "${SAMPLE}_RMdb" \
    -engine ncbi \
    "${SAMPLE}.fasta" \
    > 01_BuildDatabase.log 2>&1

echo "BuildDatabase finalizado."

# ============================================================
# 2. RepeatModeler
# ============================================================

echo
echo "============================================================"
echo "Etapa 2: RepeatModeler"
echo "============================================================"

"$REPEATMODELER" \
    -database "${SAMPLE}_RMdb" \
    -engine ncbi \
    -pa "$REPEATMODELER_THREADS" \
    -LTRStruct \
    > 02_RepeatModeler.log 2>&1

echo "RepeatModeler finalizado."

RM_DIR="$(ls -dt RM_* 2>/dev/null | head -n 1 || true)"

if [[ -z "$RM_DIR" ]]; then
    echo "ERRO: nenhum diretório RM_* foi encontrado após o RepeatModeler."
    exit 1
fi

if [[ ! -s "${RM_DIR}/consensi.fa.classified" ]]; then
    echo "ERRO: arquivo consensi.fa.classified não encontrado:"
    echo "${RM_DIR}/consensi.fa.classified"
    exit 1
fi

cp -v "${RM_DIR}/consensi.fa.classified" "${SAMPLE}.repeatmodeler.consensi.fa.classified"

"$SEQKIT" stats "${SAMPLE}.repeatmodeler.consensi.fa.classified" \
    > "${SAMPLE}.repeatmodeler.library.seqkit_stats.tsv"

# ============================================================
# 2.5 Combinar biblioteca RepeatModeler + satélites conhecidos
# ============================================================

echo
echo "============================================================"
echo "Etapa 2.5: Combinando biblioteca RepeatModeler com satélites (McapSat01/02)"
echo "============================================================"

cp -v "$SATELLITE_FASTA" "${SAMPLE}.known_satellites.fa"

cat "${SAMPLE}.repeatmodeler.consensi.fa.classified" "${SAMPLE}.known_satellites.fa" \
    > "${SAMPLE}.combined_library.raw.fa"

# cd-hit-est: colapsa sequências >=80% idênticas e >=80% cobertas na menor
# sequência, para remover redundância entre consensos redescobertos pelo
# RepeatModeler e os satélites já caracterizados manualmente.
"$CDHIT_EST" \
    -i "${SAMPLE}.combined_library.raw.fa" \
    -o "${SAMPLE}.combined_library.fa" \
    -c 0.8 \
    -aS 0.8 \
    -d 0 \
    -T "$CDHIT_THREADS" \
    -M 0 \
    > 02b_cdhit_est.log 2>&1

echo "Biblioteca combinada finalizada."

"$SEQKIT" stats "${SAMPLE}.combined_library.fa" \
    > "${SAMPLE}.combined_library.seqkit_stats.tsv"

# ============================================================
# 3. RepeatMasker com biblioteca combinada (custom + satélites)
# ============================================================

echo
echo "============================================================"
echo "Etapa 3: RepeatMasker"
echo "============================================================"

mkdir -p repeatmasker_custom_library

"$REPEATMASKER" \
    -pa "$REPEATMASKER_PA" \
    -engine ncbi \
    -lib "${SAMPLE}.combined_library.fa" \
    -dir repeatmasker_custom_library \
    -xsmall \
    -gff \
    -html \
    -a \
    "${SAMPLE}.fasta" \
    > 03_RepeatMasker_custom_library.log 2>&1

echo "RepeatMasker finalizado."

# ============================================================
# 4. Organizar arquivos principais
# ============================================================

MASKED_FASTA="repeatmasker_custom_library/${SAMPLE}.fasta.masked"
OUT_FILE="repeatmasker_custom_library/${SAMPLE}.fasta.out"
GFF_FILE="repeatmasker_custom_library/${SAMPLE}.fasta.out.gff"
TBL_FILE="repeatmasker_custom_library/${SAMPLE}.fasta.tbl"

if [[ -s "$MASKED_FASTA" ]]; then
    cp -v "$MASKED_FASTA" "${SAMPLE}.repeatmasked.softmasked.fasta"
else
    echo "Aviso: FASTA mascarado não encontrado: $MASKED_FASTA"
fi

if [[ -s "$OUT_FILE" ]]; then
    cp -v "$OUT_FILE" "${SAMPLE}.repeatmasker.out"
else
    echo "Aviso: arquivo .out do RepeatMasker não encontrado: $OUT_FILE"
fi

if [[ -s "$GFF_FILE" ]]; then
    cp -v "$GFF_FILE" "${SAMPLE}.repeatmasker.gff"
else
    echo "Aviso: arquivo GFF do RepeatMasker não encontrado: $GFF_FILE"
fi

if [[ -s "$TBL_FILE" ]]; then
    cp -v "$TBL_FILE" "${SAMPLE}.repeatmasker.tbl"
fi

# ============================================================
# 5. Resumos
# ============================================================

echo
echo "============================================================"
echo "Etapa 4: Resumos"
echo "============================================================"

if [[ -s "${SAMPLE}.repeatmasked.softmasked.fasta" ]]; then
    "$SEQKIT" stats "${SAMPLE}.repeatmasked.softmasked.fasta" \
        > "${SAMPLE}.repeatmasked.seqkit_stats.tsv"
fi

if [[ -n "$BUILDSUMMARY" && -s "${SAMPLE}.repeatmasker.out" ]]; then
    "$BUILDSUMMARY" "${SAMPLE}.repeatmasker.out" \
        > "${SAMPLE}.repeatmasker.summary.txt" \
        2> 04_buildSummary.err || true
fi

if [[ -s "${SAMPLE}.repeatmasker.out" ]]; then
    awk 'NR > 3 && NF >= 11 {print $11}' "${SAMPLE}.repeatmasker.out" \
        | sort \
        | uniq -c \
        | sort -k1,1nr \
        > "${SAMPLE}.repeatmasker.repeat_classes.counts.txt"
fi

if [[ -s "${SAMPLE}.repeatmasked.softmasked.fasta" ]]; then
    awk '
    BEGIN {
        total=0;
        masked=0;
    }
    /^>/ {
        next;
    }
    {
        total += length($0);
        line=$0;
        gsub(/[A-ZN]/, "", line);
        masked += length(line);
    }
    END {
        if (total > 0) {
            printf "total_bp\tmasked_bp\tmasked_percent\n";
            printf "%d\t%d\t%.4f\n", total, masked, masked*100/total;
        }
    }' "${SAMPLE}.repeatmasked.softmasked.fasta" \
        > "${SAMPLE}.softmasked_fraction.tsv"
fi

# ============================================================
# 6. Finalização
# ============================================================

echo
echo "============================================================"
echo "Análise finalizada"
echo "============================================================"
echo
echo "Arquivos principais:"
echo
echo "Biblioteca RepeatModeler (isolada):"
echo "  ${OUTDIR}/${SAMPLE}.repeatmodeler.consensi.fa.classified"
echo
echo "Biblioteca combinada (RepeatModeler + satélites, dedup):"
echo "  ${OUTDIR}/${SAMPLE}.combined_library.fa"
echo
echo "Genoma soft-masked:"
echo "  ${OUTDIR}/${SAMPLE}.repeatmasked.softmasked.fasta"
echo
echo "RepeatMasker OUT:"
echo "  ${OUTDIR}/${SAMPLE}.repeatmasker.out"
echo
echo "RepeatMasker GFF:"
echo "  ${OUTDIR}/${SAMPLE}.repeatmasker.gff"
echo
echo "Tabela RepeatMasker:"
echo "  ${OUTDIR}/${SAMPLE}.repeatmasker.tbl"
echo
echo "Fração soft-masked:"
echo "  ${OUTDIR}/${SAMPLE}.softmasked_fraction.tsv"
echo
echo "Logs:"
echo "  ${OUTDIR}/01_BuildDatabase.log"
echo "  ${OUTDIR}/02_RepeatModeler.log"
echo "  ${OUTDIR}/02b_cdhit_est.log"
echo "  ${OUTDIR}/03_RepeatMasker_custom_library.log"
echo
