#!/usr/bin/env bash

set -euo pipefail

# ============================================================
# Repeat annotation - Melipona capixaba - genoma final (hifiasm, curado)
# Duas passadas: satelites (McapSat01/02) -> RepeatModeler -> interspersos
# ============================================================

WORKDIR="/home/thiagomafra/projetos/asf/capixaba/anotacao/repeats"
INPUT_FASTA="${WORKDIR}/mcap_genome_final.fasta"
SATELLITE_FASTA="/home/thiagomafra/projetos/asf/capixaba/satelites/McapSats.fasta"

SAMPLE="Mcapixaba"
OUTDIR="${WORKDIR}/${SAMPLE}_repeat_annotation"

REPEATMODELER_THREADS=64
REPEATMASKER_PA=16

BUILDDATABASE="/opt/apps/RepeatModeler-2.0.3/BuildDatabase"
REPEATMODELER="/usr/local/bin/RepeatModeler"
REPEATMASKER="/data/RepeatMasker/RepeatMasker"

SAMTOOLS="$(command -v samtools || true)"
SEQKIT="$(command -v seqkit || true)"
BUILDSUMMARY="/data/RepeatMasker/util/buildSummary.pl"
PYTHON3="$(command -v python3 || true)"

echo "Checando programas..."

for prog in "$BUILDDATABASE" "$REPEATMODELER" "$REPEATMASKER"; do
    if [[ ! -x "$prog" ]]; then
        echo "ERRO: não executável ou não encontrado: $prog"
        exit 1
    fi
done

if [[ -z "$SAMTOOLS" ]]; then
    echo "ERRO: samtools não encontrado no PATH."
    exit 1
fi

if [[ -z "$SEQKIT" ]]; then
    echo "ERRO: seqkit não encontrado no PATH."
    exit 1
fi

if [[ -z "$PYTHON3" ]]; then
    echo "ERRO: python3 não encontrado no PATH (necessário para a reconstrução do fasta final)."
    exit 1
fi

echo "BuildDatabase:   $BUILDDATABASE"
echo "RepeatModeler:   $REPEATMODELER"
echo "RepeatMasker:    $REPEATMASKER"
echo "samtools:        $SAMTOOLS"
echo "seqkit:          $SEQKIT"
echo "python3:         $PYTHON3"

if [[ -x "$BUILDSUMMARY" ]]; then
    echo "buildSummary.pl: $BUILDSUMMARY"
else
    echo "Aviso: buildSummary.pl não encontrado ou não executável em $BUILDSUMMARY. O resumo via buildSummary.pl será pulado."
    BUILDSUMMARY=""
fi

if [[ ! -s "$INPUT_FASTA" ]]; then
    echo "ERRO: FASTA de entrada não encontrado ou vazio: $INPUT_FASTA"
    exit 1
fi

if [[ ! -s "$SATELLITE_FASTA" ]]; then
    echo "ERRO: FASTA de satélites não encontrado ou vazio: $SATELLITE_FASTA"
    exit 1
fi

mkdir -p "$OUTDIR"
cd "$OUTDIR"

echo
echo "Diretório de trabalho original: $WORKDIR"
echo "FASTA de entrada:              $INPUT_FASTA"
echo "Biblioteca de satélites:       $SATELLITE_FASTA"
echo "Diretório de saída:            $OUTDIR"
echo

cp -v "$INPUT_FASTA" "${SAMPLE}.fasta"
cp -v "$SATELLITE_FASTA" "${SAMPLE}.known_satellites.fa"

"$SAMTOOLS" faidx "${SAMPLE}.fasta"
"$SEQKIT" stats "${SAMPLE}.fasta" > "${SAMPLE}.seqkit_stats.tsv"

# ============================================================
# Etapa 1: RepeatMasker - satélites conhecidos (hardmask)
# ============================================================

echo
echo "============================================================"
echo "Etapa 1: RepeatMasker com biblioteca de satélites (hardmask)"
echo "============================================================"

mkdir -p repeatmasker_satellites

"$REPEATMASKER" \
    -pa "$REPEATMASKER_PA" \
    -engine ncbi \
    -lib "${SAMPLE}.known_satellites.fa" \
    -dir repeatmasker_satellites \
    -gff \
    -html \
    -a \
    "${SAMPLE}.fasta" \
    > 01_RepeatMasker_satellites.log 2>&1

SAT_MASKED="repeatmasker_satellites/${SAMPLE}.fasta.masked"
SAT_OUT="repeatmasker_satellites/${SAMPLE}.fasta.out"
SAT_GFF="repeatmasker_satellites/${SAMPLE}.fasta.out.gff"
SAT_TBL="repeatmasker_satellites/${SAMPLE}.fasta.tbl"

if [[ ! -s "$SAT_MASKED" ]]; then
    echo "ERRO: fasta hardmasked de satélites não encontrado: $SAT_MASKED"
    exit 1
fi

cp -v "$SAT_MASKED" "${SAMPLE}.satellite_hardmasked.fasta"
cp -v "$SAT_OUT" "${SAMPLE}.satellites.out"
[[ -s "$SAT_GFF" ]] && cp -v "$SAT_GFF" "${SAMPLE}.satellites.gff"
[[ -s "$SAT_TBL" ]] && cp -v "$SAT_TBL" "${SAMPLE}.satellites.tbl"

echo "Etapa 1 finalizada."

# ============================================================
# Etapa 2: BuildDatabase + RepeatModeler (sobre fasta com satélites em N)
# ============================================================

echo
echo "============================================================"
echo "Etapa 2: BuildDatabase + RepeatModeler"
echo "============================================================"

"$BUILDDATABASE" \
    -name "${SAMPLE}_RMdb" \
    -engine ncbi \
    "${SAMPLE}.satellite_hardmasked.fasta" \
    > 02a_BuildDatabase.log 2>&1

"$REPEATMODELER" \
    -database "${SAMPLE}_RMdb" \
    -engine ncbi \
    -pa "$REPEATMODELER_THREADS" \
    -LTRStruct \
    > 02b_RepeatModeler.log 2>&1

RM_DIR="$(ls -dt RM_* 2>/dev/null | head -n 1 || true)"

if [[ -z "$RM_DIR" ]]; then
    echo "ERRO: nenhum diretório RM_* foi encontrado após o RepeatModeler."
    exit 1
fi

if [[ ! -s "${RM_DIR}/consensi.fa.classified" ]]; then
    echo "ERRO: arquivo consensi.fa.classified não encontrado: ${RM_DIR}/consensi.fa.classified"
    exit 1
fi

cp -v "${RM_DIR}/consensi.fa.classified" "${SAMPLE}.repeatmodeler.consensi.fa.classified"

"$SEQKIT" stats "${SAMPLE}.repeatmodeler.consensi.fa.classified" \
    > "${SAMPLE}.repeatmodeler.library.seqkit_stats.tsv"

echo "Etapa 2 finalizada."

# ============================================================
# Etapa 3: RepeatMasker - biblioteca RepeatModeler (softmask)
# ============================================================

echo
echo "============================================================"
echo "Etapa 3: RepeatMasker com biblioteca RepeatModeler (softmask)"
echo "============================================================"

mkdir -p repeatmasker_interspersed

"$REPEATMASKER" \
    -pa "$REPEATMASKER_PA" \
    -engine ncbi \
    -lib "${SAMPLE}.repeatmodeler.consensi.fa.classified" \
    -dir repeatmasker_interspersed \
    -xsmall \
    -gff \
    -html \
    -a \
    "${SAMPLE}.satellite_hardmasked.fasta" \
    > 03_RepeatMasker_interspersed.log 2>&1

INTER_MASKED="repeatmasker_interspersed/${SAMPLE}.satellite_hardmasked.fasta.masked"
INTER_OUT="repeatmasker_interspersed/${SAMPLE}.satellite_hardmasked.fasta.out"
INTER_GFF="repeatmasker_interspersed/${SAMPLE}.satellite_hardmasked.fasta.out.gff"
INTER_TBL="repeatmasker_interspersed/${SAMPLE}.satellite_hardmasked.fasta.tbl"

if [[ ! -s "$INTER_MASKED" ]]; then
    echo "ERRO: fasta softmasked de interspersos não encontrado: $INTER_MASKED"
    exit 1
fi

cp -v "$INTER_MASKED" "${SAMPLE}.interspersed_softmasked.fasta"
cp -v "$INTER_OUT" "${SAMPLE}.interspersed.out"
[[ -s "$INTER_GFF" ]] && cp -v "$INTER_GFF" "${SAMPLE}.interspersed.gff"
[[ -s "$INTER_TBL" ]] && cp -v "$INTER_TBL" "${SAMPLE}.interspersed.tbl"

echo "Etapa 3 finalizada."

# ============================================================
# Etapa 4: reconstrução do fasta final (satélites restaurados em minúsculo)
# ============================================================

echo
echo "============================================================"
echo "Etapa 4: reconstrução do genoma final softmasked"
echo "============================================================"

"$PYTHON3" "${WORKDIR}/reconstruct_final_masked_fasta.py" \
    --original "${SAMPLE}.fasta" \
    --interspersed-masked "${SAMPLE}.interspersed_softmasked.fasta" \
    --satellite-out "${SAMPLE}.satellites.out" \
    --output "${SAMPLE}.repeatmasked.final.fasta" \
    > 04_reconstruction.log 2>&1

if [[ ! -s "${SAMPLE}.repeatmasked.final.fasta" ]]; then
    echo "ERRO: reconstrução do fasta final falhou. Ver 04_reconstruction.log"
    exit 1
fi

echo "Etapa 4 finalizada."

# ============================================================
# Etapa 5: Resumos
# ============================================================

echo
echo "============================================================"
echo "Etapa 5: Resumos"
echo "============================================================"

"$SEQKIT" stats "${SAMPLE}.repeatmasked.final.fasta" \
    > "${SAMPLE}.repeatmasked.final.seqkit_stats.tsv"

if [[ -n "$BUILDSUMMARY" ]]; then
    "$BUILDSUMMARY" "${SAMPLE}.satellites.out" \
        > "${SAMPLE}.satellites.summary.txt" \
        2> 05a_buildSummary_satellites.err || true

    "$BUILDSUMMARY" "${SAMPLE}.interspersed.out" \
        > "${SAMPLE}.interspersed.summary.txt" \
        2> 05b_buildSummary_interspersed.err || true
fi

awk 'NR > 3 && NF >= 11 {print $11}' "${SAMPLE}.satellites.out" \
    | sort | uniq -c | sort -k1,1nr \
    > "${SAMPLE}.satellites.repeat_classes.counts.txt" || true

awk 'NR > 3 && NF >= 11 {print $11}' "${SAMPLE}.interspersed.out" \
    | sort | uniq -c | sort -k1,1nr \
    > "${SAMPLE}.interspersed.repeat_classes.counts.txt" || true

awk '
BEGIN { total=0; masked=0; }
/^>/ { next; }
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
}' "${SAMPLE}.repeatmasked.final.fasta" \
    > "${SAMPLE}.softmasked_fraction.tsv"

echo
echo "============================================================"
echo "Análise finalizada"
echo "============================================================"
echo
echo "Genoma final softmasked (satélites + interspersos):"
echo "  ${OUTDIR}/${SAMPLE}.repeatmasked.final.fasta"
echo
echo "Satélites - .out / .tbl / resumo de classes:"
echo "  ${OUTDIR}/${SAMPLE}.satellites.out"
echo "  ${OUTDIR}/${SAMPLE}.satellites.tbl"
echo "  ${OUTDIR}/${SAMPLE}.satellites.repeat_classes.counts.txt"
echo
echo "Interspersos - .out / .tbl / resumo de classes:"
echo "  ${OUTDIR}/${SAMPLE}.interspersed.out"
echo "  ${OUTDIR}/${SAMPLE}.interspersed.tbl"
echo "  ${OUTDIR}/${SAMPLE}.interspersed.repeat_classes.counts.txt"
echo
echo "Fração total mascarada (combinada):"
echo "  ${OUTDIR}/${SAMPLE}.softmasked_fraction.tsv"
echo
echo "Logs:"
echo "  ${OUTDIR}/01_RepeatMasker_satellites.log"
echo "  ${OUTDIR}/02a_BuildDatabase.log"
echo "  ${OUTDIR}/02b_RepeatModeler.log"
echo "  ${OUTDIR}/03_RepeatMasker_interspersed.log"
echo "  ${OUTDIR}/04_reconstruction.log"
echo
