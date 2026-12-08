#!/usr/bin/env bash

set -euo pipefail

# ============================================================
# Repeat annotation - Melipona capixaba - final genome (hifiasm, curated)
# Two passes: satellites (McapSat01/02) -> RepeatModeler -> interspersed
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

echo "Checking programs..."

for prog in "$BUILDDATABASE" "$REPEATMODELER" "$REPEATMASKER"; do
    if [[ ! -x "$prog" ]]; then
        echo "ERROR: not executable or not found: $prog"
        exit 1
    fi
done

if [[ -z "$SAMTOOLS" ]]; then
    echo "ERROR: samtools not found in PATH."
    exit 1
fi

if [[ -z "$SEQKIT" ]]; then
    echo "ERROR: seqkit not found in PATH."
    exit 1
fi

if [[ -z "$PYTHON3" ]]; then
    echo "ERROR: python3 not found in PATH (needed to rebuild the final fasta)."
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
    echo "Warning: buildSummary.pl not found or not executable at $BUILDSUMMARY. The buildSummary.pl summary will be skipped."
    BUILDSUMMARY=""
fi

if [[ ! -s "$INPUT_FASTA" ]]; then
    echo "ERROR: input FASTA not found or empty: $INPUT_FASTA"
    exit 1
fi

if [[ ! -s "$SATELLITE_FASTA" ]]; then
    echo "ERROR: satellite FASTA not found or empty: $SATELLITE_FASTA"
    exit 1
fi

mkdir -p "$OUTDIR"
cd "$OUTDIR"

echo
echo "Original working directory: $WORKDIR"
echo "Input FASTA:                $INPUT_FASTA"
echo "Satellite library:          $SATELLITE_FASTA"
echo "Output directory:           $OUTDIR"
echo

cp -v "$INPUT_FASTA" "${SAMPLE}.fasta"
cp -v "$SATELLITE_FASTA" "${SAMPLE}.known_satellites.fa"

"$SAMTOOLS" faidx "${SAMPLE}.fasta"
"$SEQKIT" stats "${SAMPLE}.fasta" > "${SAMPLE}.seqkit_stats.tsv"

# ============================================================
# Step 1: RepeatMasker - known satellites (hardmask)
# ============================================================

echo
echo "============================================================"
echo "Step 1: RepeatMasker with the satellite library (hardmask)"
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
    echo "ERROR: satellite-hardmasked fasta not found: $SAT_MASKED"
    exit 1
fi

cp -v "$SAT_MASKED" "${SAMPLE}.satellite_hardmasked.fasta"
cp -v "$SAT_OUT" "${SAMPLE}.satellites.out"
[[ -s "$SAT_GFF" ]] && cp -v "$SAT_GFF" "${SAMPLE}.satellites.gff"
[[ -s "$SAT_TBL" ]] && cp -v "$SAT_TBL" "${SAMPLE}.satellites.tbl"

echo "Step 1 finished."

# ============================================================
# Step 2: BuildDatabase + RepeatModeler (on the fasta with satellites as N)
# ============================================================

echo
echo "============================================================"
echo "Step 2: BuildDatabase + RepeatModeler"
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
    echo "ERROR: no RM_* directory found after RepeatModeler."
    exit 1
fi

if [[ ! -s "${RM_DIR}/consensi.fa.classified" ]]; then
    echo "ERROR: consensi.fa.classified not found: ${RM_DIR}/consensi.fa.classified"
    exit 1
fi

cp -v "${RM_DIR}/consensi.fa.classified" "${SAMPLE}.repeatmodeler.consensi.fa.classified"

"$SEQKIT" stats "${SAMPLE}.repeatmodeler.consensi.fa.classified" \
    > "${SAMPLE}.repeatmodeler.library.seqkit_stats.tsv"

echo "Step 2 finished."

# ============================================================
# Step 3: RepeatMasker - RepeatModeler library (softmask)
# ============================================================

echo
echo "============================================================"
echo "Step 3: RepeatMasker with the RepeatModeler library (softmask)"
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
    echo "ERROR: interspersed softmasked fasta not found: $INTER_MASKED"
    exit 1
fi

cp -v "$INTER_MASKED" "${SAMPLE}.interspersed_softmasked.fasta"
cp -v "$INTER_OUT" "${SAMPLE}.interspersed.out"
[[ -s "$INTER_GFF" ]] && cp -v "$INTER_GFF" "${SAMPLE}.interspersed.gff"
[[ -s "$INTER_TBL" ]] && cp -v "$INTER_TBL" "${SAMPLE}.interspersed.tbl"

echo "Step 3 finished."

# ============================================================
# Step 4: rebuild the final fasta (satellites restored in lowercase)
# ============================================================

echo
echo "============================================================"
echo "Step 4: rebuilding the final softmasked genome"
echo "============================================================"

"$PYTHON3" "${WORKDIR}/reconstruct_final_masked_fasta.py" \
    --original "${SAMPLE}.fasta" \
    --interspersed-masked "${SAMPLE}.interspersed_softmasked.fasta" \
    --satellite-out "${SAMPLE}.satellites.out" \
    --output "${SAMPLE}.repeatmasked.final.fasta" \
    > 04_reconstruction.log 2>&1

if [[ ! -s "${SAMPLE}.repeatmasked.final.fasta" ]]; then
    echo "ERROR: rebuilding the final fasta failed. See 04_reconstruction.log"
    exit 1
fi

echo "Step 4 finished."

# ============================================================
# Step 5: Summaries
# ============================================================

echo
echo "============================================================"
echo "Step 5: Summaries"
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
echo "Analysis finished"
echo "============================================================"
echo
echo "Final softmasked genome (satellites + interspersed):"
echo "  ${OUTDIR}/${SAMPLE}.repeatmasked.final.fasta"
echo
echo "Satellites - .out / .tbl / class summary:"
echo "  ${OUTDIR}/${SAMPLE}.satellites.out"
echo "  ${OUTDIR}/${SAMPLE}.satellites.tbl"
echo "  ${OUTDIR}/${SAMPLE}.satellites.repeat_classes.counts.txt"
echo
echo "Interspersed - .out / .tbl / class summary:"
echo "  ${OUTDIR}/${SAMPLE}.interspersed.out"
echo "  ${OUTDIR}/${SAMPLE}.interspersed.tbl"
echo "  ${OUTDIR}/${SAMPLE}.interspersed.repeat_classes.counts.txt"
echo
echo "Total masked fraction (combined):"
echo "  ${OUTDIR}/${SAMPLE}.softmasked_fraction.tsv"
echo
echo "Logs:"
echo "  ${OUTDIR}/01_RepeatMasker_satellites.log"
echo "  ${OUTDIR}/02a_BuildDatabase.log"
echo "  ${OUTDIR}/02b_RepeatModeler.log"
echo "  ${OUTDIR}/03_RepeatMasker_interspersed.log"
echo "  ${OUTDIR}/04_reconstruction.log"
echo
