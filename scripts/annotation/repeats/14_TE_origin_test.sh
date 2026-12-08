#!/usr/bin/env bash
set -uo pipefail

BASE="$HOME/projetos/asf/capixaba/anotacao/repeats"
SATDIR="${BASE}/McapSat01_internal"
OUT="${SATDIR}/te_origin_test"
mkdir -p "$OUT"
cd "$OUT"

RM_DIR="/data/RepeatMasker"
LIBDIR="${RM_DIR}/Libraries"
REPEATPEPS="${LIBDIR}/RepeatPeps.lib"
FAMDB="${RM_DIR}/famdb.py"
RCLASS="/opt/apps/RepeatModeler-2.0.3/RepeatClassifier"
REPEATMASKER="${RM_DIR}/RepeatMasker"
KNOWN="${BASE}/Mcapixaba_repeat_annotation/Mcapixaba.known_satellites.fa"

for p in blastx makeblastdb seqkit; do
    command -v "$p" >/dev/null || { echo "ERROR: $p missing."; exit 1; }
done
[[ -s "$KNOWN" ]] || { echo "ERROR: missing: $KNOWN"; exit 1; }

echo "############ 0. LIBRARY DIAGNOSTICS ############"
echo "--- contents of ${LIBDIR} ---"
ls -1 "$LIBDIR" 2>/dev/null | head -20 || echo "  (not accessible)"
echo
echo "--- famdb / Dfam ---"
if [[ -f "$FAMDB" ]]; then
    echo "  famdb.py: present"
    ls -1 "${LIBDIR}/famdb/" 2>/dev/null | head -5 || echo "  (no famdb/ directory)"
    python3 "$FAMDB" -i "${LIBDIR}/famdb" info 2>&1 | head -12 \
        || python3 "$FAMDB" info 2>&1 | head -12 \
        || echo "  (could not be queried)"
else
    echo "  famdb.py MISSING in ${FAMDB}"
fi
echo
echo "--- RepeatPeps.lib (TE protein library) ---"
if [[ -s "$REPEATPEPS" ]]; then
    echo "  present: $(grep -c '^>' "$REPEATPEPS") sequences"
else
    echo "  MISSING in ${REPEATPEPS}"
    find "$RM_DIR" -name "RepeatPeps*" 2>/dev/null | head -3
fi
echo
echo "--- RepeatClassifier ---"
[[ -x "$RCLASS" ]] && echo "  present: $RCLASS" || echo "  MISSING in $RCLASS"

echo
echo "############ 1. PREPARING QUERIES AND CONTROLS ############"
seqkit grep -nrp "McapSat01" "$KNOWN" | seqkit seq -i > McapSat01.fa
seqkit grep -nrp "McapSat02" "$KNOWN" | seqkit seq -i > McapSat02.fa
seqkit stats McapSat01.fa McapSat02.fa

python3 - <<'PY'
import random
random.seed(42)
seq = []
for line in open("McapSat01.fa"):
    if not line.startswith(">"):
        seq.append(line.strip())
s = list("".join(seq))
with open("shuffled_controls.fa", "w") as fh:
    for i in range(3):
        random.shuffle(s)
        fh.write(f">shuffle_{i+1}\n{''.join(s)}\n")
print(f"  3 shuffled controls generated ({len(s)} bp each, composition preserved)")
PY

cat McapSat01.fa McapSat02.fa shuffled_controls.fa > all_queries.fa

echo
echo "############ 2. MAIN TEST: blastx vs RepeatPeps.lib ############"
if [[ -s "$REPEATPEPS" ]]; then
    makeblastdb -in "$REPEATPEPS" -dbtype prot -out repeatpeps_db \
        > makeblastdb.peps.log 2>&1
    blastx -query all_queries.fa -db repeatpeps_db \
        -evalue 10 -word_size 3 -max_target_seqs 20 -num_threads 8 \
        -outfmt '6 qseqid sseqid pident length qstart qend evalue bitscore' \
        > blastx_vs_repeatpeps.tsv 2>/dev/null

    echo "  best hit per query (lowest evalue):"
    printf "  %-14s %-42s %6s %6s %11s %8s\n" query target ident aa evalue bits
    for q in McapSat01-2523 McapSat02-197 shuffle_1 shuffle_2 shuffle_3; do
        line=$(awk -F'\t' -v q="$q" '$1==q' blastx_vs_repeatpeps.tsv | sort -k7,7g | head -1)
        if [[ -n "$line" ]]; then
            echo "$line" | awk -F'\t' '{printf "  %-14s %-42s %5.1f%% %6s %11s %8s\n",$1,$2,$3,$4,$7,$8}'
        else
            printf "  %-14s %-42s\n" "$q" "(no hit)"
        fi
    done

    echo
    echo "  all McapSat01 hits with evalue < 1:"
    awk -F'\t' '$1 ~ /McapSat01/ && $7 < 1' blastx_vs_repeatpeps.tsv \
        | sort -k7,7g | head -15 \
        | awk -F'\t' '{printf "    %-42s %5.1f%%  %4s aa  q:%s-%s  E=%s\n",$2,$3,$4,$5,$6,$7}'
    [[ $(awk -F'\t' '$1 ~ /McapSat01/ && $7 < 1' blastx_vs_repeatpeps.tsv | wc -l) -eq 0 ]] \
        && echo "    none"

    echo
    echo "  TE classes hit by McapSat01 (evalue < 10):"
    awk -F'\t' '$1 ~ /McapSat01/ {split($2,a,"#"); if(length(a)>1) print a[2]}' \
        blastx_vs_repeatpeps.tsv | sort | uniq -c | sort -k1,1nr | head -10
else
    echo "  SKIPPED: RepeatPeps.lib not found."
fi

echo
echo "############ 3. RepeatClassifier (Dfam + RepeatPeps) ############"
if [[ -x "$RCLASS" ]]; then
    mkdir -p rclass && cd rclass
    cp ../McapSat01.fa ../McapSat02.fa .
    "$RCLASS" -consensi McapSat01.fa > ../repeatclassifier_sat01.log 2>&1
    "$RCLASS" -consensi McapSat02.fa > ../repeatclassifier_sat02.log 2>&1
    echo "  assigned classification:"
    grep "^>" McapSat01.fa.classified 2>/dev/null | sed 's/^/    /' \
        || echo "    (failed - see repeatclassifier_sat01.log)"
    grep "^>" McapSat02.fa.classified 2>/dev/null | sed 's/^/    /' \
        || echo "    (failed - see repeatclassifier_sat02.log)"
    cd ..
else
    echo "  SKIPPED: RepeatClassifier not found."
fi

echo
echo "############ 4. RepeatMasker vs Dfam (DNA level) ############"
if [[ -x "$REPEATMASKER" && -f "$FAMDB" ]]; then
    mkdir -p rm_dfam
    "$REPEATMASKER" -species insecta -nolow -no_is -pa 4 \
        -dir rm_dfam McapSat01.fa > rm_dfam.log 2>&1
    if [[ -s rm_dfam/McapSat01.fa.out ]]; then
        echo "  hits (header excluded):"
        awk 'NR>3 && NF>=11 {printf "    %-28s %-18s div=%s%%  q:%s-%s\n",$10,$11,$2,$6,$7}' \
            rm_dfam/McapSat01.fa.out | head -15
        [[ $(awk 'NR>3 && NF>=11' rm_dfam/McapSat01.fa.out | wc -l) -eq 0 ]] \
            && echo "    no hit"
    else
        echo "  no output - see rm_dfam.log (likely: Dfam not configured)"
    fi
else
    echo "  SKIPPED: RepeatMasker or famdb missing."
fi

echo
echo "Outputs in: ${OUT}"
