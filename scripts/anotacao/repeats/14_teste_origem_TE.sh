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
    command -v "$p" >/dev/null || { echo "ERRO: $p ausente."; exit 1; }
done
[[ -s "$KNOWN" ]] || { echo "ERRO: ausente: $KNOWN"; exit 1; }

echo "############ 0. DIAGNOSTICO DE BIBLIOTECAS ############"
echo "--- conteudo de ${LIBDIR} ---"
ls -1 "$LIBDIR" 2>/dev/null | head -20 || echo "  (inacessivel)"
echo
echo "--- famdb / Dfam ---"
if [[ -f "$FAMDB" ]]; then
    echo "  famdb.py: presente"
    ls -1 "${LIBDIR}/famdb/" 2>/dev/null | head -5 || echo "  (sem diretorio famdb/)"
    python3 "$FAMDB" -i "${LIBDIR}/famdb" info 2>&1 | head -12 \
        || python3 "$FAMDB" info 2>&1 | head -12 \
        || echo "  (nao foi possivel consultar)"
else
    echo "  famdb.py AUSENTE em ${FAMDB}"
fi
echo
echo "--- RepeatPeps.lib (biblioteca de proteinas de TE) ---"
if [[ -s "$REPEATPEPS" ]]; then
    echo "  presente: $(grep -c '^>' "$REPEATPEPS") sequencias"
else
    echo "  AUSENTE em ${REPEATPEPS}"
    find "$RM_DIR" -name "RepeatPeps*" 2>/dev/null | head -3
fi
echo
echo "--- RepeatClassifier ---"
[[ -x "$RCLASS" ]] && echo "  presente: $RCLASS" || echo "  AUSENTE em $RCLASS"

echo
echo "############ 1. PREPARANDO QUERIES E CONTROLES ############"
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
print(f"  3 controles embaralhados gerados ({len(s)} pb cada, composicao preservada)")
PY

cat McapSat01.fa McapSat02.fa shuffled_controls.fa > all_queries.fa

echo
echo "############ 2. TESTE PRINCIPAL: blastx vs RepeatPeps.lib ############"
if [[ -s "$REPEATPEPS" ]]; then
    makeblastdb -in "$REPEATPEPS" -dbtype prot -out repeatpeps_db \
        > makeblastdb.peps.log 2>&1
    blastx -query all_queries.fa -db repeatpeps_db \
        -evalue 10 -word_size 3 -max_target_seqs 20 -num_threads 8 \
        -outfmt '6 qseqid sseqid pident length qstart qend evalue bitscore' \
        > blastx_vs_repeatpeps.tsv 2>/dev/null

    echo "  melhor hit por query (evalue mais baixo):"
    printf "  %-14s %-42s %6s %6s %11s %8s\n" query alvo ident aa evalue bits
    for q in McapSat01-2523 McapSat02-197 shuffle_1 shuffle_2 shuffle_3; do
        line=$(awk -F'\t' -v q="$q" '$1==q' blastx_vs_repeatpeps.tsv | sort -k7,7g | head -1)
        if [[ -n "$line" ]]; then
            echo "$line" | awk -F'\t' '{printf "  %-14s %-42s %5.1f%% %6s %11s %8s\n",$1,$2,$3,$4,$7,$8}'
        else
            printf "  %-14s %-42s\n" "$q" "(nenhum hit)"
        fi
    done

    echo
    echo "  todos os hits de McapSat01 com evalue < 1:"
    awk -F'\t' '$1 ~ /McapSat01/ && $7 < 1' blastx_vs_repeatpeps.tsv \
        | sort -k7,7g | head -15 \
        | awk -F'\t' '{printf "    %-42s %5.1f%%  %4s aa  q:%s-%s  E=%s\n",$2,$3,$4,$5,$6,$7}'
    [[ $(awk -F'\t' '$1 ~ /McapSat01/ && $7 < 1' blastx_vs_repeatpeps.tsv | wc -l) -eq 0 ]] \
        && echo "    nenhum"

    echo
    echo "  classes de TE atingidas por McapSat01 (evalue < 10):"
    awk -F'\t' '$1 ~ /McapSat01/ {split($2,a,"#"); if(length(a)>1) print a[2]}' \
        blastx_vs_repeatpeps.tsv | sort | uniq -c | sort -k1,1nr | head -10
else
    echo "  PULADO: RepeatPeps.lib nao encontrado."
fi

echo
echo "############ 3. RepeatClassifier (Dfam + RepeatPeps) ############"
if [[ -x "$RCLASS" ]]; then
    mkdir -p rclass && cd rclass
    cp ../McapSat01.fa ../McapSat02.fa .
    "$RCLASS" -consensi McapSat01.fa > ../repeatclassifier_sat01.log 2>&1
    "$RCLASS" -consensi McapSat02.fa > ../repeatclassifier_sat02.log 2>&1
    echo "  classificacao atribuida:"
    grep "^>" McapSat01.fa.classified 2>/dev/null | sed 's/^/    /' \
        || echo "    (falhou - ver repeatclassifier_sat01.log)"
    grep "^>" McapSat02.fa.classified 2>/dev/null | sed 's/^/    /' \
        || echo "    (falhou - ver repeatclassifier_sat02.log)"
    cd ..
else
    echo "  PULADO: RepeatClassifier nao encontrado."
fi

echo
echo "############ 4. RepeatMasker vs Dfam (nivel DNA) ############"
if [[ -x "$REPEATMASKER" && -f "$FAMDB" ]]; then
    mkdir -p rm_dfam
    "$REPEATMASKER" -species insecta -nolow -no_is -pa 4 \
        -dir rm_dfam McapSat01.fa > rm_dfam.log 2>&1
    if [[ -s rm_dfam/McapSat01.fa.out ]]; then
        echo "  hits (excluindo cabecalho):"
        awk 'NR>3 && NF>=11 {printf "    %-28s %-18s div=%s%%  q:%s-%s\n",$10,$11,$2,$6,$7}' \
            rm_dfam/McapSat01.fa.out | head -15
        [[ $(awk 'NR>3 && NF>=11' rm_dfam/McapSat01.fa.out | wc -l) -eq 0 ]] \
            && echo "    nenhum hit"
    else
        echo "  sem saida - ver rm_dfam.log (provavel: Dfam nao configurado)"
    fi
else
    echo "  PULADO: RepeatMasker ou famdb ausente."
fi

echo
echo "Saidas em: ${OUT}"
