#!/usr/bin/env bash
set -uo pipefail

SINT="$HOME/projetos/asf/capixaba/sintenia"
OUT="${SINT}/12_correspondencia_1a1"
mkdir -p "$OUT"

if [[ $# -lt 2 ]]; then
    echo "MODO INVENTARIO (nenhum argumento fornecido)"
    echo
    echo "### full_table BUSCO sob ${SINT} ###"
    find "$SINT" -name "full_table*.tsv" 2>/dev/null | while read -r f; do
        n=$(awk -F'\t' '$1!~/^#/ && $2=="Complete"' "$f" | wc -l)
        s=$(awk -F'\t' '$1!~/^#/ && $2=="Complete" {print $3}' "$f" | sort -u | wc -l)
        printf "  %s\n     Complete=%s  sequencias distintas=%s\n" "$f" "$n" "$s"
    done
    echo
    echo "### tabelas de sintenia / mapeamento ###"
    find "$SINT" -maxdepth 3 \( -name "*.tsv" -o -name "*.txt" -o -name "*.map" \) \
         2>/dev/null | grep -iE "synt|mapp|corresp|chr|anchor" | head -20
    echo
    echo "USO:"
    echo "  bash $0 <full_table_capixaba.tsv> <full_table_quadrifasciata.tsv>"
    exit 0
fi

CAP="$1"
QUAD="$2"
for f in "$CAP" "$QUAD"; do
    [[ -s "$f" ]] || { echo "ERRO: ausente: $f"; exit 1; }
done

echo "capixaba:        $CAP"
echo "quadrifasciata:  $QUAD"
echo

awk -F'\t' '$1!~/^#/ && $2=="Complete" {print $1"\t"$3}' "$CAP"  | sort -k1,1 > "${OUT}/cap.tsv"
awk -F'\t' '$1!~/^#/ && $2=="Complete" {print $1"\t"$3}' "$QUAD" | sort -k1,1 > "${OUT}/quad.tsv"

NC=$(wc -l < "${OUT}/cap.tsv"); NQ=$(wc -l < "${OUT}/quad.tsv")
echo "BUSCOs Complete: capixaba=${NC}  quadrifasciata=${NQ}"

join -t$'\t' -1 1 -2 1 "${OUT}/cap.tsv" "${OUT}/quad.tsv" > "${OUT}/pairs.tsv"
NP=$(wc -l < "${OUT}/pairs.tsv")
echo "BUSCOs compartilhados (base da analise): ${NP}"
[[ "$NP" -lt 100 ]] && { echo "ERRO: poucos BUSCOs em comum; verifique se sao o mesmo odb."; exit 1; }
echo

echo "############ MATRIZ DE CORRESPONDENCIA ############"
awk -F'\t' '{n[$2"\t"$3]++; tc[$2]++} END{for(k in n){split(k,a,"\t"); print a[1]"\t"a[2]"\t"n[k]"\t"tc[a[1]]}}' \
    "${OUT}/pairs.tsv" | sort -k1,1 -k3,3nr > "${OUT}/matrix.tsv"

awk -F'\t' '{print $2}' "${OUT}/pairs.tsv" | sort | uniq -c | sort -k1,1nr \
    | awk '{print $2"\t"$1}' > "${OUT}/cap_totals.tsv"

echo "Para cada pseudocromossomo de capixaba (ordenado por n de BUSCOs):"
printf "  %-12s %8s   %-22s %8s %8s   %-22s %8s\n" \
       cap_seq n_busco quad_principal n pct quad_secundario pct
while IFS=$'\t' read -r cs tot; do
    [[ "$tot" -lt 20 ]] && continue
    read -r q1 n1 q2 n2 <<<"$(awk -F'\t' -v c="$cs" '$1==c {print $2"\t"$3}' "${OUT}/matrix.tsv" \
        | sort -k2,2nr | head -2 | awk '{printf "%s %s ", $1, $2}')"
    awk -v c="$cs" -v t="$tot" -v a="$q1" -v x="${n1:-0}" -v b="${q2:-}" -v y="${n2:-0}" 'BEGIN{
        printf "  %-12s %8d   %-22s %8d %7.1f%%   %-22s %7.1f%%\n", c, t, a, x, x*100/t, (b==""?"-":b), (t>0? y*100/t : 0)
    }'
done < "${OUT}/cap_totals.tsv" | tee "${OUT}/correspondencia.txt"

echo
echo "############ RECIPROCIDADE (teste de 1:1) ############"
awk -F'\t' '{if($3>best[$1]){best[$1]=$3; bq[$1]=$2}} END{for(c in bq) print c"\t"bq[c]}' \
    "${OUT}/matrix.tsv" | sort -k1,1 > "${OUT}/cap2quad.tsv"
awk -F'\t' '{if($3>best[$2]){best[$2]=$3; bc[$2]=$1}} END{for(q in bc) print q"\t"bc[q]}' \
    "${OUT}/matrix.tsv" | sort -k1,1 > "${OUT}/quad2cap.tsv"

awk -F'\t' 'NR==FNR{r[$1]=$2; next} {
    q=$2
    if (q in r && r[q]==$1) printf "  OK        %-12s <-> %s\n", $1, q
    else printf "  NAO-RECIP %-12s  -> %-20s (mas %s -> %s)\n", $1, q, q, (q in r ? r[q] : "nenhum")
}' "${OUT}/quad2cap.tsv" "${OUT}/cap2quad.tsv" | sort | tee "${OUT}/reciprocidade.txt"

echo
echo "############ ALERTAS DE FUSAO / FISSAO ############"
FLAG=0
while IFS=$'\t' read -r cs tot; do
    [[ "$tot" -lt 20 ]] && continue
    awk -F'\t' -v c="$cs" -v t="$tot" '$1==c && $3*100/t >= 20 {print c"\t"$2"\t"$3"\t"t}' "${OUT}/matrix.tsv"
done < "${OUT}/cap_totals.tsv" | awk -F'\t' '{n[$1]++; d[$1]=d[$1] sprintf(" %s(%.0f%%)", $2, $3*100/$4)}
END{for(c in n) if(n[c]>1){printf "  FUSAO?  %-12s ->%s\n", c, d[c]; f=1} }' | tee "${OUT}/alertas.txt"
[[ -s "${OUT}/alertas.txt" ]] || echo "  nenhum: cada pseudocromossomo mapeia predominantemente em um unico scaffold"

echo
echo "Saidas em: ${OUT}"
