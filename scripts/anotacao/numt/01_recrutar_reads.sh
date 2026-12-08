#!/usr/bin/env bash
# Recruta reads HiFi com qualquer trecho similar ao mtDNA (minimap2, parâmetros map-ont para
# tolerar a divergência das cópias nucleares). Referências de recrutamento: KP202303 e o
# trecho 1-14900 da montagem NOVOPlasty run15 (servem apenas para pescar os reads).
# CQ947 = indivíduo da montagem; CP743 = indivíduo de outra população, não usado na montagem.
set -euo pipefail
source "$(dirname "$0")/00_config.sh"
D=$O/02_reads; mkdir -p "$D"; cd "$D"
{ seqkit seq -u -w0 "$MSCUT" | sed 's/^>.*/>Mscut_KP202303/'
  seqkit seq -u -w0 "$MCAP" | seqkit subseq -r 1:14900 | seqkit seq -w0 | sed 's/^>.*/>Mcap_run15_1-14900/'; } > refs_recrutamento.fa
for S in CQ947 CP743; do
  if [[ $S == CQ947 ]]; then Q=$READS_CQ; else Q=$READS_CP; fi
  minimap2 -t $T -x map-ont -K 200M --secondary=no refs_recrutamento.fa "$Q" 2> $S.minimap2.log \
    | awk '$11>=200' > $S.recrutamento.paf
  cut -f1 $S.recrutamento.paf | sort -u > $S.ids.txt
  seqkit grep -j 4 -f $S.ids.txt "$Q" 2> $S.seqkit.log | seqkit fq2fa > $S.recrutados.fa
  seqkit stats -T $S.recrutados.fa > $S.recrutados.stats.tsv
  seqkit stats -T -j 4 "$Q" > $S.todos.stats.tsv
done
echo OK
