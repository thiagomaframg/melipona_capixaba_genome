#!/usr/bin/env bash
# Segmenta cada read recrutado por blastn contra mtDNA + McapSat01 + McapSat02.
# mtDNA = região codificadora (1-15120) da organela CQ947, a mesma para os dois indivíduos
# (diferença de ~0,5% na região codificadora), e KP202303 em dobro (cobre a volta do círculo).
# A região controle fica de fora: suas repetições em tandem multiplicam os alinhamentos e
# inviabilizam a busca.
# Em amostra de 130 reads (2,0 Mb), megablast (word 16) cobriu quase o mesmo que
# blastn word 11 (mito -0,1%, McapSat01 -3%, McapSat02 -0,4%), ~17x mais rápido.
set -euo pipefail
source "$(dirname "$0")/00_config.sh"
D=$O/02_reads; cd "$D"; rm -rf progresso.log reads.done *.segmentos.blast.tsv.gz *.partes
{ seqkit seq -w0 $O/01_busca/mtDNA_organela_CQ947.fa | seqkit subseq -r 1:15120 | seqkit seq -w0 | sed 's/^>.*/>Mcap_org_CQ947/'
  seqkit seq -w0 "$MSCUT" | awk '/^>/{print ">Mscut_KP202303"; next}{print $0 $0}'
  seqkit seq -u -w0 "$SATFA" | awk '/^>/{split(substr($0,2),a,"-"); h=">"a[1]; n=(a[1]=="McapSat01")?2:4; next}
       {s=""; for(i=0;i<n;i++) s=s $0; print h; print s}'; } > seg_db.fa
makeblastdb -in seg_db.fa -dbtype nucl -out seg_db -logfile makeblastdb.seg.log
for S in CQ947 CP743; do
  rm -rf $S.partes; seqkit split2 -p $T -O $S.partes $S.recrutados.fa 2> $S.split.log
  ls $S.partes/*.fa | xargs -P $T -I{} sh -c \
   'blastn -task megablast -query "$1" -db seg_db -word_size 16 -searchsp 20000000000 -evalue 1e-8 -dust no -soft_masking false -max_hsps 5000 \
      -outfmt "6 qseqid sseqid pident length qstart qend sstart send bitscore qlen" > "$1.tsv"' _ {}
  cat $S.partes/*.tsv | gzip > $S.segmentos.blast.tsv.gz
  rm -rf $S.partes
  echo "$S OK $(date)" >> progresso.log
done
echo OK > reads.done
