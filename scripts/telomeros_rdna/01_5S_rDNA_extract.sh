#!/usr/bin/env bash
set -euo pipefail
cd ~/projetos/asf/capixaba/rDNA_5S
G=../mcap_final_genome.fa
OLD=../sintenia/vs_mquadri/rrna/rrna.gff   # mesmo diretório do genoma final

MISSING=$(comm -23 <(grep 5S_rRNA "$OLD" | awk '$1=="Chr03"{print $4,$5,$7}' | sort) \
                   <(grep 5S_rRNA chr03_test.gff | awk '{print $4,$5,$7}' | sort) | wc -l)
[[ $MISSING -eq 0 ]] && echo "== OK: todas as coordenadas antigas de Chr03 presentes no genoma final" \
  || { echo "== $MISSING coordenadas antigas ausentes: GFF NÃO corresponde"; exit 1; }

## 1) o GFF antigo corresponde ao genoma final? (compara com o teste de Chr03)
#diff <(grep 5S_rRNA "$OLD" | awk '$1=="Chr03"{print $4,$5,$7}' | sort) \
#     <(grep 5S_rRNA chr03_test.gff | awk '{print $4,$5,$7}' | sort) \
#  && echo "== OK: coordenadas de Chr03 idênticas" || { echo "== GFF antigo NÃO bate com o genoma final"; exit 1; }
echo "== 5S por sequência no GFF antigo"; grep 5S_rRNA "$OLD" | cut -f1 | sort | uniq -c

# 2) Infernal + modelo Rfam RF00001
command -v cmsearch >/dev/null || { echo "instale: conda create -n infernal -c bioconda infernal"; exit 1; }
[[ -s RF00001.cm ]] || wget -q https://rfam.org/family/RF00001/cm -O RF00001.cm
CLEN=$(awk '/^CLEN/{print $2; exit}' RF00001.cm); echo "== CLEN do modelo: $CLEN"

# 3) janelas de ±50 pb em torno de cada hit, cmsearch nelas
grep 5S_rRNA "$OLD" | awk 'BEGIN{OFS="\t"}{s=$4-51; if(s<0)s=0; print $1,s,$5+50}' \
  | sort -k1,1 -k2,2n | bedtools merge > 5S_win.bed
bedtools getfasta -fi "$G" -bed 5S_win.bed > 5S_win.fa
samtools faidx 5S_win.fa
cmsearch --cpu 40 --tblout 5S_cm.tbl RF00001.cm 5S_win.fa > 5S_cm.out

# 4) só hits significativos, não truncados, cobrindo o modelo inteiro
awk -v L="$CLEN" 'BEGIN{OFS="\t"} !/^#/ && $17=="!" && $11=="no" && $6==1 && $7==L {
  if($10=="+"){s=$8-1;e=$9}else{s=$9-1;e=$8}; print $1,s,e,$1"|"$10,".",$10}' 5S_cm.tbl > 5S_full.bed
echo "== hits totais: $(grep -vc '^#' 5S_cm.tbl) | completos: $(wc -l < 5S_full.bed)"

bedtools getfasta -fi 5S_win.fa -bed 5S_full.bed -s -name > 5S_full_all.fa
seqkit fx2tab 5S_full_all.fa | cut -f2 | tr a-z A-Z | sort | uniq -c | sort -k1,1nr > 5S_variants.txt
echo "== top 5 variantes (contagem, comprimento)"; head -5 5S_variants.txt | awk '{print $1, length($2)}'

# 5) checagem do terminador Pol III: 10 pb a jusante de cada cópia
awk 'BEGIN{OFS="\t"}{if($6=="+"){print $1,$3,$3+10,$4,".",$6}else{s=$2-10; if(s<0)s=0; print $1,s,$2,$4,".",$6}}' 5S_full.bed > 5S_3flank.bed
bedtools getfasta -fi 5S_win.fa -bed 5S_3flank.bed -s | grep -v '>' | tr a-z A-Z \
  | awk '/TTTT/{t++} END{print "== cópias com TTTT nos 10 pb a jusante: " t "/" NR}'

N=$(wc -l < 5S_full.bed)
read -r TOP SEQ < <(head -1 5S_variants.txt)
printf ">Melipona_capixaba_5S_rRNA representative_variant copies=%s/%s len=%s\n%s\n" \
  "$TOP" "$N" "${#SEQ}" "$SEQ" | seqkit seq -w 60 > Mcapixaba_5S_rRNA.fa
cat Mcapixaba_5S_rRNA.fa
