#!/usr/bin/env bash
set -euo pipefail
cd ~/projetos/asf/capixaba/rDNA_5S
G=../mcap_final_genome.fa
OLD=../sintenia/vs_mquadri/rrna/rrna.gff   # same directory as the final genome

MISSING=$(comm -23 <(grep 5S_rRNA "$OLD" | awk '$1=="Chr03"{print $4,$5,$7}' | sort) \
                   <(grep 5S_rRNA chr03_test.gff | awk '{print $4,$5,$7}' | sort) | wc -l)
[[ $MISSING -eq 0 ]] && echo "== OK: all old Chr03 coordinates present in the final genome" \
  || { echo "== $MISSING old coordinates missing: the GFF does NOT correspond"; exit 1; }

## 1) does the old GFF correspond to the final genome? (compared with the Chr03 test)
#diff <(grep 5S_rRNA "$OLD" | awk '$1=="Chr03"{print $4,$5,$7}' | sort) \
#     <(grep 5S_rRNA chr03_test.gff | awk '{print $4,$5,$7}' | sort) \
#  && echo "== OK: Chr03 coordinates identical" || { echo "== old GFF does NOT match the final genome"; exit 1; }
echo "== 5S per sequence in the old GFF"; grep 5S_rRNA "$OLD" | cut -f1 | sort | uniq -c

# 2) Infernal + Rfam model RF00001
command -v cmsearch >/dev/null || { echo "install: conda create -n infernal -c bioconda infernal"; exit 1; }
[[ -s RF00001.cm ]] || wget -q https://rfam.org/family/RF00001/cm -O RF00001.cm
CLEN=$(awk '/^CLEN/{print $2; exit}' RF00001.cm); echo "== model CLEN: $CLEN"

# 3) ±50 bp windows around each hit, cmsearch on them
grep 5S_rRNA "$OLD" | awk 'BEGIN{OFS="\t"}{s=$4-51; if(s<0)s=0; print $1,s,$5+50}' \
  | sort -k1,1 -k2,2n | bedtools merge > 5S_win.bed
bedtools getfasta -fi "$G" -bed 5S_win.bed > 5S_win.fa
samtools faidx 5S_win.fa
cmsearch --cpu 40 --tblout 5S_cm.tbl RF00001.cm 5S_win.fa > 5S_cm.out

# 4) only significant, non-truncated hits covering the whole model
awk -v L="$CLEN" 'BEGIN{OFS="\t"} !/^#/ && $17=="!" && $11=="no" && $6==1 && $7==L {
  if($10=="+"){s=$8-1;e=$9}else{s=$9-1;e=$8}; print $1,s,e,$1"|"$10,".",$10}' 5S_cm.tbl > 5S_full.bed
echo "== total hits: $(grep -vc '^#' 5S_cm.tbl) | complete: $(wc -l < 5S_full.bed)"

bedtools getfasta -fi 5S_win.fa -bed 5S_full.bed -s -name > 5S_full_all.fa
seqkit fx2tab 5S_full_all.fa | cut -f2 | tr a-z A-Z | sort | uniq -c | sort -k1,1nr > 5S_variants.txt
echo "== top 5 variants (count, length)"; head -5 5S_variants.txt | awk '{print $1, length($2)}'

# 5) check of the Pol III terminator: 10 bp downstream of each copy
awk 'BEGIN{OFS="\t"}{if($6=="+"){print $1,$3,$3+10,$4,".",$6}else{s=$2-10; if(s<0)s=0; print $1,s,$2,$4,".",$6}}' 5S_full.bed > 5S_3flank.bed
bedtools getfasta -fi 5S_win.fa -bed 5S_3flank.bed -s | grep -v '>' | tr a-z A-Z \
  | awk '/TTTT/{t++} END{print "== copies with TTTT in the 10 bp downstream: " t "/" NR}'

N=$(wc -l < 5S_full.bed)
read -r TOP SEQ < <(head -1 5S_variants.txt)
printf ">Melipona_capixaba_5S_rRNA representative_variant copies=%s/%s len=%s\n%s\n" \
  "$TOP" "$N" "${#SEQ}" "$SEQ" | seqkit seq -w 60 > Mcapixaba_5S_rRNA.fa
cat Mcapixaba_5S_rRNA.fa
