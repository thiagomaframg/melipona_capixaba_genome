#!/usr/bin/env bash
set -euo pipefail
source ~/bin/anaconda3/etc/profile.d/conda.sh
conda activate jcvi
DIAMOND=/opt/apps/GeneMark-ETP/tools/diamond
cd ~/projetos/asf/capixaba/sintenia/vs_mquadri_genebased

# restricts mquad to the 9 real chromosomes (excludes scaffold_13/31 and other fragments)
MQUAD_CHRS="Mquad_scaffold_1|Mquad_scaffold_2|Mquad_scaffold_3|Mquad_scaffold_4|Mquad_scaffold_5|Mquad_scaffold_6|Mquad_scaffold_7|Mquad_scaffold_8|Mquad_scaffold_9"
awk -F'\t' -v chrs="$MQUAD_CHRS" 'BEGIN{split(chrs,a,"|"); for(i in a) keep[a[i]]=1} keep[$1]' mquad.bed > mquad.filtered.bed
mv mquad.filtered.bed mquad.bed

# restricts mcap to the 9 chromosomes (excludes unplaced_*/ptg*)
awk -F'\t' '$1 ~ /^Chr0[1-9]$/' mcap.bed > mcap.filtered.bed
mv mcap.filtered.bed mcap.bed

echo "final mquad.bed: $(wc -l < mquad.bed) genes | $(cut -f1 mquad.bed | sort -u | wc -l) chromosomes"
echo "final mcap.bed:  $(wc -l < mcap.bed) genes | $(cut -f1 mcap.bed | sort -u | wc -l) chromosomes"

# refilters the blast with only the IDs left in the bed (avoids anchoring on genes of excluded scaffolds)
cut -f4 mquad.bed | sort -u > mquad.kept_mrna.txt
cut -f4 mcap.bed  | sort -u > mcap.kept_mrna.txt

# maps mrna_id -> protein_id again to filter the blast (which is in protein_id)
awk -F'\t' 'NR==FNR{keep[$1];next} $1 in keep{print $2}' mquad.kept_mrna.txt mquad.mrna2protein.tsv > mquad.kept_protein.txt
awk -F'\t' 'NR==FNR{keep[$1];next} $1 in keep{print $2}' mcap.kept_mrna.txt  mcap.mrna2protein.tsv  > mcap.kept_protein.txt

awk -F'\t' 'NR==FNR{keep[$1];next} $1 in keep' mquad.kept_protein.txt mquad.mcap.blast \
  | awk -F'\t' 'NR==FNR{keep[$1];next} $2 in keep' mcap.kept_protein.txt - > mquad.mcap.blast.filtered

echo "blast hits before: $(wc -l < mquad.mcap.blast) | after the filter: $(wc -l < mquad.mcap.blast.filtered)"

# scan + screen
python -m jcvi.compara.synteny scan --qbed=mquad.bed --sbed=mcap.bed \
    mquad.mcap.blast.filtered mquad.mcap.anchors

python -m jcvi.compara.synteny screen --minspan=20 --simple \
    mquad.mcap.anchors mquad.mcap.anchors.filtered

echo "Blocks after screen (minspan=20):"
wc -l mquad.mcap.anchors.filtered.simple
