#!/usr/bin/env bash
# Gene-based synteny v3 x M. quadrifasciata: same procedure as synteny/14, 15, 15.1, filter_dominant_partner,
# extract_anchors_bp and plot_karyotype_v4 (minspan 20), with the v3 annotation.
set -eo pipefail
source ~/bin/anaconda3/etc/profile.d/conda.sh; conda activate jcvi
set -u
P=/home/thiagomafra/projetos/asf/capixaba; V=$P/versao_final; OLD=$P/sintenia/vs_mquadri_genebased
DIAMOND=/opt/apps/GeneMark-ETP/tools/diamond
MQUAD_FAA=/home/thiagomafra/projetos/asf/Mscutellaris_colab/egapx/out_Mquadri_egapx_rnaseq/mquad_proteins_longest.faa
cd $V/sintenia
cp $OLD/mquad.bed $OLD/mquad.mrna2protein.tsv $OLD/mquad.fai .
# mcap: mRNA of the longest isoform of each gene
python -m jcvi.formats.gff bed --type=mRNA --key=ID $V/anotacao/Mcap_v3.genomic.gff -o mcap.all.bed
grep '^>' $V/anotacao/Mcap_v3_proteins_longest.faa | sed 's/^>//; s/ .*//' | sort -u > mcap.longest_protein.txt
awk -F'\t' 'NR==FNR{k[$1];next} $2 in k' mcap.longest_protein.txt $V/anotacao/mrna2protein.tsv > mcap.mrna2protein.tsv
awk -F'\t' 'NR==FNR{k[$1];next} $4 in k' mcap.mrna2protein.tsv mcap.all.bed | awk '$1 ~ /^Chr0[1-9]$/' > mcap.bed
echo "mcap longest: $(wc -l < mcap.longest_protein.txt) | mrna mapeados: $(wc -l < mcap.mrna2protein.tsv) | nos 9 Chr: $(wc -l < mcap.bed)"
awk '$1 ~ /^Chr0[1-9]$/{print $1"\t"$2}' $V/montagem/mcap_final_v3.fa.fai > mcap.fai
$DIAMOND makedb --in $V/anotacao/Mcap_v3_proteins_longest.faa -d mcap_db --quiet
$DIAMOND blastp -q $MQUAD_FAA -d mcap_db -o mquad.mcap.blast -f 6 --more-sensitive -e 1e-5 -k 5 --quiet --threads 16
python3 - <<'PY'
q={l.split('\t')[1].strip():l.split('\t')[0] for l in open('mquad.mrna2protein.tsv')}
s={l.split('\t')[1].strip():l.split('\t')[0] for l in open('mcap.mrna2protein.tsv')}
qk={l.split('\t')[3] for l in open('mquad.bed')}; sk={l.split('\t')[3] for l in open('mcap.bed')}
ok=0
with open('mquad.mcap.blast.mrnaids','w') as o:
    for l in open('mquad.mcap.blast'):
        f=l.rstrip('\n').split('\t')
        if f[0] in q and f[1] in s and q[f[0]] in qk and s[f[1]] in sk:
            f[0],f[1]=q[f[0]],s[f[1]]; o.write('\t'.join(f)+'\n'); ok+=1
print('hits convertidos e nos 9+9 cromossomos:',ok)
PY
python -m jcvi.compara.synteny scan --qbed=mquad.bed --sbed=mcap.bed mquad.mcap.blast.mrnaids mquad.mcap.anchors
python -m jcvi.compara.synteny screen --minspan=20 --simple mquad.mcap.anchors mquad.mcap.anchors.filtered
python3 $OLD/filter_dominant_partner.py mquad.mcap.anchors.simple mquad.bed mcap.bed mquad.mcap.anchors.dominant.simple
python3 $OLD/extract_anchors_bp.py mquad.mcap.anchors.dominant.simple mquad.bed mcap.bed anchors_bp.tsv
awk -F'\t' 'BEGIN{OFS="\t"}{print $4,$5,$6,$1,$2,$3,$7}' anchors_bp.tsv > anchors_bp_swapped.tsv
python3 $OLD/plot_karyotype_v4.py --fai-top mcap.fai --fai-bottom mquad.fai --anchors anchors_bp_swapped.tsv \
  --order-top Chr01,Chr02,Chr03,Chr04,Chr05,Chr06,Chr07,Chr08,Chr09 \
  --order-bottom Mquad_scaffold_6,Mquad_scaffold_8,Mquad_scaffold_9,Mquad_scaffold_1,Mquad_scaffold_4,Mquad_scaffold_7,Mquad_scaffold_3,Mquad_scaffold_2,Mquad_scaffold_5 \
  --out-pdf Figure1_macrosynteny_v3.pdf --out-png Figure1_macrosynteny_v3.png
echo "ancoras: $(grep -vc '^#' mquad.mcap.anchors) | blocos minspan20: $(wc -l < mquad.mcap.anchors.simple) | dominantes: $(wc -l < mquad.mcap.anchors.dominant.simple)"
