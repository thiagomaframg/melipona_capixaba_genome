#!/usr/bin/env bash
set -euo pipefail

source ~/miniconda3/etc/profile.d/conda.sh 2>/dev/null || source ~/bin/anaconda3/etc/profile.d/conda.sh
conda activate jcvi

DIAMOND=/opt/apps/GeneMark-ETP/tools/diamond

WORKDIR=~/projetos/asf/capixaba/sintenia/vs_mquadri_genebased
mkdir -p "$WORKDIR"
cd "$WORKDIR"

MQUAD_GFF=/home/thiagomafra/projetos/asf/Mscutellaris_colab/egapx/out_Mquadri_egapx_rnaseq/complete.genomic.gff
MQUAD_FAA=/home/thiagomafra/projetos/asf/Mscutellaris_colab/egapx/out_Mquadri_egapx_rnaseq/mquad_proteins_longest.faa
MCAP_GFF=/home/thiagomafra/projetos/asf/capixaba/anotacao/egapx/out_Mcapixaba_final_egapx_rnaseq/complete.genomic.gff
MCAP_FAA=/home/thiagomafra/projetos/asf/capixaba/anotacao/egapx/out_Mcapixaba_final_egapx_rnaseq/mcap_proteins_longest.faa

for f in "$MQUAD_GFF" "$MQUAD_FAA" "$MCAP_GFF" "$MCAP_FAA"; do
    [[ -s "$f" ]] || { echo "ERRO: arquivo ausente ou vazio: $f"; exit 1; }
done

grep '^>' "$MQUAD_FAA" | sed 's/^>//; s/ .*//' | sort -u > mquad.longest_ids.txt
grep '^>' "$MCAP_FAA"  | sed 's/^>//; s/ .*//' | sort -u > mcap.longest_ids.txt
echo "mquad: $(wc -l < mquad.longest_ids.txt) IDs | mcap: $(wc -l < mcap.longest_ids.txt) IDs"

python -m jcvi.formats.gff bed --type=mRNA --key=ID "$MQUAD_GFF" -o mquad.all.bed
python -m jcvi.formats.gff bed --type=mRNA --key=ID "$MCAP_GFF"  -o mcap.all.bed

awk 'NR==FNR{ids[$1]; next} $4 in ids' mquad.longest_ids.txt mquad.all.bed > mquad.bed
awk 'NR==FNR{ids[$1]; next} $4 in ids' mcap.longest_ids.txt  mcap.all.bed  > mcap.bed

echo "mquad.bed: $(wc -l < mquad.bed) linhas | mcap.bed: $(wc -l < mcap.bed) linhas"
echo "--- Confira se bate com a contagem de IDs acima."
echo ""
echo "Cromossomos/scaffolds em mquad.bed:"
cut -f1 mquad.bed | sort -u
echo "Cromossomos/scaffolds em mcap.bed:"
cut -f1 mcap.bed | sort -u

"$DIAMOND" makedb --in "$MCAP_FAA" -d mcap_db --quiet
"$DIAMOND" blastp -q "$MQUAD_FAA" -d mcap_db -o mquad.mcap.blast \
    -f 6 --more-sensitive -e 1e-5 -k 5 --quiet

echo "diamond concluído: $(wc -l < mquad.mcap.blast) hits em mquad.mcap.blast"
