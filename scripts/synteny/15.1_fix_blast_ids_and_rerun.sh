#!/usr/bin/env bash
set -euo pipefail
source ~/bin/anaconda3/etc/profile.d/conda.sh
conda activate jcvi
cd ~/projetos/asf/capixaba/sintenia/vs_mquadri_genebased

# reverse mapping: protein_id -> mRNA_id (inverse of the existing one)
awk -F'\t' '{print $2"\t"$1}' mquad.mrna2protein.tsv > mquad.protein2mrna.tsv
awk -F'\t' '{print $2"\t"$1}' mcap.mrna2protein.tsv  > mcap.protein2mrna.tsv

# converts column 1 (query, mquad) and column 2 (subject, mcap) of the blast from protein_id -> mrna_id
awk -F'\t' 'BEGIN{OFS="\t"}
    NR==FNR{q[$1]=$2; next}
    FNR==NR2{}
    {print}
' mquad.protein2mrna.tsv mquad.mcap.blast.filtered > /dev/null  # placeholder, see below

# correct way: two maps loaded together, replaces fields 1 and 2
awk -F'\t' 'BEGIN{OFS="\t"}
    NR==FNR{qmap[$1]=$2; next}
    NR==FNR+0{}
' mquad.protein2mrna.tsv > /dev/null  # discarded, awk does not handle 2 files + a 3rd one well in a single simple call

python3 - <<'EOF'
qmap = dict(l.strip().split('\t') for l in open('mquad.protein2mrna.tsv'))
smap = dict(l.strip().split('\t') for l in open('mcap.protein2mrna.tsv'))

n_ok, n_skip = 0, 0
with open('mquad.mcap.blast.filtered') as fin, open('mquad.mcap.blast.mrnaids', 'w') as fout:
    for line in fin:
        f = line.rstrip('\n').split('\t')
        q, s = f[0], f[1]
        if q in qmap and s in smap:
            f[0] = qmap[q]
            f[1] = smap[s]
            fout.write('\t'.join(f) + '\n')
            n_ok += 1
        else:
            n_skip += 1

print(f"converted: {n_ok} | discarded (no mapping): {n_skip}")
EOF

wc -l mquad.mcap.blast.mrnaids

# rerun scan + screen with the corrected blast
python -m jcvi.compara.synteny scan --qbed=mquad.bed --sbed=mcap.bed \
    mquad.mcap.blast.mrnaids mquad.mcap.anchors

python -m jcvi.compara.synteny screen --minspan=20 --simple \
    mquad.mcap.anchors mquad.mcap.anchors.filtered

echo "Blocks after screen (minspan=20):"
wc -l mquad.mcap.anchors.filtered.simple
