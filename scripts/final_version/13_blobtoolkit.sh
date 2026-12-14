#!/usr/bin/env bash
# Snail plots of v3 (Figure S4): BlobToolKit with the v3 FASTA and the genome BUSCO of the trimmed version (ptg -> unplaced;
# the removed mitochondrial contig has no BUSCO). A: whole assembly; B: the 9 pseudochromosomes only.
set -eo pipefail
source ~/bin/anaconda3/etc/profile.d/conda.sh; conda activate blobtoolkit
P=/home/thiagomafra/projetos/asf/capixaba; V=$P/versao_final; B=$V/blobtools
cd $B
python3 - <<'PY'
ren=dict(l.rstrip('\n').split('\t') for l in open('/home/thiagomafra/projetos/asf/capixaba/assembly_renamed/rename_map.tsv'))
src='/home/thiagomafra/projetos/asf/capixaba/avaliacao_duplicacoes/versao_aparada/busco_genoma/run_hymenoptera_odb12/full_table.tsv'
with open('full_table_v3.tsv','w') as o:
    for l in open(src):
        if l.startswith('#'): o.write(l); continue
        f=l.split('\t')
        if len(f)>2: f[2]=ren.get(f[2],f[2])
        o.write('\t'.join(f))
PY
rm -rf blobdir_v3 blobdir_v3_chr
blobtools create --fasta $V/montagem/mcap_final_v3.fa --busco full_table_v3.tsv --taxid 596970 \
  --taxdump /home/thiagomafra/projetos/data/taxdump blobdir_v3 2>&1 | tail -3 || \
blobtools create --fasta $V/montagem/mcap_final_v3.fa --busco full_table_v3.tsv blobdir_v3
blobtools view --plot --view snail --out $B blobdir_v3
python3 -c "import json;json.dump({'identifiers':['Chr0%d'%i for i in range(1,10)]},open('lista_chr.json','w'))"
blobtools filter --json lista_chr.json --fasta $V/montagem/mcap_final_v3.fa --output blobdir_v3_chr blobdir_v3
blobtools view --plot --view snail --out $B blobdir_v3_chr
ls -la $B/*.png
echo FIM
