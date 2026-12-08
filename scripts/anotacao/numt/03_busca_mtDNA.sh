#!/usr/bin/env bash
# Busca de sequências similares ao mtDNA no genoma (sem mascaramento) e na biblioteca
# RepeatModeler. Controle negativo: as mesmas referências invertidas (sem complementar),
# que preservam composição e baixa complexidade.
# Mcap = mtDNA da organela do indivíduo da montagem (CQ947), reconstruído de reads HiFi por
# 02_montar_organela.sh. A montagem NOVOPlasty run15 NÃO é usada: é quimera de organela,
# cópias nucleares e McapSat01 (ver 12_run15_quimera.py).
set -euo pipefail
source "$(dirname "$0")/00_config.sh"
D=$O/01_busca; mkdir -p "$D"; cd "$D"
{ seqkit seq -u -w0 "$MSCUT" | sed 's/^>.*/>Mscut_KP202303/'
  seqkit seq -u -w0 mtDNA_organela_CQ947.fa | sed 's/^>.*/>Mcap_org_CQ947/'; } | seqkit seq -w 70 > mito_refs.fa
seqkit seq -r -w 70 mito_refs.fa | sed 's/^>.*/&_rev/' > mito_refs_rev.fa
cat mito_refs.fa mito_refs_rev.fa > mito_db.fa
seqkit fx2tab -n -l -g mito_refs.fa > mito_refs.stats.tsv

FMT='6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore'
# checagens das referências
blastn -task blastn -query mito_refs.fa -subject "$SATFA" -evalue 1e-5 -outfmt "$FMT" > mito_refs.vs_satelites.tsv
blastn -task blastn -query <(seqkit grep -r -p '^Mcap' mito_refs.fa) -subject <(seqkit grep -r -p '^Mscut' mito_refs.fa) \
  -evalue 1e-10 -outfmt "$FMT" > Mcap_vs_Mscut.tsv

# genoma como query (dividido em $T partes), mtDNA como banco; espaço de busca fixo
makeblastdb -in mito_db.fa -dbtype nucl -out mito_db -logfile makeblastdb.mito.log
mkdir -p partes
seqkit split2 -p $T -O partes -f "$GENOME" 2> split.log
ls partes/*.fasta | xargs -P $T -I{} sh -c \
 'blastn -task blastn -query "$1" -db mito_db -searchsp 20000000000000 -evalue 1e-5 -dust yes -soft_masking true -outfmt "$2" > "$1.tsv"' _ {} "$FMT"
cat partes/*.tsv > genoma.vs_mito.todos.tsv
awk '$2 !~ /_rev$/' genoma.vs_mito.todos.tsv > genoma.vs_mito.tsv
awk '$2  ~ /_rev$/' genoma.vs_mito.todos.tsv > genoma.vs_mito_rev.tsv
rm -r partes

# biblioteca RepeatModeler
blastn -task blastn -query "$LIB" -db mito_db -searchsp 20000000000000 -evalue 1e-5 -dust yes -soft_masking true \
  -num_threads $T -outfmt "$FMT qlen" > lib.vs_mito.todos.tsv
echo OK > busca.done
