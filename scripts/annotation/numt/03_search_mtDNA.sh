#!/usr/bin/env bash
# Searches for mtDNA-like sequences in the genome (unmasked) and in the RepeatModeler
# library. Negative control: the same references reversed (not complemented),
# which preserve composition and low complexity.
# Mcap = organellar mtDNA of the assembly individual (CQ947), rebuilt from HiFi reads by
# 02_assemble_organelle.sh. The NOVOPlasty run15 assembly is NOT used: it is a chimera of organelle,
# nuclear copies and McapSat01 (see 12_run15_chimera.py).
set -euo pipefail
source "$(dirname "$0")/00_config.sh"
D=$O/01_busca; mkdir -p "$D"; cd "$D"
{ seqkit seq -u -w0 "$MSCUT" | sed 's/^>.*/>Mscut_KP202303/'
  seqkit seq -u -w0 mtDNA_organela_CQ947.fa | sed 's/^>.*/>Mcap_org_CQ947/'; } | seqkit seq -w 70 > mito_refs.fa
seqkit seq -r -w 70 mito_refs.fa | sed 's/^>.*/&_rev/' > mito_refs_rev.fa
cat mito_refs.fa mito_refs_rev.fa > mito_db.fa
seqkit fx2tab -n -l -g mito_refs.fa > mito_refs.stats.tsv

FMT='6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore'
# reference checks
blastn -task blastn -query mito_refs.fa -subject "$SATFA" -evalue 1e-5 -outfmt "$FMT" > mito_refs.vs_satelites.tsv
blastn -task blastn -query <(seqkit grep -r -p '^Mcap' mito_refs.fa) -subject <(seqkit grep -r -p '^Mscut' mito_refs.fa) \
  -evalue 1e-10 -outfmt "$FMT" > Mcap_vs_Mscut.tsv

# genome as query (split into $T parts), mtDNA as database; fixed search space
makeblastdb -in mito_db.fa -dbtype nucl -out mito_db -logfile makeblastdb.mito.log
mkdir -p partes
seqkit split2 -p $T -O partes -f "$GENOME" 2> split.log
ls partes/*.fasta | xargs -P $T -I{} sh -c \
 'blastn -task blastn -query "$1" -db mito_db -searchsp 20000000000000 -evalue 1e-5 -dust yes -soft_masking true -outfmt "$2" > "$1.tsv"' _ {} "$FMT"
cat partes/*.tsv > genoma.vs_mito.todos.tsv
awk '$2 !~ /_rev$/' genoma.vs_mito.todos.tsv > genoma.vs_mito.tsv
awk '$2  ~ /_rev$/' genoma.vs_mito.todos.tsv > genoma.vs_mito_rev.tsv
rm -r partes

# RepeatModeler library
blastn -task blastn -query "$LIB" -db mito_db -searchsp 20000000000000 -evalue 1e-5 -dust yes -soft_masking true \
  -num_threads $T -outfmt "$FMT qlen" > lib.vs_mito.todos.tsv
echo OK > busca.done
