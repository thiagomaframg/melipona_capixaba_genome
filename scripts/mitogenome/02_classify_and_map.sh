#!/usr/bin/env bash
# Aligns the recruited reads to the circle x3, computes identity in the coding region,
# separates the organellar reads and generates the pileup.
set -euo pipefail
source "$(dirname "$0")/00_config.sh"
cd "$D/02_validacao"
MM=${MM:-minimap2}; DIV=${DIV:-0.005}
FA=${1:-$ASM}; P=${2:-entrada}
seqkit seq -w0 "$FA" | awk '/^>/{print ">circ_x3"; next}{print $0 $0 $0}' > $P.x3.fa
[ -s $P.todos.bam.bai ] || $MM -t $((T-4)) -a --eqx -x map-hifi --secondary=no $P.x3.fa $D/01_reads/CQ947.recrutados.fa 2> $P.todos.mm2.log \
  | samtools sort -@ 4 -o $P.todos.bam
[ -s $P.todos.bam.bai ] || samtools index $P.todos.bam
# 02_classify_reads.py works modulo L = half of the reference: uses a BAM on the circle x2
seqkit seq -w0 "$FA" | awk '/^>/{print ">circ_x2"; next}{print $0 $0}' > $P.x2.fa
[ -s $P.x2.bam.bai ] || $MM -t $((T-4)) -a --eqx -x map-hifi --secondary=no $P.x2.fa $D/01_reads/CQ947.recrutados.fa 2> $P.x2.mm2.log \
  | samtools sort -@ 4 -o $P.x2.bam
[ -s $P.x2.bam.bai ] || samtools index $P.x2.bam
$PY $D/scripts/02_classify_reads.py $P.x2.bam $P.por_read.tsv
awk -v d=$DIV 'NR>1 && $4>=1000 && $5<=d && $3>=0.90{print $1}' $P.por_read.tsv > $P.organela.ids
seqkit grep -f $P.organela.ids $D/01_reads/CQ947.recrutados.fa > $P.organela_reads.fa
seqkit stats -T $P.organela_reads.fa > $P.organela_reads.stats.tsv
samtools view -h -N $P.organela.ids $P.todos.bam | samtools sort -@ 4 -o $P.organela.bam
samtools index $P.organela.bam
$PY $D/scripts/03_pileup.py $P.organela.bam "$FA" $P
echo OK
