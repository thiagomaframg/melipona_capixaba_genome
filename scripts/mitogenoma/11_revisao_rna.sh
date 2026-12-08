#!/bin/bash
# Revisão de trnL1/nad1: alinha o RNA-seq do indivíduo CQ947 (2 bibliotecas) à v1 e fica com as leituras da organela
# (>=50 pb alinhados e <=2% de diferença; cópias nucleares divergem 6-10%, ver RELATORIO.md seção 1).
# Uso: setsid nohup bash ~/projetos/asf/seminigra/scripts/49_com_guard.sh <caminho deste script> > log 2>&1 &
set -euo pipefail
C=~/projetos/asf/capixaba/montagem/mitogenoma_organela_CQ947; O=$C/07_revisao_trnL1_nad1
D=/data/reads/asf/capixaba/rnaseq/Data
ST=~/bin/anaconda3/envs/busco/bin/samtools
T=${T:-16}
cd $O
cp $C/final/Mcapixaba_CQ947_mitogenoma_v1.fasta v1.fa
bwa index v1.fa 2> index.log
for f in $D/Unknown_CQ947-001T000{1,2}_good_{1,2}.fq.gz; do
  b=$(basename $f _good_1.fq.gz); b=$(basename $f .fq.gz)
  echo "$(date '+%F %T') $b"
  bwa mem -t $T -k 19 -T 40 v1.fa $f 2> bwa_$b.log | $ST view -h -F 0x904 - \
   | python3 -I -B -c '
import re, sys
n = ok = 0
for l in sys.stdin:
    if l[0] == "@":
        sys.stdout.write(l); continue
    f = l.split("\t"); n += 1
    c = [(int(a), b) for a, b in re.findall(r"(\d+)([MIDSH])", f[5])]
    m = sum(a for a, b in c if b == "M"); cols = sum(a for a, b in c if b in "MID")
    nm = int(next(x for x in f[11:] if x.startswith("NM:i:"))[5:])
    if m >= 50 and nm <= 0.02 * cols:
        ok += 1; sys.stdout.write(l)
print(f"alinhadas {n}; aceitas {ok}", file=sys.stderr)
' 2> filtro_$b.txt | $ST view -b -o parte_$b.bam -
  cat filtro_$b.txt
done
$ST merge -f v1.todas.bam parte_*.bam
$ST sort -@ 2 -m 1G -o v1.rna.bam v1.todas.bam
$ST index v1.rna.bam
rm v1.todas.bam parte_*.bam
echo "11 revisao rna ok"
