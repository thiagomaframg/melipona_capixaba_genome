#!/usr/bin/env bash
# Repeats on the final v3 assembly: same libraries and same two passes as the original annotation
# (run_repeatmodeler_repeatmasker_final_v2.sh), without rerunning RepeatModeler.
set -euo pipefail
P=/home/thiagomafra/projetos/asf/capixaba
ORIG=$P/anotacao/repeats/Mcapixaba_repeat_annotation
OUT=$P/versao_final/repeticoes
RM=/data/RepeatMasker/RepeatMasker
PA=12
S=Mcap_v3
cd $OUT
cp $P/versao_final/montagem/mcap_final_v3.fa $S.fasta
cp $ORIG/Mcapixaba.known_satellites.fa $S.known_satellites.fa
cp $ORIG/Mcapixaba.repeatmodeler.consensi.fa.classified $S.repeatmodeler.consensi.fa.classified
md5sum $S.known_satellites.fa $S.repeatmodeler.consensi.fa.classified $ORIG/Mcapixaba.known_satellites.fa $ORIG/Mcapixaba.repeatmodeler.consensi.fa.classified > bibliotecas.md5
echo "$(date) passada 1 satelites"
mkdir -p rm_sat
$RM -pa $PA -engine ncbi -lib $S.known_satellites.fa -dir rm_sat -gff -a $S.fasta > 01_rm_satelites.log 2>&1
cp rm_sat/$S.fasta.masked $S.satellite_hardmasked.fasta
cp rm_sat/$S.fasta.out $S.satellites.out
echo "$(date) passada 2 interspersos"
mkdir -p rm_int
$RM -pa $PA -engine ncbi -lib $S.repeatmodeler.consensi.fa.classified -dir rm_int -xsmall -gff -a $S.satellite_hardmasked.fasta > 02_rm_interspersos.log 2>&1
cp rm_int/$S.satellite_hardmasked.fasta.masked $S.interspersed_softmasked.fasta
cp rm_int/$S.satellite_hardmasked.fasta.out $S.interspersed.out
echo "$(date) reconstrucao"
python3 $P/anotacao/repeats/reconstruct_final_masked_fasta.py --original $S.fasta --interspersed-masked $S.interspersed_softmasked.fasta \
  --satellite-out $S.satellites.out --output $S.repeatmasked.final.fasta > 03_reconstrucao.log 2>&1
echo "$(date) FIM"
