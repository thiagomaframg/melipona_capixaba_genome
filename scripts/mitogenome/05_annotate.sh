#!/usr/bin/env bash
# Independent annotations: MitoFinder (MiTFi and ARWEN), MITOS2 (RefSeq89 Metazoa) and tRNAscan-SE.
# Usage: 05_annotate.sh assembly.fa out_dir
# (in the v0_entrada run the original script's tRNAscan-SE failed; MiTFi directly, tRNAscan-SE -O and
# ARWEN over 12601..12760 were run separately, in v0_entrada/trna_extra)
set -euo pipefail
source "$(dirname "$0")/00_config.sh"
FA=$(readlink -f "$1"); O=$D/04_anotacao/$2
[ -e "$O" ] && { echo "already exists: $O"; exit 1; }
mkdir -p "$O"/{mitofinder_mitfi,mitofinder_arwen,mitos2,trnascan}
PY2=/home/thiagomafra/bin/anaconda3/envs/mitofinder_py2/bin/python2
MF=/home/thiagomafra/bin/MitoFinder/mitofinder
for t in mitfi arwen; do
  ( cd "$O/mitofinder_$t"
    seqkit seq -w70 "$FA" | sed 's/^>.*/>Mcapixaba_mt/' > mt.fasta
    PATH=/home/thiagomafra/bin/anaconda3/envs/mitofinder_py2/bin:$PATH \
      "$PY2" "$MF" -j Mcap -a mt.fasta -r "$REFGB" -o 5 -p 1 -t $t > run.log 2>&1 ) || echo "MitoFinder $t failed"
done
runmitos.py -i "$FA" -c 5 -o "$O/mitos2" -R $D/00_entrada/mitos_ref -r refseq89m --noplots > "$O/mitos2/run.log" 2>&1 || echo "MITOS2 failed"
# MiTFi directly (all tRNAs, including trnL1, in the non-repetitive part) and tRNAscan-SE
seqkit subseq -r 1:15000 "$FA" > "$O/trnascan/naoCR.fa"
( cd /home/thiagomafra/bin/MitoFinder/mitfi && java -jar mitfi.jar -fasta -top -bstrands -code 5 "$O/trnascan/naoCR.fa" ) > "$O/trnascan/naoCR.mitfi.txt"
tRNAscan-SE -O -D -X 0 -o "$O/trnascan/trnascan_O.txt" "$O/trnascan/naoCR.fa" > "$O/trnascan/run.log" 2>&1 || echo "tRNAscan failed"
echo OK
