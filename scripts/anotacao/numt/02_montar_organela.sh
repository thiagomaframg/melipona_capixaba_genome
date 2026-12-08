#!/usr/bin/env bash
# Reconstrói o mtDNA da organela de cada indivíduo a partir dos reads recrutados:
# >=70% do read alinhado a M. scutellaris (KP202303 em dobro), cobrindo nad2 (mt 600-1600;
# região quase ausente das cópias nucleares) e divergência <=5% (cópias nucleares ficam em
# ~9%). Montagem hifiasm; fica o unitig circular de 15-25 kb, orientado e iniciado como
# KP202303. Montagem de verificação, não curada para submissão.
set -euo pipefail
source "$(dirname "$0")/00_config.sh"
D=$O/02_reads/organela; mkdir -p "$D" "$O/01_busca"; cd "$D"
seqkit seq -w0 "$MSCUT" | awk '/^>/{print ">Mscut"; next}{print $0 $0}' > Mscut_x2.fa
for S in CQ947 CP743; do
  minimap2 -t $T -c -x map-ont --secondary=no Mscut_x2.fa $O/02_reads/$S.recrutados.fa 2> $S.sel.log > $S.vs_Mscut.paf
  python3 -I -B - $S.vs_Mscut.paf > $S.ids <<'PY'
import sys
from collections import defaultdict
M = 14862
r = defaultdict(list)
for line in open(sys.argv[1]):
    f = line.rstrip("\n").split("\t")
    de = next(float(x[5:]) for x in f[12:] if x.startswith("de:f:"))
    r[f[0]].append((int(f[2]), int(f[3]), int(f[7]), int(f[8]), int(f[1]), de))
for rid, al in r.items():
    L = al[0][4]
    end = cov = 0
    for a, b, *_ in sorted(al):
        cov += max(0, b - max(a, end)); end = max(end, b)
    de = sum((b - a) * d for a, b, c, e, l, d in al) / sum(b - a for a, b, *_ in al)
    nad2 = max(min(e, off + 1600) - max(c, off + 600) for a, b, c, e, l, d in al for off in (0, M))
    if cov >= 0.7 * L and de <= 0.05 and nad2 >= 800:
        print(rid)
PY
  seqkit grep -f $S.ids $O/02_reads/$S.recrutados.fa 2> /dev/null > $S.organela_reads.fa
  seqkit stats -T $S.organela_reads.fa > $S.organela_reads.stats.tsv
  hifiasm -t $T -f0 -o $S.mt $S.organela_reads.fa > $S.hifiasm.log 2>&1
  cat $S.mt.bp.p_ctg.gfa $S.mt.bp.r_utg.gfa \
    | awk '/^S/ && $2 ~ /c$/ && length($3)>=15000 && length($3)<=25000 && !n++ {print ">Morg_'$S'\n"$3}' > $S.circ.fa
  [[ -s $S.circ.fa ]] || { echo "ERRO: sem unitig circular em $S"; exit 1; }
  # orientação e início como em KP202303 (HSP mais próximo da posição 1)
  read -r strand sstart send < <(blastn -task blastn -query "$MSCUT" -subject $S.circ.fa -evalue 1e-50 -dust no \
      -outfmt '6 qstart sstart send length' | awk '$4>=500' | sort -k1,1n \
      | awk 'NR==1{print ($3>$2?"+":"-"), $2-($3>$2?$1-1:-($1-1)), $3}')
  L=$(seqkit fx2tab -n -l $S.circ.fa | cut -f2)
  if [[ $strand == - ]]; then seqkit seq -r -p -t DNA -v $S.circ.fa -w0 2>/dev/null > $S.tmp.fa; i=$((L - sstart + 1))
  else cp $S.circ.fa $S.tmp.fa; i=$sstart; fi
  i=$(( ( (i - 1) % L + L ) % L + 1 ))
  seqkit restart -i $i -w 70 $S.tmp.fa > $O/01_busca/mtDNA_organela_$S.fa; rm $S.tmp.fa
  minimap2 -t $T -c -x map-hifi --secondary=no $S.circ.fa $S.organela_reads.fa 2> /dev/null > $S.reads_vs_mt.paf
done
echo OK
