#!/usr/bin/env bash
set -euo pipefail
export PATH="/home/thiagomafra/bin/anaconda3/envs/busco/bin:$PATH"

ROOT=~/projetos/asf/capixaba
RP="$ROOT/anotacao/repeats/Mcapixaba_repeat_annotation"
OUT="$ROOT/circulares"
MITO="$ROOT/montagem/pipeasm_run1/pipeasm/results/Assembly/Mitogenome/Solo_Asm/final_mitogenome.fasta"

[[ -s "$MITO" ]] || { echo "ERROR: mitogenome not found -> $MITO"; ls -la "$(dirname "$MITO")"; exit 1; }
[[ -s "$OUT/circ.fa" ]] || { echo "ERROR: run characterize_circulars.sh first"; exit 1; }

echo "== reference mitogenome =="
seqkit fx2tab -nlg "$MITO" | awk -F'\t' '{printf "  %s\tlen=%s\tGC=%.2f%%\n",$1,$2,$3}'

echo; echo "== minimap2: circular contigs vs mitogenome =="
minimap2 -x asm20 -t 8 "$MITO" "$OUT/circ.fa" > "$OUT/vs_mito.paf" 2>/dev/null || true
if [[ -s "$OUT/vs_mito.paf" ]]; then
  awk -F'\t' '{printf "  %-16s len=%-7d aln=%-7d (%.1f%% of contig)  ident=%.1f%%  target=%s\n",
               $1,$2,$11,100*$11/$2,100*$10/$11,$6}' "$OUT/vs_mito.paf"
else
  echo "  NO hit -> confirmed: neither of the two is mitochondrial"
fi

echo; echo "== rDNA in the two contigs =="
awk -F'\t' '!/^#/ && ($1=="ptg000831c_1"||$1=="ptg001783c_1")' \
    "$ROOT/sintenia/vs_mquadri/rrna/rrna.gff" | cut -f1,3,4,5,9 || true
echo "  (empty = no rDNA)"

echo; echo "== interspersed: bp per family =="
awk -F'\t' '!/^#/ && ($1=="ptg000831c_1"||$1=="ptg001783c_1") {
  fam=$9; sub(/.*Motif:/,"",fam); sub(/["\t ].*/,"",fam)
  bp[$1"\t"fam]+=$5-$4+1 } END{for(k in bp) print k"\t"bp[k]"bp"}' \
  "$RP/Mcapixaba.interspersed.gff" | sort -k1,1 -k3,3nr | head -20

echo; echo "== dominant satellite in ptg001783c_1 =="
awk -F'\t' '!/^#/ && $1=="ptg001783c_1" {
  fam=$9; sub(/.*Motif:/,"",fam); sub(/["\t ].*/,"",fam)
  bp[fam]+=$5-$4+1 } END{for(k in bp) printf "  %s\t%d bp\n",k,bp[k]}' \
  "$RP/Mcapixaba.satellites.gff" | sort -k2,2nr

echo; echo "== fraction of ptg000831c_1 with no repeat or gene annotation =="
python3 - "$RP/Mcapixaba.interspersed.gff" "$RP/Mcapixaba.satellites.gff" <<'PY'
import sys
cov=set()
for f in sys.argv[1:]:
    for line in open(f):
        if line.startswith('#'): continue
        p=line.split('\t')
        if len(p)>5 and p[0]=='ptg000831c_1':
            cov.update(range(int(p[3]),int(p[4])+1))
print(f"  annotated: {len(cov)} bp of 20035 ({100*len(cov)/20035:.1f}%)")
print(f"  with no annotation at all: {20035-len(cov)} bp")
PY
