#!/usr/bin/env bash
set -euo pipefail

WD=~/projetos/asf/capixaba/satelites/teste_mscutellaris
mkdir -p "$WD" && cd "$WD"

# SET: consensi of the two families (FASTA, one record each)
SAT01=~/projetos/asf/capixaba/satelites/McapSat01-2523.fasta
SAT02=~/projetos/asf/capixaba/satelites/McapSat02-197.fasta
REPPEPS=$(locate RepeatPeps.lib 2>/dev/null | head -1 || true)

for f in "$SAT01" "$SAT02"; do
  [[ -s "$f" ]] || { echo "ERROR: consensus not found: $f" >&2; exit 1; }
done
command -v blastn >/dev/null || { echo "ERROR: blast+ missing" >&2; exit 1; }

EUT="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore"
for ACC in MZ983469.1 MZ983437.1; do
  [[ -s ${ACC}.fasta ]] || curl -s "${EUT}&id=${ACC}&rettype=fasta&retmode=text" -o ${ACC}.fasta
  [[ -s ${ACC}.gb    ]] || curl -s "${EUT}&id=${ACC}&rettype=gb&retmode=text"    -o ${ACC}.gb
  [[ -s ${ACC}.fasta ]] || { echo "ERROR: download failed for $ACC" >&2; exit 1; }
done

echo "===== A. Identity and size ====="
for ACC in MZ983469.1 MZ983437.1; do
  printf "%s\t%s bp\t%s\n" "$ACC" \
    "$(grep -v '^>' ${ACC}.fasta | tr -d '\n' | wc -c)" \
    "$(head -1 ${ACC}.fasta | cut -c2-)"
done
echo "--- features annotated in GenBank (LTR/CDS/repeat_region) ---"
grep -E '^ {5}(LTR|CDS|repeat_region|misc_feature|source)' MZ983469.1.gb || echo "(none besides source)"

echo; echo "===== B. Terminal repeats (LTR signature) ====="
# LTR: direct repeats at both ends, ~100-500 bp, high identity
blastn -query MZ983469.1.fasta -subject MZ983469.1.fasta -dust no \
  -outfmt "6 qstart qend sstart send length pident" \
  | awk '$1!=$3' | sort -k5,5nr | head -15

echo; echo "===== C. Tandem organisation (TRF) ====="
if command -v trf >/dev/null; then
  trf MZ983469.1.fasta 2 7 7 80 10 50 2000 -h -d -ngs > trf_MZ983469.dat 2>/dev/null || true
  awk 'NR>1 && NF>10 {printf "period=%s copies=%s identity=%s%%\n",$3,$4,$6}' \
    trf_MZ983469.dat | head || echo "(no tandem array detected)"
else
  echo "(trf missing - skip; not decisive)"
fi

echo; echo "===== D. Retroelement ORFs (gag/pol/RT/INT) ====="
if [[ -n "${REPPEPS:-}" && -s "${REPPEPS:-/dev/null}" ]]; then
  blastx -query MZ983469.1.fasta -subject "$REPPEPS" -evalue 1e-3 \
    -outfmt "6 sseqid pident length evalue qstart qend" | head -10 \
    || echo "(no protein hit)"
else
  echo "WARNING: RepeatPeps.lib not located - give the path manually"
fi

echo; echo "===== E. MZ983469.1 x McapSat01-2523 ====="
blastn -query "$SAT01" -subject MZ983469.1.fasta -dust no \
  -outfmt "6 qstart qend sstart send length pident bitscore" \
  | sort -k5,5nr | tee aln_sat01.tsv
QLEN=$(grep -v '^>' "$SAT01" | tr -d '\n' | wc -c)
SLEN=$(grep -v '^>' MZ983469.1.fasta | tr -d '\n' | wc -c)
awk -v q="$QLEN" -v s="$SLEN" '{a+=$5} END{
  printf "\ncoverage over McapSat01 (%d bp): %.1f%%\n", q, 100*a/q;
  printf "coverage over MZ983469 (%d bp): %.1f%%\n", s, 100*a/s}' aln_sat01.tsv

echo; echo "===== F. DECISIVE TEST: does the alignment exceed the Gypsy segments? ====="
printf "sat01\t62\t162\nsat01\t1095\t1314\nsat01\t2285\t2520\n" \
  | sort -k1,1 -k2,2n > gypsy_seg.bed
awk 'BEGIN{OFS="\t"}{s=($1<$2)?$1:$2; e=($1<$2)?$2:$1; print "sat01",s-1,e}' aln_sat01.tsv \
  | sort -k1,1 -k2,2n | bedtools merge > aln_sat01.bed
TOT=$(awk '{t+=$3-$2} END{print t+0}' aln_sat01.bed)
IN=$(bedtools intersect -a aln_sat01.bed -b gypsy_seg.bed | awk '{t+=$3-$2} END{print t+0}')
OUT=$(bedtools subtract -a aln_sat01.bed -b gypsy_seg.bed | awk '{t+=$3-$2} END{print t+0}')
awk -v t="$TOT" -v i="$IN" -v o="$OUT" 'BEGIN{
  printf "total aligned: %d bp\n  inside the Gypsy segments: %d bp (%.1f%%)\n  OUTSIDE the Gypsy segments: %d bp (%.1f%%)\n",
    t, i, 100*i/t, o, 100*o/t}'

echo; echo "===== POSITIVE CONTROL: MZ983437.1 x McapSat02-197 ====="
blastn -query "$SAT02" -subject MZ983437.1.fasta -dust no \
  -outfmt "6 qstart qend sstart send length pident" | head -5
