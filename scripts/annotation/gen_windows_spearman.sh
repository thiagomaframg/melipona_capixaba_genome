#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# Builds windows.tsv (1 Mb, 9 pseudochromosomes) with gene_density,
# sat01_frac, sat02_frac, and computes Spearman gene_density x satellite
# ============================================================

REPEATS_DIR=~/projetos/asf/capixaba/anotacao/repeats/Mcapixaba_repeat_annotation
EGAPX_GFF=~/projetos/asf/capixaba/anotacao/egapx/out_Mcapixaba_final_egapx_rnaseq/complete.genomic.gff
FAI=~/projetos/asf/capixaba/sintenia/vs_mquadri/mcap_final_sorted.fa.fai

WORKDIR=~/projetos/asf/capixaba/anotacao/spearman_gene_sat
mkdir -p "$WORKDIR"
cd "$WORKDIR"

# --- input validation ---
for f in "$EGAPX_GFF" "$FAI" "$REPEATS_DIR/Mcapixaba.satellites.gff"; do
    [[ -f "$f" ]] || { echo "ERROR: file not found: $f" >&2; exit 1; }
done

# --- 1. 1 Mb windows, Chr01-Chr09 only ---
grep -P '^Chr0[1-9]\t' "$FAI" | cut -f1,2 > chroms.genome
bedtools makewindows -g chroms.genome -w 1000000 > windows_1mb.bed
N_WIN=$(wc -l < windows_1mb.bed)
echo "Windows generated: $N_WIN"

# --- 2. genes protein_coding (Chr01-Chr09) ---
awk -F'\t' '$1 ~ /^Chr0[1-9]$/ && $3=="gene" && $9 ~ /gene_biotype=protein_coding/ {
    print $1"\t"$4-1"\t"$5
}' "$EGAPX_GFF" | sort -k1,1 -k2,2n > genes_protein_coding.bed
echo "Genes protein_coding: $(wc -l < genes_protein_coding.bed)"

# --- 3. McapSat01 and McapSat02, separated by Target in the GFF ---
grep 'Motif:McapSat01' "$REPEATS_DIR/Mcapixaba.satellites.gff" | \
    awk -F'\t' '$1 ~ /^Chr0[1-9]$/ {print $1"\t"$4-1"\t"$5}' | \
    sort -k1,1 -k2,2n | bedtools merge -i - > sat01.bed
grep 'Motif:McapSat02' "$REPEATS_DIR/Mcapixaba.satellites.gff" | \
    awk -F'\t' '$1 ~ /^Chr0[1-9]$/ {print $1"\t"$4-1"\t"$5}' | \
    sort -k1,1 -k2,2n | bedtools merge -i - > sat02.bed
echo "McapSat01 intervals (merged): $(wc -l < sat01.bed)"
echo "McapSat02 intervals (merged): $(wc -l < sat02.bed)"

# --- 4. gene count per window ---
bedtools intersect -a windows_1mb.bed -b genes_protein_coding.bed -c > gene_counts.bed

# --- 5. satellite coverage per window ---
bedtools coverage -a windows_1mb.bed -b sat01.bed > sat01_coverage.bed
bedtools coverage -a windows_1mb.bed -b sat02.bed > sat02_coverage.bed

# --- 6. build windows.tsv (chrom, start, end, gene_density, sat01_frac, sat02_frac) ---
# gene_density = genes / (window_length / 1e6)  [normalizes windows < 1 Mb at the end of each chromosome]
paste gene_counts.bed sat01_coverage.bed sat02_coverage.bed | \
awk -F'\t' 'BEGIN{OFS="\t"; print "chrom","start","end","gene_density","sat01_frac","sat02_frac"}
{
    chrom=$1; start=$2; end=$3; genes=$4;
    len=end-start;
    dens = genes / (len/1000000.0);
    sat1 = $11;   # coverage fraction (sat01): gene_counts(4 cols) + sat01_coverage cols 5-11, fraction = 7th col of the block = field 11
    sat2 = $18;   # coverage fraction (sat02): sat02_coverage cols 12-18, fraction = field 18
    print chrom, start, end, dens, sat1, sat2
}' > windows.tsv

echo "windows.tsv written: $(($(wc -l < windows.tsv)-1)) data windows"
echo "Saved to: $WORKDIR/windows.tsv"

# --- 7. Spearman: gene_density vs (sat01_frac + sat02_frac) and vs sat01_frac alone ---
python3 - <<'PYEOF'
import csv
from scipy.stats import spearmanr

rows = list(csv.DictReader(open("windows.tsv"), delimiter="\t"))
dens  = [float(r["gene_density"]) for r in rows]
sat1  = [float(r["sat01_frac"]) for r in rows]
sat2  = [float(r["sat02_frac"]) for r in rows]
satc  = [a+b for a, b in zip(sat1, sat2)]

n = len(rows)

rho_c, p_c = spearmanr(dens, satc)
rho_1, p_1 = spearmanr(dens, sat1)
rho_2, p_2 = spearmanr(dens, sat2)

print(f"\nn = {n} windows\n")
print(f"gene_density vs (McapSat01+McapSat02): rho = {rho_c:.3f}, P = {p_c:.3e}")
print(f"gene_density vs McapSat01 alone:       rho = {rho_1:.3f}, P = {p_1:.3e}")
print(f"gene_density vs McapSat02 alone:       rho = {rho_2:.3f}, P = {p_2:.3e}")
PYEOF
