#!/usr/bin/env bash
set -euo pipefail

# ============================================================
# Gera windows.tsv (1-Mb, 9 pseudocromossomos) com gene_density,
# sat01_frac, sat02_frac, e calcula Spearman gene_density x satelite
# ============================================================

REPEATS_DIR=~/projetos/asf/capixaba/anotacao/repeats/Mcapixaba_repeat_annotation
EGAPX_GFF=~/projetos/asf/capixaba/anotacao/egapx/out_Mcapixaba_final_egapx_rnaseq/complete.genomic.gff
FAI=~/projetos/asf/capixaba/sintenia/vs_mquadri/mcap_final_sorted.fa.fai

WORKDIR=~/projetos/asf/capixaba/anotacao/spearman_gene_sat
mkdir -p "$WORKDIR"
cd "$WORKDIR"

# --- validação de entrada ---
for f in "$EGAPX_GFF" "$FAI" "$REPEATS_DIR/Mcapixaba.satellites.gff"; do
    [[ -f "$f" ]] || { echo "ERRO: arquivo nao encontrado: $f" >&2; exit 1; }
done

# --- 1. janelas de 1 Mb, só Chr01-Chr09 ---
grep -P '^Chr0[1-9]\t' "$FAI" | cut -f1,2 > chroms.genome
bedtools makewindows -g chroms.genome -w 1000000 > windows_1mb.bed
N_WIN=$(wc -l < windows_1mb.bed)
echo "Janelas geradas: $N_WIN"

# --- 2. genes protein_coding (Chr01-Chr09) ---
awk -F'\t' '$1 ~ /^Chr0[1-9]$/ && $3=="gene" && $9 ~ /gene_biotype=protein_coding/ {
    print $1"\t"$4-1"\t"$5
}' "$EGAPX_GFF" | sort -k1,1 -k2,2n > genes_protein_coding.bed
echo "Genes protein_coding: $(wc -l < genes_protein_coding.bed)"

# --- 3. McapSat01 e McapSat02, separados por Target no GFF ---
grep 'Motif:McapSat01' "$REPEATS_DIR/Mcapixaba.satellites.gff" | \
    awk -F'\t' '$1 ~ /^Chr0[1-9]$/ {print $1"\t"$4-1"\t"$5}' | \
    sort -k1,1 -k2,2n | bedtools merge -i - > sat01.bed
grep 'Motif:McapSat02' "$REPEATS_DIR/Mcapixaba.satellites.gff" | \
    awk -F'\t' '$1 ~ /^Chr0[1-9]$/ {print $1"\t"$4-1"\t"$5}' | \
    sort -k1,1 -k2,2n | bedtools merge -i - > sat02.bed
echo "Intervalos McapSat01 (mesclados): $(wc -l < sat01.bed)"
echo "Intervalos McapSat02 (mesclados): $(wc -l < sat02.bed)"

# --- 4. contagem de genes por janela ---
bedtools intersect -a windows_1mb.bed -b genes_protein_coding.bed -c > gene_counts.bed

# --- 5. cobertura de satélite por janela ---
bedtools coverage -a windows_1mb.bed -b sat01.bed > sat01_coverage.bed
bedtools coverage -a windows_1mb.bed -b sat02.bed > sat02_coverage.bed

# --- 6. montar windows.tsv (chrom, start, end, gene_density, sat01_frac, sat02_frac) ---
# gene_density = genes / (comprimento_da_janela / 1e6)  [normaliza janelas < 1 Mb no fim de cada cromossomo]
paste gene_counts.bed sat01_coverage.bed sat02_coverage.bed | \
awk -F'\t' 'BEGIN{OFS="\t"; print "chrom","start","end","gene_density","sat01_frac","sat02_frac"}
{
    chrom=$1; start=$2; end=$3; genes=$4;
    len=end-start;
    dens = genes / (len/1000000.0);
    sat1 = $11;   # fração de cobertura (sat01): gene_counts(4 cols) + sat01_coverage cols 5-11, fracao = 7a col do bloco = campo 11
    sat2 = $18;   # fração de cobertura (sat02): sat02_coverage cols 12-18, fracao = campo 18
    print chrom, start, end, dens, sat1, sat2
}' > windows.tsv

echo "windows.tsv gerado: $(($(wc -l < windows.tsv)-1)) janelas de dados"
echo "Salvo em: $WORKDIR/windows.tsv"

# --- 7. Spearman: gene_density vs (sat01_frac + sat02_frac) e vs sat01_frac isolado ---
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

print(f"\nn = {n} janelas\n")
print(f"gene_density vs (McapSat01+McapSat02): rho = {rho_c:.3f}, P = {p_c:.3e}")
print(f"gene_density vs McapSat01 isolado:     rho = {rho_1:.3f}, P = {p_1:.3e}")
print(f"gene_density vs McapSat02 isolado:     rho = {rho_2:.3f}, P = {p_2:.3e}")
PYEOF
