#!/usr/bin/env bash
set -euo pipefail

########################################
# CONFIG
########################################
BASE="$HOME/projetos/asf/capixaba/montagem/hic_scaffold/3d_dna/canu"
JUICER="$HOME/bin/juicer-current"
THREEDDNA="$HOME/bin/3d-dna"

GENOME_ID="canu_capixaba"
ENZYME="DpnII"
THREADS=64

R1="/data/reads/asf/capixaba/hic/Data/capixaba_HiC_R1.fq.gz"
R2="/data/reads/asf/capixaba/hic/Data/capixaba_HiC_R2.fq.gz"

REAL_FASTA="/home/thiagomafra/projetos/asf/capixaba/montagem/canu_run1/purge_dups_run/nextpolish_run/round2/genome.nextpolish.fasta"

REF="$BASE/references/assembly.fasta"
CHROMSIZES="$BASE/references/assembly.chrom.sizes"
SITEFILE="$JUICER/restriction_sites/${GENOME_ID}_${ENZYME}.txt"

THREEDDNA_DIR="$BASE/3ddna"
LOG_JUICER="$BASE/juicer_canu.log"
LOG_3DDNA="$THREEDDNA_DIR/run_3ddna_canu.log"

########################################
# CHECKS
########################################
echo "[INFO] Checking tools..."
command -v bwa >/dev/null 2>&1 || { echo "[ERRO] bwa não encontrado"; exit 1; }
command -v samtools >/dev/null 2>&1 || { echo "[ERRO] samtools não encontrado"; exit 1; }
command -v python >/dev/null 2>&1 || { echo "[ERRO] python não encontrado"; exit 1; }

[[ -x "$JUICER/CPU/juicer.sh" ]] || { echo "[ERRO] juicer.sh não encontrado em $JUICER/CPU/juicer.sh"; exit 1; }
[[ -x "$THREEDDNA/run-asm-pipeline.sh" ]] || { echo "[ERRO] run-asm-pipeline.sh não encontrado em $THREEDDNA"; exit 1; }

[[ -f "$REAL_FASTA" ]] || { echo "[ERRO] FASTA real não encontrada: $REAL_FASTA"; exit 1; }
[[ -f "$R1" ]] || { echo "[ERRO] read R1 não encontrada: $R1"; exit 1; }
[[ -f "$R2" ]] || { echo "[ERRO] read R2 não encontrada: $R2"; exit 1; }

########################################
# FIX JUICER LAYOUT
########################################
echo "[INFO] Ajustando layout do Juicer..."
mkdir -p "$JUICER/scripts"
ln -sfn "$JUICER/CPU/common" "$JUICER/scripts/common"
mkdir -p "$JUICER/restriction_sites"

########################################
# PREP DIRECTORIES
########################################
echo "[INFO] Preparando diretórios..."
mkdir -p "$BASE"
mkdir -p "$BASE/fastq" "$BASE/references"

# IMPORTANTE:
# não criar splits nem aligned manualmente antes do Juicer
rm -rf "$BASE/splits"
rm -rf "$BASE/aligned"

########################################
# FASTA LINKS
########################################
echo "[INFO] Preparando FASTA..."
rm -f "$BASE/assembly.fasta"
rm -f "$BASE/references/assembly.fasta"

ln -s "$REAL_FASTA" "$BASE/assembly.fasta"
ln -s ../assembly.fasta "$BASE/references/assembly.fasta"

readlink -f "$BASE/assembly.fasta" >/dev/null
readlink -f "$BASE/references/assembly.fasta" >/dev/null

########################################
# INDEX REFERENCE
########################################
echo "[INFO] Indexando referência..."
rm -f "$REF.fai" "$REF.amb" "$REF.ann" "$REF.bwt" "$REF.pac" "$REF.sa"

samtools faidx "$REF"
cut -f1,2 "$REF.fai" > "$CHROMSIZES"
bwa index "$REF"

########################################
# FASTQ LINKS
########################################
echo "[INFO] Linkando FASTQs..."
ln -sfn "$R1" "$BASE/fastq/capixaba_HiC_R1.fastq.gz"
ln -sfn "$R2" "$BASE/fastq/capixaba_HiC_R2.fastq.gz"

########################################
# RESTRICTION SITE FILE
########################################
echo "[INFO] Gerando arquivo de sítios de restrição..."
rm -f "${GENOME_ID}_${ENZYME}.txt"
rm -f "$SITEFILE"

python "$JUICER/misc/generate_site_positions.py" \
  "$ENZYME" "$GENOME_ID" "$REF"

if [[ -f "${GENOME_ID}_${ENZYME}.txt" ]]; then
  mv "${GENOME_ID}_${ENZYME}.txt" "$SITEFILE"
fi

[[ -f "$SITEFILE" ]] || { echo "[ERRO] site file não gerado: $SITEFILE"; exit 1; }

########################################
# JUICER
########################################
echo "[INFO] Rodando Juicer em modo --assembly..."
cd "$BASE"

bash "$JUICER/CPU/juicer.sh" \
  -d "$BASE" \
  -D "$JUICER" \
  -g "$GENOME_ID" \
  -z "$REF" \
  -p "$CHROMSIZES" \
  -y "$SITEFILE" \
  -s "$ENZYME" \
  -t "$THREADS" \
  --assembly \
  > "$LOG_JUICER" 2>&1

echo "[INFO] Juicer finalizado."

[[ -f "$BASE/aligned/merged_nodups.txt" ]] || {
  echo "[ERRO] merged_nodups.txt não encontrado em $BASE/aligned/"
  echo "[INFO] Veja o log: $LOG_JUICER"
  exit 1
}

########################################
# 3D-DNA
########################################
echo "[INFO] Preparando diretório 3ddna limpo..."
rm -rf "$THREEDDNA_DIR"
mkdir -p "$THREEDDNA_DIR"
cd "$THREEDDNA_DIR"

ln -s ../references/assembly.fasta assembly.fasta
ln -s ../aligned/merged_nodups.txt merged_nodups.txt

echo "[INFO] Rodando 3D-DNA..."
bash "$THREEDDNA/run-asm-pipeline.sh" \
  assembly.fasta \
  merged_nodups.txt \
  > "$LOG_3DDNA" 2>&1

echo "[INFO] 3D-DNA finalizado."

########################################
# OUTPUT CHECK
########################################
echo "[INFO] Checando saídas..."
ls -lh \
  "$THREEDDNA_DIR/assembly.final.fasta" \
  "$THREEDDNA_DIR/assembly.FINAL.fasta" \
  "$THREEDDNA_DIR/assembly.final.assembly" \
  "$THREEDDNA_DIR/assembly.final.hic"

echo "[INFO] Concluído com sucesso."
echo "[INFO] Arquivos principais:"
echo "  FASTA final:    $THREEDDNA_DIR/assembly.FINAL.fasta"
echo "  FASTA final 2:  $THREEDDNA_DIR/assembly.final.fasta"
echo "  Assembly:       $THREEDDNA_DIR/assembly.final.assembly"
echo "  HIC:            $THREEDDNA_DIR/assembly.final.hic"
echo "  Log Juicer:     $LOG_JUICER"
echo "  Log 3D-DNA:     $LOG_3DDNA"
