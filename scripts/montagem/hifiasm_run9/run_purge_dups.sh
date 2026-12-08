#!/usr/bin/env bash
set -euo pipefail

THREADS=64
ASM="Mcap.bp.p_ctg.fa"
READS="/data/reads/asf/capixaba/pacbio/run2/CQ947-S01-001P0001/cell/CQ947-S01-001P0001.ccs.fastq.gz"

OUTDIR="purge_dups_run"
LOGDIR="${OUTDIR}/logs"

die(){ echo "ERRO: $*" >&2; exit 1; }
say(){ echo -e "\n[INFO] $*\n"; }

for exe in minimap2 purge_dups pbcstat calcuts split_fa get_seqs gzip python3; do
  command -v "$exe" >/dev/null 2>&1 || die "'$exe' não encontrado no PATH."
done

[ -s "$ASM" ]   || die "Montagem não encontrada/vazia: $ASM"
[ -s "$READS" ] || die "Reads não encontradas/vazias: $READS"

mkdir -p "$OUTDIR" "$LOGDIR"

say "Workdir: $(pwd)\nOUTDIR: $OUTDIR\nASM: $ASM\nREADS: $READS\nThreads: $THREADS"

# 1) Reads -> assembly em PAF (pbcstat usa PAF!)
say "1/6 Mapear HiFi -> Hifiasm (PAF.gz para pbcstat)"
PAF="${OUTDIR}/hifiasm9.hifi.paf.gz"
minimap2 -t "$THREADS" -x map-hifi "$ASM" "$READS" 2> "${LOGDIR}/minimap2.map-hifi.log" \
  | gzip -c > "$PAF"

# 2) pbcstat + calcuts
say "2/6 Rodar pbcstat + calcuts"
(
  cd "$OUTDIR"
  pbcstat hifiasm9.hifi.paf.gz > "logs/pbcstat.log" 2>&1
  calcuts PB.stat > cutoffs.txt
)
echo "[INFO] Cutoffs:"
cat "${OUTDIR}/cutoffs.txt"

# 3) split assembly
say "3/6 Split da montagem"
split_fa "$ASM" > "${OUTDIR}/assembly.split.fa"

# 4) self-alignment
say "4/6 Self-alignment (asm5)"
minimap2 -t "$THREADS" -x asm5 "${OUTDIR}/assembly.split.fa" "${OUTDIR}/assembly.split.fa" \
  2> "${LOGDIR}/minimap2.asm5.log" | gzip -c > "${OUTDIR}/assembly.self.paf.gz"

# 5) purge_dups
say "5/6 Rodar purge_dups"
purge_dups -2 -T "${OUTDIR}/cutoffs.txt" -c "${OUTDIR}/PB.base.cov" "${OUTDIR}/assembly.self.paf.gz" \
  > "${OUTDIR}/dups.bed" 2> "${LOGDIR}/purge_dups.log"

# 6) get_seqs
say "6/6 Gerar purged.fa + hap.fa"
(
  cd "$OUTDIR"
  get_seqs dups.bed "../${ASM}" > "logs/get_seqs.log" 2>&1
)

say "✅ Finalizado. Principais outputs:"
ls -lh "${OUTDIR}/purged.fa" "${OUTDIR}/hap.fa" "${OUTDIR}/dups.bed" "${OUTDIR}/cutoffs.txt" 2>/dev/null || true

echo
echo "[INFO] Contigs:"
printf "assembly.fasta\t"; grep -c '^>' "${ASM}" || true
printf "purged.fa\t";      grep -c '^>' "${OUTDIR}/purged.fa" || true
printf "hap.fa\t";         grep -c '^>' "${OUTDIR}/hap.fa" || true

echo
echo "[INFO] Total bp:"
python3 - <<'PY'
def size(fa):
    s=0
    with open(fa) as f:
        for l in f:
            if l and l[0] != '>':
                s += len(l.strip())
    return s

for label, path in [
  ("assembly.fasta", "assembly.fasta"),
  ("purged.fa",      "purge_dups_run/purged.fa"),
  ("hap.fa",         "purge_dups_run/hap.fa"),
]:
    try:
        print(f"{label}\t{size(path):,}")
    except FileNotFoundError:
        pass
PY

say "Logs em: ${LOGDIR}"
