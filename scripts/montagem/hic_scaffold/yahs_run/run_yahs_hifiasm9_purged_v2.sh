#!/usr/bin/env bash
set -euo pipefail

##############################################################################
# YaHS Hi-C scaffolding — Melipona capixaba (hifiasm9, purge_dups v2, corrigido)
#
# Melhorias sobre a rodada anterior (yahs_runHifiasm9):
#   0. ASM atualizado para a montagem pós-purge_dups v2 + inspector-correct
#      (small-scale corrigido; os 26 erros estruturais NÃO foram corrigidos —
#      bug conhecido do inspector-correct.py com Flye local assembly — ficam
#      para resolução na curadoria manual)
#   1. Dedup de Hi-C com samblaster (entrada agrupada por nome -> SEM coord-sort)
#   2. Filtro SAM -F 3340 (remove unmapped/mate-unmapped/secondary/dup/supp)
#   3. YaHS com enzima de restrição (-e GATC) e MAPQ explícito (-q 20)
#   4. Dois runs de YaHS para comparação: com vs sem contig error-correction
#   5. Mapa de contato JBAT (.hic) para diagnóstico + curadoria manual no Juicebox
#   6. (OPCIONAL) run extra com Sat02 hard-masked, para comparar
#
# Genoma é repeat-rich (~73%); o Sat01 (~52%) NÃO tem sítio GATC (zona cega ao
# DpnII) e o Sat02 (~21%) tem 1 GATC/monômero (fonte de multimapeamento).
# Por isso: dedup + MAPQ + (opcional) mascarar SOMENTE Sat02. NUNCA mascarar Sat01.
#
# CONSEQUÊNCIA DIRETA: NÃO espere ~9 pseudocromossomos de tamanho semelhante.
# Os braços ricos em Sat01 são invisíveis ao Hi-C -> desequilíbrio de tamanho é
# o resultado ESPERADO, não um artefato de processamento.
##############################################################################

############################# CONFIG #########################################
ASM="/home/thiagomafra/projetos/asf/capixaba/montagem/hifiasm_run9/purge_dups_run_v2/inspector-correct_run/contig_corrected.fa"

OUTDIR="/home/thiagomafra/projetos/asf/capixaba/montagem/hic_scaffold/yahs_run/yahs_run_correctedV2"
PREFIX="mcap_correctedv2"

R1="/data/reads/asf/capixaba/hic/Data/capixaba_HiC_R1.fq.gz"
R2="/data/reads/asf/capixaba/hic/Data/capixaba_HiC_R2.fq.gz"

THREADS=48
MINLEN=50000          # comprimento mínimo de contig mantido no scaffolding
ENZYME="GATC"         # DpnII
MAPQ=30               # filtro de reads do YaHS (default é 10; aqui mais conservador).
                      # Suba p/ 30 se o mapa ainda tiver ruído de multimapeamento de satélite.

# Salva os contigs < MINLEN num FASTA separado, para reanexá-los como 'unplaced'
# APÓS a curadoria (juicer post). Evita perder conteúdo genômico do assembly final.
REATTACH_REMOVED="true"

# juicer_tools jar (Aiden lab) — necessário SÓ para gerar o .hic
JUICER_TOOLS="/home/thiagomafra/bin/juicer_tools.jar"
JUICER_XMX="48G"      # RAM p/ juicer_tools pre; genoma grande -> não deixe baixo

# ---- run opcional com Sat02 hard-masked (comparação) ----
RUN_SAT02_MASKED="false"     # mude para "true" para habilitar
SAT02_FA="/home/thiagomafra/projetos/asf/capixaba/satellites/McapSat02-197.fasta"

CONDA_ENV="yahs"
##############################################################################

log(){ echo "[$(date '+%F %T')] $*"; }

mkdir -p "$OUTDIR"; cd "$OUTDIR"

# ---- conda ----
# set +u ao redor do activate: scripts do conda referenciam vars não-setadas
# (ex.: PS1) e quebram sob 'set -u'.
if command -v conda &>/dev/null; then
  set +u
  eval "$(conda shell.bash hook)"
  conda activate "$CONDA_ENV"
  set -u
else
  echo "ERROR: conda not found in PATH"; exit 1
fi

# ---- checagem de ferramentas obrigatórias ----
for t in bwa-mem2 samtools samblaster yahs seqkit; do
  command -v "$t" &>/dev/null || { echo "ERROR: tool not found: $t"; exit 1; }
done

# ---- checagem de arquivos de entrada (falha cedo, com mensagem clara) ----
for f in "$ASM" "$R1" "$R2"; do
  [[ -f "$f" ]] || { echo "ERROR: input não encontrado: $f"; exit 1; }
done

# opcionais (.hic)
HAVE_JUICER=1
command -v juicer &>/dev/null || { log "WARN: 'juicer' (ferramenta do YaHS) ausente — .hic será pulado"; HAVE_JUICER=0; }
[[ -f "$JUICER_TOOLS" ]] || { log "WARN: juicer_tools.jar não encontrado em $JUICER_TOOLS — .hic será pulado"; HAVE_JUICER=0; }

##############################################################################
# Funções reutilizáveis
##############################################################################

# Mapeia Hi-C -> dedup (samblaster) -> filtra -F 3340 -> BAM agrupado por nome.
# NÃO ordena por coordenada (YaHS pareia reads pelo nome; samblaster exige nome-agrupado).
map_hic(){
  local ref="$1" obam="$2"
  log "Mapping Hi-C -> $(basename "$obam")"
  bwa-mem2 mem -5SP -T0 -t "$THREADS" "$ref" "$R1" "$R2" 2> "${obam%.bam}.bwa.err" \
    | samblaster 2> "${obam%.bam}.samblaster.err" \
    | samtools view -@ 8 -bh -F 3340 -o "$obam"
  samtools quickcheck -v "$obam" || { echo "ERROR: $obam failed quickcheck"; exit 1; }
}

# Roda YaHS num subdiretório próprio. $4 = flags extras (ex.: "--no-contig-ec").
run_yahs(){
  local ref="$1" bam="$2" rdir="$3" extra="${4:-}"
  mkdir -p "$rdir"
  local out="$rdir/${PREFIX}.yahs"
  log "YaHS -> $rdir   (extra='$extra')"
  yahs -e "$ENZYME" -q "$MAPQ" $extra -o "$out" "$ref" "$bam" \
    1> "${out}.log" 2> "${out}.err"
  [[ -s "${out}_scaffolds_final.fa" ]] || { echo "ERROR: YaHS não gerou scaffolds em $rdir (veja ${out}.err)"; exit 1; }
  log "Stats $rdir:"
  seqkit stats -a "${out}_scaffolds_final.fa" | tee "${out}.seqkit_stats.txt"
  # top scaffolds (esperado: ~9 pseudocromossomos; tamanhos DESIGUAIS são o
  # esperado — braços ricos em Sat01 são cegos ao DpnII).
  # NB: escrevemos em arquivo antes do head. 'head' fecharia o pipe cedo e o
  # SIGPIPE no sort/seqkit (exit 141) derrubaria o script sob 'set -o pipefail'.
  seqkit fx2tab -n -l "${out}_scaffolds_final.fa" | sort -k2,2nr > "${out}.all_scaffolds.txt"
  head -n 15 "${out}.all_scaffolds.txt" | tee "${out}.top_scaffolds.txt"
}

# Gera o mapa JBAT (.hic) p/ Juicebox: diagnóstico + curadoria manual.
# Usa o .bin do YaHS + a .agp + o .fai dos contigs (NÃO precisa remapear).
# NB: 'juicer pre' emite a linha PRE_C_SIZE no STDERR -> captura com 2>.
make_jbat(){
  local ref="$1" rdir="$2"
  local out="$rdir/${PREFIX}.yahs"
  if [[ "$HAVE_JUICER" -ne 1 ]]; then log "skip .hic ($rdir)"; return 0; fi
  log "JBAT .hic -> $rdir"
  ( juicer pre -a -o "${out}_JBAT" "${out}.bin" "${out}_scaffolds_final.agp" "${ref}.fai" ) \
      2> "${out}_JBAT.pre.log"
  java -Xmx"$JUICER_XMX" -jar "$JUICER_TOOLS" pre \
      "${out}_JBAT.txt" "${out}_JBAT.hic.part" \
      <(grep PRE_C_SIZE "${out}_JBAT.pre.log" | awk '{print $2" "$3}') \
    && mv "${out}_JBAT.hic.part" "${out}_JBAT.hic"
  log ".hic pronto: ${out}_JBAT.hic"
  log "  -> abra no Juicebox, faça a curadoria, e exporte '${PREFIX}.yahs_JBAT.review.assembly'"
}

##############################################################################
# 1) Filtro de comprimento
#    NOTA: contigs < MINLEN são REMOVIDOS do input de scaffolding (muitos são
#    fragmentos de satélite). Isso limpa o mapa. Com REATTACH_REMOVED=true eles
#    são salvos num FASTA separado para reanexar como 'unplaced' APÓS a curadoria
#    -> nenhum conteúdo genômico é perdido do assembly final.
##############################################################################
REF="${OUTDIR}/${PREFIX}.min${MINLEN}.fa"
REMOVED="${OUTDIR}/${PREFIX}.removed_lt${MINLEN}.fa"
log "Filtrando contigs >= ${MINLEN} bp"
seqkit seq -m "$MINLEN" "$ASM" > "$REF"
if [[ "$REATTACH_REMOVED" == "true" ]]; then
  seqkit seq -M "$((MINLEN-1))" "$ASM" > "$REMOVED"
  log "Contigs < ${MINLEN} bp salvos em: $REMOVED (reanexar como 'unplaced' após juicer post)"
fi
seqkit stats -a "$ASM" "$REF" ${REATTACH_REMOVED:+$([[ "$REATTACH_REMOVED" == "true" ]] && echo "$REMOVED")} \
  | tee "${OUTDIR}/${PREFIX}.input_stats.txt"

##############################################################################
# 2) Index
##############################################################################
log "Indexando FASTA (faidx + bwa-mem2 index)"
samtools faidx "$REF"
bwa-mem2 index "$REF" 2> "${REF}.bwa_index.err"

##############################################################################
# 3) Mapeamento Hi-C (compartilhado pelos dois runs de YaHS)
##############################################################################
BAM="${OUTDIR}/${PREFIX}.hic.bam"
map_hic "$REF" "$BAM"

##############################################################################
# 4) YaHS run A — com contig error-correction (default)
#    Mantido apenas como controle/comparação. Em genoma repeat-rich a EC tende a
#    super-fragmentar contigs bons -> o keeper esperado é o run B (noec).
##############################################################################
run_yahs "$REF" "$BAM" "${OUTDIR}/ec"
make_jbat "$REF" "${OUTDIR}/ec"

##############################################################################
# 5) YaHS run B — SEM contig error-correction (--no-contig-ec)  [KEEPER]
##############################################################################
run_yahs "$REF" "$BAM" "${OUTDIR}/noec" "--no-contig-ec"
make_jbat "$REF" "${OUTDIR}/noec"

##############################################################################
# 6) (OPCIONAL) Run com Sat02 hard-masked
#    Mascara SOMENTE o Sat02 (satélite pequeno cortado pelo DpnII); mapeia na
#    referência mascarada, mas faz o SCAFFOLDING dos contigs NÃO mascarados
#    (mesmas coordenadas/nomes/comprimentos -> BAM é válido nos dois).
#    Sat01 jamais é mascarado (perderia ~52% do genoma sem ganho).
##############################################################################
if [[ "$RUN_SAT02_MASKED" == "true" ]]; then
  for t in RepeatMasker bedtools; do
    command -v "$t" &>/dev/null || { echo "ERROR: need $t for Sat02-masked run"; exit 1; }
  done
  [[ -f "$SAT02_FA" ]] || { echo "ERROR: SAT02_FA não encontrado: $SAT02_FA"; exit 1; }

  log "=== Run opcional: Sat02 hard-masked ==="
  SMDIR="${OUTDIR}/sat02mask"; mkdir -p "$SMDIR/rm"
  RepeatMasker -pa $(( THREADS/4 > 0 ? THREADS/4 : 1 )) -lib "$SAT02_FA" \
    -no_is -nolow -dir "$SMDIR/rm" "$REF"
  awk 'NR>3 && NF>0 {print $5"\t"$6-1"\t"$7}' "$SMDIR/rm/$(basename "$REF").out" \
    | sort -k1,1 -k2,2n | bedtools merge > "$SMDIR/sat02.bed"
  log "Sat02 BED: $(wc -l < "$SMDIR/sat02.bed") intervalos; $(awk '{s+=$3-$2}END{print s}' "$SMDIR/sat02.bed") pb mascarados"

  MASKEDREF="${SMDIR}/$(basename "${REF%.fa}").sat02masked.fa"
  bedtools maskfasta -fi "$REF" -bed "$SMDIR/sat02.bed" -fo "$MASKEDREF"
  samtools faidx "$MASKEDREF"
  bwa-mem2 index "$MASKEDREF" 2> "${MASKEDREF}.bwa_index.err"

  MBAM="${SMDIR}/${PREFIX}.hic.sat02masked.bam"
  map_hic "$MASKEDREF" "$MBAM"

  # scaffold dos contigs NÃO mascarados usando os contatos do mapeamento mascarado
  run_yahs "$REF" "$MBAM" "${SMDIR}/noec" "--no-contig-ec"
  make_jbat "$REF" "${SMDIR}/noec"
fi

##############################################################################
# Resumo
##############################################################################
log "DONE."
echo
echo "Compare os conjuntos de stats. Espere ~9 pseudocromossomos, mas de tamanhos"
echo "DESIGUAIS (Sat01 ~52% é cego ao DpnII -> braços heterocromáticos não ancoram):"
echo "  EC      : ${OUTDIR}/ec/${PREFIX}.yahs.seqkit_stats.txt"
echo "  no-EC   : ${OUTDIR}/noec/${PREFIX}.yahs.seqkit_stats.txt   [keeper esperado]"
[[ "$RUN_SAT02_MASKED" == "true" ]] && echo "  Sat02mask: ${OUTDIR}/sat02mask/noec/${PREFIX}.yahs.seqkit_stats.txt"
echo
echo "Mapas para Juicebox (diagnóstico + curadoria):"
echo "  ${OUTDIR}/ec/${PREFIX}.yahs_JBAT.hic"
echo "  ${OUTDIR}/noec/${PREFIX}.yahs_JBAT.hic"
[[ "$REATTACH_REMOVED" == "true" ]] && echo && echo "Contigs < ${MINLEN} bp guardados p/ reanexar: $REMOVED"
echo
cat <<EOF
### Pós-curadoria (depois de editar no Juicebox e exportar *.review.assembly): ###
#   juicer post -o ${PREFIX}.yahs_JBAT_curated \\
#       ${PREFIX}.yahs_JBAT.review.assembly \\
#       ${PREFIX}.yahs_JBAT.liftover.agp \\
#       ${REF}
#   -> gera o FASTA + AGP curados (9 pseudocromossomos revisados).
#
# Reanexar os contigs curtos como 'unplaced' (se REATTACH_REMOVED=true):
#   cat ${PREFIX}.yahs_JBAT_curated.FA ${REMOVED} > ${PREFIX}.final_with_unplaced.fa
EOF
