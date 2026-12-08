#!/usr/bin/env bash
# 03_build_jbrowse.sh
# 1) Refaz a track de satelites em GFF3 correto: separa McapSat01/McapSat02 (colorida)
#    das repeticoes simples. Remove a track malformada gerada pelo 01.
# 2) Escreve config.json (assembly + 4 tracks) e valida.
# 3) Baixa o build estatico do JBrowse web (best-effort) e cria serve.sh.
# Nao toca em arquivos de origem.

set -uo pipefail
PROJ="$HOME/projetos/asf/capixaba"
PORTAL="$PROJ/portal_mcapixaba_final"
JB="$PORTAL/jbrowse"
SAT_SRC="$PROJ/anotacao/repeats/Mcapixaba_repeat_annotation/Mcapixaba.satellites.gff"
LOG="$PORTAL/03_build_$(date +%Y%m%d_%H%M%S).log"
log(){ echo -e "$*" | tee -a "$LOG"; }
hr(){  log "------------------------------------------------------------"; }

for t in bgzip tabix sort awk grep zcat python3; do
  command -v "$t" >/dev/null 2>&1 || { echo "FALTA: $t"; exit 1; }
done
[[ -f "$SAT_SRC" ]] || { echo "NAO ENCONTREI: $SAT_SRC"; exit 1; }
[[ -f "$JB/Mcapixaba_final_genome.fasta.gz.fai" ]] || { echo "Referencia nao preparada — rode o 01 antes."; exit 1; }
mkdir -p "$JB/tracks/satellites" "$JB/tracks/repeats"

# ---------- 1. satelites McapSat (colorida) + repeticoes simples ----------
log "[1] Satelites: McapSat01/McapSat02 (colorida) + repeticoes simples"
SATF=$(mktemp); SIMF=$(mktemp)
awk -v SATF="$SATF" -v SIMF="$SIMF" 'BEGIN{FS=OFS="\t"}
  /^#/{next} NF<9{next}
  {
    attr=$9
    motif=attr; sub(/.*Target "Motif:/,"",motif); sub(/".*/,"",motif)
    te=attr;    sub(/.*" /,"",te)
    if (motif ~ /^McapSat/) { ns++; $3="satellite_DNA";
      $9="ID=sat_" ns ";Name=" motif ";Target=" motif " " te; print > SATF }
    else { nl++;
      $9="ID=simp_" nl ";Name=" motif ";Target=" motif " " te; print > SIMF }
  }' "$SAT_SRC"

pack () {  # temp_unsorted  ->  sorted.gff3.gz + tbi
  local tmp="$1" out="$2" label="$3"
  { echo "##gff-version 3"; sort -k1,1 -k4,4n -k5,5n "$tmp"; } > "${out%.gz}"
  bgzip -f "${out%.gz}"; tabix -f -p gff "$out"
  log "  [$label] $out ($(zcat "$out" | grep -vc '^#') features)"
}
pack "$SATF" "$JB/tracks/satellites/Mcapixaba_McapSat.sorted.gff3.gz"       "satelites McapSat"
pack "$SIMF" "$JB/tracks/repeats/Mcapixaba_simple_repeats.sorted.gff3.gz"   "repeticoes simples"
rm -f "$SATF" "$SIMF"
# remove a track de satelites malformada do 01, se existir
rm -f "$JB/tracks/satellites/Mcapixaba_satellites.sorted.gff3.gz"{,.tbi}
log "  (track malformada do 01 removida, se existia)"
hr

# ---------- 2. config.json ----------
log "[2] config.json"
cat > "$JB/config.json" <<'JSON'
{
  "assemblies": [
    {
      "name": "Mcapixaba_final",
      "displayName": "Melipona capixaba (final assembly)",
      "sequence": {
        "type": "ReferenceSequenceTrack",
        "trackId": "Mcapixaba_final-ref",
        "adapter": {
          "type": "BgzipFastaAdapter",
          "fastaLocation": { "uri": "Mcapixaba_final_genome.fasta.gz" },
          "faiLocation":   { "uri": "Mcapixaba_final_genome.fasta.gz.fai" },
          "gziLocation":   { "uri": "Mcapixaba_final_genome.fasta.gz.gzi" }
        }
      }
    }
  ],
  "tracks": [
    {
      "type": "FeatureTrack",
      "trackId": "egapx_genes",
      "name": "Genes & ncRNA — EGAPx",
      "assemblyNames": ["Mcapixaba_final"],
      "category": ["Gene annotation"],
      "adapter": {
        "type": "Gff3TabixAdapter",
        "gffGzLocation": { "uri": "tracks/genes/Mcapixaba_EGAPx_genes.sorted.gff3.gz" },
        "index": { "location": { "uri": "tracks/genes/Mcapixaba_EGAPx_genes.sorted.gff3.gz.tbi" } }
      }
    },
    {
      "type": "FeatureTrack",
      "trackId": "mcap_satellites",
      "name": "Satellite DNA — McapSat01 / McapSat02",
      "assemblyNames": ["Mcapixaba_final"],
      "category": ["Repeats"],
      "adapter": {
        "type": "Gff3TabixAdapter",
        "gffGzLocation": { "uri": "tracks/satellites/Mcapixaba_McapSat.sorted.gff3.gz" },
        "index": { "location": { "uri": "tracks/satellites/Mcapixaba_McapSat.sorted.gff3.gz.tbi" } }
      },
      "displays": [
        {
          "type": "LinearBasicDisplay",
          "displayId": "mcap_satellites-lgv",
          "renderer": {
            "type": "SvgFeatureRenderer",
            "color1": "jexl:get(feature,'name')=='McapSat01'?'#332288':'#CC6677'"
          }
        }
      ]
    },
    {
      "type": "FeatureTrack",
      "trackId": "interspersed_repeats",
      "name": "Interspersed repeats (RepeatModeler families)",
      "assemblyNames": ["Mcapixaba_final"],
      "category": ["Repeats"],
      "adapter": {
        "type": "Gff3TabixAdapter",
        "gffGzLocation": { "uri": "tracks/repeats/Mcapixaba_interspersed_repeats.sorted.gff3.gz" },
        "index": { "location": { "uri": "tracks/repeats/Mcapixaba_interspersed_repeats.sorted.gff3.gz.tbi" } }
      },
      "displays": [
        { "type": "LinearBasicDisplay", "displayId": "interspersed_repeats-lgv",
          "renderer": { "type": "SvgFeatureRenderer", "color1": "#DDCC77" } }
      ]
    },
    {
      "type": "FeatureTrack",
      "trackId": "simple_repeats",
      "name": "Simple / low-complexity repeats",
      "assemblyNames": ["Mcapixaba_final"],
      "category": ["Repeats"],
      "adapter": {
        "type": "Gff3TabixAdapter",
        "gffGzLocation": { "uri": "tracks/repeats/Mcapixaba_simple_repeats.sorted.gff3.gz" },
        "index": { "location": { "uri": "tracks/repeats/Mcapixaba_simple_repeats.sorted.gff3.gz.tbi" } }
      },
      "displays": [
        { "type": "LinearBasicDisplay", "displayId": "simple_repeats-lgv",
          "renderer": { "type": "SvgFeatureRenderer", "color1": "#BBBBBB" } }
      ]
    }
  ]
}
JSON
python3 -m json.tool "$JB/config.json" > /dev/null && log "  config.json valido" || { log "  >>> config.json INVALIDO"; exit 1; }
hr

# ---------- 3. app estatico do JBrowse (best-effort) ----------
log "[3] JBrowse web (build estatico)"
if [[ -f "$JB/index.html" ]]; then
  log "  index.html ja presente — pulando download."
else
  if command -v curl >/dev/null 2>&1; then
    log "  buscando ultimo release jbrowse-web via GitHub API..."
    URL=$(curl -sL https://api.github.com/repos/GMOD/jbrowse-components/releases/latest \
          | grep -oE '"browser_download_url": *"[^"]*jbrowse-web-[^"]*\.zip"' \
          | head -1 | sed 's/.*: *"//; s/"$//')
    if [[ -n "${URL:-}" ]]; then
      log "  baixando: $URL"
      curl -sL -o /tmp/jbrowse-web.zip "$URL" \
        && ( cd "$JB" && unzip -o -q /tmp/jbrowse-web.zip ) \
        && log "  descompactado em $JB" \
        || log "  >>> falha no download/unzip — ver instrucao manual abaixo"
      # alguns zips extraem num subdir; normaliza se index.html nao ficou na raiz
      if [[ ! -f "$JB/index.html" ]]; then
        SUB=$(find "$JB" -maxdepth 2 -name index.html 2>/dev/null | head -1)
        [[ -n "$SUB" ]] && cp -r "$(dirname "$SUB")"/* "$JB"/ && log "  index.html normalizado para a raiz"
      fi
    else
      log "  >>> nao consegui resolver a URL do release."
    fi
  else
    log "  curl indisponivel."
  fi
fi
[[ -f "$JB/index.html" ]] && log "  OK: app pronto em $JB/index.html" \
  || log "  MANUAL: baixe o zip 'jbrowse-web-*.zip' de github.com/GMOD/jbrowse-components/releases e rode: unzip -o <zip> -d $JB"
hr

# ---------- 4. serve.sh ----------
cat > "$PORTAL/serve.sh" <<SERVE
#!/usr/bin/env bash
cd "$JB" && python3 -m http.server 8088
SERVE
chmod +x "$PORTAL/serve.sh"
log "[4] serve.sh criado."
log ""
log "Para ver localmente:"
log "  no chapolin:   bash $PORTAL/serve.sh"
log "  na sua maquina: ssh -L 8090:localhost:8088 <usuario>@<servidor>"
log "  navegador:     http://localhost:8090"
hr
log "FIM. Log: $LOG"
