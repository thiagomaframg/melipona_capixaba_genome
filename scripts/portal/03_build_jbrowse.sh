#!/usr/bin/env bash
# 03_build_jbrowse.sh
# 1) Rebuilds the satellite track as correct GFF3: separates McapSat01/McapSat02 (coloured)
#    from simple repeats. Removes the malformed track produced by script 01.
# 2) Writes config.json (assembly + 4 tracks) and validates it.
# 3) Downloads the static JBrowse web build (best effort) and creates serve.sh.
# Does not touch source files.

set -uo pipefail
PROJ="$HOME/projetos/asf/capixaba"
PORTAL="$PROJ/portal_mcapixaba_final"
JB="$PORTAL/jbrowse"
SAT_SRC="$PROJ/anotacao/repeats/Mcapixaba_repeat_annotation/Mcapixaba.satellites.gff"
LOG="$PORTAL/03_build_$(date +%Y%m%d_%H%M%S).log"
log(){ echo -e "$*" | tee -a "$LOG"; }
hr(){  log "------------------------------------------------------------"; }

for t in bgzip tabix sort awk grep zcat python3; do
  command -v "$t" >/dev/null 2>&1 || { echo "MISSING: $t"; exit 1; }
done
[[ -f "$SAT_SRC" ]] || { echo "NOT FOUND: $SAT_SRC"; exit 1; }
[[ -f "$JB/Mcapixaba_final_genome.fasta.gz.fai" ]] || { echo "Reference not prepared — run script 01 first."; exit 1; }
mkdir -p "$JB/tracks/satellites" "$JB/tracks/repeats"

# ---------- 1. McapSat satellites (coloured) + simple repeats ----------
log "[1] Satellites: McapSat01/McapSat02 (coloured) + simple repeats"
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
pack "$SATF" "$JB/tracks/satellites/Mcapixaba_McapSat.sorted.gff3.gz"       "McapSat satellites"
pack "$SIMF" "$JB/tracks/repeats/Mcapixaba_simple_repeats.sorted.gff3.gz"   "simple repeats"
rm -f "$SATF" "$SIMF"
# remove the malformed satellite track from script 01, if present
rm -f "$JB/tracks/satellites/Mcapixaba_satellites.sorted.gff3.gz"{,.tbi}
log "  (malformed track from step 01 removed, if present)"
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
python3 -m json.tool "$JB/config.json" > /dev/null && log "  config.json valid" || { log "  >>> config.json INVALID"; exit 1; }
hr

# ---------- 3. static JBrowse app (best-effort) ----------
log "[3] JBrowse web (static build)"
if [[ -f "$JB/index.html" ]]; then
  log "  index.html already present — skipping download."
else
  if command -v curl >/dev/null 2>&1; then
    log "  looking up the latest jbrowse-web release via GitHub API..."
    URL=$(curl -sL https://api.github.com/repos/GMOD/jbrowse-components/releases/latest \
          | grep -oE '"browser_download_url": *"[^"]*jbrowse-web-[^"]*\.zip"' \
          | head -1 | sed 's/.*: *"//; s/"$//')
    if [[ -n "${URL:-}" ]]; then
      log "  downloading: $URL"
      curl -sL -o /tmp/jbrowse-web.zip "$URL" \
        && ( cd "$JB" && unzip -o -q /tmp/jbrowse-web.zip ) \
        && log "  unzipped into $JB" \
        || log "  >>> download/unzip failed — see the manual instructions below"
      # some zips extract into a subdirectory; normalize if index.html is not at the root
      if [[ ! -f "$JB/index.html" ]]; then
        SUB=$(find "$JB" -maxdepth 2 -name index.html 2>/dev/null | head -1)
        [[ -n "$SUB" ]] && cp -r "$(dirname "$SUB")"/* "$JB"/ && log "  index.html moved to the root"
      fi
    else
      log "  >>> could not resolve the release URL."
    fi
  else
    log "  curl not available."
  fi
fi
[[ -f "$JB/index.html" ]] && log "  OK: app ready at $JB/index.html" \
  || log "  MANUAL: download 'jbrowse-web-*.zip' from github.com/GMOD/jbrowse-components/releases and run: unzip -o <zip> -d $JB"
hr

# ---------- 4. serve.sh ----------
cat > "$PORTAL/serve.sh" <<SERVE
#!/usr/bin/env bash
cd "$JB" && python3 -m http.server 8088
SERVE
chmod +x "$PORTAL/serve.sh"
log "[4] serve.sh created."
log ""
log "To view locally:"
log "  no chapolin:   bash $PORTAL/serve.sh"
log "  on your machine: ssh -L 8090:localhost:8088 <user>@<server>"
log "  browser:       http://localhost:8090"
hr
log "DONE. Log: $LOG"
