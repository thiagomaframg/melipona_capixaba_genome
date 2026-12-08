#!/usr/bin/env bash
# 04_fix_colors_and_server.sh
# 1) Separa satelites em DUAS tracks: McapSat01 (azul) e McapSat02 (rosa).
# 2) Reescreve config.json com as cores corretas.
# 3) Testa integridade bgzf da referencia e troca serve.sh por servidor com HTTP Range.
# 4) Espia o formato do InterProScan/eggNOG para a integracao funcional (proximo passo).
# Nao toca em arquivos de origem.

set -uo pipefail
PROJ="$HOME/projetos/asf/capixaba"
PORTAL="$PROJ/portal_mcapixaba_final"
JB="$PORTAL/jbrowse"
SAT_SRC="$PROJ/anotacao/repeats/Mcapixaba_repeat_annotation/Mcapixaba.satellites.gff"
EGAPX="$PROJ/anotacao/egapx/out_Mcapixaba_final_egapx_rnaseq"
IPS_TSV="$EGAPX/functional_annotation/interproscan6/Mcapixaba_go_pathways_out/mcap_proteins_longest.faa.tsv"
EGGNOG="$EGAPX/functional_annotation/eggnog_mapper_run/full_eukaryota/Mcapixaba_EGAPx_eggnog_eukaryota.emapper.annotations"
PROT_LONG="$EGAPX/mcap_proteins_longest.faa"
LOG="$PORTAL/04_fix_$(date +%Y%m%d_%H%M%S).log"
log(){ echo -e "$*" | tee -a "$LOG"; }
hr(){  log "------------------------------------------------------------"; }

for t in bgzip tabix sort awk grep zcat python3; do
  command -v "$t" >/dev/null 2>&1 || { echo "FALTA: $t"; exit 1; }
done
[[ -f "$SAT_SRC" ]] || { echo "NAO ENCONTREI: $SAT_SRC"; exit 1; }

# ---------- 1. split McapSat01 / McapSat02 ----------
log "[1] Separando McapSat01 (azul) e McapSat02 (rosa)"
T1=$(mktemp); T2=$(mktemp)
awk -v T1="$T1" -v T2="$T2" 'BEGIN{FS=OFS="\t"}
  /^#/{next} NF<9{next}
  {
    attr=$9
    motif=attr; sub(/.*Target "Motif:/,"",motif); sub(/".*/,"",motif)
    te=attr;    sub(/.*" /,"",te)
    if (motif ~ /^McapSat01/)      { a++; $3="satellite_DNA"; $9="ID=sat01_" a ";Name=" motif ";Target=" motif " " te; print > T1 }
    else if (motif ~ /^McapSat02/) { b++; $3="satellite_DNA"; $9="ID=sat02_" b ";Name=" motif ";Target=" motif " " te; print > T2 }
  }' "$SAT_SRC"
pack(){ local tmp="$1" out="$2" label="$3"
  { echo "##gff-version 3"; sort -k1,1 -k4,4n -k5,5n "$tmp"; } > "${out%.gz}"
  bgzip -f "${out%.gz}"; tabix -f -p gff "$out"
  log "  [$label] $out ($(zcat "$out" | grep -vc '^#') features)"; }
pack "$T1" "$JB/tracks/satellites/Mcapixaba_McapSat01.sorted.gff3.gz" "McapSat01"
pack "$T2" "$JB/tracks/satellites/Mcapixaba_McapSat02.sorted.gff3.gz" "McapSat02"
rm -f "$T1" "$T2"
rm -f "$JB/tracks/satellites/Mcapixaba_McapSat.sorted.gff3.gz"{,.tbi}   # remove a combinada
hr

# ---------- 2. config.json ----------
log "[2] Reescrevendo config.json"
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
      "type": "FeatureTrack", "trackId": "egapx_genes",
      "name": "Genes & ncRNA — EGAPx",
      "assemblyNames": ["Mcapixaba_final"], "category": ["Gene annotation"],
      "adapter": {
        "type": "Gff3TabixAdapter",
        "gffGzLocation": { "uri": "tracks/genes/Mcapixaba_EGAPx_genes.sorted.gff3.gz" },
        "index": { "location": { "uri": "tracks/genes/Mcapixaba_EGAPx_genes.sorted.gff3.gz.tbi" } }
      }
    },
    {
      "type": "FeatureTrack", "trackId": "mcap_sat01",
      "name": "Satellite DNA — McapSat01",
      "assemblyNames": ["Mcapixaba_final"], "category": ["Repeats"],
      "adapter": {
        "type": "Gff3TabixAdapter",
        "gffGzLocation": { "uri": "tracks/satellites/Mcapixaba_McapSat01.sorted.gff3.gz" },
        "index": { "location": { "uri": "tracks/satellites/Mcapixaba_McapSat01.sorted.gff3.gz.tbi" } }
      },
      "displays": [
        { "type": "LinearBasicDisplay", "displayId": "mcap_sat01-lgv",
          "renderer": { "type": "SvgFeatureRenderer", "color1": "#0077BB" } }
      ]
    },
    {
      "type": "FeatureTrack", "trackId": "mcap_sat02",
      "name": "Satellite DNA — McapSat02",
      "assemblyNames": ["Mcapixaba_final"], "category": ["Repeats"],
      "adapter": {
        "type": "Gff3TabixAdapter",
        "gffGzLocation": { "uri": "tracks/satellites/Mcapixaba_McapSat02.sorted.gff3.gz" },
        "index": { "location": { "uri": "tracks/satellites/Mcapixaba_McapSat02.sorted.gff3.gz.tbi" } }
      },
      "displays": [
        { "type": "LinearBasicDisplay", "displayId": "mcap_sat02-lgv",
          "renderer": { "type": "SvgFeatureRenderer", "color1": "#EE3377" } }
      ]
    },
    {
      "type": "FeatureTrack", "trackId": "interspersed_repeats",
      "name": "Interspersed repeats (RepeatModeler families)",
      "assemblyNames": ["Mcapixaba_final"], "category": ["Repeats"],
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
      "type": "FeatureTrack", "trackId": "simple_repeats",
      "name": "Simple / low-complexity repeats",
      "assemblyNames": ["Mcapixaba_final"], "category": ["Repeats"],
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
python3 -m json.tool "$JB/config.json" >/dev/null && log "  config.json valido" || { log "  >>> INVALIDO"; exit 1; }
hr

# ---------- 3. integridade bgzf + servidor com Range ----------
log "[3] Referencia: teste bgzf + servidor com Range"
if bgzip -t "$JB/Mcapixaba_final_genome.fasta.gz" 2>>"$LOG"; then
  log "  bgzf OK -> o erro era o servidor (http.server ignora Range). Corrigido abaixo."
else
  log "  >>> bgzf CORROMPIDO -> regenerar: bgzip -r $JB/Mcapixaba_final_genome.fasta.gz"
fi

cat > "$PORTAL/serve_range.py" <<'PY'
#!/usr/bin/env python3
# Servidor estatico com suporte a HTTP Range (single range) — necessario p/ JBrowse/bgzf.
import http.server, os, re, sys
PORT = int(sys.argv[1]) if len(sys.argv) > 1 else 8088
class H(http.server.SimpleHTTPRequestHandler):
    def send_head(self):
        self._remaining = None
        rng = self.headers.get('Range')
        if not rng:
            return super().send_head()
        m = re.match(r'bytes=(\d+)-(\d*)', rng)
        path = self.translate_path(self.path)
        if not m or not os.path.isfile(path):
            return super().send_head()
        size = os.path.getsize(path)
        start = int(m.group(1)); end = int(m.group(2)) if m.group(2) else size - 1
        if start >= size:
            self.send_error(416); return None
        end = min(end, size - 1)
        f = open(path, 'rb'); f.seek(start)
        self.send_response(206)
        self.send_header('Content-Type', self.guess_type(path))
        self.send_header('Content-Range', f'bytes {start}-{end}/{size}')
        self.send_header('Accept-Ranges', 'bytes')
        self.send_header('Content-Length', str(end - start + 1))
        self.end_headers()
        self._remaining = end - start + 1
        return f
    def copyfile(self, source, outputfile):
        rem = getattr(self, '_remaining', None)
        if rem is None:
            return super().copyfile(source, outputfile)
        while rem > 0:
            chunk = source.read(min(65536, rem))
            if not chunk: break
            outputfile.write(chunk); rem -= len(chunk)
http.server.ThreadingHTTPServer(('', PORT), H).serve_forever()
PY

cat > "$PORTAL/serve.sh" <<SERVE
#!/usr/bin/env bash
cd "$JB" && python3 "$PORTAL/serve_range.py" 8088
SERVE
chmod +x "$PORTAL/serve.sh"
log "  serve.sh agora usa serve_range.py (Range habilitado)."
hr

# ---------- 4. probe: formato InterProScan / eggNOG (para a integracao) ----------
log "[4] PROBE anotacao funcional (para escrever a integracao)"
if [[ -f "$IPS_TSV" ]]; then
  log "  InterProScan tsv: $IPS_TSV"
  log "  n colunas (linha 1): $(awk -F'\t' 'NR==1{print NF; exit}' "$IPS_TSV")"
  log "  3 primeiras linhas:"; head -3 "$IPS_TSV" | sed 's/^/    /' | tee -a "$LOG"
  # IPS query IDs batem com o proteoma longest?
  cut -f1 "$IPS_TSV" | sort -u > /tmp/ips.ids
  grep '^>' "$PROT_LONG" | sed 's/^>//; s/[[:space:]].*//' | sort -u > /tmp/long.ids
  log "  IPS IDs que batem com mcap_proteins_longest: $(comm -12 /tmp/ips.ids /tmp/long.ids | wc -l) (de $(wc -l < /tmp/ips.ids) no IPS)"
else
  log "  >>> IPS tsv nao encontrado em $IPS_TSV"
fi
if [[ -f "$EGGNOG" ]]; then
  log "  eggNOG: confirmando que -P1 (representante) existe no arquivo (all-isoform):"
  grep -v '^#' "$EGGNOG" | cut -f1 | grep -c 'P1$' | sed 's/^/    P1 (aprox representantes): /' | tee -a "$LOG" || true
fi
hr
log "FIM. Reinicie o serve.sh e recarregue o navegador."
log "Log: $LOG"
