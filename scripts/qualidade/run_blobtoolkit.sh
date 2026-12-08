#!/bin/bash
set -euo pipefail

#set +u
#conda activate blobtoolkit
#set -u

BASE="$HOME/projetos/asf/capixaba/sintenia/vs_mquadri"
ASSEMBLY="$BASE/mcap_final_sorted.fa"
OUTDIR="$HOME/projetos/asf/capixaba/blobtools"
BLOBDIR="$OUTDIR/blobdir_capixaba"
FILTERED="$OUTDIR/blobdir_capixaba_chr_only"

[[ -d "$BLOBDIR" ]] || { echo "ERRO: BlobDir original não encontrado: $BLOBDIR"; exit 1; }

# gera a lista JSON com os 9 IDs de cromossomo diretamente do FASTA
python3 - "$ASSEMBLY" > "$OUTDIR/lista_chr.json" <<'EOF'
import sys, json, re
ids = []
with open(sys.argv[1]) as f:
    for line in f:
        if line.startswith(">"):
            hid = line[1:].strip().split()[0]
            if re.match(r"^Chr\d{2}$", hid):
                ids.append(hid)
json.dump({"identifiers": ids}, sys.stdout)
EOF

echo "IDs incluídos no filtro:"
cat "$OUTDIR/lista_chr.json"
echo

blobtools filter \
    --json "$OUTDIR/lista_chr.json" \
    --fasta "$ASSEMBLY" \
    --output "$FILTERED" \
    "$BLOBDIR"

blobtools view \
    --plot \
    --view snail \
    --out "$OUTDIR/chr_only/" \
    "$FILTERED"

echo "Feito. Verifique snail.png em $OUTDIR/chr_only/"
