#set +u
#conda activate blobtoolkit
#set -u

BAM="$HOME/projetos/asf/capixaba/blobtools/hifi_vs_mcap_final.sorted.bam"
BLOBDIR="$HOME/projetos/asf/capixaba/blobtools/blobdir_capixaba"

samtools index -c -@ 64 "$BAM"

blobtools add \
    --cov "$BAM" \
    --threads 64 \
    "$BLOBDIR"

blobtools view \
    --plot \
    --view blob \
    --out "$HOME/projetos/asf/capixaba/blobtools/" \
    "$BLOBDIR"
