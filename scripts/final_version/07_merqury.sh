#!/usr/bin/env bash
# Merqury on v3 with the same CQ947 k-mer database used for the original and trimmed versions.
set -eo pipefail
H=/home/thiagomafra/projetos/asf/capixaba
cd $H/versao_final/merqury
ln -sf $H/versao_final/montagem/mcap_final_v3.fa mcap_final_v3.fa
source $HOME/bin/anaconda3/etc/profile.d/conda.sh; conda activate merqury; export OMP_NUM_THREADS=8
nice merqury.sh $H/montagem/hifiasm_run9/CQ947.meryl mcap_final_v3.fa v3 > merqury.log 2>&1
echo FIM
