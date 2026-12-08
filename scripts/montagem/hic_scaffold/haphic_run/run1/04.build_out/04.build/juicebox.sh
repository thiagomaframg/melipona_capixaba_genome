#!/bin/bash

ln -s /home/thiagomafra/projetos/asf/capixaba/montagem/hifiasm_run9/purge_dups_run_v2/purged_v2.fa .
samtools faidx purged_v2.fa
/home/thiagomafra/bin/HapHiC/scripts/../utils/juicer pre -a -q 1 -o out_JBAT /home/thiagomafra/projetos/asf/capixaba/montagem/hic_scaffold/haphic_run/HiC.filtered.bam scaffolds.raw.agp purged_v2.fa.fai >out_JBAT.log 2>&1
(java -Djava.awt.headless=true -jar -Xmx32G /home/thiagomafra/bin/HapHiC/scripts/../utils/juicer_tools.1.9.9_jcuda.0.8.jar pre out_JBAT.txt out_JBAT.hic.part <(cat out_JBAT.log | grep PRE_C_SIZE | awk '{print $2" "$3}')) && (mv out_JBAT.hic.part out_JBAT.hic)
