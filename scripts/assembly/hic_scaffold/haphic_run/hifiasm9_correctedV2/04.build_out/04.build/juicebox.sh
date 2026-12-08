#!/bin/bash

ln -s /home/thiagomafra/projetos/asf/capixaba/montagem/hic_scaffold/haphic_run/hifiasm9_correctedV2/contig_corrected.min50000.fa .
samtools faidx contig_corrected.min50000.fa
/home/thiagomafra/bin/HapHiC/scripts/../utils/juicer pre -a -q 1 -o out_JBAT /home/thiagomafra/projetos/asf/capixaba/montagem/hic_scaffold/haphic_run/hifiasm9_correctedV2/HiC.filtered.bam scaffolds.raw.agp contig_corrected.min50000.fa.fai >out_JBAT.log 2>&1
(java -Djava.awt.headless=true -jar -Xmx32G /home/thiagomafra/bin/HapHiC/scripts/../utils/juicer_tools.1.9.9_jcuda.0.8.jar pre out_JBAT.txt out_JBAT.hic.part <(cat out_JBAT.log | grep PRE_C_SIZE | awk '{print $2" "$3}')) && (mv out_JBAT.hic.part out_JBAT.hic)
