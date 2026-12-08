# Caminhos comuns. Tudo é gravado em $D; entradas são somente leitura.
D=/home/thiagomafra/projetos/asf/capixaba/montagem/mitogenoma_organela_CQ947
N=/home/thiagomafra/projetos/asf/capixaba/anotacao/repeats/numt_revisao
ASM=$D/00_entrada/mtDNA_organela_CQ947.fa
READS_CQ=/data/reads/asf/capixaba/pacbio/run2/CQ947-S01-001P0001/cell/CQ947-S01-001P0001.ccs.fastq.gz
REFGB=/home/thiagomafra/projetos/asf/scutellaris/Mscutellaris_mtDNA.gb
REFFA=/home/thiagomafra/projetos/asf/scutellaris/Mscutellaris_mtDNA.fasta
CURADO=/home/thiagomafra/projetos/asf/capixaba/montagem/pipeasm_run1
T=16
PY=/home/thiagomafra/bin/anaconda3/envs/inspector_env/bin/python   # pysam, edlib, numpy, Biopython
CURADO_GB=/home/thiagomafra/projetos/asf/capixaba/montagem/pipeasm_run1/pipeasm/results/Assembly/Mitogenome/Solo_Asm/polimento_hifi_mitogenoma/busca_nd2_reads_hifi/mitofinder_curated_final_mitfi/Melipona_capixaba_mitogenome_curated_mitfi/Melipona_capixaba_mitogenome_curated_mitfi_MitoFinder_mitfi_Final_Results/Melipona_capixaba_mitogenome_curated_final_circular_control_region.gb
