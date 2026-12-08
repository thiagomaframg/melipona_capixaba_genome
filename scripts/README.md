# Índice dos scripts

Os scripts estão agrupados por etapa. Várias pastas trazem também testes e versões anteriores que não entraram no
resultado final. Os caminhos apontam para `~/projetos/asf/capixaba/` no servidor original.

| Pasta | Conteúdo |
|---|---|
| `montagem/size_estimation/` | histograma de k-mers e GenomeScope2 |
| `montagem/hifiasm_run9/` | **versão final dos contigs**: purge_dups com filtro de satélite (`purge_dups_run_v2/filter_sat_paf.py`) e Merqury |
| `montagem/hic_scaffold/`, `montagem/run_haphic.sh` | scaffolding com Hi-C: **HapHiC** (usado na versão final); YaHS, ALLHiC e 3D-DNA foram testes |
| `sintenia/` | curadoria guiada por sintenia (`01_*` a `10_*`), rDNA (`11_*`, `13_*`) e figuras de sintenia (`vs_mquadri_genebased/`) |
| `anotacao/repeats/` | RepeatModeler/RepeatMasker em duas passagens, TRF, dímero do McapSat02 e origem em elementos transponíveis |
| `anotacao/numt/` | sequências de origem mitocondrial no genoma nuclear |
| `anotacao/egapx/` | execução e configuração do EGAPx |
| `anotacao/funcional/` | InterProScan 6 e escolha da isoforma mais longa |
| `anotacao/gen_windows_spearman.sh` | densidade gênica e satélite em janelas, correlação de Spearman |
| `telomeros_rdna/` | repetições teloméricas e unidades de rDNA 5S |
| `mitogenoma/` | recrutamento de leituras, validação, região controle, anotação e GenBank |
| `contaminacao/` | busca de adaptadores, BLASTN contra o `core_nt` e remoção do contig mitocondrial |
| `satelites/` | busca de satélites nas leituras HiFi e comparação com um satélite de *M. scutellaris* |
| `qualidade/` | cobertura e BlobToolKit |
| `figuras/` | circos, arquitetura dos satélites, mapa do mitogenoma e gráficos da anotação funcional |
| `portal/` | preparo de dados e do navegador do portal, renomeação das sequências e teste de contigs circulares |

Não entraram os geradores das páginas do portal nem os auxiliares de inventário.
