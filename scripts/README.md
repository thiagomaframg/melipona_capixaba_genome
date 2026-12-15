# Script index

Scripts are grouped by step. Several folders also hold tests and earlier versions that did not make it into the final
result. Paths point to the project folder on the original server (`~/projetos/asf/capixaba/`); folder and data file
names inside those paths are kept as they exist there.

| Folder | Contents |
|---|---|
| `assembly/size_estimation/` | k-mer histogram and GenomeScope2 |
| `assembly/trim_duplications/` | **final assembly**: read-depth detection, trimming and read check of artificial duplications (01, 02, 04, 11, 12, 14) |
| `final_version/` | **final assembly (v3)**: nuclear FASTA, AGP, repeats, numbers in the manuscript tables, rDNA, telomeres, Merqury and snail plots; some output names are in Portuguese |
| `assembly/hifiasm_run9/` | **final contig version**: purge_dups with a satellite filter (`purge_dups_run_v2/filter_sat_paf.py`) and Merqury |
| `assembly/hic_scaffold/`, `assembly/run_haphic.sh` | Hi-C scaffolding: **HapHiC** (used in the final version); YaHS, ALLHiC and 3D-DNA were tests |
| `synteny/` | synteny-guided curation (`01_*` to `10_*`), rDNA (`11_*`, `13_*`) and synteny figures (`vs_mquadri_genebased/`) |
| `annotation/repeats/` | two-pass RepeatModeler/RepeatMasker, TRF, McapSat02 dimer and origin from transposable elements |
| `annotation/numt/` | sequences of mitochondrial origin in the nuclear genome |
| `comparative/` | McapSat01/02 and the NUMT unit in reads and assemblies of other *Melipona* (public data), and read depth by sequence class (`01_*` to `03_*`) |
| `annotation/egapx/` | EGAPx run and configuration |
| `annotation/functional/` | InterProScan 6 and selection of the longest isoform |
| `annotation/gen_windows_spearman.sh` | gene and satellite density in windows, Spearman correlation |
| `telomeres_rdna/` | telomeric repeats and 5S rDNA units |
| `mitogenome/` | read recruitment, validation, control region, annotation and GenBank |
| `contamination/` | adapter search, BLASTN against `core_nt` and removal of the mitochondrial contig |
| `satellites/` | satellite search in the HiFi reads and comparison with an *M. scutellaris* satellite |
| `quality/` | coverage and BlobToolKit |
| `figures/` | circos, satellite architecture, mitogenome map, NUMT units (also `fig_numt_scutellaris.py`), the cross-species comparison (`fig5_comparison.py`), macrosynteny and functional annotation charts |
| `portal/` | data and genome browser preparation for the portal, sequence renaming and test of circular contigs |

The portal page generators and inventory helpers are not included.
