# *Melipona capixaba* genome

Scripts, figures and summary results for the nuclear genome assembly, repeat annotation, gene annotation and mitogenome
of *Melipona capixaba* (Hymenoptera: Apidae: Meliponini), a threatened stingless bee endemic to the Atlantic Forest of
Espírito Santo, Brazil.

**Manuscript (in preparation):** Satellite DNA amplification and embedded mitochondrial sequence shape the large genome of the endangered stingless bee *Melipona capixaba* (Hymenoptera: Apidae)

Thiago Mafra Batista<sup>1&#42;</sup> <a href="https://orcid.org/0000-0002-0755-1206">ORCID</a>, Vander Calmon Tosta<sup>2</sup> <a href="https://orcid.org/0000-0003-3069-5221">ORCID</a>, Rafael Rodrigues Ferrari<sup>3</sup>, Gisele Amaro Teixeira<sup>4</sup> <a href="https://orcid.org/0000-0002-7106-5798">ORCID</a>, Fabrício Rodrigues dos Santos<sup>3</sup> <a href="https://orcid.org/0000-0001-9088-1750">ORCID</a>, Gustavo Ferreira Martins<sup>4</sup> <a href="https://orcid.org/0000-0003-0614-8551">ORCID</a>, Denilce Meneses Lopes<sup>4</sup> <a href="https://orcid.org/0000-0001-7209-4411">ORCID</a>

<sup>1</sup> Ministério da Ciência, Tecnologia e Inovação, Instituto Nacional da Mata Atlântica, Santa Teresa, ES, Brazil<br>
<sup>2</sup> Departamento de Ciências Agrárias e Biológicas, Universidade Federal do Espírito Santo, São Mateus, ES, Brazil<br>
<sup>3</sup> Departamento de Genética, Ecologia e Evolução, ICB, Universidade Federal de Minas Gerais, Belo Horizonte, MG, Brazil<br>
<sup>4</sup> Departamento de Biologia Geral, Universidade Federal de Viçosa, Viçosa, MG, Brazil<br>
<sup>&#42;</sup> Corresponding author

> **Status:** manuscript in preparation; raw reads are not yet public (assembly and annotation are under [Data](#data)). NCBI BioProject: **PRJNA1577892**.
>
> **Project page:** https://thiagomaframg.github.io/melipona_capixaba_genome/

![Melipona capixaba workers at the nest entrance](photos/01_nest_entrance.jpg)

*Workers at the nest entrance. Photo: Thiago Mafra Batista.*

## Photos

| | |
|:---:|:---:|
| ![Workers on the entrance structure](photos/02_guards.jpg)<br>Workers on the entrance structure | ![Entrance structure of the nest](photos/03_entrance_structure.jpg)<br>Entrance structure |
| ![Workers inside the hive](photos/04_inside_hive.jpg)<br>Inside the hive | ![Workers and open pots inside the hive](photos/05_pots.jpg)<br>Inside the hive: workers and pots |

All photos: Thiago Mafra Batista.

## Genome portal

**Portal:** under construction, not online yet.

It will provide gene search, assembly and annotation summaries, a genome browser and downloads. Sequence files are not
listed on this page are in [Downloads](#downloads).

## Downloads

| File | Contents |
|---|---|
| [Mcapixaba_CQ947_v3.genome.fa.gz](https://github.com/thiagomaframg/melipona_capixaba_genome/releases/download/v3-data/Mcapixaba_CQ947_v3.genome.fa.gz) (300 MB) | nuclear assembly v3, 2,083 sequences |
| [genes.gff3.gz](data/annotation/Mcapixaba_CQ947_v3.genes.gff3.gz) | gene annotation |
| [proteins.faa.gz](data/annotation/Mcapixaba_CQ947_v3.proteins.faa.gz) | proteins, all isoforms (15,896) |
| [cds.fna.gz](data/annotation/Mcapixaba_CQ947_v3.cds.fna.gz) | coding sequences |
| [transcripts.fna.gz](data/annotation/Mcapixaba_CQ947_v3.transcripts.fna.gz) | transcripts, including non-coding RNAs |
| [McapSat_consensus.fa](data/satellites/McapSat_consensus.fa) | McapSat01-2523 and McapSat02-197 consensus sequences |
| [McapSat02_dimer_395.fa](data/satellites/McapSat02_dimer_395.fa) | 395 bp higher-order unit of McapSat02 |
| [mitogenome FASTA](data/mitogenome/Mcapixaba_CQ947_mitogenoma_v2.fasta), [GenBank](data/mitogenome/Mcapixaba_CQ947_mitogenoma_v2.gb) | mitogenome, 18,900 bp |

Gene identifiers use the NCBI locus tag prefix `ADDM0X` (for example `ADDM0X_003796`), as in the GenBank submission
(BioProject PRJNA1577892), which is not yet released. The protein identifiers (`gnl|INMA|...`) are provisional
and will be replaced by GenBank accessions. These data belong to a
manuscript in preparation; please contact the corresponding author before using them in publications.

## Genome size

Flow cytometry gives **1.38 pg (about 1.35 Gb)** for the species (Tavares et al. 2010). The assembly (1.36 Gb) is
100.6% of that value.

> Tavares MG, Carvalho CR, Soares FAF (2010) Genome size variation in *Melipona* species (Hymenoptera: Apidae) and
> sub-grouping by their DNA content. *Apidologie* 41: 636–642.
> [doi:10.1051/apido/20010023](https://doi.org/10.1051/apido/20010023)

<img src="figures/genomescope_k21.png" alt="GenomeScope2 profile of the HiFi k-mers" width="520">

*GenomeScope2 model of the HiFi k-mers of isolate CQ947 (k = 21, ploidy 2).*

GenomeScope2 estimates only 979 Mb (heterozygosity 0.31–0.39%). The full k-mer histogram has a long high-multiplicity
tail that the model does not cover, so the difference is attributed to high-copy repeats.

## Assembly

| Metric | Value |
|---|---|
| Total length | 1,357,425,501 bp |
| Pseudochromosomes | 9 (2n = 18), 485.3 Mb (35.7% of the assembly) |
| Sequences (unplaced) | 2,083 (2,074; 872.2 Mb) |
| Contigs | 2,449 |
| Scaffold N50 / L50 | 1.54 Mb / 89 |
| Contig N50 | 1.14 Mb |
| Largest sequence | 70.5 Mb |
| GC | 31.76% |
| BUSCO, genome (hymenoptera_odb12, n = 5,920) | C 99.5% [S 99.1, D 0.4], F 0.0, M 0.4 |
| Merqury QV / k-mer completeness (HiFi, k = 21) | 64.25 / 94.48% |
| Repetitive / satellite-array DNA | 84.04% / 75.24% |

Two corrections were applied after scaffolding. Blocks present twice in the assembly but with the read depth of a single
copy were trimmed (40 cuts, 10.16 Mb; [scripts/assembly/trim_duplications](scripts/assembly/trim_duplications)), and a
25,941 bp mitochondrial contig was removed.

<img src="figures/snail_plot.png" alt="Snail plot of the whole assembly" width="420"> <img src="figures/snail_plot_chromosomes.png" alt="Snail plot of the nine pseudochromosomes" width="420">

*Snail plots of the whole assembly (left) and of the nine pseudochromosomes (right).*

### Chromosome-scale scaffolding and synteny

Hi-C data defined the chromosomal groups. Order and orientation within each pseudochromosome follow the single-copy
BUSCO synteny with the chromosome-level assembly of *M. quadrifasciata*, because the Hi-C signal between contigs is
dominated by contacts shared among satellite arrays. The nine pseudochromosomes correspond one-to-one to the nine
chromosomes of the reference.

![Macrosynteny with Melipona quadrifasciata](figures/macrosynteny.png)

*Gene-based macrosynteny (DIAMOND and jcvi/MCscan) between* M. capixaba *(top) and* M. quadrifasciata *(bottom).*

![Genomic landscape of the nine pseudochromosomes](figures/circos_landscape.png)

*Gene density, McapSat01 and McapSat02 fractions and GC content in 1 Mb windows along the nine pseudochromosomes.*

### Ribosomal DNA and telomeres

- One major 45S rDNA array on Chr02 (1.19 Mb, 72 complete units), collapsed about 4.6-fold according to read depth.
- Two main 5S rDNA clusters, on Chr01 (7 monomers) and Chr03 (11 monomers).
- Terminal (TTAGG)n arrays at both ends of Chr04 and Chr09 and at one end of Chr05, Chr07 and Chr08.

## Repeats

**84.04%** of the assembly is repetitive, mostly two satellite DNA families.

### Method

1. RepeatMasker 4.1.4 (rmblast 2.11.0) with the two main satellite consensus sequences, McapSat01-2523 and
   McapSat02-197, followed by hard-masking.
2. RepeatModeler 2.0.3 (`-LTRStruct`) on the masked genome, and a second RepeatMasker pass with that library.
3. Families built from the gaps inside satellite arrays (at least 90% of their footprint inside arrays) were counted as
   intra-array satellite structure.
4. Seven families that are nuclear copies of mitochondrial DNA (NUMT) were counted separately.

### Composition

| Category | Mb | % of assembly |
|---|---:|---:|
| Satellite array space | 1,021.36 | 75.24 |
| — McapSat01 | 707.85 | 52.15 |
| — McapSat02 | 293.41 | 21.62 |
| — intra-array structure | 20.10 | 1.48 |
| Mitochondrial origin (NUMT) | 46.32 | 3.41 |
| Interspersed repeats | 58.97 | 4.34 |
| — retroelements | 14.08 | 1.04 |
| — DNA transposons | 12.66 | 0.93 |
| — unclassified | 32.14 | 2.37 |
| Simple repeats and low complexity | 13.36 | 0.98 |
| Other (small RNA and similar) | 0.75 | 0.05 |
| **Total repetitive** | **1,140.76** | **84.04** |

Each base is counted once, with priority McapSat01 > McapSat02 > intra-array > NUMT > other classes. Totals by
RepeatMasker class, before and after the two reclassifications, are in
[results/repeats/classes.tsv](results/repeats/classes.tsv).

### Satellite architecture

![Composition and satellite architecture](figures/satellite_architecture.png)

- **McapSat02** is organised as a 395 bp higher-order unit made of two diverged monomers of about 197 bp.
- **McapSat01** has a 2,523 bp unit with two halves of about 1.2 kb (68% identity) and three short segments homologous
  to a Gypsy retroelement.

### Mitochondrial sequence in the nuclear genome

About 46 Mb of the assembly derive from mitochondrial DNA, at roughly 91% identity to the organelle. Most copies are
long units embedded in McapSat01 arrays, and HiFi reads run without interruption from the mitochondrial sequence into
the satellites. Scripts: [scripts/annotation/numt](scripts/annotation/numt).

![Mitochondrion-derived units embedded in McapSat01 arrays](figures/numt_units.png)

*(A) An interval of Chr01 with McapSat01, McapSat02 and composite NUMT units. (B) One unit: an inverted block followed
by a direct block, flanked by McapSat01. (C) Mitogenome of CQ947; bands link each nuclear block to its mitochondrial
region of origin. tRNA genes are omitted from the gene row in B.*

The same composite unit is found in public Oxford Nanopore reads of *M. scutellaris* (SRR31893449), again between
McapSat arrays:

![Mitochondrion-derived units embedded in McapSat arrays of M. scutellaris](figures/numt_units_scutellaris.png)

*(A) Six reads with the unit between McapSat01 and McapSat02 arrays; reads are oriented so that the inverted block
(reverse strand) comes first. (B) Coverage of the M. scutellaris mitogenome (NC_026198.1) by mitochondrial segments
flanked by satellite: reverse-strand segments start at 2.2 kb and forward-strand segments at 7.5 kb, as in M. capixaba.*

### Comparison with other Melipona

McapSat01 and McapSat02 make up 56-59% of the read bases of *M. scutellaris* (also subgenus Michmelia) but less than
0.1% in public data of *M. quadrifasciata*, *M. bicolor* and *M. fasciculata*; the composite NUMT unit shows the same
distribution. Only public data were used.

![McapSat satellites and the NUMT unit across Melipona species](figures/satellites_numt_across_melipona.png)

*(A) Percentage of bases matching McapSat01 and McapSat02 in assemblies (A), Illumina reads (S) and long reads
(L; for M. capixaba, L1 and L2 are HiFi reads of CQ947 and CP743). (B) Reads with the junction between the inverted and
direct NUMT blocks, in 300 Mb of long reads. (C) Percentage of evaluable borders of mitochondrial segments next to
satellite.*

Scripts: [scripts/comparative](scripts/comparative) (`01_satellites_in_reads.py`, `02_numt_long_reads.py`,
`03_depth_by_class.py`) and the figure scripts in [scripts/figures](scripts/figures) (`fig5_comparison.py`,
`fig_numt_scutellaris.py`). They read local copies of the public reads and assemblies (accessions in the manuscript
supplement) and write to a scratch directory set by `WORKDIR`.

Because long reads of the satellite arrays are covered at about 63% of the single-copy depth (14.0x against 22.2x in
HiFi reads of CQ947, the same in arrays anchored next to single-copy sequence and in unanchored ones), the satellite
fraction in reads is lower than in the assembly (75.5%); this is a sampling effect, not redundant haplotypes.

### Caveats

- RepeatModeler consensus sequences were not curated by hand.
- The intra-array and NUMT categories apply to the tables and figures; RepeatMasker output files keep the original class.
- 77% of McapSat01 and 87% of McapSat02 are in unplaced contigs.

## Fluorescence *in situ* hybridization

![FISH with the McapSat01-2523 and McapSat02-197 probes](figures/fish_satellites.png)

*McapSat01-2523 (A–C) and McapSat02-197 (D–F) probes on mitotic chromosomes of* M. capixaba*, with DAPI
counterstaining. Scale bar = 5 µm.*

![FISH controls](figures/fish_controls.png)

*Controls. (A–C) no probe; (D–F) McapSat01-2523; (G–I) McapSat02-197 with a mixture of labelled and unlabelled probes;
(j–l) 18S rDNA.*

## Gene annotation

### Prediction

Genes were predicted with **NCBI EGAPx 0.5.2** (taxid 596970), using paired-end RNA-seq from an adult and a pupa,
protein alignments with miniprot, Gnomon, tRNAscan-SE and cmsearch.

### Gene set

| Feature | Count |
|---|---:|
| Protein-coding genes | 10,280 |
| lncRNA genes | 762 |
| rRNA / tRNA / snRNA / snoRNA genes | 202 / 176 / 167 / 19 |
| Other ncRNA genes | 1 |
| **Total genes** | **11,607** |
| Pseudogenes | 477 |
| mRNAs of protein-coding genes | 15,896 |
| Protein-coding genes with two or more mRNAs | 3,092 |

| Structure of protein-coding genes | Value |
|---|---:|
| Mean / median gene length | 14,966 / 3,668 bp |
| Mean exons per mRNA | 7.8 |
| Mean CDS length per mRNA | 1,745 bp |
| Single-exon genes | 338 |

10,172 protein-coding genes (98.95%) are on the nine pseudochromosomes, and genes are essentially confined to the
non-satellite compartment of the genome (356 Mb, 28.9 genes/Mb). One gene model annotated by EGAPx on Chr06, almost
entirely mitochondrial-derived sequence, was removed from the final gene set.

BUSCO 6.0.0 on the proteins (longest isoform per gene, hymenoptera_odb12, n = 5,920):
**C 99.4% [S 99.0, D 0.4], F 0.2, M 0.5**.

### Functional annotation

| Source | Genes | % of protein-coding |
|---|---:|---:|
| InterProScan 6.0.0, any signature | 10,022 | 97.5 |
| — InterPro entry | 9,179 | 89.3 |
| — Pfam | 8,787 | 85.5 |
| — GO term | 8,218 | 79.9 |
| eggNOG-mapper 2.1.12 (eukaryotes), orthologous group | 9,848 | 95.8 |
| — Pfam | 8,859 | 86.2 |
| — KEGG orthologue | 6,356 | 61.8 |
| — GO term | 6,020 | 58.6 |
| Signal peptide (SignalP 6.0) | 1,235 | 12.0 |
| Transmembrane helix (Phobius) | 2,803 | 27.3 |
| **InterProScan or eggNOG** | **10,125** | **98.5** |

![Functional annotation](figures/functional_overview.png)

<!-- functional-charts -->
#### Charts by database

Click a database to open its chart.

<details>
<summary><b>InterPro</b>: 9,179 genes (89.3%)</summary>

![Most frequent InterPro entries](figures/functional/interpro.png)

Top 20 of 11,871 entries.

</details>

<details>
<summary><b>Pfam (InterProScan)</b>: 8,787 genes (85.5%)</summary>

![Most frequent Pfam domains](figures/functional/pfam.png)

Top 20 of 5,967 domains.

</details>

<details>
<summary><b>GO (InterProScan)</b>: 8,218 genes (79.9%)</summary>

![Most frequent GO terms](figures/functional/go.png)

Top 7 per ontology (BP: biological process; MF: molecular function; CC: cellular component). Root and obsolete terms are left out.

</details>

<details>
<summary><b>KEGG KO</b>: 6,356 genes (61.8%)</summary>

![Most frequent KEGG pathways](figures/functional/kegg.png)

Top 20 pathways, global and overview maps excluded. Disease maps appear because KEGG pathways are shared across organisms.

</details>

<details>
<summary><b>eggNOG</b>: 9,848 genes (95.8%)</summary>

![COG categories (eggNOG)](figures/functional/eggnog_cog.png)

9,066 genes have a COG category; a gene may have more than one.

</details>

<details>
<summary><b>SignalP</b>: 1,235 genes (12.0%)</summary>

![Signal peptide length (SignalP 6.0)](figures/functional/signalp.png)

767 of the 1,235 proteins have no transmembrane helix (Phobius).

</details>

<details>
<summary><b>Transmembrane helix (Phobius)</b>: 2,803 genes (27.3%)</summary>

![Number of transmembrane helices (Phobius)](figures/functional/phobius.png)

Genes with at least one predicted helix.

</details>

**[Open the interactive version](https://thiagomaframg.github.io/melipona_capixaba_genome/functional_annotation.html)**: click a database in panel (a) and its chart appears in panel (b).
<!-- /functional-charts -->

### Caveats

- The EGAPx gene set was not filtered further (for example for transposable-element domains).

## Mitogenome

A circular molecule of **18,900 bp** (isolate CQ947, GC 11.45%) with **13 protein-coding genes, 22 tRNAs, 2 rRNAs**
and an A+T-rich control region of about 4 kb.

![Mitogenome map](figures/mitogenome_map.png)

### Method

1. **Reads.** Because the nuclear genome carries many mitochondrial copies, organellar HiFi reads were selected against
   *M. scutellaris* (KP202303) by aligned fraction (≥ 70%), divergence (≤ 5%) and coverage of `nad2`, a region almost
   absent from the nuclear copies.
2. **Sequence.** Assembled with hifiasm and checked against 881 organellar reads, which indicated no correction in the
   coding region.
3. **Annotation.** MitoFinder, MITOS2, MiTFi, ARWEN and tRNAscan-SE, with boundaries compared with other *Melipona*.
   The `trnL1` / `nad1` boundary was revised by hand, with RNA-seq from the same individual.

### Protein-coding genes

| Gene | Position | Strand | Amino acids | Start / stop |
|---|---|:---:|---:|---|
| `nad2` | 441–1422 | + | 327 | ATA / T |
| `cox1` | 1675–3240 | + | 521 | ATT / TAA |
| `cox2` | 3306–3983 | + | 225 | ATA / TAA |
| `atp8` | 4065–4223 | + | 52 | ATA / TAA |
| `atp6` | 4214–4897 | + | 227 | ATG / TAA |
| `cox3` | 4913–5692 | + | 259 | ATG / TAA |
| `nad3` | 5769–6122 | + | 117 | ATA / TAA |
| `nad5` | 6483–8102 | − | 539 | ATA / TAA |
| `nad4` | 8193–9498 | − | 435 | ATG / T |
| `nad4L` | 9502–9777 | − | 91 | ATA / TAA |
| `nad6` | 9977–10501 | + | 174 | ATG / TAA |
| `cytb` | 10502–11645 | + | 381 | ATG / T |
| `nad1` | 11710–12636 | − | 308 | ATA / TAA |

A stop shown as "T" is completed by polyadenylation. The full table, including tRNAs and rRNAs, is
[genes_v2.tsv](results/mitogenome/genes_v2.tsv).

### Caveats

- **The control region is not resolved.** Its length varies among reads (3.5–6.4 kb for the segment that spans it) and
  no read reproduces the reported sequence, which is one representative variant. Heteroplasmy and sequencing error
  could not be separated.
- `trnL1` and `trnE` are low-scoring predictions, and RNA-seq does not decide the `trnL1` 3′ end.
- rRNA boundaries were inferred from neighbouring genes and homology.

## Contaminant screening

Run on the assembly before the duplicated blocks were trimmed.

**No adaptor and no external contaminant** were found in what could be tested. The only sequence removed was the
mitochondrial contig.

| Step | Input | Result |
|---|---|---|
| VecScreen (UniVec) plus PacBio and Nanopore adaptors | all sequences | 5 short internal vector-like hits, all in microsatellites or poly-A and spanned by HiFi reads |
| BLASTN megablast, `core_nt` (2026-11-21) | 340 Mb left after masking satellites and simple repeats | 99.94% of hit bases in Hymenoptera; no contaminant candidate |
| Review of 132 small non-Hymenoptera regions | read support and repeat content | all spanned by HiFi reads |

**Scope:** satellite DNA and simple repeats were not searched, 591 sequences (68.5 Mb) had too little unmasked sequence
to be tested, and NCBI FCS-adaptor and FCS-GX were not run.

## Data

| Library | Platform | Yield | Use |
|---|---|---|---|
| HiFi, isolate CQ947 | PacBio Revio | 21.37 Gb (read N50 15.1 kb) | nuclear assembly, mitogenome |
| HiFi, isolate CP743 | PacBio Revio | 8.69 Gb (read N50 20.5 kb) | second individual, used in comparisons |
| PCR-free WGS | Illumina NextSeq 2000, 2 × 150 bp | 142.30 Gb | short-read resource |
| Hi-C (DpnII) | Illumina NextSeq 2000, 2 × 150 bp | 74.08 Gb | scaffolding |
| RNA-seq (adult and pupa) | Illumina | | gene annotation |

The data will be available under NCBI BioProject **PRJNA1577892**; run and assembly accessions will be added when the
data are released.

## Workflow

1. hifiasm 0.25.0 on the CQ947 HiFi reads: `--telo-m TTAGG --hg-size 1.35g --hom-cov 21`.
2. purge_dups 1.2.6, ignoring satellite-to-satellite self-alignments; after scaffolding, trimming of blocks present
   twice with single-copy read depth.
3. Inspector 1.3.1, correcting small-scale errors only.
4. Hi-C: BWA-MEM2, samblaster, HapHiC 1.0.7; then synteny-guided curation with *M. quadrifasciata*.
5. Repeats: satellite masking, RepeatModeler 2.0.3, RepeatMasker 4.1.4; TRF; barrnap for rDNA.
6. Genes: EGAPx 0.5.2.
7. Function: InterProScan 6.0.0, eggNOG-mapper 2.1.12, SignalP 6.0, Phobius.
8. Quality: BUSCO 6.0.0, Merqury, Inspector, read mapping, BlobToolKit; contaminant screening with VecScreen and BLAST.

[scripts/README.md](scripts/README.md) lists the scripts by step.

<img src="figures/kmer_copy_number.png" alt="Merqury copy-number spectrum" width="520">

*Merqury copy-number spectrum of the final assembly (k = 21).*

![Hi-C contact map](figures/hic_contact_map.png)

*Hi-C contact map (500 kb bins). The nine pseudochromosomes are at the lower left; the unplaced contigs follow.*

## Limitations

- Only 36% of the assembly is anchored to pseudochromosomes; satellite-only contigs carry no genes for synteny and give
  almost no Hi-C ligation junctions.
- Order and orientation inside the pseudochromosomes come from synteny with *M. quadrifasciata*, so rearrangements
  between the two species could be missed.
- Pseudochromosomes are numbered by assembled length, not by the karyotype.
- Tandem arrays (satellites and rDNA) may be collapsed.
- Contaminant screening could not assess satellite DNA.

## Permits

Both documents refer to the project *Uruçu Capixaba: uma estratégia multidisciplinar para conservar a abelha do Espírito
Santo* and are official records in Portuguese.

| Document | Number | Date | Holder / user |
|---|---|---|---|
| ICMBio/SISBIO authorization for scientific activities | [90541-1](permits/SISBIO_90541-1_redacted.pdf) | issued 25 Sep 2023 | Denilce Meneses Lopes, Universidade Federal de Viçosa |
| SisGen registration of access to genetic heritage (Law 13,123/2015) | [A2DDFCA](permits/SisGen_A2DDFCA.pdf) | registered 13 Sep 2026 | Universidade Federal de Viçosa |

Personal tax numbers (CPF) and the authentication code are blacked out in the SISBIO copy.

## Repository layout

```
scripts/     analysis scripts, grouped by step
data/        annotation, gene sequences, satellite consensus and mitogenome
docs/        interactive functional annotation page
results/     BUSCO summaries, repeat table, mitogenome gene table, functional counts
figures/     figures used on this page
photos/      photos of the species
permits/     collection authorization and genetic heritage registration
```

## Reusing the scripts

They are a record of the analyses run on one shared server, not a packaged pipeline. Paths are hard-coded, some data folder
and file names are in Portuguese, and the software (conda environments, containers, databases) must be installed separately.
Raw reads and the repeat library that some scripts read are not stored here. SignalP and Phobius require their own licences.

## License

The scripts in `scripts/` are released under the [MIT License](LICENSE). The figures, results and text describe a
manuscript in preparation and are not covered by it. The photos in `photos/` are not covered by it either; ask the
author before reusing them.

## Contact

Thiago Mafra Batista ([@thiagomaframg](https://github.com/thiagomaframg))
