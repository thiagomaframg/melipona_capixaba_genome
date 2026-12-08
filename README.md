# *Melipona capixaba* genome

Scripts, figures and summary results for the nuclear genome assembly, repeat annotation, gene annotation and mitogenome
of *Melipona capixaba* (Hymenoptera: Apidae: Meliponini), a threatened stingless bee endemic to the Atlantic Forest of
Espírito Santo, Brazil.

> **Status:** manuscript in preparation; sequence data are not yet public.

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
stored in this repository.

## Genome size

Flow cytometry gives **1.38 pg (about 1.35 Gb)** for the species (Tavares et al. 2010). The assembly (1.37 Gb) is
about 101% of that value.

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
| Total length | 1,367,582,448 bp |
| Pseudochromosomes | 9 (2n = 18), 494.3 Mb (36.1% of the assembly) |
| Sequences (unplaced) | 2,083 (2,074; 873.3 Mb) |
| Contigs | 2,450 |
| Scaffold N50 / L50 | 1.56 Mb / 86 |
| Contig N50 | 1.15 Mb |
| Largest sequence | 71.6 Mb |
| GC | 31.82% |
| BUSCO, genome (hymenoptera_odb12, n = 5,920) | C 99.6% [S 95.8, D 3.8], F 0.0, M 0.4 |
| Merqury QV / k-mer completeness (HiFi, k = 18) | 65.4 / 95.7% |
| Merqury QV / k-mer completeness (HiFi, k = 21, contigs before scaffolding) | 64.2 / 94.6% |
| CRAQ R-AQI / S-AQI | 91.8 / 99.7 |
| Repetitive / satellite DNA | 83.54% / 74.69% |

A 25,941 bp contig that was the mitochondrial genome was removed from the nuclear assembly. BUSCO, CRAQ and the figures
were produced before the removal; the contig carries no gene or BUSCO.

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

- One major 45S rDNA array on Chr02 (1.19 Mb, 73 complete units), collapsed about 4.6-fold according to read depth.
- Two main 5S rDNA clusters, on Chr01 (7 monomers) and Chr03 (11 monomers).
- Terminal (TTAGG)n arrays at both ends of Chr04 and Chr09 and at one end of Chr05, Chr07 and Chr08.

## Repeats

**83.54%** of the assembly is repetitive, mostly two satellite DNA families.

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
| Satellite array space | 1,021.43 | 74.69 |
| — McapSat01 | 707.92 | 51.76 |
| — McapSat02 | 293.48 | 21.46 |
| — intra-array structure | 20.10 | 1.47 |
| Mitochondrial origin (NUMT) | 46.38 | 3.39 |
| Interspersed repeats | 60.40 | 4.42 |
| — retroelements | 14.01 | 1.02 |
| — DNA transposons | 12.58 | 0.92 |
| — unclassified | 33.80 | 2.47 |
| Simple repeats and low complexity | 15.15 | 1.11 |
| **Total repetitive** | **1,142.45** | **83.54** |

The categories overlap slightly (about 0.9 Mb), so they add up to a little more than the total. Totals by RepeatMasker
class, before and after those two reclassifications, are in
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

### Caveats

- RepeatModeler consensus sequences were not curated by hand.
- The intra-array and NUMT categories apply to the tables and figures; RepeatMasker output files keep the original class.
- 77% of McapSat01 and 87% of McapSat02 are in unplaced contigs.

## Gene annotation

### Prediction

Genes were predicted with **NCBI EGAPx 0.5.2** (taxid 596970), using paired-end RNA-seq from an adult and a pupa,
protein alignments with miniprot, Gnomon, tRNAscan-SE and cmsearch.

### Gene set

| Feature | Count |
|---|---:|
| Protein-coding genes | 10,593 |
| lncRNA genes | 757 |
| rRNA / tRNA / snRNA / snoRNA genes | 202 / 185 / 164 / 23 |
| Other ncRNA genes | 1 |
| **Total genes** | **11,925** |
| Pseudogenes | 488 |
| mRNAs of protein-coding genes | 16,371 |
| Protein-coding genes with two or more mRNAs | 3,188 |

| Structure of protein-coding genes | Value |
|---|---:|
| Mean / median gene length | 15,021 / 3,678 bp |
| Mean exons per mRNA | 7.8 |
| Mean CDS length per mRNA | 1,743 bp |
| Single-exon genes | 350 |

10,445 protein-coding genes (98.6%) are on the nine pseudochromosomes, and genes are essentially confined to the
non-satellite compartment of the genome (366 Mb, 28.9 genes/Mb).

BUSCO 6.0.0 on the proteins (longest isoform per gene, hymenoptera_odb12, n = 5,920):
**C 99.3% [S 95.6, D 3.7], F 0.2, M 0.5**.

### Functional annotation

| Source | Genes | % of protein-coding |
|---|---:|---:|
| InterProScan 6.0.0, any signature | 10,336 | 97.6 |
| — InterPro entry | 9,466 | 89.4 |
| — Pfam | 9,073 | 85.7 |
| — GO term | 8,488 | 80.1 |
| eggNOG-mapper 2.1.12 (eukaryotes), orthologous group | 10,158 | 95.9 |
| — Pfam | 9,141 | 86.3 |
| — KEGG orthologue | 6,575 | 62.1 |
| — GO term | 6,220 | 58.7 |
| Signal peptide (SignalP 6.0) | 1,270 | 12.0 |
| Transmembrane helix (Phobius) | 2,875 | 27.1 |
| **InterProScan or eggNOG** | **10,442** | **98.6** |

![Functional annotation](figures/functional_overview.png)

*In this figure the Pfam, KEGG and GO bars come from eggNOG-mapper.*

<!-- functional-charts -->
#### Charts by database

Click a database to open its chart.

<details>
<summary><b>InterPro</b>: 9,466 genes (89.4%)</summary>

![Most frequent InterPro entries](figures/functional/interpro.png)

Top 20 of 11,873 entries.

</details>

<details>
<summary><b>Pfam (InterProScan)</b>: 9,073 genes (85.7%)</summary>

![Most frequent Pfam domains](figures/functional/pfam.png)

Top 20 of 5,968 domains.

</details>

<details>
<summary><b>GO (InterProScan)</b>: 8,488 genes (80.1%)</summary>

![Most frequent GO terms](figures/functional/go.png)

Top 7 per ontology (BP: biological process; MF: molecular function; CC: cellular component). Root and obsolete terms are left out.

</details>

<details>
<summary><b>KEGG KO</b>: 6,575 genes (62.1%)</summary>

![Most frequent KEGG pathways](figures/functional/kegg.png)

Top 20 pathways, global and overview maps excluded. Disease maps appear because KEGG pathways are shared across organisms.

</details>

<details>
<summary><b>eggNOG</b>: 10,158 genes (95.9%)</summary>

![COG categories (eggNOG)](figures/functional/eggnog_cog.png)

9,354 genes have a COG category; a gene may have more than one.

</details>

<details>
<summary><b>SignalP</b>: 1,270 genes (12.0%)</summary>

![Signal peptide length (SignalP 6.0)](figures/functional/signalp.png)

792 of the 1,270 proteins have no transmembrane helix (Phobius).

</details>

<details>
<summary><b>Transmembrane helix (Phobius)</b>: 2,875 genes (27.1%)</summary>

![Number of transmembrane helices (Phobius)](figures/functional/phobius.png)

Genes with at least one predicted helix.

</details>

**[Open the interactive version](https://thiagomaframg.github.io/melipona_capixaba_genome/functional_annotation.html)**: click a database in panel (a) and its chart appears in panel (b).
<!-- /functional-charts -->

### Caveats

- The EGAPx gene set was not filtered further (for example for transposable-element domains).
- One gene on Chr06 is almost entirely mitochondrial-derived sequence.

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

NCBI accessions will be added when the data are released.

## Workflow

1. hifiasm 0.25.0 on the CQ947 HiFi reads: `--telo-m TTAGG --hg-size 1.35g --hom-cov 21`.
2. purge_dups 1.2.6, ignoring satellite-to-satellite self-alignments.
3. Inspector 1.3.1, correcting small-scale errors only.
4. Hi-C: BWA-MEM2, samblaster, HapHiC 1.0.7; then synteny-guided curation with *M. quadrifasciata*.
5. Repeats: satellite masking, RepeatModeler 2.0.3, RepeatMasker 4.1.4; TRF; barrnap for rDNA.
6. Genes: EGAPx 0.5.2.
7. Function: InterProScan 6.0.0, eggNOG-mapper 2.1.12, SignalP 6.0, Phobius.
8. Quality: BUSCO 6.0.0, Merqury, CRAQ, read mapping, BlobToolKit; contaminant screening with VecScreen and BLAST.

[scripts/README.md](scripts/README.md) lists the scripts by step.

<img src="figures/kmer_copy_number.png" alt="Merqury copy-number spectrum" width="520">

*Merqury copy-number spectrum of the purged contigs (k = 21).*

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
docs/        interactive functional annotation page
results/     BUSCO summaries, repeat table, mitogenome gene table, functional counts
figures/     figures used on this page
photos/      photos of the species
permits/     collection authorization and genetic heritage registration
```

## Reusing the scripts

They are a record of the analyses run on one shared server, not a packaged pipeline. Paths are hard-coded, some data folder
and file names are in Portuguese, and the software (conda environments, containers, databases) must be installed separately.
Sequence files, including the satellite consensus sequences and the repeat library that some scripts read, are not
stored here. SignalP and Phobius require their own licences.

## License

The scripts in `scripts/` are released under the [MIT License](LICENSE). The figures, results and text describe a
manuscript in preparation and are not covered by it. The photos in `photos/` are not covered by it either; ask the
author before reusing them.

## Contact

Thiago Mafra Batista ([@thiagomaframg](https://github.com/thiagomaframg))
