#!/usr/bin/env bash
set -euo pipefail

ROOT=~/projetos/asf/capixaba
OUT="$ROOT/assembly_renamed"
ASM_OLD="$ROOT/sintenia/vs_mquadri/mcap_final_sorted.fa"
NEW="$OUT/mcap_final_renamed.fa"

[[ -s "$OUT/rename_map.tsv" ]] || { echo "ERROR: run standardize_names.sh first"; exit 1; }
[[ -s "$NEW.fai" ]] || { echo "ERROR: $NEW.fai missing"; exit 1; }

# full table: old name, new name, size, hifiasm topology
{
  printf "original_name\tfinal_name\tlength_bp\thifiasm_topology\n"
  awk -F'\t' 'NR==FNR{len[$1]=$2; next}
              {topo = ($1 ~ /c_1$/) ? "circular" : ($1 ~ /l_1$/) ? "linear" : "not_applicable"
               print $1"\t"$2"\t"len[$1]"\t"topo}' \
      "$ASM_OLD.fai" "$OUT/rename_map.tsv"
} > "$OUT/sequence_correspondence.tsv"

echo "== circular contigs (hifiasm) =="
awk -F'\t' '$4=="circular"' "$OUT/sequence_correspondence.tsv" | column -t

SPAN=$(awk '{s+=$2} END{print s}' "$NEW.fai")
NSEQ=$(wc -l < "$NEW.fai")
NREN=$(($(wc -l < "$OUT/rename_map.tsv")))

cat > "$OUT/README.md" <<MD
# *Melipona capixaba* assembly — standardized naming

Generated on $(date +%Y-%m-%d) from \`mcap_final_sorted.fa\`.

## What changed

The ${NREN} contigs named \`ptg######[lc]_1\` (inherited from hifiasm) were
renamed to the \`unplaced_#####\` pattern already used by the other unplaced
contigs. Numbering continues from the highest pre-existing \`unplaced_\`,
in decreasing order of length among the renamed ones. The nine
pseudochromosomes (\`Chr01\`–\`Chr09\`) were not changed.

No sequence was removed. Full correspondence in
\`sequence_correspondence.tsv\`.

- Sequences: ${NSEQ}
- Span total: ${SPAN} bp

## Circular contigs

The \`c\` suffix in the original hifiasm naming marks a circular contig
(\`l\` = linear). Two contigs were circular and were **kept** in the assembly
after verification. Because the suffix is lost on renaming, the topology is
recorded in the \`hifiasm_topology\` column of \`sequence_correspondence.tsv\`.

### Check performed

Median HiFi coverage of the genome: 14x.

| original contig | length | GC | coverage | satellite | genes | conclusion |
|---|---|---|---|---|---|---|
| ptg000831c_1 | 20,035 bp | 32.62% | 10x | 6.6% | 0 | island of repetitive elements; 99.4% covered by nine RepeatModeler families |
| ptg001783c_1 | 43,970 bp | 28.75% | 12x | 97.4% | 0 | McapSat01 array (38,127 bp) + McapSat02 (4,544 bp) |

Mitochondrial origin was tested and **ruled out** for both, by three
independent lines of evidence: (i) coverage equal to or below the nuclear median,
incompatible with mtDNA; (ii) nuclear GC (32.62% and 28.75%) against 15.97% of the
*M. capixaba* mitogenome; (iii) alignment against the mitogenome
(\`minimap2 -x asm20\`) with no hit for ptg000831c_1 and only spurious hits for
ptg001783c_1 (7.0–14.4% identity, ~2% of the contig each).

Bacterial origin (symbionts) is also unlikely: both contigs are
covered by repeat families modelled on the *M. capixaba* genome itself,
and no bacterial chromosome accompanies the contigs.

Circularization is interpreted as an assembly artefact in tandem repeat
regions, where indistinguishable units close the graph onto itself.
The sequences are nuclear and were kept.

## Files

| file | contents |
|---|---|
| mcap_final_renamed.fa | assembly with standardized naming |
| sequence_correspondence.tsv | original name, final name, length, topology |
| complete.genomic.renamed.gff | structural annotation (EGAPx) |
| Mcapixaba.satellites.renamed.gff | satellites |
| Mcapixaba.interspersed.renamed.gff | interspersed repeats |
| rrna.renamed.gff | rRNA (barrnap) |
| satellite_regions.renamed.bed | satellite regions |
MD

echo; echo "written: $OUT/README.md"
echo "written: $OUT/sequence_correspondence.tsv"
