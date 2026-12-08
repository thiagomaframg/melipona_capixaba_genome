#!/usr/bin/env bash
set -euo pipefail

ROOT=~/projetos/asf/capixaba
OUT="$ROOT/assembly_renamed"
ASM_OLD="$ROOT/sintenia/vs_mquadri/mcap_final_sorted.fa"
NEW="$OUT/mcap_final_renamed.fa"

[[ -s "$OUT/rename_map.tsv" ]] || { echo "ERRO: rode uniformiza_nomes.sh antes"; exit 1; }
[[ -s "$NEW.fai" ]] || { echo "ERRO: $NEW.fai ausente"; exit 1; }

# tabela completa: nome antigo, nome novo, tamanho, topologia hifiasm
{
  printf "nome_original\tnome_final\tcomprimento_bp\ttopologia_hifiasm\n"
  awk -F'\t' 'NR==FNR{len[$1]=$2; next}
              {topo = ($1 ~ /c_1$/) ? "circular" : ($1 ~ /l_1$/) ? "linear" : "nao_aplicavel"
               print $1"\t"$2"\t"len[$1]"\t"topo}' \
      "$ASM_OLD.fai" "$OUT/rename_map.tsv"
} > "$OUT/sequence_correspondence.tsv"

echo "== contigs circulares (hifiasm) =="
awk -F'\t' '$4=="circular"' "$OUT/sequence_correspondence.tsv" | column -t

SPAN=$(awk '{s+=$2} END{print s}' "$NEW.fai")
NSEQ=$(wc -l < "$NEW.fai")
NREN=$(($(wc -l < "$OUT/rename_map.tsv")))

cat > "$OUT/README.md" <<MD
# Assembly de *Melipona capixaba* — nomenclatura uniformizada

Gerado em $(date +%Y-%m-%d) a partir de \`mcap_final_sorted.fa\`.

## O que mudou

Os ${NREN} contigs com nomenclatura \`ptg######[lc]_1\` (herdada do hifiasm) foram
renomeados para o padrao \`unplaced_#####\`, ja usado pelos demais contigs nao
posicionados. A numeracao continua a partir do maior \`unplaced_\` preexistente,
em ordem de comprimento decrescente entre os renomeados. Os nove
pseudocromossomos (\`Chr01\`–\`Chr09\`) nao foram alterados.

Nenhuma sequencia foi removida. Correspondencia completa em
\`sequence_correspondence.tsv\`.

- Sequencias: ${NSEQ}
- Span total: ${SPAN} bp

## Contigs circulares

O sufixo \`c\` na nomenclatura original do hifiasm indica contig circular
(\`l\` = linear). Dois contigs eram circulares e foram **mantidos** no assembly
apos verificacao. Como o sufixo se perde na renomeacao, a topologia fica
registrada na coluna \`topologia_hifiasm\` de \`sequence_correspondence.tsv\`.

### Verificacao realizada

Mediana de cobertura HiFi do genoma: 14x.

| contig original | comprimento | GC | cobertura | satelite | genes | conclusao |
|---|---|---|---|---|---|---|
| ptg000831c_1 | 20.035 bp | 32,62% | 10x | 6,6% | 0 | ilha de elementos repetitivos; 99,4% coberto por nove familias do RepeatModeler |
| ptg001783c_1 | 43.970 bp | 28,75% | 12x | 97,4% | 0 | array de McapSat01 (38.127 bp) + McapSat02 (4.544 bp) |

Origem mitocondrial foi testada e **descartada** para ambos, por tres
evidencias independentes: (i) cobertura igual ou inferior a mediana nuclear,
incompativel com mtDNA; (ii) GC nuclear (32,62% e 28,75%) contra 15,97% do
mitogenoma de *M. capixaba*; (iii) alinhamento contra o mitogenoma
(\`minimap2 -x asm20\`) sem hits para ptg000831c_1 e apenas hits espurios para
ptg001783c_1 (7,0–14,4% de identidade, ~2% do contig cada).

Origem bacteriana (simbiontes) tambem e improvavel: ambos os contigs sao
cobertos por familias de repeticao modeladas no proprio genoma de
*M. capixaba*, e nenhum cromossomo bacteriano acompanha os contigs.

A circularizacao e interpretada como artefato de montagem em regioes de
repeticao em tandem, onde unidades indistinguiveis fecham o grafo sobre si
mesmas. As sequencias sao nucleares e foram mantidas.

## Arquivos

| arquivo | conteudo |
|---|---|
| mcap_final_renamed.fa | assembly com nomenclatura uniformizada |
| sequence_correspondence.tsv | nome original, nome final, comprimento, topologia |
| complete.genomic.renamed.gff | anotacao estrutural (EGAPx) |
| Mcapixaba.satellites.renamed.gff | satelites |
| Mcapixaba.interspersed.renamed.gff | repeticoes interspersas |
| rrna.renamed.gff | rRNA (barrnap) |
| satellite_regions.renamed.bed | regioes satelite |
MD

echo; echo "escrito: $OUT/README.md"
echo "escrito: $OUT/sequence_correspondence.tsv"
