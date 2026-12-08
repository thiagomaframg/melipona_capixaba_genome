#!/usr/bin/env bash
set -euo pipefail
cd ~/projetos/asf/capixaba/rDNA_5S
command -v mafft >/dev/null || { echo "instale: conda install -c bioconda mafft"; exit 1; }

echo "== posições por cromossomo (cópias completas)"
awk -F'[:\t-]' '{print $1, $2+$5}' 5S_full.bed | sort -k1,1 -k2,2n \
  | awk '{c[$1]=c[$1]" "$2} END{for(k in c) print k":"c[k]}' | sort

mafft --quiet --auto 5S_full_all.fa > 5S_full_aln.fa

python3 - <<'EOF'
from collections import Counter
seqs, name = {}, None
for l in open('5S_full_aln.fa'):
    l = l.strip()
    if l.startswith('>'): name = l[1:]; seqs[name] = ''
    else: seqs[name] += l.upper()
n = len(seqs); L = len(next(iter(seqs.values())))
cons_aln = ''
print(f"== n={n} comprimento_alinhamento={L}")
print("== posições variáveis (posição: contagens)")
for i, col in enumerate(zip(*seqs.values()), 1):
    cnt = Counter(col).most_common()
    cons_aln += cnt[0][0]
    if len(cnt) > 1:
        tie = " <-- EMPATE" if len(cnt) > 1 and cnt[0][1] == cnt[1][1] else ""
        print(f"  {i}: {dict(cnt)}{tie}")
cons = cons_aln.replace('-', '')
print("== diferenças de cada cópia para a consenso")
for k, s in seqs.items():
    d = sum(a != b for a, b in zip(s, cons_aln))
    print(f"  {d}\t{k}")
ident = sum(s.replace('-', '') == cons for s in seqs.values())
print(f"== consenso: {len(cons)} pb | cópias idênticas no genoma: {ident}/{n}")
with open('Mcapixaba_5S_rRNA_consensus.fa', 'w') as f:
    f.write(f">Melipona_capixaba_5S_rRNA majority_consensus n={n} len={len(cons)}\n")
    f.write('\n'.join(cons[j:j+60] for j in range(0, len(cons), 60)) + '\n')
EOF
cat Mcapixaba_5S_rRNA_consensus.fa
