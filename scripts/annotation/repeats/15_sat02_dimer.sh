#!/usr/bin/env bash
set -uo pipefail

BASE="$HOME/projetos/asf/capixaba/anotacao/repeats"
RMDIR="${BASE}/Mcapixaba_repeat_annotation"
OUT="${RMDIR}/sat02_dimer_analysis"
mkdir -p "$OUT"

SATOUT="${RMDIR}/Mcapixaba.satellites.out"
GENOME="${RMDIR}/Mcapixaba.fasta"
SAT02="${OUT}/McapSat02-197.fa"

for f in "$SATOUT" "$GENOME"; do
    [[ -s "$f" ]] || { echo "ERROR: missing: $f"; exit 1; }
done
for p in bedtools blastn makeblastdb seqkit; do
    command -v "$p" >/dev/null || { echo "ERROR: $p missing."; exit 1; }
done

seqkit grep -nrp "McapSat02" "${RMDIR}/Mcapixaba.known_satellites.fa" \
  | seqkit seq -i > "$SAT02"

echo "############ 1. Phased 395 bp windows ############"
python3 - "$SATOUT" "${OUT}/windows.bed" <<'PY'
import sys
from collections import defaultdict

rm_out, bed_out = sys.argv[1], sys.argv[2]
hits = defaultdict(list)
with open(rm_out) as fh:
    for i, line in enumerate(fh):
        if i < 3:
            continue
        f = line.split()
        if len(f) < 15 or "McapSat02" not in f[9]:
            continue
        hits[f[4]].append((int(f[5]), int(f[6]), f[8]))

n = 0
with open(bed_out, "w") as out:
    for seqid, hl in hits.items():
        hl.sort()
        for j in range(len(hl) - 1):
            s1, e1, st1 = hl[j]
            s2, e2, st2 = hl[j + 1]
            if st1 != st2:
                continue
            if s2 - s1 != 395:
                continue
            strand = "-" if st1 == "C" else "+"
            out.write(f"{seqid}\t{s1-1}\t{s1-1+395}\tw{n}\t0\t{strand}\n")
            n += 1
print(f"  windows in phase (spacing exactly 395, same strand): {n}")
PY

[[ -s "${OUT}/windows.bed" ]] || { echo "ERROR: no window generated."; exit 1; }

echo
echo "############ 2. Sampling and extraction ############"
shuf -n 20000 --random-source=<(yes) "${OUT}/windows.bed" \
  | sort -k1,1 -k2,2n > "${OUT}/windows.sample.bed"
echo "  sampled: $(wc -l < "${OUT}/windows.sample.bed")"

bedtools getfasta -fi "$GENOME" -bed "${OUT}/windows.sample.bed" -s \
  -fo "${OUT}/units395.fa" 2>/dev/null
echo "  sequences extracted: $(grep -c '^>' "${OUT}/units395.fa")"

echo
echo "############ 3. Consensus, conservation and A vs B alignment ############"
python3 - "${OUT}/units395.fa" "${OUT}" <<'PY'
import sys, os
from collections import Counter

fa, outdir = sys.argv[1], sys.argv[2]

seqs = []
cur = []
for line in open(fa):
    if line.startswith(">"):
        if cur:
            s = "".join(cur).upper()
            if len(s) == 395 and set(s) <= set("ACGTN"):
                seqs.append(s)
        cur = []
    else:
        cur.append(line.strip())
if cur:
    s = "".join(cur).upper()
    if len(s) == 395 and set(s) <= set("ACGTN"):
        seqs.append(s)

print(f"  units used: {len(seqs)}")
if len(seqs) < 100:
    sys.exit("  ERROR: not enough units.")

cons, conserv = [], []
for i in range(395):
    col = Counter(s[i] for s in seqs if s[i] != "N")
    if not col:
        cons.append("N"); conserv.append(0.0); continue
    b, c = col.most_common(1)[0]
    cons.append(b)
    conserv.append(100.0 * c / sum(col.values()))
cons = "".join(cons)

with open(os.path.join(outdir, "consensus395.fa"), "w") as fh:
    fh.write(">McapSat02_dimer_395\n")
    for i in range(0, 395, 60):
        fh.write(cons[i:i+60] + "\n")

with open(os.path.join(outdir, "conservation_by_position.tsv"), "w") as fh:
    fh.write("position\tconsensus_base\tconservation_pct\n")
    for i in range(395):
        fh.write(f"{i+1}\t{cons[i]}\t{conserv[i]:.2f}\n")

print("\n  -- conservation per position (mean over 20 bp windows) --")
for start in range(0, 395, 20):
    seg = conserv[start:start+20]
    bar = "#" * int(sum(seg)/len(seg)/4)
    print(f"    {start+1:>4}-{min(start+20,395):<4} {sum(seg)/len(seg):5.1f}%  {bar}")
print(f"\n  region 338-395 (predicted gap):  {sum(conserv[337:])/len(conserv[337:]):.1f}%")
print(f"  region   1-337 (annotated):       {sum(conserv[:337])/337:.1f}%")

def nw(a, b, match=1, mis=-1, gap=-2):
    n, m = len(a), len(b)
    S = [[0]*(m+1) for _ in range(n+1)]
    P = [[0]*(m+1) for _ in range(n+1)]
    for i in range(1, n+1):
        S[i][0] = i*gap; P[i][0] = 1
    for j in range(1, m+1):
        S[0][j] = j*gap; P[0][j] = 2
    for i in range(1, n+1):
        for j in range(1, m+1):
            d = S[i-1][j-1] + (match if a[i-1] == b[j-1] else mis)
            u = S[i-1][j] + gap
            l = S[i][j-1] + gap
            best = max(d, u, l)
            S[i][j] = best
            P[i][j] = 0 if best == d else (1 if best == u else 2)
    A, B = [], []
    i, j = n, m
    while i > 0 or j > 0:
        p = P[i][j]
        if p == 0:
            A.append(a[i-1]); B.append(b[j-1]); i -= 1; j -= 1
        elif p == 1:
            A.append(a[i-1]); B.append("-"); i -= 1
        else:
            A.append("-"); B.append(b[j-1]); j -= 1
    return "".join(reversed(A)), "".join(reversed(B))

for split in (197, 198):
    hA, hB = cons[:split], cons[split:]
    A, B = nw(hA, hB)
    ident = sum(1 for x, y in zip(A, B) if x == y and x != "-")
    aln = len(A)
    print(f"\n  -- cut at {split}: half A={len(hA)} bp, half B={len(hB)} bp --")
    print(f"     alignment {aln} bp, identity {100.0*ident/aln:.1f}%")

    prof = []
    pa = 0
    for x, y in zip(A, B):
        if x != "-":
            pa += 1
        prof.append((pa, 1 if (x == y and x != "-") else 0))
    print("     identity A vs B per 20 bp window (position in A):")
    for st in range(0, split, 20):
        seg = [m for p, m in prof if st < p <= st+20]
        if not seg:
            continue
        pct = 100.0*sum(seg)/len(seg)
        print(f"       {st+1:>4}-{min(st+20,split):<4} {pct:5.1f}%  {'#'*int(pct/4)}")

    with open(os.path.join(outdir, f"AvsB_split{split}.aln"), "w") as fh:
        for i in range(0, aln, 60):
            fh.write(f"A {i+1:>4} {A[i:i+60]}\n")
            fh.write(f"B {i+1:>4} {B[i:i+60]}\n\n")
PY

echo
echo "############ 4. Self-alignment of the consensus (analogous to McapSat01) ############"
makeblastdb -in "${OUT}/consensus395.fa" -dbtype nucl -out "${OUT}/self_db" >/dev/null 2>&1
blastn -query "${OUT}/consensus395.fa" -db "${OUT}/self_db" \
  -task blastn -dust no -soft_masking false -evalue 10 -word_size 7 \
  -outfmt '6 qstart qend sstart send pident length evalue' 2>/dev/null \
  | awk '$6 < 390 {printf "  q:%-4s-%-4s  s:%-4s-%-4s  %5.1f%%  %s bp  E=%s\n",$1,$2,$3,$4,$5,$6,$7}'
[[ $(blastn -query "${OUT}/consensus395.fa" -db "${OUT}/self_db" -task blastn -dust no \
     -soft_masking false -evalue 10 -word_size 7 -outfmt '6 length' 2>/dev/null \
     | awk '$1<390' | wc -l) -eq 0 ]] && echo "  no internal hit (expected if divergence is high)"

echo
echo "############ 5. Each half vs the McapSat02-197 consensus ############"
makeblastdb -in "$SAT02" -dbtype nucl -out "${OUT}/mono_db" >/dev/null 2>&1
blastn -query "${OUT}/consensus395.fa" -db "${OUT}/mono_db" \
  -task blastn -dust no -soft_masking false -evalue 10 -word_size 7 \
  -outfmt '6 qstart qend sstart send pident length evalue' 2>/dev/null \
  | sort -k7,7g \
  | awk '{printf "  q:%-4s-%-4s  monomer:%-4s-%-4s  %5.1f%%  %s bp  E=%s\n",$1,$2,$3,$4,$5,$6,$7}'

echo
echo "Outputs in: ${OUT}"
