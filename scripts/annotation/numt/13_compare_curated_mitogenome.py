#!/usr/bin/env python3
"""Compares the curated mitogenome (and related versions) with the organelle rebuilt from
HiFi reads of the SAME individual (CP743) and with the nuclear family consensi (NUMT).

For each position of the tested molecule, the best HSP (highest bitscore) defines the state
against each reference. "NUMT base" = position where the molecule differs from the organelle and
has the same base as a NUMT consensus.
Includes the test of the stop codon upstream of the annotated ND1 start (integrity of the
remaining CDS: script 14).
Read-only on the original files.
Usage: python3 -I -B scripts/13_compare_curated_mitogenome.py
"""
import re
import subprocess
import tempfile

C = "/home/thiagomafra/projetos/asf/capixaba"
R = f"{C}/anotacao/repeats/Mcapixaba_repeat_annotation"
O = f"{C}/anotacao/repeats/numt_revisao"
S = f"{C}/montagem/pipeasm_run1/pipeasm/results/Assembly/Mitogenome/Solo_Asm"
F = (f"{S}/polimento_hifi_mitogenoma/busca_nd2_reads_hifi/mitofinder_curated_final_mitfi/"
     "Melipona_capixaba_mitogenome_curated_mitfi/"
     "Melipona_capixaba_mitogenome_curated_mitfi_MitoFinder_mitfi_Final_Results")
GB = f"{F}/Melipona_capixaba_mitogenome_curated_final_circular_control_region.gb"
MC = "/home/thiagomafra/projetos/mitogenomas/mitocurator"
OTHERS = {
    "pipeasm/MitoHiFi final_mitogenome": f"{S}/final_mitogenome.fasta",
    "mitocurator apply (11-12)": f"{MC}/mcapixaba_apply_output/08_final_molecule/final_molecule.fasta",
    "mitocurator rbmf_fwd (11-13)": f"{MC}/mcapixaba_rbmf_suggest_fwd_output/08_final_molecule/final_molecule.fasta",
    "NOVOPlasty run15": f"{C}/montagem/mitogenoma/novoplasty_run/run15/Contigs_1_capixaba.fasta",
}
COMP = str.maketrans("ACGTN", "TGCAN")
rc = lambda s: s.translate(COMP)[::-1]


def fasta(path):
    d, k = {}, None
    for l in open(path):
        if l.startswith(">"):
            k = l[1:].split()[0]
            d[k] = []
        else:
            d[k].append(l.strip().upper())
    return {k: "".join(v) for k, v in d.items()}


one = lambda p: next(iter(fasta(p).values()))


def parse_gb(path):
    txt = open(path).read()
    seq = re.sub(r"[^acgtnACGTN]", "", txt.split("\nORIGIN", 1)[1].split("//")[0]).upper()
    feats, cur = [], None
    for l in txt.split("\nORIGIN")[0].split("\n"):
        m = re.match(r"^     (\S+)\s+(\S+)", l)
        if m:
            cur = {"type": m.group(1), "loc": m.group(2)}
            feats.append(cur)
        elif cur is not None:
            q = re.match(r'^\s+/(gene|product|note)="?([^"]*)', l)
            if q:
                cur.setdefault(q.group(1), q.group(2))
    return seq, feats


# genetic code 5 (invertebrate mitochondrial)
BASES = "TCAG"
AA5 = "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG"
CODE = {a + b + c: AA5[16 * i + 4 * j + k] for i, a in enumerate(BASES)
        for j, b in enumerate(BASES) for k, c in enumerate(BASES)}


def align(query, ref, tmp):
    """query position -> (ref base or '-', 0-based ref position)."""
    open(f"{tmp}/q.fa", "w").write(f">q\n{query}\n")
    open(f"{tmp}/r.fa", "w").write(f">r\n{ref}\n")
    out = subprocess.run(
        ["blastn", "-task", "blastn", "-dust", "no", "-soft_masking", "false", "-evalue", "1e-10",
         "-query", f"{tmp}/q.fa", "-subject", f"{tmp}/r.fa",
         "-outfmt", "6 qstart qend sstart send bitscore qseq sseq"],
        capture_output=True, text=True, check=True).stdout.split("\n")
    hsps = sorted((l.split("\t") for l in out if l), key=lambda h: -float(h[4]))
    m = {}
    for h in hsps:
        q, s, step = int(h[0]) - 1, int(h[2]) - 1, 1 if int(h[3]) >= int(h[2]) else -1
        for a, b in zip(h[5], h[6]):
            if a != "-":
                if q not in m:
                    m[q] = (b.upper(), s if b != "-" else None, step)
                q += 1
            if b != "-":
                s += step
    return m


org = one(f"{O}/01_busca/mtDNA_organela_CP743.fa")
orgCQ = one(f"{O}/01_busca/mtDNA_organela_CQ947.fa")
lib = fasta(f"{R}/Mcapixaba.repeatmodeler.consensi.fa.classified")
numts = {k.split("#")[0]: v for k, v in lib.items()
         if k.split("#")[0] in ("rnd-2_family-3", "rnd-3_family-58", "rnd-4_family-1031",
                                "rnd-5_family-301", "rnd-6_family-2")}
mscut = one(f"{C}/montagem/mitogenoma/Mscutellaris_mtDNA.fasta")
cur, feats = parse_gb(GB)
out = []
p = out.append

mols = {"CURATED final (05-05)": cur}
for k, v in OTHERS.items():
    try:
        mols[k] = one(v)
    except FileNotFoundError:
        p(f"(missing file: {v})")
mols["organelle CQ947 (other individual)"] = orgCQ

with tempfile.TemporaryDirectory() as tmp:
    p("molecule\tbp\tbp_aligned_to_organelle\tident_vs_organelle_CP743_%\tdifferences\t"
      "differences_with_NUMT_base\tdifferences_in_NUMT_covered_region\tident_vs_scutellaris_%")
    maps = {}
    for name, seq in mols.items():
        mo = align(seq, org + org, tmp)
        ms = align(seq, mscut + mscut, tmp)
        mn = [align(seq, v, tmp) for v in numts.values()]
        maps[name] = (mo, mn)
        diff = [i for i, (b, _, _) in mo.items() if b != seq[i]]
        cov = [i for i in diff if any(i in x for x in mn)]
        numt_like = [i for i in cov if any(i in x and x[i][0] == seq[i] for x in mn)]
        p(f"{name}\t{len(seq)}\t{len(mo)}\t{100*(1-len(diff)/len(mo)):.2f}\t{len(diff)}\t"
          f"{len(numt_like)}\t{len(cov)}\t"
          f"{100*sum(1 for i,(b,_,_) in ms.items() if b==seq[i])/len(ms):.2f}")

    p("\nCURATED, by gene / region")
    p("feature\tcoordinates\tbp\tident_vs_organelle_%\tident_vs_best_NUMT_%\tdiff_vs_organelle\t"
      "diff_with_NUMT_base")
    mo, mn = maps["CURATED final (05-05)"]
    seen = set()
    for f in feats:
        if f["type"] not in ("CDS", "rRNA", "misc_feature", "D-loop", "rep_origin"):
            continue
        nums = [int(x) for x in re.findall(r"\d+", f["loc"])]
        a, b = min(nums) - 1, max(nums)
        name = f.get("gene") or f.get("product") or f.get("note", f["type"])[:40]
        if (name, a, b) in seen:
            continue
        seen.add((name, a, b))
        pos = [i for i in range(a, b) if i in mo]
        if not pos:
            p(f"{name}\t{f['loc']}\t{b-a}\tno alignment")
            continue
        diff = [i for i in pos if mo[i][0] != cur[i]]
        nl = [i for i in diff if any(i in x and x[i][0] == cur[i] for x in mn)]
        best = 0
        for x in mn:
            q = [i for i in range(a, b) if i in x]
            if len(q) > 0.8 * (b - a):
                best = max(best, 100 * sum(1 for i in q if x[i][0] == cur[i]) / len(q))
        p(f"{name}\t{f['loc']}\t{b-a}\t{100*(1-len(diff)/len(pos)):.2f}\t"
          f"{best:.2f}\t{len(diff)}\t{len(nl)}")

# ND1: the ORF annotated in the curated version starts 16 codons later because of an upstream TAG
p("\nND1 (forward strand of the curated version): open frame upstream of the annotated start (17285)")
mq = [align(cur, o + o, tempfile.mkdtemp()) for o in (org, orgCQ)]
i = 17284
while CODE.get(cur[i - 3:i], "X") != "*":
    i -= 3
pos = i - 1                                      # last base of the stop codon (0-based)
p(f"stop codon in the curated version: positions {i - 2}-{i} = {cur[i - 3:i]}")
p(f"base at position {i}: curated {cur[pos]}; organelle CP743 {mq[0][pos][0]}; organelle CQ947 {mq[1][pos][0]}")
fix = cur[:pos] + mq[0][pos][0] + cur[pos + 1:]
j = i
while CODE.get(fix[j - 3:j], "X") != "*":
    j -= 3
p(f"open reading frame (codons up to 18166): curated {(18166 - i) // 3}; with the organelle base {(18166 - j) // 3}")

txt = "\n".join(out) + "\n"
print(txt)
open(f"{O}/03_tabelas/T29_mitogenoma_curado.tsv", "w").write(txt)
