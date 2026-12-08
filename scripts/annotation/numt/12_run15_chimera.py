#!/usr/bin/env python3
"""Shows that the NOVOPlasty run15 assembly is a chimera: in 500 bp windows, the
best identity against the organelle (CQ947), against the consensus of the main nuclear
family (rnd-2_family-3) and against McapSat01.
Usage: python3 -I -B scripts/12_run15_chimera.py
"""
import subprocess
import tempfile

C = "/home/thiagomafra/projetos/asf/capixaba"
R = f"{C}/anotacao/repeats/Mcapixaba_repeat_annotation"
O = f"{C}/anotacao/repeats/numt_revisao"
RUN15 = f"{C}/montagem/mitogenoma/novoplasty_run/run15/Contigs_1_capixaba.fasta"


def fasta(path):
    d, k = {}, None
    for l in open(path):
        if l.startswith(">"):
            k = l[1:].split()[0]
            d[k] = []
        else:
            d[k].append(l.strip().upper())
    return {k: "".join(v) for k, v in d.items()}


run = next(iter(fasta(RUN15).values()))
org = next(iter(fasta(f"{O}/01_busca/mtDNA_organela_CQ947.fa").values()))
numt = next(v for k, v in fasta(f"{R}/Mcapixaba.repeatmodeler.consensi.fa.classified").items()
            if k.startswith("rnd-2_family-3#"))
sat = next(v for k, v in fasta(f"{R}/Mcapixaba.known_satellites.fa").items() if k.startswith("McapSat01"))
refs = {"organelle_CQ947": org + org, "NUMT_rnd-2_family-3": numt, "McapSat01": sat + sat}
rows = []
with tempfile.TemporaryDirectory() as tmp:
    for name, s in refs.items():
        open(f"{tmp}/{name}.fa", "w").write(f">{name}\n{s}\n")
    for i in range(0, len(run), 500):
        w = run[i:i + 500]
        open(f"{tmp}/q.fa", "w").write(f">w\n{w}\n")
        res = []
        for name in refs:
            out = subprocess.run(
                ["blastn", "-task", "blastn", "-dust", "no", "-evalue", "1e-5", "-query", f"{tmp}/q.fa",
                 "-subject", f"{tmp}/{name}.fa", "-outfmt", "6 pident length bitscore"],
                capture_output=True, text=True, check=True).stdout.split("\n")
            hits = [l.split("\t") for l in out if l]
            if hits:
                h = max(hits, key=lambda x: float(x[2]))
                res.append(f"{float(h[0]):.1f} ({h[1]})")
            else:
                res.append("-")
        rows.append((i + 1, i + len(w), *res))
txt = "run15_start\trun15_end\t" + "\t".join(f"ident_{n} (aligned bp)" for n in refs) + "\n"
txt += "".join("\t".join(map(str, r)) + "\n" for r in rows)
print(txt)
open(f"{O}/03_tabelas/T28_run15_quimera.tsv", "w").write(txt)
