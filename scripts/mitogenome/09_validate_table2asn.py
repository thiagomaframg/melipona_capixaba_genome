"""Converts the final GenBank into a feature table (.tbl) and validates it with table2asn (offline).
Usage: 09_validate_table2asn.py annotated.gb assembly.fasta out_dir"""
import shutil
import subprocess
import sys
from pathlib import Path
from Bio import SeqIO

r = SeqIO.read(sys.argv[1], "genbank")
o = Path(sys.argv[3]); o.mkdir(exist_ok=True)
shutil.copy(sys.argv[2], o / "mt.fsa")
with open(o / "mt.tbl", "w") as t:
    print(f">Feature {r.id}", file=t)
    for f in r.features:
        if f.type == "source":
            continue
        parts = f.location.parts
        for i, p in enumerate(parts):
            a, b = int(p.start) + 1, int(p.end)
            if p.strand == -1:
                a, b = b, a
            print(a, b, f.type if i == 0 else "", sep="\t", file=t)
        for k, vs in f.qualifiers.items():
            if k in ("translation",):
                continue
            for v in vs:
                print("", "", "", k, v, sep="\t", file=t)
res = subprocess.run(["table2asn", "-i", str(o / "mt.fsa"), "-f", str(o / "mt.tbl"), "-o", str(o / "mt.sqn"),
                      "-V", "vb", "-Z", "-j", "[organism=Melipona capixaba] [location=mitochondrion] [mgcode=5] [topology=circular]"],
                     capture_output=True, text=True)
print(res.stdout, res.stderr)
for p in sorted(o.glob("mt*")):
    if p.suffix in (".val", ".dr", ".stats"):
        print("=====", p.name); print(p.read_text()[:4000])
