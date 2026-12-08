#!/usr/bin/env python3
# 07_contato_pontas.py — contatos entre janelas terminais de 1 Mb
import sys, subprocess
from collections import Counter

BAM   = sys.argv[1]
ALVOS = set(sys.argv[2:])
W     = 1_000_000

tam = {}
for l in subprocess.run(["samtools","view","-H",BAM],capture_output=True,text=True).stdout.splitlines():
    if l.startswith("@SQ"):
        d = dict(x.split(":",1) for x in l.split("\t")[1:])
        tam[d["SN"]] = int(d["LN"])

def ponta(c, p):
    L = tam[c]; w = min(W, L//2)
    if p <= w:      return c + ":ini"
    if p >= L - w:  return c + ":fim"
    return None

cnt = Counter()
proc = subprocess.Popen(["samtools","view","-@","8","-F","3852","-q","1",BAM],
                        stdout=subprocess.PIPE, text=True, bufsize=1<<20)
for line in proc.stdout:
    f = line.split("\t", 9)
    if not (int(f[1]) & 64): continue        # so read1, evita contagem dupla
    a, b = f[2], f[6]
    if b in ("=", "*") or a not in ALVOS or b not in ALVOS: continue
    ea, eb = ponta(a, int(f[3])), ponta(b, int(f[7]))
    if ea and eb:
        cnt[tuple(sorted((ea, eb)))] += 1

for (a, b), k in sorted(cnt.items(), key=lambda x: -x[1])[:40]:
    print(f"{a:28s} {b:28s} {k:8d}")
