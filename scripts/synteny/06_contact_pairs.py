#!/usr/bin/env python3
# 06_contact_pairs.py — v2, no index: scans the whole BAM
import sys, subprocess
from collections import Counter

BAM   = sys.argv[1]
TARGETS = sys.argv[2:]

sz, cnt = {}, Counter()
for l in subprocess.run(["samtools","view","-H",BAM], capture_output=True, text=True).stdout.splitlines():
    if l.startswith("@SQ"):
        d = dict(x.split(":",1) for x in l.split("\t")[1:])
        sz[d["SN"]] = int(d["LN"])

lacking = [c for c in TARGETS if c not in sz]
if lacking:
    sys.exit(f"ERROR: contigs missing from the BAM (names do not match?): {lacking}")

target = set(TARGETS)
p = subprocess.Popen(["samtools","view","-@","8","-F","3852","-q","1",BAM],
                     stdout=subprocess.PIPE, text=True, bufsize=1<<20)
n = 0
for line in p.stdout:
    f = line.split("\t", 8)
    a, b = f[2], f[6]
    if b == "=" or b == "*":
        continue
    if a in target and b in target:
        cnt[tuple(sorted((a, b)))] += 1
    n += 1
    if n % 50_000_000 == 0:
        print(f"  ... {n/1e6:.0f}M lines", file=sys.stderr)

print(f"{'contig A':22s} {'contig B':22s} {'pairs':>9s} {'dens/Mb2':>10s}")
for (a, b), k in sorted(cnt.items(), key=lambda x: -x[1]):
    d = k / ((sz[a]/1e6) * (sz[b]/1e6))
    print(f"{a:22s} {b:22s} {k:9d} {d:10.1f}")
