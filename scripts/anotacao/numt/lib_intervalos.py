"""Operações simples com intervalos (0-based, semiabertos) agrupados por sequência.

Formato: dict {seq: [(inicio, fim), ...]}, sempre ordenado e sem sobreposição
depois de passar por merge().
"""
from collections import defaultdict

# famílias "Unknown" do RepeatModeler com >=50% da pegada similar ao mtDNA (T05)
MITO5 = ["rnd-2_family-3", "rnd-3_family-58", "rnd-4_family-1031",
         "rnd-5_family-301", "rnd-6_family-2"]
MITO_FAMS = MITO5 + ["rnd-6_family-332", "rnd-5_family-292"]


def merge(d, gap=0):
    out = {}
    for c, iv in d.items():
        res = []
        for s, e in sorted(iv):
            if res and s <= res[-1][1] + gap:
                if e > res[-1][1]:
                    res[-1][1] = e
            else:
                res.append([s, e])
        out[c] = [tuple(x) for x in res]
    return out


def total(d):
    return sum(e - s for iv in d.values() for s, e in iv)


def union(*ds):
    u = defaultdict(list)
    for d in ds:
        for c, iv in d.items():
            u[c].extend(iv)
    return merge(u)


def intersect(a, b):
    """a e b já unidos (merge)."""
    out = {}
    for c, x in a.items():
        y = b.get(c)
        if not y:
            continue
        i = j = 0
        res = []
        while i < len(x) and j < len(y):
            s = max(x[i][0], y[j][0])
            e = min(x[i][1], y[j][1])
            if s < e:
                res.append((s, e))
            if x[i][1] < y[j][1]:
                i += 1
            else:
                j += 1
        if res:
            out[c] = res
    return out


def subtract(a, b):
    """a menos b; ambos já unidos."""
    out = {}
    for c, x in a.items():
        y = b.get(c, [])
        j = 0
        res = []
        for s, e in x:
            while j < len(y) and y[j][1] <= s:
                j += 1
            k = j
            cur = s
            while k < len(y) and y[k][0] < e:
                if y[k][0] > cur:
                    res.append((cur, y[k][0]))
                cur = max(cur, y[k][1])
                k += 1
            if cur < e:
                res.append((cur, e))
        if res:
            out[c] = res
    return out


def read_bed(path):
    d = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            d[f[0]].append((int(f[1]), int(f[2])))
    return merge(d)


def write_bed(d, path):
    with open(path, "w") as fh:
        for c in sorted(d):
            for s, e in d[c]:
                fh.write(f"{c}\t{s}\t{e}\n")


def read_rm_out(path):
    """RepeatMasker .out -> lista de (seq, inicio0, fim, familia, classe)."""
    rows = []
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) < 11 or not f[0].isdigit():
                continue
            rows.append((f[4], int(f[5]) - 1, int(f[6]), f[9], f[10]))
    return rows


def group(rows, keep=lambda r: True):
    d = defaultdict(list)
    for r in rows:
        if keep(r):
            d[r[0]].append((r[1], r[2]))
    return merge(d)
