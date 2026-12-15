#!/usr/bin/env python3
"""Fraction of McapSat01-2523 and McapSat02-197 in reads and assemblies of Melipona, using only public data for the other
species. M. capixaba is the calibrator (PCR-free CP743 and HiFi of CQ947 and CP743).

Illumina reads: the first 1 M R1 reads of each library (100 bp). Long reads: the first ~300 Mb (>= 1 kb).
blastn -task blastn (E <= 1e-5, no DUST) against each consensus concatenated in tandem (so that reads crossing the
monomer boundary align) and against a shuffled control; HSPs with >= 65% identity and >= 50 bp; fraction = covered bases
(merged intervals) / total bases.
Usage: set WORKDIR (scratch space) and run python3 -I -B 01_satellites_in_reads.py
Output: 08_satelites_leituras/satelites.tsv (column names kept as in the analysis)
"""
import collections, os, random, subprocess, time
O = "/home/thiagomafra/projetos/asf/capixaba/anotacao/repeats/numt_revisao"
OUT = f"{O}/08_satelites_leituras"
TMP = os.environ.get("WORKDIR", "/tmp/satleit")
os.makedirs(OUT, exist_ok=True); os.makedirs(TMP, exist_ok=True)
CONS = "/home/thiagomafra/projetos/asf/capixaba/melipona_capixaba_genome/data/satellites/McapSat_consensus.fa"
G = "/home/thiagomafra/projetos/asf/encontro_abelhas/genomas_meliponini"
ENA = "https://ftp.sra.ebi.ac.uk/vol1/fastq"
ILL = {
 "capixaba": "/data/reads/asf/capixaba/illumina/pcr-free/capixaba_pcrfree_good_R1.fq",
 "scutellaris": f"{ENA}/SRR156/021/SRR15677621/SRR15677621_1.fastq.gz",
 "quadrifasciata": f"{ENA}/SRR194/005/SRR1945415/SRR1945415_1.fastq.gz",
 "bicolor": f"{ENA}/SRR150/043/SRR15068743/SRR15068743_1.fastq.gz",
 "fasciculata": f"{ENA}/SRR230/062/SRR23032962/SRR23032962_1.fastq.gz",
}
LONG = {
 "capixaba_CQ947": ("HiFi CQ947", "/data/reads/asf/capixaba/pacbio/run2/CQ947-S01-001P0001/cell/CQ947-S01-001P0001.ccs.fastq.gz"),
 "capixaba_CP743": ("HiFi CP743", "/data/reads/asf/capixaba/pacbio/CP743-001P0001/cell/hifi_capixaba_trimmed.fastq.gz"),
 "scutellaris": ("ONT SRR31893449", f"{ENA}/SRR318/049/SRR31893449/SRR31893449_1.fastq.gz"),
 "quadrifasciata": ("ONT SRR31893453", f"{ENA}/SRR318/053/SRR31893453/SRR31893453_1.fastq.gz"),
 "bicolor": ("PacBio Sequel SRR11826732", f"{ENA}/SRR118/032/SRR11826732/SRR11826732_subreads.fastq.gz"),
}
ASM = {
 "capixaba": "/home/thiagomafra/projetos/asf/capixaba/versao_final/montagem/mcap_final_v3.fa",
 "scutellaris": f"{G}/M.scutellaris.fasta", "quadrifasciata": f"{G}/M.quadrifasciata.fasta",
 "bicolor": f"{G}/M.bicolor.fasta",   # public assemblies, downloaded beforehand
}

def sh(c): subprocess.run(c, shell=True, check=True, executable="/bin/bash")
def fasta(path):
    name, s = None, []
    for l in open(path):
        if l[0] == ">":
            if name: yield name, "".join(s)
            name, s = l[1:].split()[0], []
        else: s.append(l.strip().upper())
    if name: yield name, "".join(s)

def database():
    rng = random.Random(42)
    with open(f"{TMP}/db.fa", "w") as fh:
        for name, seq in fasta(CONS):
            fam = "Sat01" if "Sat01" in name else "Sat02"
            n = 2 if len(seq) > 1000 else 4
            shuf = list(seq); rng.shuffle(shuf)
            fh.write(f">{fam}\n{seq * n}\n>{fam}_shuf\n{''.join(shuf) * n}\n")
    sh(f"makeblastdb -in {TMP}/db.fa -dbtype nucl -out {TMP}/db -logfile {TMP}/mk.log")

def baixa(url, out, mb):
    """First `mb` MB of a .fastq.gz, in 10-MB blocks with retries (ENA drops and refuses connections)."""
    block = 10 * 1024 * 1024
    while (os.path.getsize(out) if os.path.exists(out) else 0) < mb * 1024 * 1024:
        ini = os.path.getsize(out) if os.path.exists(out) else 0
        for attempt in range(60):
            r = subprocess.run(["curl", "-sSf", "--max-time", "600", "-r", f"{ini}-{ini + block - 1}", "-o", out + ".block", url])
            if r.returncode == 0: break
            if r.returncode == 22 and ini: return   # end of file
            time.sleep(20)
        else: raise SystemExit(f"download failed: {url}")
        data = open(out + ".block", "rb").read()
        open(out, "ab").write(data)
        if len(data) < block: return

def fetch(src, out, awk, unit, target, mb):
    """First reads of a fastq (local or URL) as FASTA; awk stops at the target."""
    if os.path.exists(out + ".done"): return
    if src.startswith("http"):
        gz = out + ".part.gz"; baixa(src, gz, mb); cat = f"zcat {gz}"
    else: cat = f"zcat {src}" if src.endswith(".gz") else f"cat {src}"
    subprocess.run(f"{cat} 2>/dev/null | awk '{awk}' > {out}", shell=True, executable="/bin/bash")
    got = sum((1 if unit == "reads" else len(l.strip())) for l in open(out) if (l[0] == ">") == (unit == "reads"))
    print(os.path.basename(out), got, unit, flush=True)
    if got < target: raise SystemExit(f"prefix too short ({got} de {target}): {src}")
    open(out + ".done", "w").write("ok")

def blast(query, label):
    """query FASTA -> {family: covered bases}, total bases, number of sequences."""
    d = f"{TMP}/b_{label}"; os.makedirs(d, exist_ok=True)
    total = nseq = 0; files = [open(f"{d}/p{i:02d}.fa", "w") for i in range(32)]; size = [0] * 32
    for name, seq in fasta(query):
        total += len(seq); nseq += 1
        for k in range(0, len(seq), 1_000_000):
            chunk = seq[k:k + 1_000_000]; i = size.index(min(size)); size[i] += len(chunk)
            files[i].write(f">{name}__{k}\n{chunk}\n")
    for f in files: f.close()
    sh(f"ls {d}/p*.fa | nice xargs -P 32 -I{{}} sh -c 'blastn -task blastn -query \"$1\" -db {TMP}/db -evalue 1e-5 "
       f"-dust no -soft_masking false -max_target_seqs 10 -outfmt \"6 qseqid sseqid pident length qstart qend\" > \"$1.tsv\"' _ {{}}")
    iv = collections.defaultdict(list)
    for i in range(32):
        for l in open(f"{d}/p{i:02d}.fa.tsv"):
            q, s, pid, ln, a, b = l.split("\t")
            if float(pid) >= 65 and int(ln) >= 50: iv[(s, q)].append((int(a) - 1, int(b)))
    cov = collections.Counter()
    for (s, _), v in iv.items():
        v.sort(); end = 0
        for a, b in v:
            if b > end: cov[s] += b - max(a, end); end = b
    sh(f"rm -r {d}")
    return cov, total, nseq

database()
done = set()
if os.path.exists(f"{OUT}/satelites.tsv"):
    done = {tuple(l.split("\t")[:2]) for l in open(f"{OUT}/satelites.tsv")}
res = open(f"{OUT}/satelites.tsv", "a")
if not done: res.write("especie\tfonte\tn_seq\tbases\tMcapSat01_pct\tMcapSat02_pct\tctrl_Sat01_pct\tctrl_Sat02_pct\n")
def row(sp, src, query, label):
    if (sp, src) in done: return
    cov, total, n = blast(query, label)
    pct = [100 * cov[k] / total for k in ("Sat01", "Sat02", "Sat01_shuf", "Sat02_shuf")]
    res.write(f"{sp}\t{src}\t{n}\t{total}\t" + "\t".join(f"{x:.4f}" for x in pct) + "\n"); res.flush()
    print(sp, src, n, total, pct, flush=True)

for sp, path in ASM.items(): row(sp, "montagem", path, f"asm_{sp}")
for sp, src in ILL.items():
    fa = f"{TMP}/{sp}.illumina.fa"
    fetch(src, fa, 'NR%4==2{print ">r" ++n; print substr($0,1,100); if(n==1000000) exit}', "reads", 1000000, 220 if sp == "fasciculata" else 110)
    row(sp, "Illumina", fa, f"ill_{sp}")
for sp, (label, src) in LONG.items():
    fa = f"{TMP}/{sp}.long.fa"
    fetch(src, fa, 'NR%4==2 && length($0)>=1000{print ">r" ++n; print; t+=length($0); if(t>=300000000) exit}', "bases", 300000000, 480)
    row(sp.split("_")[0], label, fa, f"long_{sp}")
res.close()

print("DONE")
