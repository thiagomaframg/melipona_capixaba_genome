#!/usr/bin/env python3
"""NUMT in long reads: own HiFi reads of M. capixaba (CQ947 and CP743) and public reads of 3 other Melipona (the same
~300 Mb used for the satellites; 01_satellites_in_reads.py), all aligned to the same mtDNA (M. scutellaris, NC_026198.1):
(a) internal junction of the composite unit: consecutive segments >= 200 bp on opposite strands (gap -100..150 bp)
    with breakpoints at mt 2.0-2.4 kb and 7.2-7.6 kb;
(b) mitochondrial segment (>= 500 bp) flanked by satellite: a 500-bp window starting within 100 bp of the border with
    >= 50% McapSat01/02.
Output: 08_satelites_leituras/numt_longas.tsv   Usage: WORKDIR=... python3 -I -B 02_numt_long_reads.py"""
import collections, os, subprocess
O='/home/thiagomafra/projetos/asf/capixaba/anotacao/repeats/numt_revisao'
T=os.environ.get('WORKDIR','/tmp/satleit')
REF=os.environ.get('MTDNA_REF','NC_026198.1.fasta')   # M. scutellaris mitogenome, downloaded from NCBI
def sh(c): return subprocess.run(c,shell=True,check=True,capture_output=True,text=True,executable='/bin/bash').stdout
def merge(v):
    v.sort(); m=[]
    for s,e in v:
        if m and s<=m[-1][1]: m[-1][1]=max(m[-1][1],e)
        else: m.append([s,e])
    return m
sh(f"seqkit seq -u -w 70 {REF} > {T}/mt.fa; makeblastdb -in {T}/mt.fa -dbtype nucl -out {T}/mtdb -logfile {T}/mt.log")
out=open(f'{O}/08_satelites_leituras/numt_longas.tsv','w')
def w(*a): out.write('\t'.join(map(str,a))+'\n'); out.flush(); print(*a,sep='\t',flush=True)
w('especie','leituras','bases','leituras_com_mt','juncoes_fitas_opostas','juncao_mosaico','bordas_avaliaveis','bordas_com_satelite','bordas_com_controle')
for sp,preset in (('capixaba_CQ947','map-hifi'),('capixaba_CP743','map-hifi'),('scutellaris','map-ont'),('quadrifasciata','map-ont'),('bicolor','map-pb')):
    fa=f'{T}/{sp}.long.fa'
    L={}; n=None
    for l in open(fa):
        if l[0]=='>': n=l[1:].strip()
        else: L[n]=len(l.strip())
    # (a) junction
    paf=sh(f"/opt/apps/minimap2/minimap2 -x {preset} -t 24 --secondary=no {T}/mt.fa {fa} 2>/dev/null")
    al=collections.defaultdict(list)
    for l in paf.split('\n'):
        if l:
            f=l.split('\t'); al[f[0]].append((int(f[2]),int(f[3]),f[4],int(f[7]),int(f[8])))
    opp=mos=0
    for v in al.values():
        v=sorted(a for a in v if a[4]-a[3]>=200)
        for a,b in zip(v,v[1:]):
            if not -100<=b[0]-a[1]<=150 or a[2]==b[2]: continue
            opp+=1
            x=a[4] if a[2]=='+' else a[3]; y=b[3] if b[2]=='+' else b[4]
            k={x//400*400,y//400*400}
            mos+= k=={2000,7200}
    # (b) flanks
    mt=collections.defaultdict(list)
    for l in sh(f"blastn -task megablast -word_size 16 -dust no -evalue 1e-8 -num_threads 24 -query {fa} -db {T}/mtdb -outfmt '6 qseqid qstart qend pident length'").split('\n'):
        if l:
            q,s,e,p,ln=l.split('\t')
            if float(p)>=80 and int(ln)>=100: mt[q].append((int(s)-1,int(e)))
    mt={q:[x for x in merge(v) if x[1]-x[0]>=500] for q,v in mt.items()}
    mt={q:v for q,v in mt.items() if v}
    sel=f'{T}/{sp}.mtreads.fa'; keep=False
    with open(sel,'w') as fo:
        for l in open(fa):
            if l[0]=='>': keep=l[1:].strip() in mt
            if keep: fo.write(l)
    sat=collections.defaultdict(list)
    if mt:
        for l in sh(f"blastn -task blastn -dust no -soft_masking false -evalue 1e-5 -num_threads 24 -max_target_seqs 10 -query {sel} -db {T}/db -outfmt '6 qseqid sseqid pident length qstart qend'").split('\n'):
            if l:
                q,s,p,ln,a,b=l.split('\t')
                if float(p)>=65 and int(ln)>=50: sat[(q,'shuf' in s)].append((int(a)-1,int(b)))
    sat={k:merge(v) for k,v in sat.items()}
    def cov(q,c,a,b): return sum(max(0,min(e,b)-max(s,a)) for s,e in sat.get((q,c),[]))
    ev=hit=ctl=0
    for q,v in mt.items():
        for s,e in v:
            for lado,p in (('e',s),('d',e)):
                if (lado=='e' and p<500) or (lado=='d' and L[q]-p<500): continue
                ev+=1
                jan=[(p-500-d,p-d) for d in (0,50,100)] if lado=='e' else [(p+d,p+500+d) for d in (0,50,100)]
                jan=[(a,b) for a,b in jan if a>=0 and b<=L[q]]
                hit+=any(cov(q,False,a,b)>=250 for a,b in jan); ctl+=any(cov(q,True,a,b)>=250 for a,b in jan)
    w(sp,len(L),sum(L.values()),len(mt),opp,mos,ev,hit,ctl)
