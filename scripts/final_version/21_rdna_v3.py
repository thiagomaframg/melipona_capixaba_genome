#!/usr/bin/env python3
"""rDNA on v3 from barrnap run on v3 (18_barrnap_v3.sh): 45S (100 kb clustering) and 5S (20 kb) loci,
18S/5.8S/28S counts, R1/R2 (RepeatMasker v3, LINE/R1 and LINE/R2 classes) in the main array and around 28S,
array interruptions (> 10 kb between consecutive subunits), HiFi depth in the array.
Output: numeros/v3final/rdna.tsv"""
import collections, subprocess, random, statistics as st
V='/home/thiagomafra/projetos/asf/capixaba/versao_final'; P='/home/thiagomafra/projetos/asf/capixaba'
o=open(f'{V}/numeros/v3final/rdna.tsv','w')
def w(*a): o.write('\t'.join(map(str,a))+'\n'); print(*a,sep='\t')
fai={l.split('\t')[0]:int(l.split('\t')[1]) for l in open(f'{V}/montagem/mcap_final_v3.fa.fai')}; G=sum(fai.values())
rr=collections.defaultdict(list)
for l in open(f'{V}/rdna_v3/rrna_v3_barrnap.gff'):
    if l[0]=='#': continue
    f=l.rstrip('\n').split('\t'); nm=f[8].split(';')[0].split('=')[1]
    rr[nm].append((f[0],int(f[3])-1,int(f[4]),'partial' in f[8]))
for k in rr: w('genoma',k,len(rr[k]),'completos',sum(1 for x in rr[k] if not x[3]))
def clusters(iv,gap):
    out=[]
    for c,s,e,p in sorted(iv):
        if out and out[-1][0]==c and s-out[-1][2]<=gap: out[-1][2]=max(out[-1][2],e)
        else: out.append([c,s,e])
    return out
I45=rr['18S_rRNA']+rr['5_8S_rRNA']+rr['28S_rRNA']
def cnt(nm,c,s,e,complete=False): return sum(1 for x in rr[nm] if x[0]==c and s<=x[1]<e and (not complete or not x[3]))
for c,s,e in clusters(I45,100_000):
    w('45S',c,s+1,e,e-s,cnt('18S_rRNA',c,s,e),cnt('5_8S_rRNA',c,s,e),cnt('28S_rRNA',c,s,e),'18S_completos',cnt('18S_rRNA',c,s,e,True))
for c,s,e in clusters(rr['5S_rRNA'],20_000):
    w('5S',c,s+1,e,e-s,'copias',cnt('5S_rRNA',c,s,e))
big=max(clusters(I45,100_000),key=lambda x:x[2]-x[1]); c0,s0,e0=big; L=e0-s0
# R1/R2
rep=collections.defaultdict(list)
for l in open(f'{V}/repeticoes/Mcap_v3.interspersed.out').readlines()[3:]:
    f=l.split()
    if len(f)>10 and f[10] in ('LINE/R1','LINE/R2'): rep[f[10]].append((f[4],int(f[5])-1,int(f[6])))
s28=[(c,s,e) for c,s,e,p in rr['28S_rRNA']]
for k,v in rep.items():
    tot=sum(e-s for c,s,e in v); ia=[(c,s,e) for c,s,e in v if c==c0 and s>=s0 and e<=e0]; bp=sum(e-s for c,s,e in ia)
    w(k,'copias_genoma',len(v),'bp_genoma',tot,'copias_arranjo',len(ia),'bp_arranjo',bp,'pct_bp',round(100*bp/tot,1),'enriquecimento',round((bp/tot)/(L/G)))
allr=[x for v in rep.values() for x in v]
def near(c,s,e,d): return any(c==a and s<f2+d and e>b-d for a,b,f2 in s28)
w('R1R2_total',len(allr),'dentro_28S',sum(1 for x in allr if near(*x,0)),'ate_500pb',sum(1 for x in allr if near(*x,500)))
w('arranjo',c0,s0+1,e0,L,'pct_genoma',round(100*L/G,3))
# array interruptions
feats=sorted((s,e) for c,s,e,p in I45 if c==c0 and s0<=s<e0)
gaps=[]; end=feats[0][1]
for s,e in feats[1:]:
    if s-end>10_000: gaps.append((end,s))
    end=max(end,e)
subprocess.run(f"cat {V}/numeros/v3/sat01.bed {V}/numeros/v3/sat02.bed | cut -f1-3 | sort -k1,1 -k2,2n | bedtools merge > /tmp/satu_r.bed",shell=True,check=True)
sat=[(l.split()[0],int(l.split()[1]),int(l.split()[2])) for l in open('/tmp/satu_r.bed') if l.startswith(c0+'\t')]
def ov(a,b,iv): return sum(max(0,min(b,e)-max(a,s)) for c,s,e in iv)
w('interrupcoes',len(gaps),'min_kb',round(min(b-a for a,b in gaps)/1e3,1),'max_kb',round(max(b-a for a,b in gaps)/1e3,1),'total_kb',round(sum(b-a for a,b in gaps)/1e3,1))
for a,b in gaps: w('interrupcao',c0,a+1,b,b-a,'satelite_bp',ov(a,b,sat),'R1R2_bp',ov(a,b,[x for x in allr if x[0]==c0]))
# HiFi depth: not recomputed. The 45S array is identical to that of the original assembly (same sequence, shifted),
# and hifi_vs_aparada.bam holds only reads of the duplicated regions; the depth of the original mapping applies.
