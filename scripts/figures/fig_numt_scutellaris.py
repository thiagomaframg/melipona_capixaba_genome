#!/usr/bin/env python3
"""Figure of the mitochondrion + satellite composite unit in M. scutellaris (public ONT reads SRR31893449, 300 Mb).
A: individual reads with satellite (McapSat01/02) and mitochondrial segments; B: coverage of the mtDNA (NC_026198.1) by mitochondrial
segments flanked by satellite, by strand. Output: figuras_bmc/FigureS_NUMT_scutellaris.{pdf,png}"""
import collections, re, subprocess, sys
import bmc, numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Patch
import os
T=os.environ.get('WORKDIR','/tmp/satleit')
GB='/home/thiagomafra/projetos/asf/scutellaris/Mscutellaris_mtDNA.gb'
SAT1,SAT2,DIR,INV='#0072B2','#CC79A7','#D55E00','#E69F00'
def sh(c): return subprocess.run(c,shell=True,check=True,capture_output=True,text=True,executable='/bin/bash').stdout
def merge(v):
    v.sort(); m=[]
    for s,e,*r in v:
        if m and s<=m[-1][1]: m[-1][1]=max(m[-1][1],e)
        else: m.append([s,e,*r])
    return m
fa=f'{T}/scutellaris.mtreads.fa'; L={}; n=None
for l in open(fa):
    if l[0]=='>': n=l[1:].split()[0]; L[n]=0
    else: L[n]+=len(l.strip())
mt=collections.defaultdict(list)
for l in sh(f"blastn -task megablast -word_size 16 -dust no -evalue 1e-8 -num_threads 24 -query {fa} -db {T}/mtdb -outfmt '6 qseqid qstart qend pident length sstart send'").split('\n'):
    if l:
        q,qs,qe,p,ln,ss,se=l.split('\t')
        if float(p)>=80 and int(ln)>=100: mt[q].append([int(qs)-1,int(qe),'+' if int(se)>int(ss) else '-',min(int(ss),int(se))-1,max(int(ss),int(se))])
def mrg(v):
    out=[]
    for st in '+-':
        for x in merge([[r[0],r[1],r[2],r[3],r[4]] for r in v if r[2]==st]):
            pass
    return out
def mergeS(v):
    o=[]
    for st in '+-':
        w=sorted(r for r in v if r[2]==st); cur=None
        for r in w:
            if cur and r[0]<=cur[1]+300: cur[1]=max(cur[1],r[1]); cur[3]=min(cur[3],r[3]); cur[4]=max(cur[4],r[4])
            else:
                if cur and cur[1]-cur[0]>=500: o.append(tuple(cur))
                cur=list(r)
        if cur and cur[1]-cur[0]>=500: o.append(tuple(cur))
    return sorted(o)
mt={q:mergeS(v) for q,v in mt.items()}; mt={q:v for q,v in mt.items() if v}
sat=collections.defaultdict(list)
for l in sh(f"blastn -task blastn -dust no -soft_masking false -evalue 1e-5 -num_threads 24 -max_target_seqs 10 -query {fa} -db {T}/db -outfmt '6 qseqid sseqid pident length qstart qend'").split('\n'):
    if l:
        q,s,p,ln,a,b=l.split('\t')
        if 'shuf' not in s and float(p)>=65 and int(ln)>=50: sat[q].append((int(a)-1,int(b),s))
satm={q:[(a,b,s) for a,b,s in merge([list(x) for x in v]) ] for q,v in sat.items()}
sat={q:{k:merge([[a,b] for a,b,s in v if s==k]) for k in ('Sat01','Sat02')} for q,v in sat.items()}
def cov(q,a,b): return sum(max(0,min(e,b)-max(s,a)) for k in sat.get(q,{}) for s,e in sat[q][k])
def flank(q,a,b):  # satellite in the 500 bp on each side (up to 100 bp away)
    r=[]
    for lado in ('e','d'):
        ok=False
        for d in (0,50,100):
            x,y=(a-500-d,a-d) if lado=='e' else (b+d,b+500+d)
            if x>=0 and y<=L[q] and cov(q,x,y)>=250: ok=True
        r.append(ok)
    return r
sel=[]; seg=[]
for q,v in mt.items():
    ok=[flank(q,x[0],x[1]) for x in v]
    for x,(e,d) in zip(v,ok):
        if e or d: seg.append((x[3],x[4],x[2]))
    junc=any(a[2]!=b[2] and -100<=b[0]-a[1]<=300 for a,b in zip(v,v[1:]))
    if junc and any(e or d for e,d in ok): sel.append((q,L[q],v))
print('reads with the junction and flanking satellite:',len(sel),' flanked segments:',len(seg))
sel.sort(key=lambda x:-x[1]); pick=sel[:6] if len(sel)>=6 else sel
def ok2(x):
    q,l,v=x
    if len(v)!=2 or v[0][2]==v[1][2]: return False
    fl=[flank(q,y[0],y[1]) for y in v]; return fl[0][0] and fl[1][1] or fl[0][1] and fl[1][0]
pick=[]; vistos=set()
for x in sorted([x for x in sel if ok2(x)],key=lambda x:-x[1]):
    q,l,v=x; inicio=min(y[0] for y in v); chave=(round(inicio/1500),round((l-max(y[1] for y in v))/1500))
    if chave in vistos or sum(e-s for k in sat[q] for s,e in sat[q][k])<4000: continue
    vistos.add(chave); pick.append(x)
    if len(pick)==6: break
# orienta cada leitura para que o bloco invertido (fita -) venha primeiro
def orienta(x):
    q,l,v=x
    if sorted(v)[0][2]=='-': return x,False
    return x,True
print('selecionadas',[(q,l) for q,l,v in pick])
# genes
genes,k=[],None
for l in open(GB):
    m=re.match(r"     (CDS|tRNA|rRNA)\s+\D*(\d+)\.\.(\d+)",l)
    if m: k=(m[1],int(m[2]),int(m[3])); continue
    m=re.match(r'\s+/(?:gene|product)="([^"]+)"',l)
    if m and k: genes.append((m[1],)+k); k=None
MTL=14862
def build(w):
    fig=plt.figure(figsize=(w,w*0.95))
    gs=fig.add_gridspec(2,1,height_ratios=[1.35,1],hspace=0.34)
    ax=fig.add_subplot(gs[0]); ax.set_xlim(0,max(l for _,l,_ in pick)*1.02); n=len(pick)
    ax.set_ylim(-0.5,n-0.4); ax.invert_yaxis()
    for i,(q,l,v) in enumerate(pick):
        fl=sorted(v)[0][2]=='+'
        F=(lambda a,b:(l-b,l-a)) if fl else (lambda a,b:(a,b))
        ax.add_patch(Rectangle((0,i-0.03),l,0.06,color='0.65',lw=0))
        for k,c in (('Sat01',SAT1),('Sat02',SAT2)):
            for s,e in sat[q][k]: s2,e2=F(s,e); ax.add_patch(Rectangle((s2,i-0.28),e2-s2,0.56,color=c,lw=0))
        for a in v:
            s2,e2=F(a[0],a[1]); ax.add_patch(Rectangle((s2,i-0.34),e2-s2,0.68,color=DIR if a[2]=='+' else INV,lw=0))
        ax.text(-0.01*l,i,f'read {i+1}',ha='right',va='center',fontsize=7)
        ax.text(l*1.005,i,f'{l/1000:.1f} kb',ha='left',va='center',fontsize=7)
    ax.set_yticks([]); ax.spines[['left','right','top']].set_visible(False)
    ax.set_xlabel('Read position (kb)'); ax.set_xticks(np.arange(0,max(l for _,l,_ in pick),5000)); ax.set_xticklabels([f'{x//1000}' for x in ax.get_xticks()])
    ax.text(-0.09,1.12,'A',fontsize=12,fontweight='bold',transform=ax.transAxes)
    ax.legend(handles=[Patch(color=SAT1,label='McapSat01'),Patch(color=SAT2,label='McapSat02'),Patch(color=DIR,label='mtDNA, forward strand'),Patch(color=INV,label='mtDNA, reverse strand')],
              loc='lower center',bbox_to_anchor=(0.5,1.0),ncol=4,frameon=False,fontsize=7)
    bx=fig.add_subplot(gs[1]); x=np.arange(MTL); cp=np.zeros(MTL); cm=np.zeros(MTL)
    for s,e,st in seg:
        (cp if st=='+' else cm)[s:e]+=1
    bx.fill_between(x,0,cp,color=DIR,lw=0,label='forward strand'); bx.fill_between(x,0,-cm,color=INV,lw=0,label='reverse strand')
    m=max(cp.max(),cm.max())*1.02;
    for xx,tt in ((2219,'inverted block\nstarts (2.2 kb)'),(7466,'direct block\nstarts (7.5 kb)')): bx.axvline(xx,color='k',lw=0.6,ls=':'); bx.text(xx+80,m*1.07,tt,fontsize=6.5,va='top')
    bx.set_ylim(-m*1.45,m*1.1); bx.set_xlim(0,MTL)
    for nme,t,g0,g1 in genes:
        c={'CDS':'0.75','rRNA':'0.3','tRNA':'k'}[t]
        bx.add_patch(Rectangle((g0,-m*1.42),g1-g0,m*0.3,color=c,lw=0))
        if t!='tRNA' and g1-g0>600: nme={'16S ribosomal RNA':'rrnL','12S ribosomal RNA':'rrnS'}.get(nme,nme.lower()); bx.text((g0+g1)/2,-m*1.27,nme,ha='center',va='center',fontsize=6,color='w' if t=='rRNA' else 'k',rotation=90 if g1-g0<1100 else 0,clip_on=True)
    bx.axhline(0,color='k',lw=0.5)
    h=int(round(m*0.5,-1)); bx.set_yticks([-h,0,h]); bx.set_yticklabels([h,0,h])
    bx.set_ylabel('Segments flanked by\nsatellite (n per strand)'); bx.set_xlabel('M. scutellaris mitogenome (NC_026198.1) position (kb)')
    bx.set_xticks(range(0,MTL,2000)); bx.set_xticklabels([f'{t//1000}' for t in range(0,MTL,2000)])
    bx.spines[['right','top']].set_visible(False); bx.legend(frameon=False,fontsize=7,loc='lower right',bbox_to_anchor=(1.0,1.0),ncol=2)
    bx.text(-0.02,1.02,'B',fontsize=12,fontweight='bold',transform=bx.transAxes,ha='right')
    return fig
bmc.save(build,'FigureS_NUMT_scutellaris')
