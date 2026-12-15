#!/usr/bin/env python3
"""HiFi (CQ947) read depth on the v3 assembly in 10-kb windows, by class (satellite / single-copy) and location.
Input: profundidade_sat/cq947.paf (minimap2 -x map-hifi --secondary=no). Output: profundidade_sat/resumo.tsv and janelas.tsv."""
import collections, numpy as np
V='/home/thiagomafra/projetos/asf/capixaba/versao_final'; D=f'{V}/profundidade_sat'; W=10000
L={l.split()[0]:int(l.split()[1]) for l in open(f'{V}/montagem/mcap_final_v3.fa.fai')}
cov={c:np.zeros(n//W+1) for c,n in L.items()}; cov0={c:np.zeros(n//W+1) for c,n in L.items()}
def soma(a,s,e,v=1):
    for k in range(s//W,(e-1)//W+1): a[k]+=v*(min(e,(k+1)*W)-max(s,k*W))
qlen={}; alin=collections.defaultdict(int)
for l in open(f'{D}/cq947.paf'):
    f=l.split('\t'); q=f[0]; qlen[q]=int(f[1]); alin[q]+=int(f[3])-int(f[2])
    soma(cov[f[5]],int(f[7]),int(f[8]))
    if int(f[11])==0: soma(cov0[f[5]],int(f[7]),int(f[8]))
sat={c:np.zeros(n//W+1) for c,n in L.items()}
for bed in (f'{V}/numeros/v3/sat01.bed',f'{V}/satelites_v3/sat02_raw.bed'):
    for l in open(bed):
        c,s,e=l.split()[:3]; soma(sat[c],int(s),int(e))
J=[]
for c,n in L.items():
    for k in range(n//W+1):
        t=min(W,n-k*W)
        if t<W//2: continue
        J.append((c,k*W,t,min(1,sat[c][k]/t),cov[c][k]/t,cov0[c][k]/t))
with open(f'{D}/janelas.tsv','w') as f:
    f.write('seq\tini\ttam\tfrac_sat\tprof\tprof_mapq0\n')
    for j in J: f.write('%s\t%d\t%d\t%.3f\t%.2f\t%.2f\n'%j)
out=open(f'{D}/resumo.tsv','w')
def w(*a): out.write('\t'.join(map(str,a))+'\n'); print(*a,sep='\t')
tot=sum(qlen.values()); w('leituras_mapeadas',len(qlen),'bases_das_mapeadas',tot,'bases_alinhadas',sum(alin.values()))
def resumo(nome,x):
    if not x: return
    d=np.array([j[4] for j in x]); t=np.array([j[2] for j in x])
    o=np.argsort(d); med=d[o][np.searchsorted(np.cumsum(t[o]),t.sum()/2)]
    h,_=np.histogram(d,bins=[0,5,8,12,15,18,22,26,32,1e9],weights=t)
    w(nome,f'Mb={t.sum()/1e6:.1f}',f'media={np.average(d,weights=t):.1f}',f'mediana={med:.1f}',
      f'mapq0={np.average([j[5] for j in x],weights=t)/max(np.average(d,weights=t),1e-9):.2f}',
      'pct[0-5,5-8,8-12,12-15,15-18,18-22,22-26,26-32,>32]='+','.join(f'{100*v/t.sum():.0f}' for v in h))
ns=[j for j in J if j[3]<0.1]; s=[j for j in J if j[3]>=0.9]
chr_=lambda j: j[0].startswith('Chr')
resumo('nao_satelite_pseudocromossomos',[j for j in ns if chr_(j)])
resumo('nao_satelite_fora',[j for j in ns if not chr_(j)])
resumo('satelite_pseudocromossomos',[j for j in s if chr_(j)])
resumo('satelite_nao_ancorado',[j for j in s if not chr_(j)])
# satellite within 50 kb of single-copy sequence on the same pseudochromosome: necessarily the same haplotype as anchored genes
u=collections.defaultdict(set)
for j in ns:
    if chr_(j): u[j[0]].add(j[1]//W)
resumo('satelite_ate_50kb_de_unico',[j for j in s if chr_(j) and any(j[1]//W+d in u[j[0]] for d in range(-5,6))])
resumo('satelite_contigs_curtos_<100kb',[j for j in s if not chr_(j) and L[j[0]]<100000])
resumo('satelite_contigs_>=500kb',[j for j in s if not chr_(j) and L[j[0]]>=500000])
