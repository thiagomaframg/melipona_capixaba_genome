#!/usr/bin/env python3
"""Remaining recounts on v3: Table S2 (BUSCOs shared with M. quadrifasciata per pseudochromosome, on anchor
contigs with >= 5 shared BUSCOs), Figure S4 B (GC and BUSCO of the pseudochromosomes only), telomeres (total hits and
overlap with satellites). Output: numeros/v3final/recontagens.tsv"""
import collections, subprocess
P='/home/thiagomafra/projetos/asf/capixaba'; V=f'{P}/versao_final'
o=open(f'{V}/numeros/v3final/recontagens.tsv','w')
def w(*a): o.write('\t'.join(map(str,a))+'\n'); print(*a,sep='\t')
def ft(fn):
    d={}
    for l in open(fn):
        if l[0]=='#': continue
        f=l.rstrip('\n').split('\t')
        if f[1]=='Complete': d[f[0]]=(f[2],int(f[3]),int(f[4]))
        elif f[1] in ('Duplicated','Fragmented','Missing'): d.setdefault('_'+f[1],set()).add(f[0])
    return d
mc=ft(f'{P}/avaliacao_duplicacoes/versao_aparada/busco_genoma/run_hymenoptera_odb12/full_table.tsv')
mq=ft(f'{P}/sintenia/vs_mquadri/busco_mquad/run_hymenoptera_odb12/full_table.tsv')
shared=[b for b in mc if not b.startswith('_') and b in mq]
comp=collections.defaultdict(list)
for l in open(f'{V}/agp/mcap_final_v3.agp'):
    f=l.rstrip('\n').split('\t')
    if len(f)>5 and f[4]=='W': comp[f[0]].append((int(f[1]),int(f[2]),f[5]))
def where(c,p):
    for s,e,n in comp.get(c,[]):
        if s<=p<=e: return n
per=collections.defaultdict(collections.Counter)
for b in shared:
    c,s,e=mc[b]
    if c.startswith('Chr'): per[c][where(c,s)]+=1
for c in sorted(per):
    w('S2_busco_compartilhados',c,sum(v for v in per[c].values() if v>=5),'contigs_ancora',sum(1 for v in per[c].values() if v>=5))
# Figure S4B: GC and BUSCO of the pseudochromosomes only
gc=subprocess.run(f"samtools faidx {V}/montagem/mcap_final_v3.fa "+' '.join(f'Chr0{i}' for i in range(1,10))+" | grep -v '>' | tr -d '\\nNn' | awk '{{n+=length($0); g+=gsub(/[GCgc]/,\"\")}} END{{printf \"%.2f\", 100*g/n}}'",shell=True,capture_output=True,text=True).stdout
w('GC_pseudocromossomos',gc)
tab=[l.rstrip('\n').split('\t') for l in open(f'{P}/avaliacao_duplicacoes/versao_aparada/busco_genoma/run_hymenoptera_odb12/full_table.tsv') if l[0]!='#']
st=collections.defaultdict(set)
for f in tab:
    if f[1] in('Complete','Duplicated','Fragmented') and f[2].startswith('Chr'): st[f[0]].add(f[1])
alln={f[0] for f in tab}; N=len(alln)
C=sum(1 for b in alln if st[b]&{'Complete','Duplicated'}); D=sum(1 for b in alln if 'Duplicated' in st[b] and len([1 for f in tab if f[0]==b and f[1]=='Duplicated' and f[2].startswith('Chr')])>1)
F=sum(1 for b in alln if not st[b]&{'Complete','Duplicated'} and 'Fragmented' in st[b])
w('BUSCO_pseudocromossomos','C',round(100*C/N,1),'D',round(100*D/N,1),'F',round(100*F/N,1),'M',round(100*(N-C-F)/N,1),'n',N)
# telomeres
sat=f'{V}/numeros/v3/sat01.bed'
subprocess.run(f"cat {V}/numeros/v3/sat01.bed {V}/numeros/v3/sat02.bed | cut -f1-3 | sort -k1,1 -k2,2n | bedtools merge > /tmp/satu_tel.bed",shell=True,check=True)
tel=f'{V}/liftover/telomere_hits_clean_v3.bed'
tot=sum(1 for _ in open(tel)); ov=len(subprocess.run(f'sort -k1,1 -k2,2n {tel} | bedtools intersect -u -a - -b /tmp/satu_tel.bed',shell=True,capture_output=True,text=True).stdout.splitlines())
w('telomero_hits_genoma',tot,'sobre_satelite',ov)
