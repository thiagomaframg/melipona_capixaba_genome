#!/usr/bin/env python3
"""Final annotation: removes gene egapxtmp_005637 (Chr06; 'NADH-ubiquinone oxidoreductase chain 5'; 524 of 534 bp of CDS
in mitochondrial sequence = NUMT annotated as a gene) and recomputes the manuscript numbers."""
import re, statistics as st, subprocess, collections as C
V='/home/thiagomafra/projetos/asf/capixaba/versao_final'; A=f'{V}/anotacao'
RM='egapxtmp_005637'
o=open(f'{V}/numeros/v3/anotacao_final.tsv','w')
def w(*a): o.write('\t'.join(map(str,a))+'\n'); print(*a,sep='\t')
# 1. filter GFF/GTF/faa
n=0
with open(f'{A}/Mcap_v3.genomic.gff') as fi, open(f'{A}/Mcap_v3.final.genomic.gff','w') as fo:
    for l in fi:
        if not l.startswith('#') and f'locus_tag={RM}' in l: n+=1; continue
        fo.write(l)
w('linhas_GFF_retiradas',n)
with open(f'{A}/Mcap_v3.genomic.gtf') as fi, open(f'{A}/Mcap_v3.final.genomic.gtf','w') as fo:
    for l in fi:
        if RM in l: continue
        fo.write(l)
out=open(f'{A}/Mcap_v3_final_proteins_longest.faa','w'); keep=True
for l in open(f'{A}/Mcap_v3_proteins_longest.faa'):
    if l[0]=='>': keep = RM not in l
    if keep: out.write(l)
out.close()
# 2. structure
fai={l.split('\t')[0]:int(l.split('\t')[1]) for l in open(f'{V}/montagem/mcap_final_v3.fa.fai')}
genes={}; mrna2gene={}; exons=C.Counter(); biot=C.Counter()
for l in open(f'{A}/Mcap_v3.final.genomic.gff'):
    f=l.rstrip('\n').split('\t')
    if len(f)!=9: continue
    a=dict(x.split('=',1) for x in f[8].split(';') if '=' in x)
    if f[2]=='gene':
        biot[a.get('gene_biotype','NA')]+=1
        if a.get('gene_biotype')=='protein_coding': genes[a['ID']]=(f[0],int(f[3]),int(f[4]))
    elif f[2]=='mRNA': mrna2gene[a['ID']]=a['Parent']
    elif f[2]=='exon' and a.get('Parent','').startswith('rna-') and a['Parent'] in mrna2gene: exons[a['Parent']]+=1
for k,v in sorted(biot.items()): w('biotype',k,v)
ps=[l for l in open(f'{A}/Mcap_v3.final.genomic.gff') if '\tpseudogene\t' in l and 'ID=gene-' in l]
w('pseudogenes',len(ps)); w('pseudogenes_em_Chr',sum(1 for l in ps if l.startswith('Chr')))
G=len(genes); w('genes_codificantes',G)
iso=C.Counter(g for m,g in mrna2gene.items() if g in genes)
w('mRNAs',sum(iso.values())); w('isoformas_por_gene',round(sum(iso.values())/G,2)); w('genes_1_isoforma_pct',round(100*sum(1 for g in genes if iso[g]==1)/G,1))
ex=[exons[m] for m,g in mrna2gene.items() if g in genes]
w('exons_media_por_mRNA',round(st.mean(ex),2)); w('mRNA_monoexonicos_pct',round(100*sum(1 for e in ex if e==1)/len(ex),1))
seqs={}; cur=None
for l in open(f'{A}/Mcap_v3_final_proteins_longest.faa'):
    if l[0]=='>': cur=l[1:].split()[0]; seqs[cur]=0
    else: seqs[cur]+=len(l.strip().rstrip('*'))
L=list(seqs.values()); w('proteinas_longest',len(L)); w('proteina_media_aa',round(st.mean(L))); w('proteina_mediana_aa',round(st.median(L)))
# 3. per chromosome, compartment
chrs=[f'Chr0{i}' for i in range(1,10)]
pc=C.Counter(c for c,s,e in genes.values())
for c in chrs: w('genes',c,pc[c],round(pc[c]/(fai[c]/1e6),1))
onchr=sum(pc[c] for c in chrs); w('genes_em_Chr',onchr,round(100*onchr/G,2)); w('genes_nao_ancorados',G-onchr,round(100*(G-onchr)/G,2))
L9=sum(fai[c] for c in chrs)/1e6; w('densidade_ancorados',round(onchr/L9,1))
mid='/tmp/mid.bed'
with open(mid,'w') as f:
    for g,(c,s,e) in sorted(genes.items(), key=lambda x:(x[1][0],x[1][1])): f.write(f'{c}\t{(s+e)//2}\t{(s+e)//2+1}\t{g}\n')
def bt(*args): return subprocess.run(['bedtools',*args],capture_output=True,text=True,check=True).stdout
subprocess.run(f"sort -k1,1 -k2,2n {mid} > {mid}.s",shell=True,check=True)
sat=f'/tmp/sat.bed'; subprocess.run(f"cat {V}/numeros/v3/sat01.bed {V}/numeros/v3/sat02.bed | cut -f1-3 | sort -k1,1 -k2,2n | bedtools merge > {sat}",shell=True,check=True)
ins=len(bt('intersect','-u','-a',f'{mid}.s','-b',sat).splitlines()); w('genes_ponto_medio_em_satelite',ins)
satbp=sum(int(l.split()[2])-int(l.split()[1]) for l in open(sat)); tot=sum(fai.values())
ns=tot-satbp; w('compartimento_nao_satelite_bp',ns); w('densidade_nao_satelite',round(G/(ns/1e6),1))
numt=f'/tmp/numt.bed'; subprocess.run(f"cut -f1-3 {V}/numeros/v3/numt.bed | sort -k1,1 -k2,2n | bedtools merge > {numt}",shell=True,check=True)
numt_ns=sum(int(l.split()[2])-int(l.split()[1]) for l in bt('subtract','-a',numt,'-b',sat).splitlines())
w('nao_satelite_sem_NUMT_bp',ns-numt_ns); w('densidade_sem_NUMT',round(G/((ns-numt_ns)/1e6),1))
# 4. 1 Mb windows (Spearman, Figure 4)
win=f'{V}/numeros/v3/chr_win.bed'
gw={(l.split()[0],l.split()[1]):int(l.split()[-1]) for l in bt('intersect','-c','-a',win,'-b',f'{mid}.s').splitlines()}
cov={}
for l in bt('coverage','-a',win,'-b',f"{V}/numeros/v3/sat01.bed").splitlines():
    f=l.split(); cov[(f[0],f[1])]=float(f[-1])
from scipy.stats import spearmanr
k=[x for x in gw if x in cov]
wl={(l.split()[0],l.split()[1]):(int(l.split()[2])-int(l.split()[1]))/1e6 for l in open(win)}
dens=[gw[x]/wl[x] for x in k]; r=spearmanr(dens,[cov[x] for x in k])
w('spearman_sat01',len(k),round(r.correlation,3),r.pvalue)
w('janelas_acima_60',sum(1 for d in dens if d>60),round(100*sum(1 for d in dens if d>60)/len(dens),1),'max',round(max(dens),1))
# 5. functional (same files and criteria as funcional_v3.py), without the removed gene
F='/home/thiagomafra/projetos/asf/capixaba/anotacao/egapx_aparada/funcional'
P={k.rsplit('-P',1)[0] for k in seqs}
ips=C.defaultdict(set); pf=C.defaultdict(set); go_ips=set()
for l in open(f'{F}/ips/out/mcap_proteins_longest.faa.tsv'):
    f=l.rstrip('\n').split('\t'); p=f[0].rsplit('-P',1)[0]
    if p not in P: continue
    ips[p].add(f[3])
    if f[3]=='Pfam': pf[p].add(f[4])
    if len(f)>13 and f[13] not in ('','-'): go_ips.add(p)
egg={}; ko=set(); go_egg=set(); cog={}
for l in open(f'{F}/eggnog/Mcap_aparada_eggnog_eukaryota.emapper.annotations'):
    if l[0]=='#': continue
    f=l.rstrip('\n').split('\t'); p=f[0].split('|')[-1].rsplit('-P',1)[0]
    if p not in P or p in egg: continue
    egg[p]=f; 
    if f[11] not in ('-',''): ko.add(p)
    if f[9] not in ('-',''): go_egg.add(p)
    cog[p]=f[6]
w('InterProScan',len(ips),round(100*len(ips)/len(P),1)); w('eggNOG',len(egg),round(100*len(egg)/len(P),1))
u=set(ips)|set(egg); w('uniao',len(u),round(100*len(u)/len(P),1)); w('sem_anotacao',len(P)-len(u),round(100*(len(P)-len(u))/len(P),1))
w('Pfam',len(pf),round(100*len(pf)/len(P),1)); w('KO',len(ko),round(100*len(ko)/len(P),1))
w('GO_uniao_IPS_eggNOG',len(go_ips|go_egg),round(100*len(go_ips|go_egg)/len(P),1)); w('GO_IPS',len(go_ips)); w('GO_eggNOG',len(go_egg))
fam=C.Counter(x for s in pf.values() for x in s)
for acc,nn in fam.most_common(6): w('Pfam_top',acc,nn)
cc=C.Counter(); onlyS=0
for p,c in cog.items():
    if c in ('-',''): continue
    if c=='S': onlyS+=1
    for x in c:
        if x!='S': cc[x]+=1
w('COG_so_S',onlyS)
for x,nn in cc.most_common(5): w('COG',x,nn)
