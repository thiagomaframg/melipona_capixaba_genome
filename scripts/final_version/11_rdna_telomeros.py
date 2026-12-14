#!/usr/bin/env python3
"""rDNA and telomeres on v3 from the lifted-over annotations: 45S and 5S arrays
(same clustering as in Methods: 100 kb for 45S, 20 kb for 5S), complete 45S units (complete 18S),
R1/R2 in the array, and terminal (TTAGG)n hits (100 kb window)."""
import collections
V='/home/thiagomafra/projetos/asf/capixaba/versao_final'
fai={l.split('\t')[0]:int(l.split('\t')[1]) for l in open(f'{V}/montagem/mcap_final_v3.fa.fai')}
G=sum(fai.values())
rr=collections.defaultdict(list)
for l in open(f'{V}/liftover/rrna_v3.gff'):
    if l[0]=='#': continue
    f=l.rstrip('\n').split('\t'); nm=f[8].split(';')[0].split('=')[1]; part='partial' in f[8]
    rr[nm].append((f[0],int(f[3])-1,int(f[4]),part))
def clusters(iv,gap):
    out=[]
    for c,s,e,p in sorted(iv):
        if out and out[-1][0]==c and s-out[-1][2]<=gap: out[-1][2]=max(out[-1][2],e); out[-1][3].append(p)
        else: out.append([c,s,e,[p]])
    return out
o=open(f'{V}/numeros/v3/rdna_telomeros.tsv','w')
def w(*a): o.write('\t'.join(map(str,a))+'\n'); print(*a,sep='\t')
I45=rr['18S_rRNA']+rr['28S_rRNA']+rr['5_8S_rRNA']
for c,s,e,ps in clusters(I45,100_000):
    n18=sum(1 for x in rr['18S_rRNA'] if x[0]==c and s<=x[1]<e and not x[3])
    if n18>=2 or e-s>100_000: w('45S',c,s+1,e,f'{(e-s)/1e6:.2f} Mb',f'18S completos {n18}')
big=[(c,s,e) for c,s,e,ps in clusters(I45,100_000) if e-s>100_000]
for c,s,e,ps in clusters(rr['5S_rRNA'],20_000):
    if len(ps)>=5: w('5S',c,s+1,e,f'{(e-s)/1e3:.1f} kb',f'copias {len(ps)}')
w('18S completos (genoma)',sum(1 for x in rr['18S_rRNA'] if not x[3]))
for nm in ('r1r2_v3.bed','r1r2_strict_v3.bed'):
    iv=[(l.split()[0],int(l.split()[1]),int(l.split()[2])) for l in open(f'{V}/liftover/{nm}')]
    for c,s,e in big:
        inn=sum(1 for x in iv if x[0]==c and s<=x[1]<e); L=e-s
        w(nm,'no array',inn,'fora',len(iv)-inn,'enriquecimento',f'{(inn/L)/((len(iv)-inn)/(G-L)):.0f}x')
hits=collections.defaultdict(collections.Counter)
for l in open(f'{V}/liftover/telomere_hits_clean_v3.bed'):
    c,s,e=l.split()[:3]; s,e=int(s),int(e)
    if not c.startswith('Chr'): continue
    k='5p' if s<=100_000 else '3p' if fai[c]-e<=100_000 else 'interno'; hits[c][k]+=1
for c in sorted(hits): w('telomero',c,'5p',hits[c]['5p'],'3p',hits[c]['3p'],'interno',hits[c]['interno'])
