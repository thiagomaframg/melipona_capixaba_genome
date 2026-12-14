#!/usr/bin/env python3
"""Satellite organisation on v3 (Table 3, Table S4, Figure S7, TRF/spacing paragraphs):
- TRF filter as in Methods (period >= 20, length >= 1000, copies >= 5, >= 80% matches), checked
  first on the original output (expected: 7,263 arrays of 395 bp and 303,017,879 bp);
- Table S4 (diagnostic periods), 395 bp arrays, reciprocal coverage with McapSat02;
- spacing between annotations (same method as measure_satellite_periodicity.py) and annotation statistics;
- interstices (395 arrays minus satellites): n, median, % internal.
Outputs in satelites_v3/ and numeros/v3final/satelites.tsv"""
import collections, subprocess, statistics as st, csv, os
P='/home/thiagomafra/projetos/asf/capixaba'; V=f'{P}/versao_final'; O=f'{V}/satelites_v3'
os.makedirs(f'{V}/numeros/v3final',exist_ok=True)
out=open(f'{V}/numeros/v3final/satelites.tsv','w')
def w(*a): out.write('\t'.join(map(str,a))+'\n'); print(*a,sep='\t')
G=sum(int(l.split()[1]) for l in open(f'{V}/montagem/mcap_final_v3.fa.fai'))
def arrays(fn):
    A=[]
    for r in csv.DictReader(open(fn),delimiter='\t'):
        L=int(r['end'])-int(r['start'])+1
        if int(r['period'])>=20 and L>=1000 and float(r['copies'])>=5 and float(r['percent_matches'])>=80:
            A.append((r['seqid'],int(r['start'])-1,int(r['end']),int(r['period']),L))
    return A
orig=arrays(f'{P}/anotacao/repeats/Mcapixaba_repeat_annotation/trf_satellite_validation_final/01_trf/Mcapixaba.TRF.all.tsv')
o395=[a for a in orig if a[3]==395]; w('conferencia_original_395',len(o395),sum(a[4] for a in o395))
A=arrays(f'{O}/trf/Mcap_v3.TRF.all.tsv')
PER=[196,197,198,393,394,395,396,591,592,788,789,790,985,986]
for p in PER:
    x=[a for a in A if a[3]==p]; w('S4',p,len(x),sum(a[4] for a in x))
x395=[a for a in A if a[3]==395]
with open(f'{O}/period395.bed','w') as f:
    for c,s,e,p,L in sorted(x395): f.write(f'{c}\t{s}\t{e}\n')
sh=lambda c: subprocess.run(c,shell=True,check=True,capture_output=True,text=True).stdout
sh(f'sort -k1,1 -k2,2n {O}/period395.bed | bedtools merge > {O}/period395.merged.bed')
nr=sum(int(l.split()[2])-int(l.split()[1]) for l in open(f'{O}/period395.merged.bed'))
cnt=collections.Counter(a[3] for a in A); dom=cnt.most_common(1)[0]
w('periodo_dominante',dom[0],'arrays',dom[1])
w('arrays_395',len(x395),'soma_bp',sum(a[4] for a in x395),'nao_redundante_bp',nr,'pct',round(100*nr/G,2),'media_kb',round(st.mean(a[4] for a in x395)/1e3,1),'unidades',round(st.mean(a[4] for a in x395)/395))
mon=[a for a in A if abs(a[3]-197)<=1]; w('monomero_+-1',len(mon),sum(a[4] for a in mon),'razao',round(sum(a[4] for a in x395)/max(1,sum(a[4] for a in mon))))
# reciprocal coverage (BEDs of the v3 partition)
S02=f'{V}/numeros/v3/sat02.bed'; S01=f'{V}/numeros/v3/sat01.bed'
sat02raw=f'{O}/sat02_raw.bed'
sh(f"awk 'NR>3 && $10 ~ /^McapSat02/ {{print $5\"\\t\"$6-1\"\\t\"$7}}' {V}/repeticoes/Mcap_v3.satellites.out | sort -k1,1 -k2,2n | bedtools merge > {sat02raw}")
s02=sum(int(l.split()[2])-int(l.split()[1]) for l in open(sat02raw))
inn=sum(int(l.split()[2])-int(l.split()[1]) for l in sh(f'bedtools intersect -a {sat02raw} -b {O}/period395.merged.bed').splitlines())
w('McapSat02_em_arrays395_pct',round(100*inn/s02,2)); w('arrays395_anotados_McapSat02_pct',round(100*inn/nr,2))
sh(f"cat {S01} {sat02raw} | cut -f1-3 | sort -k1,1 -k2,2n | bedtools merge > {O}/satu.bed")
covs=[float(l.split()[-1]) for l in sh(f'sort -k1,1 -k2,2n {O}/period395.bed | bedtools coverage -a - -b {O}/satu.bed').splitlines()]
w('arrays_cobertura>=90',sum(c>=0.9 for c in covs),round(100*sum(c>=0.9 for c in covs)/len(covs),1),'abaixo_50',sum(c<0.5 for c in covs))
# interstices
sh(f'bedtools subtract -a {O}/period395.merged.bed -b {O}/satu.bed | sort -k1,1 -k2,2n > {O}/intersticios.bed')
I=[(l.split()[0],int(l.split()[1]),int(l.split()[2])) for l in open(f'{O}/intersticios.bed')]
arr={}; 
for l in open(f'{O}/period395.merged.bed'):
    c,s,e=l.split(); arr.setdefault(c,[]).append((int(s),int(e)))
term=0
for c,s,e in I:
    if any(s==a or e==b for a,b in arr[c]): term+=1
Ls=[e-s for c,s,e in I]
w('intersticios_n',len(I),'bp',sum(Ls),'mediana',st.median(Ls),'internos_pct',round(100*(len(I)-term)/len(I),1))
gc=sh(f"bedtools nuc -fi {V}/montagem/mcap_final_v3.fa -bed {O}/intersticios.bed | awk 'NR>1{{g+=$8+$9; t+=$7+$8+$9+$10}} END{{printf \"%.2f\", 100*g/t}}'")
w('intersticios_GC',gc)
# spacing: same script as the original
sh(f'python3 {P}/anotacao/repeats/measure_satellite_periodicity.py --rm-out {V}/repeticoes/Mcap_v3.satellites.out --outdir {O}/periodicidade > {O}/periodicidade.log 2>&1')
print(open(f'{O}/periodicidade.log').read())
# rDNA sub-repeats (period 110-125 bp) inside the main 45S array (Chr02:66,133,663-67,327,518)
sr=[a for a in A if a[0]=='Chr02' and 110<=a[3]<=125 and a[1]>=66133662 and a[2]<=67327518]
if sr: w('subrepeticoes_rDNA',len(sr),round(min(a[1] for a in sr)/1e6,2),round(max(a[2] for a in sr)/1e6,2))
