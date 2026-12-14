#!/usr/bin/env python3
"""[v3 final: 395-bp TRF arrays from TRF run on v3; annotation without egapxtmp_005637]
Repeat partition of v3 (each base counted once), intra-array and NUMT reclassification, Tables 2/3,
non-satellite compartment, gene density, 1 Mb windows (Circos) and Spearman.
Usage: 09b_repeticoes_numeros_final.py <sat.out> <interspersed.out> <tag>
Rules (same as the original annotation and numt/11_manuscript_tables.py):
- satellites = McapSat01/McapSat02 families of the first pass;
- interstices = TRF arrays of 395 bp period minus the union of satellites; second-pass families with >=90% of their
  footprint in interstices are 'confined', and their part inside interstices becomes intra-array structure;
- NUMT = footprint of the 7 mitochondrial families minus other interspersed families, intra-array and satellites;
- priority partition: McapSat01 > McapSat02 > intra-array > NUMT > retro > DNA > RC > Unknown >
  simple/low complexity (both passes) > others (small RNAs etc.)."""
import sys, os, bisect, collections, subprocess
sys.path.insert(0,'/home/thiagomafra/projetos/asf/capixaba/anotacao/repeats/numt_revisao/scripts')
from lib_intervalos import merge,total,union,intersect,subtract,read_rm_out,group,write_bed,MITO_FAMS
from scipy.stats import spearmanr
P='/home/thiagomafra/projetos/asf/capixaba'; V=f'{P}/versao_final'
satf,intf,tag=sys.argv[1:4]
OUT=f'{V}/numeros/{tag}'; os.makedirs(OUT,exist_ok=True)
ren=dict(l.rstrip('\n').split('\t') for l in open(f'{P}/assembly_renamed/rename_map.tsv'))
FAI={l.split('\t')[0]:int(l.split('\t')[1]) for l in open(f'{V}/montagem/mcap_final_v3.fa.fai')}
G=sum(FAI.values())
def rd(fn):
    rows=[]
    for s,a,b,fam,cls in read_rm_out(fn):
        s=ren.get(s,s)
        if s in FAI: rows.append((s,a,b,fam,cls))
    return rows
sat=rd(satf); inter=rd(intf)
# --- 395 bp TRF arrays recomputed on v3 (16_trf_v3.sh + 19_satelites_v3.py) ---
p395=collections.defaultdict(list)
for l in open(f'{V}/satelites_v3/period395.merged.bed'):
    c,s,e=l.split()[:3]; p395[c].append((int(s),int(e)))
P395=merge(p395)
S01=group(sat,lambda r:r[3].startswith('McapSat01')); S02=subtract(group(sat,lambda r:r[3].startswith('McapSat02')),S01)
SATU=union(S01,S02)
INTERST=subtract(P395,SATU)
famfoot=collections.defaultdict(list)
for r in inter: famfoot[r[3]].append(r)
conf=[]
for fam,rs in famfoot.items():
    d=group(rs); t=total(d)
    if not t: continue
    i=total(intersect(d,INTERST))
    if i: conf.append((fam,rs[0][4],t,i,100*i/t))
conf.sort(key=lambda x:-x[4])
CONF={f for f,_,_,_,p in conf if p>=90}
RECL=subtract(intersect(group(inter,lambda r:r[3] in CONF),INTERST),SATU)
is_int=lambda k:k=='Unknown' or k.split('/')[0] in('LTR','LINE','SINE','DNA','RC')
F7=group(inter,lambda r:r[3] in MITO_FAMS)
OTHER=group(inter,lambda r:r[3] not in MITO_FAMS and is_int(r[4]))
NUMT=subtract(F7,union(OTHER,RECL,SATU))
taken=union(SATU,RECL,NUMT)
cats=[]
def take(name,d):
    global taken
    x=subtract(d,taken); taken=union(taken,x); cats.append((name,x))
top=lambda k:k.split('/')[0]
take('retroelements',group(inter,lambda r:r[3] not in MITO_FAMS and top(r[4]) in('LTR','LINE','SINE')))
take('DNA transposons',group(inter,lambda r:r[3] not in MITO_FAMS and top(r[4])=='DNA'))
take('rolling-circles',group(inter,lambda r:r[3] not in MITO_FAMS and top(r[4])=='RC'))
take('unclassified',group(inter,lambda r:r[3] not in MITO_FAMS and r[4]=='Unknown'))
SIMPLE=union(group(sat,lambda r:r[4] in('Simple_repeat','Low_complexity')),group(inter,lambda r:r[4] in('Simple_repeat','Low_complexity')))
take('simple',SIMPLE)
take('other',union(group(sat),group(inter)))
D={n:x for n,x in cats}
INTER_TOT=sum(total(D[k]) for k in('retroelements','DNA transposons','rolling-circles','unclassified'))
MASK=total(taken)
pc=lambda a,b=G:f'{100*a/b:.2f}'
sub=collections.Counter()
for r in inter:
    if r[3] not in MITO_FAMS and top(r[4]) in('LTR','LINE','SINE'): sub[top(r[4])]+=0
lines=[('Satellite array space',total(SATU)+total(RECL)),('- McapSat01-2523',total(S01)),('- McapSat02-197',total(S02)),
 ('- intra-array structure (reclassified)',total(RECL)),('Mitochondrial-derived (NUMT) sequence',total(NUMT)),
 ('Interspersed repeats',INTER_TOT)]
# retroelement subclasses (same priority)
R=D['retroelements']
for k in('LTR','LINE','SINE'):
    d=intersect(R,group(inter,lambda r,k=k:r[3] not in MITO_FAMS and top(r[4])==k)); lines.append((f'-- {k}',total(d)))
gy=intersect(R,group(inter,lambda r:r[4] in('LTR/Gypsy','LTR/DIRS'))); lines.append(('--- Gypsy/DIRS1',total(gy)))
tc=intersect(D['DNA transposons'],group(inter,lambda r:r[4]=='DNA/TcMar-Tc1' or 'Tc1' in r[4] or 'Pogo' in r[4])); 
lines += [('- retroelements',total(R)),('- DNA transposons',total(D['DNA transposons'])),('-- Tc1-IS630-Pogo',total(tc)),
 ('- rolling-circles',total(D['rolling-circles'])),('- unclassified',total(D['unclassified'])),
 ('Simple repeats and low complexity',total(D['simple'])),('Other (small RNA and similar)',total(D['other'])),
 ('Total masked',MASK),('Unmasked',G-MASK),('Assembly total',G)]
with open(f'{OUT}/tabela2.tsv','w') as o:
    o.write('categoria\tbp\tpct\n')
    for k,v in lines: o.write(f'{k}\t{v}\t{pc(v)}\n')
with open(f'{OUT}/confinamento.tsv','w') as o:
    o.write('familia\tclasse\tpegada_bp\tem_intersticios_bp\tpct\n')
    for c in conf: o.write('%s\t%s\t%d\t%d\t%.2f\n'%c)
for n,d in [('sat01',S01),('sat02',S02),('intra_array',RECL),('numt',NUMT),('intersticios',INTERST),('p395_v3',P395)]: write_bed(d,f'{OUT}/{n}.bed')
# genes
genes=[]
for l in open(f'{V}/anotacao/Mcap_v3.final.genomic.gff'):
    f=l.rstrip('\n').split('\t')
    if len(f)==9 and f[2]=='gene' and 'gene_biotype=protein_coding' in f[8]: genes.append((f[0],int(f[3])-1,int(f[4])))
mid_out=sum(1 for c,s,e in genes if not intersect({c:[((s+e)//2,(s+e)//2+1)]},SATU))
comp=G-total(SATU); numt_out=total(subtract(NUMT,SATU))
chroms=[f'Chr0{i}' for i in range(1,10)]
genes_chr=sum(1 for g in genes if g[0] in chroms)
with open(f'{OUT}/compartimento.tsv','w') as o:
    for k,v in [('genome_bp',G),('McapSat01+02_bp',total(SATU)),('McapSat01+02_pct',pc(total(SATU))),
      ('nao_satelite_bp',comp),('genes_codificantes',len(genes)),('genes_codificantes_em_Chr01-09',genes_chr),
      ('pct_genes_em_Chr',f'{100*genes_chr/len(genes):.2f}'),('genes_ponto_medio_fora_satelite',mid_out),
      ('densidade_genes_por_Mb_nao_satelite',f'{mid_out/comp*1e6:.1f}'),('nao_satelite_sem_NUMT_bp',comp-numt_out),
      ('densidade_sem_NUMT',f'{mid_out/(comp-numt_out)*1e6:.1f}'),('interspersos_pct_do_nao_satelite',pc(INTER_TOT,comp)),
      ('unmasked_euchromatic_bp',G-MASK),('familias_confinadas',len(CONF)),('NUMT_pct',pc(total(NUMT)))]:
        o.write(f'{k}\t{v}\n')
# per chromosome
with open(f'{OUT}/por_cromossomo.tsv','w') as o:
    o.write('seq\tcomprimento\tMcapSat01\tMcapSat02\tsat_pct\tNUMT\tgenes_codificantes\n')
    for c in chroms+['nao_ancorados']:
        sel=[c] if c in FAI else [x for x in FAI if x not in chroms]
        L=sum(FAI[x] for x in sel); a=sum(e-s for x in sel for s,e in S01.get(x,[])); b=sum(e-s for x in sel for s,e in S02.get(x,[]))
        m=sum(e-s for x in sel for s,e in NUMT.get(x,[])); g=sum(1 for q in genes if q[0] in sel)
        o.write(f'{c}\t{L}\t{a}\t{b}\t{pc(a+b,L)}\t{m}\t{g}\n')
# 1 Mb windows (Circos) + Spearman
win=[]
for c in chroms:
    for s in range(0,FAI[c],1_000_000): win.append((c,s,min(s+1_000_000,FAI[c])))
gcount=collections.Counter()
for c,s,e in genes:
    if c in chroms:
        for w in win:
            if w[0]==c and w[1]<e and s<w[2]: gcount[w]+=1
def frac(d,w): return total(intersect({w[0]:[(w[1],w[2])]},d))/(w[2]-w[1])
rows=[]
with open(f'{OUT}/windows.tsv','w') as o:
    o.write('chrom\tstart\tend\tgene_density\tsat01_frac\tsat02_frac\n')
    for w in win:
        dens=gcount[w]/((w[2]-w[1])/1e6); a=frac(S01,w); b=frac(S02,w); rows.append((dens,a,b))
        o.write(f'{w[0]}\t{w[1]}\t{w[2]}\t{dens:.4f}\t{a:.6f}\t{b:.6f}\n')
with open(f'{OUT}/chr_win.bed','w') as o:
    for w in win: o.write('%s\t%d\t%d\n'%w)
r1=spearmanr([x[0] for x in rows],[x[1]+x[2] for x in rows]); r2=spearmanr([x[0] for x in rows],[x[1] for x in rows])
with open(f'{OUT}/spearman.txt','w') as o:
    o.write(f'n_janelas\t{len(rows)}\nrho_sat01+02\t{r1.correlation:.3f}\tP\t{r1.pvalue:.2e}\nrho_sat01\t{r2.correlation:.3f}\tP\t{r2.pvalue:.2e}\n')
subprocess.run(f"bedtools nuc -fi {V}/montagem/mcap_final_v3.fa -bed {OUT}/chr_win.bed | awk '!/^#/ {{printf \"%s\\t%s\\t%s\\t%.6f\\n\", $1, $2, $3, ($7+$8)/($6+$7+$8+$9)}}' > {OUT}/gc_windows.tsv",shell=True,check=True)
for f in('tabela2.tsv','compartimento.tsv','por_cromossomo.tsv','spearman.txt'): print(f'== {f}'); print(open(f'{OUT}/{f}').read())
