#!/usr/bin/env python3
"""AGP 2.1 of the v3 assembly: original curated AGP (mcap_renamed_reordered.agp) + cuts of the trimmed
version (liftover.tsv), v3 names (ptg -> unplaced), without unplaced_02010. Validated by rebuilding each object from
the contigs (contig_corrected.fa) and comparing base by base with mcap_final_v3.fa."""
import sys, collections
P='/home/thiagomafra/projetos/asf/capixaba'
OLDAGP=f'{P}/sintenia/vs_mquadri/mcap_renamed_reordered.agp'
LIFT=f'{P}/avaliacao_duplicacoes/versao_aparada/liftover.tsv'
CTG=f'{P}/montagem/hifiasm_run9/purge_dups_run_v2/inspector-correct_run/contig_corrected.fa'
V3=f'{P}/versao_final/montagem/mcap_final_v3.fa'
OUT=f'{P}/versao_final/agp/mcap_final_v3.agp'
EVID='align_genus;proximity_ligation'
ren=dict(l.rstrip('\n').split('\t') for l in open(f'{P}/assembly_renamed/rename_map.tsv'))
def readfa(fn):
    d={};n=None;b=[]
    for l in open(fn):
        if l[0]=='>':
            if n: d[n]=''.join(b)
            n=l[1:].split()[0];b=[]
        else: b.append(l.strip())
    if n: d[n]=''.join(b)
    return d
ctg=readfa(CTG); v3=readfa(V3)
comp=collections.defaultdict(list)   # old object -> [(ob,oe,type,cname,cb,ce,ori)] 0-based half-open in the object
for l in open(OLDAGP):
    if l.startswith('#') or not l.strip(): continue
    f=l.rstrip('\n').split('\t'); ob,oe=int(f[1])-1,int(f[2])
    if f[4]=='W': comp[f[0]].append((ob,oe,'W',f[5],int(f[6]),int(f[7]),f[8]))
    else: comp[f[0]].append((ob,oe,'G',None,None,None,None))
rows=collections.defaultdict(list)
for l in open(LIFT):
    if l.startswith('seq_nova'): continue
    sn,ns,ne,so,os_,oe=l.split('\t'); rows[ren.get(sn,sn)].append((int(ns),int(ne),so,int(os_),int(oe)))
def rc(s): return s[::-1].translate(str.maketrans('ACGTNacgtn','TGCANtgcan'))
out=open(OUT,'w'); out.write('##agp-version 2.1\n# Melipona capixaba mcap_final_v3 (aparada, sem mitocondria)\n')
nW=nG=0; erros=0
for obj in v3:
    if obj not in rows: print('sem liftover:',obj); erros+=1; continue
    parts=[]  # (type, length, cname, cb, ce, ori)
    pos=0
    for ns,ne,so,os_,oe in sorted(rows[obj]):
        if ns>pos: parts.append(('G',ns-pos,None,None,None,None))
        elif ns<pos: print('sobreposicao',obj,ns,pos); erros+=1
        old=comp.get(so) or [(0,oe if False else len(ctg[so]),'W',so,1,len(ctg[so]),'+')]
        for ob,cend,t,cn,cb,ce,ori in old:
            s,e=max(ob,os_),min(cend,oe)
            if s>=e: continue
            if t=='G': parts.append(('G',e-s,None,None,None,None)); continue
            if ori=='+': b=cb+(s-ob); en=cb+(e-ob)-1
            else: en=ce-(s-ob); b=ce-(e-ob)+1
            parts.append(('W',e-s,cn,b,en,ori))
        pos=ne
    if pos<len(v3[obj]): parts.append(('G',len(v3[obj])-pos,None,None,None,None))
    # merge adjacent gaps
    m=[]
    for p in parts:
        if m and p[0]=='G' and m[-1][0]=='G': m[-1]=('G',m[-1][1]+p[1],None,None,None,None)
        else: m.append(p)
    seq=[];x=1
    for i,(t,L,cn,b,en,ori) in enumerate(m,1):
        if t=='W':
            s=ctg[cn][b-1:en]; seq.append(s if ori=='+' else rc(s))
            out.write(f'{obj}\t{x}\t{x+L-1}\t{i}\tW\t{cn}\t{b}\t{en}\t{ori}\n'); nW+=1
        else:
            seq.append('N'*L)
            out.write(f'{obj}\t{x}\t{x+L-1}\t{i}\tU\t{L}\tscaffold\tyes\t{EVID}\n' if L==100 else
                      f'{obj}\t{x}\t{x+L-1}\t{i}\tN\t{L}\tscaffold\tyes\t{EVID}\n'); nG+=1
        x+=L
    if ''.join(seq).upper()!=v3[obj].upper(): print('DIFERE',obj,len(''.join(seq)),len(v3[obj])); erros+=1
out.close()
print(f'objetos {len(v3)} | componentes W {nW} | lacunas {nG} | erros {erros}')
