#!/usr/bin/env python3
"""Structural annotation of the trimmed assembly (EGAPx 0.5.2) with the v3 names (ptg -> unplaced).
Checks that every seqid exists in v3 and that nothing lies on the removed mitochondrial contig."""
P='/home/thiagomafra/projetos/asf/capixaba'
EG=f'{P}/anotacao/egapx_aparada/out_Mcap_aparada_egapx_rnaseq'
ren=dict(l.rstrip('\n').split('\t') for l in open(f'{P}/assembly_renamed/rename_map.tsv'))
fai={l.split('\t')[0]:int(l.split('\t')[1]) for l in open(f'{P}/versao_final/montagem/mcap_final_v3.fa.fai')}
for src,dst in [('complete.genomic.gff','Mcap_v3.genomic.gff'),('complete.genomic.gtf','Mcap_v3.genomic.gtf')]:
    n=0
    with open(f'{EG}/{src}') as fi, open(f'{P}/versao_final/anotacao/{dst}','w') as fo:
        for l in fi:
            if l.startswith('##sequence-region'):
                f=l.split(); f[1]=ren.get(f[1],f[1])
                if f[1] not in fai: continue
                fo.write(' '.join(f)+'\n'); continue
            if l.startswith('#') or not l.strip(): fo.write(l); continue
            f=l.split('\t'); f[0]=ren.get(f[0],f[0])
            assert f[0] in fai, f[0]
            assert int(f[4])<=fai[f[0]], (f[0],f[4])
            fo.write('\t'.join(f)); n+=1
    print(dst,'linhas',n)
# mRNA -> protein map (orig_protein_id without prefix)
with open(f'{P}/versao_final/anotacao/mrna2protein.tsv','w') as fo:
    for l in open(f'{P}/versao_final/anotacao/Mcap_v3.genomic.gff'):
        f=l.rstrip('\n').split('\t')
        if len(f)==9 and f[2]=='mRNA':
            a=dict(x.split('=',1) for x in f[8].split(';') if '=' in x)
            if 'orig_protein_id' in a: fo.write(f"{a['ID']}\t{a['orig_protein_id'].split('|')[-1]}\n")
