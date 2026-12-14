#!/usr/bin/env python3
"""Final assembly: trimmed version, ptg names -> unplaced (rename_map), without unplaced_02010 (mitochondrion)."""
import hashlib
AP='../avaliacao_duplicacoes/versao_aparada/mcap_aparada.fa'
RMAP='../assembly_renamed/rename_map.tsv'
REMOVE={'unplaced_02010'}
ren=dict(l.rstrip('\n').split('\t') for l in open(RMAP))
assert len(set(ren.values()))==len(ren)
def read(fn):
    name=None;buf=[]
    for l in open(fn):
        if l.startswith('>'):
            if name: yield name,''.join(buf)
            name=l[1:].split()[0];buf=[]
        else: buf.append(l.strip())
    if name: yield name,''.join(buf)
out=open('montagem/mcap_final_v3.fa','w'); tab=open('montagem/nomes_v3.tsv','w')
tab.write('nome_aparada\tnome_final\tcomprimento\tmd5\tstatus\n')
n=tot=0
for nm,s in read(AP):
    new=ren.get(nm,nm); md=hashlib.md5(s.encode()).hexdigest()
    if new in REMOVE:
        tab.write(f'{nm}\t{new}\t{len(s)}\t{md}\tremovida_mitocondria\n')
        open('montagem/removida_unplaced_02010.fa','w').write(f'>{new} {nm}\n{s}\n'); continue
    tab.write(f'{nm}\t{new}\t{len(s)}\t{md}\tmantida\n')
    out.write(f'>{new}\n')
    for i in range(0,len(s),80): out.write(s[i:i+80]+'\n')
    n+=1;tot+=len(s)
out.close(); print('sequencias',n,'bp',tot)
