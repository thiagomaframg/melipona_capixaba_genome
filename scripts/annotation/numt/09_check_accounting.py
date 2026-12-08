import sys
sys.path.insert(0,'scripts')
from lib_intervals import *
R="/home/thiagomafra/projetos/asf/capixaba/anotacao/repeats/Mcapixaba_repeat_annotation"
inter=read_rm_out(f"{R}/Mcapixaba.interspersed.out"); sat=read_rm_out(f"{R}/Mcapixaba.satellites.out")
G=1367608389
def top(k): return k.split('/')[0]
sel={'Retro':lambda r:top(r[4]) in('LTR','LINE','SINE'),'DNA':lambda r:top(r[4])=='DNA','Unknown':lambda r:r[4]=='Unknown','RC':lambda r:top(r[4])=='RC',
'Simple/low':lambda r:r[4] in('Simple_repeat','Low_complexity'),'smallRNA':lambda r:top(r[4]) in('rRNA','tRNA','snRNA','scRNA','srpRNA')}
D={k:group(inter,f) for k,f in sel.items()}
for k,v in D.items(): print(k,total(v), 'raw sum', sum(r[2]-r[1] for r in inter if sel[k](r)))
I=union(D['Retro'],D['DNA'],D['Unknown']); print('interspersed (union .out)',total(I),'tbl 126897960')
MITO5=set(MITO_FAMS)
F5=group(inter,lambda r:r[3] in MITO5)
other=group(inter,lambda r:r[3] not in MITO5 and (sel['Retro'](r) or sel['DNA'](r) or sel['Unknown'](r)))
other_all=group(inter,lambda r:r[3] not in MITO5)
print('F5',total(F5),'F5∩other interspersed',total(intersect(F5,other)),'F5∩any other 2nd-round annotation',total(intersect(F5,other_all)))
RECL=read_bed(f"{R}/trf_satellite_validation_final/13_reclassificacao_exata/reclassificar.merged.bed")
S=group(sat,lambda r:r[4].startswith('Satellite')); SL=group(sat,lambda r:r[4] in('Simple_repeat','Low_complexity'))
ALL1=group(sat); ALL2=group(inter)
print('1st round union',total(ALL1),'2nd',total(ALL2),'overlap',total(intersect(ALL1,ALL2)),'union',total(union(ALL1,ALL2)))
print('F5∩simple 1a',total(intersect(F5,SL)),'F5∩sat',total(intersect(F5,S)))
for k in ('Retro','DNA','Unknown'): print('class_name',k,'∩ reclass',total(intersect(D[k],RECL)),' ∩ round 1',total(intersect(D[k],ALL1)))
Unk=D['Unknown']; Uex=subtract(Unk,union(D['Retro'],D['DNA']))
print('Unknown exclusive',total(Uex))
print('Reclass outside the 2nd round',total(subtract(RECL,ALL2)))
