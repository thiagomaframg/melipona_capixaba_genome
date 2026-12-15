"""Figure 5: McapSat01/02 and the NUMT unit in Melipona, public data (numt_revisao/08_satelites_leituras/)."""
import csv
from bmc import plt, save
D='/home/thiagomafra/projetos/asf/capixaba/anotacao/repeats/numt_revisao/08_satelites_leituras'
S={(r['especie'],{'montagem':'asm','Illumina':'ill','HiFi CP743':'long2'}.get(r['fonte'],'long')):
   (float(r['McapSat01_pct']),float(r['McapSat02_pct'])) for r in csv.DictReader(open(f'{D}/satelites.tsv'),delimiter='\t')}
del S[('fasciculata','asm')]   # assembly without public deposit
N={r['especie']:r for r in csv.DictReader(open(f'{D}/numt_longas.tsv'),delimiter='\t')}
SP=['capixaba','scutellaris','quadrifasciata','bicolor','fasciculata']
SUB=['Michmelia','Michmelia','Melipona s. str.','Eomelipona','Melikerria']
def build(w):
    fig=plt.figure(figsize=(w,w*0.72))
    gs=fig.add_gridspec(2,2,height_ratios=[1.25,1],hspace=0.62,wspace=0.3)
    a=fig.add_subplot(gs[0,:]); b=fig.add_subplot(gs[1,0]); c=fig.add_subplot(gs[1,1])
    for i,sp in enumerate(SP):
        cols=[('asm','A'),('ill','S'),('long','L')]
        if sp=='capixaba': cols=[('asm','A'),('ill','S'),('long','L1'),('long2','L2')]
        larg=0.21 if len(cols)==4 else 0.27
        for j,(k,lab) in enumerate(cols):
            x=i+(j-(len(cols)-1)/2)*larg
            if (sp,k) not in S:
                a.text(x,1.5,'n.a.',ha='center',va='bottom',fontsize=6,color='0.4',rotation=90); continue
            s1,s2=S[(sp,k)]
            a.bar(x,s1,larg-0.02,color='#B5205C'); a.bar(x,s2,larg-0.02,bottom=s1,color='#0B6E6E')
            t=s1+s2
            a.text(x,t+1.2,'<0.1' if t<0.1 else f'{t:.1f}',ha='center',va='bottom',fontsize=6)
            a.text(x,-2.5,lab,ha='center',va='top',fontsize=6.5)
    a.set_xticks(range(len(SP))); a.set_xticklabels([f'M. {s}\n({g})' for s,g in zip(SP,SUB)],fontsize=7,style='italic')
    a.tick_params(axis='x',length=0,pad=11); a.set_ylim(0,86); a.set_ylabel('McapSat01 + McapSat02 (% of bases)',fontsize=7)
    a.legend(handles=[plt.Rectangle((0,0),1,1,color=c_) for c_ in ('#B5205C','#0B6E6E')],labels=['McapSat01','McapSat02'],frameon=False,fontsize=7,loc='upper right')
    sp4=['capixaba_CQ947','capixaba_CP743','scutellaris','quadrifasciata','bicolor']
    nomes=['M. capixaba (L1)','M. capixaba (L2)','M. scutellaris','M. quadrifasciata','M. bicolor']
    junc=[int(N[s]['juncao_mosaico']) for s in sp4]
    flan=[100*int(N[s]['bordas_com_satelite'])/int(N[s]['bordas_avaliaveis']) for s in sp4]
    for ax,v,fmt,yl in ((b,junc,'{:.0f}','Reads with the NUMT-unit junction'),(c,flan,'{:.0f}','NUMT borders next to satellite (%)')):
        ax.bar(range(5),v,0.6,color='#E8A317')
        for i,y in enumerate(v): ax.text(i,y+max(v)*0.02,fmt.format(y),ha='center',va='bottom',fontsize=6.5)
        ax.set_xticks(range(5)); ax.set_xticklabels(nomes,rotation=35,ha='right',fontsize=6.5,style='italic')
        ax.set_ylim(0,max(v)*1.14); ax.set_ylabel(yl,fontsize=7)
    for ax,l in ((a,'A'),(b,'B'),(c,'C')):
        ax.spines[['top','right']].set_visible(False); ax.tick_params(axis='y',labelsize=6.5)
        ax.text(-0.075 if ax is a else -0.19,1.04,l,transform=ax.transAxes,fontsize=10,fontweight='bold')
    return fig
save(build,'Figure5')
