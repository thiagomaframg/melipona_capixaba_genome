#!/usr/bin/env python3
# 16_link_ids.py — reescreve assets/app.js: busca + ficha de gene com IDs linkados
# aos respectivos bancos (Pfam/InterPro/GO/KEGG/EC/CAZy). Nao toca em outras paginas.
import os
PORTAL = os.path.expanduser("~/projetos/asf/capixaba/portal_mcapixaba_final")

JS = r"""
function dbUrl(kind,id){id=(id||'').trim();switch(kind){
 case 'pfam':return 'https://www.ebi.ac.uk/interpro/entry/pfam/'+id+'/';
 case 'interpro':return 'https://www.ebi.ac.uk/interpro/entry/InterPro/'+id+'/';
 case 'go':return 'https://www.ebi.ac.uk/QuickGO/term/'+id;
 case 'ko':return 'https://www.kegg.jp/entry/'+id;
 case 'kegg_path':return 'https://www.kegg.jp/pathway/'+id;
 case 'ec':return 'https://enzyme.expasy.org/EC/'+id;
 case 'cazy':return 'http://www.cazy.org/'+id.split('_')[0]+'.html';}return null;}
function linkify(kind,value){
 if(!value||value==='—')return '—';
 var sep=(kind==='interpro'||kind==='pfam'||kind==='go')?'|':',';
 var join=(kind==='interpro')?'<br>':', ';
 return value.split(sep).map(function(t){t=t.trim();if(!t)return '';
  var id=t,label=t;
  if(kind==='interpro')id=t.split(':')[0];
  if(kind==='ko'){id=t.replace(/^ko:/,'');label=id;}
  var u=dbUrl(kind,id);
  return u?('<a href="'+u+'" target="_blank" rel="noopener">'+label+'</a>'):label;
 }).filter(Boolean).join(join);}
function geneRows(g){return [
  ['Gene ID',g.gene_id],['Symbol',g.gene_symbol||'—'],['Product',g.product||'—'],['Biotype',g.biotype],
  ['Location',g.seqid+':'+g.start+'-'+g.end+' ('+g.strand+')'],['Representative protein',g.rep_protein||'—'],
  ['InterPro',linkify('interpro',g.interpro)],['Pfam',linkify('pfam',g.pfam)],['GO',linkify('go',g.go)],
  ['KEGG KO',linkify('ko',g.kegg_ko)],['KEGG pathway',linkify('kegg_path',g.kegg_pathway)],
  ['EC',linkify('ec',g.ec)],['CAZy',linkify('cazy',g.cazy)],['COG',g.cog_category||'—'],
  ['eggNOG description',g.eggnog_desc||'—']];}
function geneTable(g,extra){
  return '<h1>'+(g.gene_symbol||g.gene_id)+'</h1><p class="sub">'+(g.product||'')+'</p>'+(extra||'')+
    '<table>'+geneRows(g).map(function(r){return '<tr><th style="width:210px">'+r[0]+'</th><td>'+r[1]+'</td></tr>';}).join('')+'</table>';}

async function runSearch(){
  var box=document.getElementById('q'), out=document.getElementById('results');
  if(!box) return;
  var data=await (await fetch('data/gene_search_index.json')).json();
  var blob=data.map(function(d){return {d:d,q:(d.i+' '+d.n+' '+(d.p||'')+' '+d.b).toLowerCase()};});
  function render(){
    var q=box.value.trim().toLowerCase();
    if(q.length<2){out.innerHTML='<p class="hint">Type at least 2 characters (gene ID, symbol, product, biotype…).</p>';return;}
    var hits=blob.filter(function(x){return x.q.indexOf(q)>=0;}).slice(0,200).map(function(x){return x.d;});
    out.innerHTML='<p class="hint">'+hits.length+(hits.length===200?'+':'')+' results</p>'+
      '<table><tr><th>ID</th><th>Type</th><th>Location</th><th>Biotype</th><th>Product</th></tr>'+
      hits.map(function(d){
        var loc=d.c+':'+d.s+'-'+d.e;
        var jb='jbrowse/?assembly=Mcapixaba_final&loc='+encodeURIComponent(loc);
        var idc=d.k==='gene'?('<a href="gene.html?id='+encodeURIComponent(d.i)+'">'+d.i+'</a>'):('<span class="mono">'+d.i+'</span>');
        return '<tr><td>'+idc+'</td><td>'+d.k+'</td><td><a href="'+jb+'">'+loc+'</a></td><td>'+d.b+'</td><td>'+(d.p||'')+'</td></tr>';
      }).join('')+'</table>';
  }
  box.addEventListener('input',render); render();
}
async function loadGene(){
  var wrap=document.getElementById('gene'); if(!wrap) return;
  var id=new URLSearchParams(location.search).get('id');
  if(!id){wrap.innerHTML='<p>No gene id.</p>';return;}
  var db=await (await fetch('data/functional_by_gene.json')).json();
  var g=db[id]; if(!g){wrap.innerHTML='<p>Gene <span class="mono">'+id+'</span> not found.</p>';return;}
  var loc=g.seqid+':'+g.start+'-'+g.end;
  var extra='<p><a href="jbrowse/?assembly=Mcapixaba_final&loc='+encodeURIComponent(loc)+'">View in genome browser →</a></p>';
  wrap.innerHTML=geneTable(g,extra);
}
document.addEventListener('DOMContentLoaded',function(){runSearch();loadGene();});
"""
open(f"{PORTAL}/assets/app.js","w").write(JS)
print("assets/app.js reescrito (IDs linkados na ficha de gene).")
