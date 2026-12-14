#!/usr/bin/env python3
"""Per-database counts of the functional annotation and repository charts.

Reads the InterProScan 6 and eggNOG-mapper outputs (longest isoform of each gene) and writes:
  results/functional/functional_charts.json
  figures/functional/<database>.png   one chart per database, for the clickable README blocks
  docs/functional_annotation.html     standalone interactive page
and updates, in the README, the section between the <!-- functional-charts --> and <!-- /functional-charts --> markers.
Each gene counts once per category.
"""
import collections
import glob
import json
import re
import textwrap
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parents[2]
BASE = Path.home() / "projetos/asf/capixaba"
E = BASE / "anotacao/egapx_aparada/funcional"  # annotation of the trimmed (final) assembly
IPS = str(E / "ips/out/mcap_proteins_longest.faa.tsv")
EGG = str(E / "eggnog/Mcap_aparada_eggnog_eukaryota.emapper.annotations")
FINAL_PROTEINS = BASE / "versao_final/anotacao/Mcap_v3_final_proteins_longest.faa"
OBO = Path.home() / "projetos/data/TRINOTATE_DATA_DIR/go-basic.obo"
KEGG = Path.home() / "projetos/data/kegg_pathway_list.txt"
PAGES = "https://thiagomaframg.github.io/melipona_capixaba_genome"
TOP, GO_PER_NS = 20, 7
OVERVIEW = {"01100", "01110", "01120", "01130", "01200", "01210", "01212", "01220", "01230", "01232",
            "01240", "01250"}
COG = {"J": "Translation, ribosomal structure", "A": "RNA processing and modification", "K": "Transcription",
       "L": "Replication, recombination, repair", "B": "Chromatin structure and dynamics",
       "D": "Cell cycle control, division", "Y": "Nuclear structure", "V": "Defense mechanisms",
       "T": "Signal transduction", "M": "Cell wall/membrane biogenesis", "N": "Cell motility",
       "Z": "Cytoskeleton", "W": "Extracellular structures", "U": "Intracellular trafficking, secretion",
       "O": "Protein modification, turnover, chaperones", "C": "Energy production and conversion",
       "G": "Carbohydrate metabolism", "E": "Amino acid metabolism", "F": "Nucleotide metabolism",
       "H": "Coenzyme metabolism", "I": "Lipid metabolism", "P": "Inorganic ion metabolism",
       "Q": "Secondary metabolites", "R": "General function prediction", "S": "Function unknown"}

reps = {line[1:].split()[0] for line in open(FINAL_PROTEINS) if line.startswith(">")}

ipr, pfam, go = (collections.defaultdict(set) for _ in range(3))
name, signal, tm = {}, {}, collections.Counter()
ips_any = set()
for line in open(IPS):
    f = line.rstrip("\n").split("\t")
    p, db = f[0], f[3]
    if p not in reps:  # gene model removed from the final annotation (a NUMT)
        continue
    ips_any.add(p)
    if db == "Pfam":
        pfam[p].add(f[4])
        name[f[4]] = f[5]
    if db == "SignalP":
        signal[p] = int(f[7])
    if db == "Phobius" and f[4] == "TRANSMEMBRANE":
        tm[p] += 1
    if len(f) > 12 and f[11].startswith("IPR"):
        ipr[p].add(f[11])
        name[f[11]] = f[12]
    if len(f) > 13 and f[13].startswith("GO:"):
        go[p].update(re.findall(r"GO:\d{7}", f[13]))

egg = {}
for line in open(EGG):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    p = f[0].split("|")[-1]
    if p in reps:
        egg[p] = {"cog": f[6], "go": f[9], "ko": f[11], "path": f[12], "pfam": f[20]}


def has(key):
    return sum(1 for v in egg.values() if v[key] not in ("", "-"))


go_name, go_ns, obsolete, cur = {}, {}, set(), None
for line in open(OBO):
    if line.startswith("["):
        cur = None
    elif line.startswith("id: GO:"):
        cur = line[4:].strip()
    elif cur and line.startswith("name:"):
        go_name[cur] = line[6:].strip()
    elif cur and line.startswith("namespace:"):
        go_ns[cur] = {"molecular_function": "MF", "biological_process": "BP",
                      "cellular_component": "CC"}[line.split()[1]]
    elif cur and line.startswith("is_obsolete: true"):
        obsolete.add(cur)
ROOTS = {"GO:0008150", "GO:0003674", "GO:0005575"}

kegg_name = {}
for line in open(KEGG):
    f = line.rstrip("\n").split("\t")
    if len(f) >= 2:
        kegg_name[re.sub(r"\D", "", f[0])[-5:]] = f[1]


def count(values):
    c = collections.Counter()
    for v in values:
        c.update(set(v))
    return c


def top(c, n=TOP):
    return sorted(c.items(), key=lambda kv: (-kv[1], kv[0]))[:n]


c_ipr, c_pfam, c_go = count(ipr.values()), count(pfam.values()), count(go.values())
c_path = count({re.sub(r"\D", "", t)[-5:] for t in v["path"].split(",") if t not in ("", "-")} - OVERVIEW
               for v in egg.values())
c_cog = count([c for c in v["cog"] if c.isalpha()] for v in egg.values())
kept = {k: v for k, v in c_go.items() if k in go_name and k not in obsolete and k not in ROOTS}
go_bars = [[f"{ns} · {go_name[k]}", v, f"https://www.ebi.ac.uk/QuickGO/term/{k}"]
           for ns in ("BP", "MF", "CC")
           for k, v in top({k: v for k, v in kept.items() if go_ns[k] == ns}, GO_PER_NS)]
BINS = [(1, 15), (16, 18), (19, 21), (22, 24), (25, 27), (28, 30), (31, 40), (41, 999)]
sig_bars = [[f"≤ {b} aa" if a == 1 else (f"≥ {a} aa" if b == 999 else f"{a}–{b} aa"),
             sum(a <= x <= b for x in signal.values()), None] for a, b in BINS]
tm_bins = collections.Counter(min(n, 15) for n in tm.values())
tm_bars = [[f"{n} helix" if n == 1 else (f"{n} helices" if n < 15 else "15 or more"), tm_bins[n], None]
           for n in range(1, 16)]

charts = [
    ("InterPro", len(ipr), "Most frequent InterPro entries", f"Top {TOP} of {len(c_ipr):,} entries.",
     [[f"{name[k]} ({k})", v, f"https://www.ebi.ac.uk/interpro/entry/InterPro/{k}/"] for k, v in top(c_ipr)]),
    ("Pfam (InterProScan)", len(pfam), "Most frequent Pfam domains", f"Top {TOP} of {len(c_pfam):,} domains.",
     [[f"{name[k]} ({k})", v, f"https://www.ebi.ac.uk/interpro/entry/pfam/{k}/"] for k, v in top(c_pfam)]),
    ("GO (InterProScan)", len(go), "Most frequent GO terms",
     f"Top {GO_PER_NS} per ontology (BP: biological process; MF: molecular function; CC: cellular component). "
     "Root and obsolete terms are left out.", go_bars),
    ("KEGG KO", has("ko"), "Most frequent KEGG pathways",
     f"Top {TOP} pathways, global and overview maps excluded. Disease maps appear because KEGG pathways are shared "
     "across organisms.",
     [[kegg_name.get(k, f"map{k}"), v, f"https://www.kegg.jp/pathway/map{k}"] for k, v in top(c_path)]),
    ("eggNOG", len(egg), "COG categories (eggNOG)",
     f"{sum(1 for v in egg.values() if any(c.isalpha() for c in v['cog'])):,} genes have a COG category; a gene may "
     "have more than one.",
     [[f"{k}  {COG.get(k, '')}", v, None] for k, v in top(c_cog, len(c_cog))]),
    ("SignalP", len(signal), "Signal peptide length (SignalP 6.0)",
     f"{len(set(signal) - set(tm)):,} of the {len(signal):,} proteins have no transmembrane helix (Phobius).",
     sig_bars),
    ("Transmembrane helix (Phobius)", len(tm), "Number of transmembrane helices (Phobius)",
     "Genes with at least one predicted helix.", tm_bars),
]
data = {"total": len(reps),
        "sources": [{"name": a, "n": b, "title": c, "note": d, "bars": e} for a, b, c, d, e in charts]}
(REPO / "results/functional").mkdir(parents=True, exist_ok=True)
json.dump(data, open(REPO / "results/functional/functional_charts.json", "w"), ensure_ascii=False,
          separators=(",", ":"))

SLUG = {"InterPro": "interpro", "Pfam (InterProScan)": "pfam", "GO (InterProScan)": "go", "KEGG KO": "kegg",
        "eggNOG": "eggnog_cog", "SignalP": "signalp", "Transmembrane helix (Phobius)": "phobius"}
plt.rcParams.update({"font.size": 9})
(REPO / "figures/functional").mkdir(parents=True, exist_ok=True)
for s in data["sources"]:
    labels = [textwrap.fill(b[0], 52) for b in s["bars"]][::-1]
    values = [b[1] for b in s["bars"]][::-1]
    rows = sum(1 + lab.count("\n") * 0.6 for lab in labels)
    fig, ax = plt.subplots(figsize=(9, 0.9 + 0.26 * rows))
    ax.barh(range(len(values)), values, color="#8a63a8")
    ax.set_yticks(range(len(values)), labels)
    for i, v in enumerate(values):
        ax.text(v + max(values) * 0.008, i, f"{v:,}", va="center", fontsize=8, color="#6b7280")
    ax.set_xlim(0, max(values) * 1.1)
    ax.set_ylim(-0.7, len(values) - 0.3)
    ax.set_xlabel("genes")
    ax.set_title(s["title"], loc="left")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(REPO / f"figures/functional/{SLUG[s['name']]}.png", dpi=150, facecolor="white")
    plt.close(fig)

CSS = """:root{--muted:#6b7280;--line:#e5e7eb;--accent:#8a63a8}
body{font-family:system-ui,sans-serif;margin:0;color:#1f2937}main{max-width:1180px;margin:0 auto;padding:24px}
.sub,.hint{color:var(--muted);font-size:14px}a{color:#5b3f78}
.fx{display:grid;grid-template-columns:minmax(300px,2fr) 3fr;gap:20px}
@media(max-width:800px){.fx{grid-template-columns:1fr}}
.fx-panel{border:1px solid var(--line);border-radius:10px;padding:14px}
.fx-row{display:grid;grid-template-columns:minmax(120px,46%) 1fr auto;gap:8px;align-items:center;padding:3px 4px;font-size:13px}
.fx-db{width:100%;border:0;background:none;text-align:left;cursor:pointer;border-radius:6px;font:inherit;font-size:13px}
.fx-db:hover,.fx-db[aria-pressed=true]{background:#f3eef8}
.fx-track{background:#f3f4f6;border-radius:3px;height:11px;display:block}
.fx-bar{background:var(--accent);height:11px;border-radius:3px;display:block}
.fx-val{color:var(--muted);font-variant-numeric:tabular-nums}"""
JS = """(function(){
var D=__DATA__,A=document.getElementById('fx-a'),B=document.getElementById('fx-b');
function esc(s){return String(s).replace(/[&<>"]/g,function(c){return{'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'}[c];});}
function num(n){return n.toLocaleString('en-US');}
function bar(w){return '<span class="fx-track"><span class="fx-bar" style="width:'+w.toFixed(1)+'%"></span></span>';}
function show(i){
 var s=D.sources[i],max=Math.max.apply(null,s.bars.map(function(b){return b[1];}));
 Array.prototype.forEach.call(A.children,function(el,j){el.setAttribute('aria-pressed',j===i?'true':'false');});
 B.innerHTML='<h3>b) '+esc(s.title)+'</h3><p class="hint">'+esc(s.note)+'</p>'+s.bars.map(function(b){
  var lab=b[2]?'<a href="'+esc(b[2])+'" target="_blank" rel="noopener">'+esc(b[0])+'</a>':esc(b[0]);
  return '<div class="fx-row"><span>'+lab+'</span>'+bar(100*b[1]/max)+'<span class="fx-val">'+num(b[1])+'</span></div>';}).join('');}
D.sources.forEach(function(s,i){
 var el=document.createElement('button'),pct=100*s.n/D.total;
 el.type='button';el.className='fx-row fx-db';
 el.innerHTML='<span>'+esc(s.name)+'</span>'+bar(pct)+'<span class="fx-val">'+num(s.n)+' ('+pct.toFixed(1)+'%)</span>';
 el.addEventListener('click',function(){show(i);});A.appendChild(el);});
show(D.sources.findIndex(function(s){return s.name==='eggNOG';}));
})();""".replace("__DATA__", json.dumps(data, ensure_ascii=False).replace("</", "<\\/"))
(REPO / "docs").mkdir(exist_ok=True)
(REPO / "docs/.nojekyll").write_text("")
(REPO / "docs/functional_annotation.html").write_text(f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Melipona capixaba — functional annotation</title>
<style>{CSS}</style></head><body>
<main><h1><i>Melipona capixaba</i> — functional annotation</h1>
<p class="sub">{data['total']:,} protein-coding genes; longest isoform of each gene.
<a href="https://github.com/thiagomaframg/melipona_capixaba_genome">Repository</a></p>
<div class="fx">
<div class="fx-panel"><h3>a) Annotation coverage</h3>
<p class="hint">Click a database. Bars: % of the protein-coding genes.</p><div id="fx-a"></div></div>
<div class="fx-panel" id="fx-b" aria-live="polite"></div></div>
<noscript><p class="hint">The interactive chart needs JavaScript.</p></noscript>
<script>{JS}</script>
</main></body></html>
""")

blocks = ["<!-- functional-charts -->", "#### Charts by database", "", "Click a database to open its chart.", ""]
for s in data["sources"]:
    pct = 100 * s["n"] / data["total"]
    blocks += [f"<details>\n<summary><b>{s['name']}</b>: {s['n']:,} genes ({pct:.1f}%)</summary>", "",
               f"![{s['title']}](figures/functional/{SLUG[s['name']]}.png)", "", s["note"], "", "</details>", ""]
blocks += [f"**[Open the interactive version]({PAGES}/functional_annotation.html)**: click a database in panel (a) and "
           "its chart appears in panel (b).", "<!-- /functional-charts -->"]
readme = (REPO / "README.md").read_text()
new, n = re.subn(r"<!-- functional-charts -->.*?<!-- /functional-charts -->", lambda m: "\n".join(blocks), readme,
                 flags=re.S)
assert n == 1, "markers missing in the README"
(REPO / "README.md").write_text(new)

print("total", len(reps), "IPS", len(ips_any), "IPR", len(ipr), "Pfam", len(pfam), "GO", len(go))
print("egg", len(egg), "pfam", has("pfam"), "ko", has("ko"), "go", has("go"), "SP", len(signal), "TM", len(tm),
      "egg|IPS", len(set(egg) | ips_any))
