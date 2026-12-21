# Stage 9b — Assemble the page: settings panel, overview, cards, collapsible sections, and the browser-side script
INFO = json.load(open(os.path.join(RUN, "input_format.json")))
has_pos = [r for r in geno.itertuples() if r.rsid in plus and plus[r.rsid] and str(r.Pos).isdigit()]
pos_ok = all(int(r.Pos) == plus[r.rsid]["pos"] for r in has_pos)
POS_TEXT = "" if not has_pos else ("; the file's positions match gnomAD's GRCh38 positions" if pos_ok else "; the file's positions don't all match GRCh38 (an older genome build?)")
n_flip = sum("flipped" in v["note"] for v in snp_align.values()); n_pal = sum("C/G-type" in v["note"] for v in snp_align.values())
n_none = sum(l["n_assoc"] == 0 for l in ledger); n_hits = sum(l["n_assoc"] > 0 for l in ledger)

ANY_DIALS = any(v["cards"] for v in out.values())
GLANCE = "" if ANY_DIALS else " hidden"
NO_DIALS = "" if ANY_DIALS else (
    f'<div class="panel"><b>No condition dials for this file.</b> A dial needs a GWAS Catalog result with an odds ratio and a reported '
    f'risk allele. {n_none} of the file\'s {len(ledger)} SNPs have no GWAS Catalog entry at all, and the others have no result of that kind. '
    'Rare variants like these are recorded in ClinVar rather than in genome-wide association studies. The table of every SNP below '
    'says what was found for each.</div>')
CSS = """
:root{--page:#f9f9f9;--surface:#ffffff;--ink1:#191919;--ink2:#666666;--grid:#e7e7e7;--axis:#c2c2c2;--ring:rgba(11,11,11,.10);
--lo:#2370cd;--slo:#84b9f3;--mid:#efefef;--shi:#f39c97;--hi:#c8393a;--avgpt:#8c8c8c;--link:#1b64be;color-scheme:light}
@media (prefers-color-scheme:dark){:root:where(:not([data-theme="light"])){--page:#0b0b0b;--surface:#191919;--ink1:#efefef;--ink2:#9c9c9c;
--grid:#303030;--axis:#474747;--ring:rgba(255,255,255,.10);--lo:#338ced;--slo:#1757ac;--mid:#383838;--shi:#9e3838;--hi:#ec4647;--link:#6aabf1;color-scheme:dark}}
:root[data-theme="dark"]{--page:#0b0b0b;--surface:#191919;--ink1:#efefef;--ink2:#9c9c9c;--grid:#303030;--axis:#474747;--ring:rgba(255,255,255,.10);
--lo:#338ced;--slo:#1757ac;--mid:#383838;--shi:#9e3838;--hi:#ec4647;--link:#6aabf1;color-scheme:dark}
*{box-sizing:border-box}[hidden]{display:none!important}
body{margin:0;background:var(--page);color:var(--ink1);font:15px/1.5 system-ui,-apple-system,"Segoe UI",sans-serif}
main{max-width:1120px;margin:0 auto;padding:32px 20px 60px}a{color:var(--link)}
h1{font-size:28px;margin:0 0 4px}h2{font-size:20px;margin:36px 0 12px}h3{font-size:17px;margin:0}
.dim{color:var(--ink2)}.small{font-size:12.5px}.lede{max-width:820px}
.notice{border:1px solid var(--ring);border-left:4px solid var(--ink2);background:var(--surface);border-radius:8px;padding:12px 16px;margin:16px 0}
.kpis{display:grid;grid-template-columns:repeat(auto-fit,minmax(150px,1fr));gap:12px;margin:20px 0}
.kpi{background:var(--surface);border:1px solid var(--ring);border-radius:10px;padding:14px 16px}.kpi b{display:block;font-size:30px;line-height:1.1}
.panel,.card{background:var(--surface);border:1px solid var(--ring);border-radius:12px;padding:18px 20px;margin:14px 0}
.controls{display:grid;grid-template-columns:1.3fr 1.2fr .9fr;gap:22px}@media (max-width:900px){.controls{grid-template-columns:1fr}}
.ctl-title{font-weight:600;margin-bottom:6px}
.switch{display:flex;gap:10px;align-items:center;font-weight:600;cursor:pointer}.switch input{width:18px;height:18px;accent-color:var(--ink1)}
input[type=range]{width:100%;margin:10px 0 2px;accent-color:var(--ink1)}input[type=range]:disabled{opacity:.4}
.rticks{display:flex;justify-content:space-between;font-size:11.5px;color:var(--ink2)}
#relaxed-summary p{margin:8px 0 0}
.chips{display:flex;flex-wrap:wrap;gap:8px}.chip{display:inline-flex;align-items:center;gap:6px;border:1px solid var(--ring);border-radius:999px;padding:4px 10px;font-size:13px;cursor:pointer;user-select:none}
.chip input{accent-color:var(--ink1)}.chip .sw{width:10px;height:10px;border-radius:50%}.chip .n{color:var(--ink2)}.chip.empty{opacity:.5}
.linkbtn{background:none;border:none;color:var(--link);cursor:pointer;padding:0;font:inherit;font-size:12.5px}
button.btn{font:inherit;font-size:13px;border:1px solid var(--axis);background:var(--surface);color:var(--ink1);border-radius:8px;padding:4px 10px;cursor:pointer}
.ftable{display:flex;flex-direction:column}
.frow{display:grid;grid-template-columns:minmax(170px,1.6fr) 44px 2.4fr minmax(210px,1.5fr);gap:10px;align-items:center;padding:5px 6px;border-radius:6px}
.frow:not(.faxis):hover,.frow:focus{background:var(--grid)}.fname{color:var(--ink1);text-decoration:none;font-size:13.5px}.fname:hover{text-decoration:underline}
.fev{font-size:11px;color:var(--ink2);letter-spacing:1px}.fval{font-size:12.5px;color:var(--ink2)}.fval b{color:var(--ink1)}
.ftrack{position:relative;height:22px}.fband{position:absolute;top:-5px;bottom:-5px;background:var(--mid);opacity:.8}
.fgrid{position:absolute;top:-5px;bottom:-5px;border-left:1px solid var(--grid)}.fgrid.base{border-left:1.5px solid var(--axis)}
.fci{position:absolute;top:10px;height:2px;background:var(--ink2);border-radius:1px}
.fdot{position:absolute;top:4px;width:14px;height:14px;margin-left:-7px;border-radius:50%;border:2px solid var(--surface)}
.fgroup{font-size:11px;letter-spacing:.08em;color:var(--ink2);padding:10px 6px 2px}
.faxis{padding-top:0}.fticks{position:relative;height:16px;font-size:11px;color:var(--ink2)}.fticks span{position:absolute;transform:translateX(-50%)}
.dxmark{display:none;margin-left:8px;font-size:11.5px;color:var(--ink2)}.is-dx .dxmark{display:inline}
@media (max-width:640px){.frow{grid-template-columns:1fr 44px}.frow .ftrack,.frow .fval,.frow .fticks{grid-column:1 / -1}.faxis>span{display:none}}
.z-lo-bg{background:var(--lo)}.z-slo-bg{background:var(--slo)}.z-avg-bg{background:var(--avgpt)}.z-shi-bg{background:var(--shi)}.z-hi-bg{background:var(--hi)}
.chd{display:flex;justify-content:space-between;gap:12px;align-items:flex-start;flex-wrap:wrap}.chd p{margin:2px 0 0;font-size:13.5px}
.badges{display:flex;gap:6px;flex-wrap:wrap;align-items:center}.badge{font-size:12px;border:1px solid var(--ring);border-radius:999px;padding:2px 10px;color:var(--ink2);white-space:nowrap}
.dxbox{font-size:12.5px;display:inline-flex;gap:6px;align-items:center;border:1px dashed var(--axis);border-radius:999px;padding:2px 10px;cursor:pointer}
.dxbox input{accent-color:var(--ink1)}
.dxbadge{display:none;font-size:12px;font-weight:600;border:1.5px solid var(--ink1);border-radius:999px;padding:1px 8px;margin-left:6px;vertical-align:2px}
.card.is-dx{border:2px solid var(--ink1)}.card.is-dx .dxbadge{display:inline-block}.card.is-dx .dxbox{border-style:solid;border-color:var(--ink1)}
.dxnote{display:none;margin:12px 0 0;padding:8px 10px;border-left:3px solid var(--ink1);background:var(--page)}.is-dx .dxnote{display:block}.is-dx .abs{display:none}
.cbody{display:grid;grid-template-columns:240px 1fr;gap:20px;margin-top:12px;align-items:start}@media (max-width:720px){.cbody{grid-template-columns:1fr}}
.dialbox{text-align:center}.gauge{width:220px;max-width:100%;height:auto}.gauge .arc{fill:none}
.arc.z-lo{stroke:var(--lo)}.arc.z-slo{stroke:var(--slo)}.arc.z-avg{stroke:var(--mid)}.arc.z-shi{stroke:var(--shi)}.arc.z-hi{stroke:var(--hi)}
.gauge .rng{fill:none;stroke:var(--ink2);stroke-width:4;stroke-linecap:round;opacity:.75}.gauge .needle{stroke:var(--ink1);stroke-width:2.5;stroke-linecap:round}.gauge .hub{fill:var(--ink1)}
.tick{font-size:11px;fill:var(--ink2)}
.big{font-size:30px;font-weight:650;line-height:1.1;margin-top:-6px}.lab{font-weight:600;font-size:14px}
.contrib .chead{font-size:12.5px;color:var(--ink2);margin-bottom:6px}
.crow{display:grid;grid-template-columns:minmax(150px,1.1fr) 1.6fr 54px;gap:10px;align-items:center;padding:4px 0;border-top:1px solid var(--grid)}
.clabel b{display:block;font-size:13px;font-weight:600}.clabel span{font-size:11.5px;color:var(--ink2)}
.tag{font-size:10.5px;font-weight:500;border:1px solid var(--axis);border-radius:4px;padding:0 4px;color:var(--ink2);margin-left:4px}
.ctrack{position:relative;height:14px}.czero{position:absolute;left:50%;top:-3px;bottom:-3px;border-left:1.5px solid var(--axis)}
.cbar{position:absolute;top:2px;height:10px}.cbar.hi{background:var(--hi);border-radius:0 4px 4px 0}.cbar.lo{background:var(--lo);border-radius:4px 0 0 4px}
.cval{font-size:13px;text-align:right;font-variant-numeric:tabular-nums}.single p{margin:0 0 8px;font-size:13.5px}
.abs{margin-top:14px}.abs-row{display:grid;grid-template-columns:130px 1fr 52px;gap:10px;align-items:center;font-size:13px;margin:4px 0}
.mtrack{position:relative;height:12px;background:var(--grid);border-radius:6px}.mfill{position:absolute;left:0;top:0;bottom:0;border-radius:0 4px 4px 0}
.avgfill{background:var(--avgpt)}.mrange{position:absolute;top:-3px;bottom:-3px;border:1.5px solid var(--ink2);border-radius:3px}.mscale{display:flex;justify-content:space-between;font-size:11px}
@media (max-width:560px){.crow{grid-template-columns:1fr 54px}.crow .clabel{grid-column:1 / -1}.abs-row{grid-template-columns:100px 1fr 46px}}
ul.flags{margin:12px 0 0;padding-left:18px;font-size:12.5px;color:var(--ink2)}ul.flags li{margin:2px 0}
details.more{margin-top:12px}details.more>summary{cursor:pointer;color:var(--link);font-size:13.5px}
details.section{margin:30px 0 0}details.section>summary{cursor:pointer;list-style:none;display:flex;align-items:baseline;gap:10px}
details.section>summary::-webkit-details-marker{display:none}
details.section>summary h2{margin:0;display:inline}details.section>summary::before{content:"▸";font-size:16px;color:var(--ink2);transition:transform .15s}
details.section[open]>summary::before{transform:rotate(90deg)}details.section>summary .hint{font-size:12.5px;color:var(--ink2)}
.tscroll{overflow-x:auto}table{border-collapse:collapse;width:100%;font-size:12.5px;margin-top:8px}
th{text-align:left;color:var(--ink2);font-weight:600;border-bottom:1px solid var(--axis);padding:6px 8px;vertical-align:bottom}
td{border-bottom:1px solid var(--grid);padding:6px 8px;vertical-align:top;font-variant-numeric:tabular-nums}
td .lay{display:block;font-weight:400;color:var(--ink2);margin-top:3px;max-width:340px}
.grid2{display:grid;grid-template-columns:1fr 1fr;gap:0 14px}@media (max-width:900px){.grid2{grid-template-columns:1fr}}
.card.compact .cbody{grid-template-columns:200px 1fr}.card.compact .gauge{width:190px}
.arrow{font-weight:700}.arrow.up{color:var(--hi)}.arrow.down{color:var(--lo)}
.howto{display:grid;grid-template-columns:repeat(auto-fit,minmax(220px,1fr));gap:6px 18px;font-size:12.5px;color:var(--ink2);margin:0 0 6px}.howto b{color:var(--ink1)}
.tip{position:absolute;pointer-events:none;background:var(--ink1);color:var(--surface);font-size:12px;padding:6px 9px;border-radius:6px;max-width:340px;opacity:0;transition:opacity .08s;z-index:9}
ol.refs{font-size:13px;padding-left:22px}ol.refs li{margin:4px 0}
.dxf{display:flex;flex-direction:column;gap:3px;margin:12px 0 0;font-size:13px}.dxf label{cursor:pointer}.dxf input{accent-color:var(--ink1)}
"""

JS = r"""
(function(){
const D = JSON.parse(document.getElementById('report-data').textContent);
const KEY_DX='snp-report:diagnosed', KEY_PREF='snp-report:prefs', mem={};
function load(k,d){try{const v=localStorage.getItem(k);return v?JSON.parse(v):d;}catch(e){return (k in mem)?mem[k]:d;}}
function save(k,v){mem[k]=v;try{localStorage.setItem(k,JSON.stringify(v));}catch(e){}}
let dx=load(KEY_DX,{}); let prefs=Object.assign({relaxed:false,nminIdx:1,hidden:[],dxFilter:'all'},load(KEY_PREF,{}));
const $=id=>document.getElementById(id), relaxedEl=$('relaxed'), nminEl=$('nmin');
const stateKey=()=>prefs.relaxed?('r'+D.nmin[prefs.nminIdx]):'std';
function render(){
  const S=D.states[stateKey()];
  $('forest-body').innerHTML=S.forest;
  ['multi','single'].forEach(g=>{$('cards-'+g).innerHTML=S.cards.filter(c=>c.group===g).map(c=>D.cardHtml[c.key]).join('');});
  $('relaxed-summary').innerHTML=prefs.relaxed?S.summary:'';
  $('kpi-cond').textContent=S.cards.length;
  const counts={}; S.cards.forEach(c=>counts[c.cat]=(counts[c.cat]||0)+1);
  document.querySelectorAll('.chip input').forEach(i=>{const n=counts[i.dataset.cat]||0;i.checked=!prefs.hidden.includes(i.dataset.cat);
    const ch=i.closest('.chip');ch.querySelector('.n').textContent=n;ch.classList.toggle('empty',!n);});
  applyFilter(); applyDx();
}
function applyFilter(){
  const UP=['Higher than average','Slightly higher'];
  document.querySelectorAll('.card[data-cat],.frow[data-cat]').forEach(el=>{const isDx=!!dx[el.dataset.anchor],f=prefs.dxFilter;
    const ok=f==='all'||(f==='dx'&&isDx)||(f==='nodx'&&!isDx)||(f==='worth'&&!isDx&&UP.includes(el.dataset.cat));
    el.hidden=prefs.hidden.includes(el.dataset.cat)||!ok;});
  ['multi','single'].forEach(g=>{
    $('head-'+g).hidden=![...$('cards-'+g).children].some(c=>!c.hidden);
    document.querySelectorAll('.fgroup[data-group="'+g+'"]').forEach(h=>{h.hidden=![...document.querySelectorAll('.frow[data-group="'+g+'"]')].some(r=>!r.hidden);});
  });
  const shown=document.querySelectorAll('.card[data-cat]:not([hidden])').length;
  $('none-shown').hidden=shown>0||!document.querySelectorAll('.card[data-cat]').length; $('shown-count').textContent=shown+' of '+document.querySelectorAll('.card[data-cat]').length+' conditions shown';
}
function applyDx(){
  document.querySelectorAll('[data-anchor]').forEach(el=>{const on=!!dx[el.dataset.anchor];
    if(!el.matches('input')) el.classList.toggle('is-dx',on); else el.checked=on;});
  const n=Object.keys(dx).length; $('dx-count').textContent=n?(n+' marked as diagnosed'):'None marked yet';
}
document.addEventListener('change',e=>{const t=e.target;
  if(t.matches('input.dx')){if(t.checked)dx[t.dataset.anchor]=true;else delete dx[t.dataset.anchor];save(KEY_DX,dx);applyDx();applyFilter();}
  else if(t.name==='dxf'){prefs.dxFilter=t.value;save(KEY_PREF,prefs);applyFilter();}
  else if(t===relaxedEl){prefs.relaxed=t.checked;nminEl.disabled=!t.checked;save(KEY_PREF,prefs);render();}
  else if(t.matches('.chip input')){const c=t.dataset.cat;prefs.hidden=t.checked?prefs.hidden.filter(x=>x!==c):prefs.hidden.concat([c]);save(KEY_PREF,prefs);applyFilter();}
});
nminEl.addEventListener('input',()=>{prefs.nminIdx=+nminEl.value;$('nmin-label').textContent=D.nmin[prefs.nminIdx].toLocaleString('en-US');save(KEY_PREF,prefs);render();});
$('show-all').addEventListener('click',()=>{prefs.hidden=[];prefs.dxFilter='all';document.querySelectorAll('input[name=dxf]').forEach(r=>r.checked=r.value==='all');save(KEY_PREF,prefs);render();});
$('dx-clear').addEventListener('click',()=>{dx={};save(KEY_DX,dx);applyDx();applyFilter();});
const tip=document.createElement('div');tip.className='tip';document.body.appendChild(tip);
function show(el,x,y){tip.textContent=el.dataset.tip;tip.style.opacity=1;tip.style.left=Math.min(x+14,window.scrollX+document.documentElement.clientWidth-360)+'px';tip.style.top=(y+14)+'px';}
document.addEventListener('mousemove',e=>{const el=e.target.closest&&e.target.closest('[data-tip]');if(el)show(el,e.pageX,e.pageY);else tip.style.opacity=0;});
document.addEventListener('focusin',e=>{const el=e.target.closest&&e.target.closest('[data-tip]');if(el){const r=el.getBoundingClientRect();show(el,r.left+window.scrollX,r.bottom+window.scrollY);}});
document.addEventListener('focusout',()=>tip.style.opacity=0);
document.querySelectorAll('input[name=dxf]').forEach(r=>{r.checked=(r.value===prefs.dxFilter);});
relaxedEl.checked=prefs.relaxed;nminEl.value=prefs.nminIdx;nminEl.disabled=!prefs.relaxed;$('nmin-label').textContent=D.nmin[prefs.nminIdx].toLocaleString('en-US');
render();
})();
"""

ARROW = {"up": ('<span class="arrow up" aria-hidden="true">▲</span>', "likely higher"), "down": ('<span class="arrow down" aria-hidden="true">▼</span>', "likely lower"),
         "flat": ('<span class="arrow" aria-hidden="true">●</span>', "about average")}
bio_rows = "".join(
    f'<tr><td><b>{esc(b["marker"])}</b><span class="lay">{cite(b["lay"]) if b["lay"] else "No plain-language note yet."}</span></td><td><a href="https://www.ebi.ac.uk/gwas/variants/{b["rsid"]}">{b["rsid"]}</a><br><span class="dim">{esc(b["locus"])}</span></td>'
    f'<td>{esc(b["genotype_plus"])}</td><td>{esc(b["raising_allele"])}</td><td>{b["copies"]} <span class="dim">vs {b["expected"]:.2f}</span></td>'
    f'<td>{ARROW[b["arrow"]][0]} {ARROW[b["arrow"]][1]}</td><td>{b["agree"]} of {b["n_used"]}{" <span class=dim>· " + str(b["n_used"] - b["agree"]) + " disagree</span>" if b["agree"] < b["n_used"] else ""}</td>'
    f'<td>{short_ref(b["best_pmid"])}<br><span class="dim">{esc(b["best_ea"])}: {esc(b["best_beta"])} per copy · {b["best_n"]:,} people</span></td></tr>' for b in bio)
HOWTO = ('<div class="howto"><div><b>Allele that raises it:</b> the DNA letter at this spot that goes with higher levels.</div>'
         '<div><b>Copies carried vs. average:</b> 0, 1 or 2 copies of that letter (one from each parent), next to what a typical person carries.</div>'
         '<div><b>Expected level:</b> the nudge from this one SNP. Real levels also depend on many other genes, health and medicines.</div>'
         '<div><b>Studies agreeing:</b> how many studies agree on which letter raises the level.</div>'
         '<div><b>Largest agreeing study:</b> the biggest of those studies and its effect per copy (units differ between studies).</div></div>')
MORE = json.load(open(os.path.join(RUN, "biomarkers_more.json")))
MORE_NOTE = (f'<p class="small dim">Not shown: {sum(map(len, MORE.values()))} more measurable traits tied to these SNPs. Measures without a '
             f'plain-language note are limited to the 3 per SNP with the most agreeing studies; the SNP table lists how many each SNP has.</p>' if MORE else "")
BIO_HTML = (HOWTO + MORE_NOTE + '<div class="tscroll"><table><thead><tr><th>Measure (what it is)</th><th>SNP</th><th>Genotype (+ strand)</th><th>Allele that raises it</th>'
            '<th>Copies carried vs. average</th><th>Expected level</th><th>Studies agreeing</th><th>Largest agreeing study</th></tr></thead><tbody>' + bio_rows + "</tbody></table></div>")
LED_HTML = ('<div class="tscroll"><table><thead><tr><th>SNP</th><th>Gene (file)</th><th>Genotype in file</th><th>+ strand</th><th>Strand handling</th>'
            '<th>GWAS Catalog associations</th><th>How it was used</th><th>Gene source</th></tr></thead><tbody>' + "".join(
    f'<tr><td><a href="https://www.ebi.ac.uk/gwas/variants/{l["rsid"]}">{l["rsid"]}</a></td><td>{esc(l["gene"])}</td><td>{esc(l["file_gt"])}</td><td><b>{esc(l["plus_gt"])}</b></td>'
    f'<td class="dim">{esc(l["strand"])}</td><td>{l["n_assoc"]}</td><td>{esc(l["role"])}</td><td class="dim">{esc(l["gene_src"])}</td></tr>' for l in ledger) + "</tbody></table></div>")
def ref_li(p):
    r = refs[p]; n = REFNUM[p]
    name = "International Genetics of Ankylosing Spondylitis Consortium (IGAS)" if "Ankylosing" in r["first"] else f'{esc(r["first"])} {esc(r["initials"])}{" et al." if r["etal"] else ""}'
    corr = (' <span class="dim">(PubMed lists a retraction.)</span>' if "retraction" in r["notices"] else ' <span class="dim">(PubMed lists a published correction.)</span>') if r["notices"] else ""
    year = f' ({r["year"]})' if r["year"] else ""
    body = f'{esc(r["title"])} <i>{esc(r["journal"])}</i>. ' if r["title"] else '<span class="dim">Details not fetched from PubMed.</span> '
    doi = f'<a href="https://doi.org/{esc(r["doi"])}">doi:{esc(r["doi"])}</a> · ' if r["doi"] else ""
    return f'<li id="ref-{n}">{name}{year}. {body}{doi}<a href="https://pubmed.ncbi.nlm.nih.gov/{p}/">PMID {p}</a>{corr}</li>'
REF_HTML = ('<ol class="refs">' + "".join(ref_li(p) for p in cited) + '</ol><p class="small" id="ref-cdc">[CDC] Centers for Disease Control and Prevention. '
            '2021 National Health Interview Survey (NHIS) data, Table 2-1: percentage of persons with lifetime asthma, by age (adults 18+: 13.7%). '
            '<a href="https://www.cdc.gov/asthma/nhis/2021/table2-1.htm">cdc.gov/asthma/nhis/2021/table2-1.htm</a></p>'
            '<p class="small">Data services: NHGRI-EBI GWAS Catalog (associations and study records); gnomAD v4 (dataset gnomad_r4: + strand alleles and frequencies, CC0); '
            'PubMed (journal, year, DOI and correction notices).</p>')
ast = [c for c in out["std"]["cards"] if c["condition"].startswith("Asthma (any")]
LOCI_NOTE = (f'. Large asthma studies report dozens of independent loci; one found 88 variants <a href="#ref-{REFNUM["31959851"]}">[{REFNUM["31959851"]}]</a>. This file covers {ast[0]["n_loci"]} asthma loci'
             if ast and "31959851" in REFNUM else "; most conditions involve many more loci than a single file covers")
std_ro = {c["condition"]: c["ro"] for c in out["std"]["cards"]}; rel_ro = {c["condition"]: c["ro"] for c in out["r1000"]["cards"]}
moves = sorted(((abs(math.log(rel_ro[k] / std_ro[k])), k) for k in std_ro if k in rel_ro), reverse=True)
SWING = f": here {moves[0][1].lower()} goes from {fx(std_ro[moves[0][1]])} to {fx(rel_ro[moves[0][1]])} at the default size floor" if moves and moves[0][0] > 0.01 else ""
METHODS = f"""<ol>
<li><b>Look-up.</b> Every rsID in the file was searched in the NHGRI-EBI GWAS Catalog, which returned {len(assoc)} published associations for {n_hits} of the {len(geno)} SNPs.</li>
<li><b>DNA strand.</b> Genotypes and reported risk alleles were put on the + strand of the reference genome (GRCh38) using the alleles gnomAD v4 lists for each SNP. Where the letters were the opposite strand's, they were flipped. For A/T and C/G SNPs, whose two strands use the same letters, allele frequency decided; a result with no reported frequency for such a SNP isn't used.</li>
<li><b>Input and conditions.</b> The file needs an rsID, a genotype and a frequency column (read as how common that genotype is, in percent or as a fraction); gene and summary columns are optional, and a summary is read only for gene names. Each GWAS Catalog trait becomes a condition, with a few synonymous labels merged (for example, three definitions of allergic disease). Multi-trait analyses and studies limited to a subgroup, comparing one patient group with another, or pooling several diseases were left out of the dials. SNPs within 500 kb of each other form one locus, named after the gene the catalog maps them to.</li>
<li><b>Standard evidence.</b> An association counts only if it reached genome-wide significance (p ≤ 5×10⁻⁸) and reports both an odds ratio and which allele carries it.</li>
<li><b>Smaller studies (optional).</b> The switch adds associations down to p ≤ 1×10⁻⁵, the GWAS Catalog's own floor, from studies with at least the chosen number of cases. Each must be confirmed: another paper reports the same SNP with the same risk allele for the same or a closely related condition (asthma types count together, as do allergic conditions), and no paper reports the opposite allele.</li>
<li><b>One SNP per locus.</b> SNPs within 500 kb of each other are treated as one locus and counted once. The association from the study with the most cases is used (ties go to the smaller p-value).</li>
<li><b>Score.</b> For each locus: ln(odds ratio) × (risk-allele copies − 2 × risk-allele frequency). The sum, exponentiated, is the dial value: the odds compared with someone who carries the average number of risk alleles at the same SNPs. Frequencies come from the same study where reported, otherwise from gnomAD v4 (all ancestries).</li>
<li><b>Range.</b> The 95% range combines each odds ratio's published 95% confidence interval (or, where none was given, one estimated from the p-value), assuming the loci act independently.</li>
<li><b>Chance of diagnosis.</b> Shown only where a population figure is on hand (asthma): the population's odds multiplied by the dial value, turned back into a percentage.</li>
<li><b>Labels (display choices).</b> About average: 0.91–1.10×. Slightly higher: 1.10–1.25× with the whole range above 1. Higher: above 1.25× with the range above 1. The lower side mirrors this. Uncertain: the range crosses 1×.</li>
<li><b>Evidence (display choices).</b> Per locus: Strong if at least 2 separate papers report it for the condition and the study used had ≥ 10,000 cases; Moderate if one of the two holds; Limited if neither. A dial is Strong when two-thirds or more of its loci are Strong, Limited when more than half are Limited, otherwise Moderate.</li>
<li><b>Diagnoses.</b> Ticking “I've been diagnosed with this” changes no estimate. It marks the condition, hides the chance-of-diagnosis estimate (which no longer applies), and is saved only in this browser on this device.</li>
</ol>
<h3 style="margin-top:18px">What this does not capture</h3>
<ul>
<li>Only the SNPs in this file count{LOCI_NOTE}.</li>
<li>Environment, exposures, family history and rare variants are not modelled.</li>
<li>Loci are assumed to add up on the log-odds scale, with no interactions.</li>
<li>Effects from small first-discovery studies tend to be overestimated. Turning on smaller studies can move an estimate a lot{SWING}.</li>
<li>Most effect sizes and frequencies come from European-ancestry studies and may not transfer to other ancestries.</li>
<li>The 95% range reflects only the published statistical uncertainty, not the issues above.</li>
<li>Odds ratios approximate relative risks only for conditions that are uncommon.</li>
</ul>"""
CHECKS = (f'<ul><li>{INFO["n_parsed"]} genotypes read. Columns used: {esc(INFO["columns_text"])}'
          f'{("; " + str(INFO["n_skipped"]) + " rows skipped (" + esc(INFO["skip_text"]) + ")") if INFO["n_skipped"] else ""}.</li>'
          f'{"".join("<li>" + esc(x) + "</li>" for x in INFO.get("notes", []))}<li>{len(plus)} SNP{"" if len(plus) == 1 else "s"} with catalog associations matched gnomAD v4 alleles{POS_TEXT}.</li>'
          f'<li>{n_flip} genotype{"" if n_flip == 1 else "s"} {"was" if n_flip == 1 else "were"} written on the opposite DNA strand and flipped.</li>'
          f'<li>{n_pal} A/T or C/G SNP{"" if n_pal == 1 else "s"} {"was" if n_pal == 1 else "were"} oriented by allele frequency.</li>'
          f'<li>{n_none} SNP{"" if n_none == 1 else "s"} {"has" if n_none == 1 else "have"} no association in the GWAS Catalog, so {"it gets" if n_none == 1 else "they get"} no dial.</li></ul>')
CHIP_COLORS = {"Higher than average": "var(--hi)", "Slightly higher": "var(--shi)", "About average": "var(--avgpt)", "Slightly lower": "var(--slo)", "Lower than average": "var(--lo)", "Uncertain": "var(--avgpt)"}
CHIPS = "".join(f'<label class="chip"><input type="checkbox" data-cat="{esc(c)}" checked><span class="sw" style="background:{CHIP_COLORS[c]}"></span>{esc(c)} <span class="n">0</span></label>' for c in CATS)
CONTROLS = f"""<section class="panel controls" aria-label="Report settings">
<div><label class="switch"><input type="checkbox" id="relaxed"> Include smaller studies</label>
<p class="small dim" style="margin:4px 0 0">Adds results below the genome-wide bar (p ≤ 1×10⁻⁵) from studies with at least <b id="nmin-label">1,000</b> cases, but only when another study found the same risk allele.</p>
<input type="range" id="nmin" min="0" max="{len(NMIN) - 1}" step="1" value="1" aria-label="Minimum number of cases in a smaller study">
<div class="rticks">{"".join(f"<span>{n:,}</span>" for n in NMIN)}</div><div id="relaxed-summary" class="small dim"></div></div>
<div><div class="ctl-title">Show conditions rated</div><div class="chips">{CHIPS}</div>
<p class="small dim" style="margin:8px 0 0"><span id="shown-count"></span> · <button class="linkbtn" id="show-all">Show all</button></p></div>
<div><div class="ctl-title">Your diagnoses</div><p class="small dim" style="margin:0 0 8px">Tick “I've been diagnosed with this” on any condition. Saved only in this browser on this device; nothing is sent anywhere.</p>
<span id="dx-count" class="small"></span> <button class="btn" id="dx-clear">Clear</button>
<div class="dxf" role="radiogroup" aria-label="Show conditions by diagnosis"><label><input type="radio" name="dxf" value="all" checked> All conditions</label><label><input type="radio" name="dxf" value="dx"> Diagnosed only</label><label><input type="radio" name="dxf" value="nodx"> Not diagnosed</label><label><input type="radio" name="dxf" value="worth"> Above average, not diagnosed</label></div></div></section>"""
kp = [(len(geno), "SNPs in the file", ""), (n_hits, "found in the GWAS Catalog", ""), (len(assoc), "published associations reviewed", ""),
      (len(out["std"]["cards"]), "conditions with a dial", ' id="kpi-cond"'), (len(bio), "biomarker and trait links", ""), (len(refs), "source papers", "")]
KPI_HTML = '<div class="kpis">' + "".join(f'<div class="kpi"><b{a}>{v}</b><span class="dim">{esc(t)}</span></div>' for v, t, a in kp) + "</div>"
def section(title, hint, body, open_=False):
    return f'<details class="section"{" open" if open_ else ""}><summary><h2>{title}</h2><span class="hint">{hint}</span></summary><div class="panel">{body}</div></details>'

page = f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Genetic association report (prototype)</title><style>{CSS}</style></head><body><main>
<h1>Genetic association report <span class="dim" style="font-weight:400">(prototype)</span></h1>
<p class="dim">Input file: {esc(INFO["file"])} · Generated {INFO["date"]} · Sources: NHGRI-EBI GWAS Catalog, gnomAD v4, PubMed</p>
<p class="lede">Each SNP in the file was matched against published genome-wide association studies. DNA strands were lined up, and the effects were combined into one dial per condition. A dial compares this genotype's odds with those of someone who carries the average number of risk alleles at the same SNPs.</p>
<div class="notice"><b>Prototype on hypothetical data. Not a diagnosis or medical advice.</b> Common variants like these each shift the odds a little. Most of what decides whether someone develops these conditions is not captured here: other genes, environment, exposures and family history.</div>
{KPI_HTML}
{CONTROLS}
{NO_DIALS}<h2{GLANCE}>At a glance</h2>
<div class="panel"{GLANCE}><div class="ftable" id="forest-body"></div><p class="small dim" style="text-align:center;margin:2px 0 0">Odds vs. an average genotype (log scale); shaded band = about average</p>
<p class="dim small">Dots are the estimates and lines their 95% ranges. ●●● / ●●○ / ●○○ mark strong, moderate and limited evidence. Hover over a row for details, or click it to jump to its dial.</p></div>
<div class="panel"><h3>Data checks</h3>{CHECKS}</div>
<p id="none-shown" class="panel dim" hidden>No conditions match the filters you've chosen.</p>
<h2 id="head-multi">Conditions influenced by several loci</h2><div id="cards-multi"></div>
<div id="head-single"><h2>Single-locus results</h2><p class="dim">Each of these rests on a single SNP, so treat them as weaker signals.</p></div>
<div class="grid2" id="cards-single"></div>
{section("Biomarkers and measurable traits", "what each measure means, and which way these SNPs push it", '<p class="dim" style="margin-top:0">These measurements are shifted by the same SNPs. Arrows compare the copies carried with the average (2 × allele frequency); a difference of half a copy or more counts as higher or lower. Each row comes from one SNP.</p>' + BIO_HTML, open_=True)}
{section("Every SNP in the file", "how each was used, or why not", LED_HTML)}
{section("How the dials are calculated", "method, settings and limits", METHODS)}
{section("References", f"{len(refs)} papers and one CDC table", REF_HTML)}
</main><script type="application/json" id="report-data">{DATA_JSON}</script><script>{JS}</script></body></html>"""
out_name = os.environ.get("SNP_OUTPUT", "genetic_report_prototype.html")
open(out_name, "w", encoding="utf-8").write(page)
print(os.path.abspath(out_name), len(page) // 1024, "KB | sha", hashlib.sha1(page.encode()).hexdigest()[:12])
