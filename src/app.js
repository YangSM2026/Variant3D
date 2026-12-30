
'use strict';
const $=id=>document.getElementById(id),qa=s=>[...document.querySelectorAll(s)];
const D=JSON.parse($('data').textContent),engine=variantEngine(D),blank=JSON.parse($('blank').textContent);
const paths={down:'M12 3v12m-5-5 5 5 5-5 M4 15v5h16v-5',up:'M12 16V3m-5 5 5-5 5 5 M4 15v5h16v-5',
  plus:'M5 12h14 M12 5v14',minus:'M5 12h14',x:'M6 6l12 12M6 18 18 6',lock:'M5 10h14v11H5zM8 10V7a4 4 0 0 1 8 0v3M12 14v3',
  settings:'M4 6h10m4 0h2M4 12h2m4 0h10M4 18h10m4 0h2 M14 4h4v4h-4z M6 10h4v4H6z M14 16h4v4h-4z',
  play:'M7 4l12 8-12 8z',pause:'M8 5v14M16 5v14',home:'M4 10a8 8 0 1 1 2 8M4 4v6h6',full:'M4 9V4h5 M15 4h5v5 M4 15v5h5 M15 20h5v-5',
  arrow:'M5 12h14m-6-6 6 6-6 6',external:'M9 5H5v14h14v-4 M13 4h7v7 M10 14 20 4',target:'M20 12a8 8 0 1 1-16 0a8 8 0 1 1 16 0 M12 2v5m0 10v5M2 12h5m10 0h5'};
const ic=n=>`<svg class="ico" viewBox="0 0 24 24" stroke="currentColor" stroke-width="1.8" fill="none" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="${paths[n]}"/></svg>`;
qa('[data-ic]').forEach(i=>i.outerHTML=ic(i.dataset.ic));
const esc=v=>String(v??'').replace(/[&<>"']/g,k=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[k]));
const link=(url,s)=>`<a target="_blank" rel="noreferrer noopener" href="${url}">${esc(s)} ${ic('external')}</a>`;
const fmt=n=>Number(n).toLocaleString('en-US'),fixed=n=>Number(n).toFixed(2),pct=n=>(n*100).toFixed(1)+'%';
const opt=(v,s)=>`<option value="${esc(v)}">${esc(s)}</option>`;
const grid=(heads,rows)=>`<table><thead><tr>${heads.map(s=>'<th>'+esc(s)+'</th>').join('')}</tr></thead><tbody>${rows.map(r=>'<tr>'+r.map(x=>'<td>'+x+'</td>').join('')+'</tr>').join('')}</tbody></table>`;
const names={MEN1:'Menin',AIP:'AIP',GH1:'Growth hormone',GHR:'GH receptor',RET:'RET kinase',CASR:'Ca-sensing receptor',GCK:'Glucokinase',LDLR:'LDL receptor',IGF1R:'IGF-1 receptor',INS:'Insulin'};
const groupNames={'P / LP':'Pathogenic or likely pathogenic','B / LB':'Benign or likely benign','VUS':'Uncertain significance','Conflicting':'Conflicting classifications','Other':'Other classifications'};
const groupText=g=>data.example&&Object.hasOwn(groupNames,g)?groupNames[g]:g;
const pdbUrl=g=>'https://www.rcsb.org/structure/'+g.models.pdb.id;
const afUrl=g=>'https://alphafold.ebi.ac.uk/entry/'+g.un;
const publicData=engine.example();
let data=publicData,userData,m,stats,params,view='explore',cluster=0,focus=null,page=0,mode='table',seed=2026,B=4999,taskNo=0,taskWorker,timeout;
const modelView=viewer($('proteinView'),$('hover'),pos=>selectSite(pos));
function msg(text){$('toast').textContent=text;$('toast').hidden=false;clearTimeout(timeout);timeout=setTimeout(()=>$('toast').hidden=true,5600)}
function show(p){
  view=p;qa('nav button').forEach(b=>{const active=b.dataset.page===p;$(b.dataset.page).hidden=!active;b.classList.toggle('active',active)});
  $('controls').hidden=p==='methods';
  if(p==='variants')renderTable();
  if(p==='explore')modelView.refresh();
  window.scrollTo(0,0);
}

function groups(){
  const gene=$('gene').value,rows=data.rows.filter(r=>r.gene===gene),prior=$('group').options.length?$('group').value:null;
  const present=[...new Set(rows.map(r=>r.group))];
  const labels=present.filter(g=>g&&g!=='Unlabeled');
  $('group').innerHTML=opt('','All groups')+labels.map(k=>opt(k,groupText(k))).join('');
  $('group').value=prior===''||labels.includes(prior)?prior:data.example&&labels.includes('P / LP')?'P / LP':'';
  $('groupname').textContent=data.example?'ClinVar classification':data.hasSubjects?'Phenotype group':'Variant group';
  $('group').disabled=!labels.length;
}
function setData(d){
  data=d;$('clear').hidden=!userData;const keys=Object.keys(D.genes).filter(k=>data.rows.some(r=>r.gene===k));
  const active=$('gene').value;
  $('gene').innerHTML=keys.map(g=>opt(g,g+' · '+names[g])).join('');
  if(!d.example&&keys.includes(active))$('gene').value=active;
  $('group').innerHTML='';$('query').value='';$('status').value='all';
  $('origin').innerHTML=`<b>${d.example?'NCBI ClinVar · '+D.date:esc(d.source)}</b><i class="dot"></i>${fmt(d.rows.length)} observations<i class="dot"></i>${keys.length} ${keys.length===1?'protein':'proteins'}${d.subjects?' · '+fmt(d.subjects)+' carriers':''}`;
  $('restore').classList.toggle('active',!!data.example);$('own').classList.toggle('active',!data.example);
  const checks=Object.values(d.skips).reduce((a,b)=>a+b,0);
  $('notice').hidden=!checks&&!d.warnings?.length;
  $('notice').textContent=(checks?fmt(checks)+' excluded records or alleles. See the variant table for reasons. ':'')+(d.warnings||[]).join(' ');
  groups();show('explore');change();
}
const taskScript=$('worker').textContent+'\nself.onmessage=e=>{try{postMessage({answer:variantEngine().test(e.data)})}catch(err){postMessage({error:err.message})}}';
function permutation(task,primary=false){
  return new Promise((resolve,reject)=>{
    const url=URL.createObjectURL(new Blob([taskScript],{type:'text/javascript'})),worker=new Worker(url);
    URL.revokeObjectURL(url);if(primary)taskWorker=worker;
    worker.onmessage=e=>{worker.terminate();if(e.data.error)reject(Error(e.data.error));else resolve(e.data.answer)};
    worker.onerror=e=>{worker.terminate();reject(Error(e.message||'Permutation test failed.'))};
    worker.postMessage(task);
  });
}
function change(){
  const gene=$('gene').value,model=$('structure').value;
  const keep=m&&m.g.gene===gene&&params.model===model;
  params={gene,model,group:$('group').value,radius:+$('radius').value,cutoff:+$('quality').value,iterations:B,seed};
  $('qualbox').hidden=model==='pdb';
  m=engine.spatial(data,params);
  cluster=0;focus=[...m.sites.values()].sort((a,b)=>b.neighbors.length-a.neighbors.length||a.i-b.i)[0]?.i||null;
  $('protein').innerHTML=gene+`<span>${esc(m.g.name)}</span>`;
  $('ident').innerHTML=m.m.exp?`${link(pdbUrl(m.g),m.m.id)} · Chain ${[...new Set(m.m.points.map(p=>p[5]))].join(' + ')} · X-ray ${fixed(m.m.resolution)} Å`:`${link(afUrl(m.g),'AlphaFold DB '+m.g.un)} · Predicted`;
  modelView.init(m,keep);modelView.style({focus,cluster});
  renderInspector();sequence();components();stats=null;renderStats();
  page=0;if(view==='variants')renderTable();
  const k=++taskNo;taskWorker?.terminate();$('ppt').disabled=true;
  permutation(m.task,true).then(s=>{if(k===taskNo){stats=s;renderStats();$('ppt').disabled=false}}).catch(e=>{if(k===taskNo){stats={reason:e.message};renderStats();$('ppt').disabled=false}});
}
function selectSite(i){
  if(!m.sites.has(i))return;
  if(cluster&&m.sites.get(i).cluster!==cluster)cluster=0;
  focus=i;modelView.style({focus,cluster});renderInspector();sequence();components();
}
function selectCluster(k){
  cluster=k;
  const site=[...m.sites.values()].filter(s=>!k||s.cluster===k).sort((x,y)=>y.neighbors.length-x.neighbors.length)[0];
  if(site)selectSite(site.i);else modelView.style({cluster});
  modelView.reset();$('explore').scrollIntoView({block:'start'});
}
function metric(n,l){return `<div><strong>${fmt(n)}</strong><span>${l}</span></div>`}
function renderStats(){
  const t=stats;
  const txt=`<div class="between"><h2>Spatial clustering</h2><button class="textbtn" data-methods>Method ${ic('arrow')}</button></div>
    <div class="metrics">${metric(m.sites.size,'Sites')}${metric(m.links.length,'Close pairs')}${metric(m.clusters.length,'Clusters')}</div>
    <p class="small" style="margin-top:9px">${fmt(m.mapped.length)} of ${fmt(m.chosen.length)} observations mapped${m.missing?' · '+fmt(m.missing)+' unresolved':''}${m.low?' · '+fmt(m.low)+' below cutoff':''}</p><div class="rule"></div>`;
  if(!t||t.reason){
    $('stats').innerHTML=txt+`<p class="small">${esc(t?.reason||'Computing the permutation distribution…')}</p>`;return;
  }
  const isFrac=t.nullType==='Carrier labels',pretty=x=>isFrac?pct(x):Number(x.toFixed(2)).toString();
  const max=Math.max(...t.hist),x=i=>9+301*i/t.limit;
  const chart=`<svg viewBox="0 0 324 86" class="chart" role="img" aria-label="Permutation distribution. Observed ${pretty(t.observed)}, mean ${pretty(t.avg)}">
    <rect x="${x(t.low)}" y="10" width="${Math.max(.8,x(t.high)-x(t.low))}" height="52" fill="#e7f5f1"/>
    ${t.hist.map((y,i)=>y?`<rect x="${9+i*301/24}" y="${62-48*y/max}" width="10.5" height="${48*y/max}" rx="1.6" fill="#69b6a8"/>`:'').join('')}
    <path d="M8 63H313" stroke="#b9cbd0"/>
    <path d="M${x(t.observed)} 8V64" stroke="#e26939" stroke-width="2"/>
    <circle cx="${x(t.observed)}" cy="8" r="3.4" fill="#e26939"/>
    <g fill="#5e7486" font-size="11"><text x="8" y="79">0</text><text x="311" y="79" text-anchor="end">${pretty(t.limit)}</text><text x="160" y="79" text-anchor="middle">${t.statistic}</text></g></svg>`;
  $('stats').innerHTML=txt+`<div class="between"><div class="kpi">Permutation test</div><span class="pval">P = ${t.p.toFixed(t.iterations>9999?5:4)}</span></div>${chart}
    <div class="between small"><span><span class="key" style="--point:#e26939"></span>Observed <b>${pretty(t.observed)}</b></span><span><span class="key" style="--point:#69b6a8"></span>Null mean <b>${pretty(t.avg)}</b></span></div>
    <p class="small" style="margin-top:9px">${fmt(t.iterations)} draws · ${t.nullType} (${fmt(t.k)}/${fmt(t.N)})<br>95% null range ${pretty(t.low)}–${pretty(t.high)} · Unadjusted${t.constant?' · Constant null':''}</p>`;
}
function renderInspector(){
  const s=m.sites.get(focus);
  if(!s){$('inspect').innerHTML='<h2>Residue details</h2><p class="empty">No selected variant has an eligible coordinate here. Check the variant table or change structure.</p>';return}
  const pt=m.pts.get(focus),r=s.rows[0];
  const labels=[...new Set(s.rows.map(x=>x.label))],samples=new Set(s.rows.map(r=>r.sample).filter(Boolean));
  $('inspect').innerHTML=`<div class="between inspectTitle"><h2>Residue details</h2><button class="textbtn" id="focus">${ic('target')} Center</button></div>
    <div class="flex"><div class="loc">${esc(r.label)}</div><span class="pill">${s.cluster?'Cluster '+s.cluster:'Isolated'}</span></div>
    <p class="small">${m.g.np} · ${m.m.exp?'Chain '+pt[5]+' / '+pt[6]:'pLDDT '+fixed(pt[4])}</p>
    <div class="info"><span><b>${labels.length}</b> substitution${labels.length>1?'s':''}</span><span><b>${samples.size||s.rows.length}</b> ${samples.size?'carriers':'records'}</span></div>
    <div class="focusVariants">${labels.slice(0,7).map(label=>{const row=s.rows.find(q=>q.label===label);return row.id?link('https://www.ncbi.nlm.nih.gov/clinvar/variation/'+row.id+'/',row.label):'<span class="small">'+esc(row.label)+'</span>'}).join(' ')}</div>
    <div class="between inspectrow"><h3>Nearest linked sites</h3><small>${s.neighbors.length} total</small></div>
    <div class="chips">${s.neighbors.slice(0,4).map(([i,d])=>`<button data-site="${i}">${m.g.seq[i-1]}${i} <small>${d.toFixed(1)} Å</small></button>`).join('')||'<small>No neighbor meets both cutoffs.</small>'}</div>
    <button class="textbtn" id="seeSite">Inspect records ${ic('arrow')}</button>`;
  $('focus').onclick=()=>modelView.focus(focus);
  $('seeSite').onclick=()=>{$('query').value=String(focus);$('status').value='all';page=0;show('variants')};
}
function sequence(){
  const n=m.g.seq.length,x=i=>5+(i-1)*750/(n-1),thick=Math.max(1,750/n);
  $('trackSubtitle').textContent=m.eligible.size+' / '+n+' residues eligible';
  $('trackLegend').textContent=m.m.exp?'Gray gaps lack verified coordinates':'Blue ≥90 · Teal ≥70 · Yellow ≥50 · Orange <50';
  const rects=m.m.points.map(([i,,,,c])=>`<rect x="${x(i)}" y="25" width="${thick+.28}" height="7" fill="${m.m.exp?'#86a8bf':c>=90?'#377cb8':c>=70?'#30adac':c>=50?'#e2b648':'#db7545'}" opacity="${m.eligible.has(i)?1:.5}"/>`).join('');
  const marks=[...m.sites.values()].filter(s=>!cluster||s.cluster===cluster).map(s=>`<path d="M${x(s.i)} 24v-${Math.min(19,5+2*s.rows.length)}" stroke="${s.neighbors.length?'#e26d43':'#c09b55'}" stroke-width="2"/>`).join('');
  $('sequence').innerHTML=`<svg viewBox="0 0 765 55" preserveAspectRatio="none" role="img" aria-label="Variant positions and coordinate coverage">
   <rect x="5" y="25" width="753" height="7" rx="2" fill="#e0e7ec"/>${rects}${marks}${focus?`<path d="M${x(focus)} 4V34" stroke="#006b5a" stroke-width="2"/><circle cx="${x(focus)}" cy="5" r="4" fill="#027d66"/>`:''}
   ${[1,Math.round(n*.25),Math.round(n*.5),Math.round(n*.75),n].map(i=>`<text x="${x(i)}" y="49" font-size="12" text-anchor="${i===1?'start':i===n?'end':'middle'}" fill="#667a89">${i}</text>`).join('')}</svg>`;
  $('sequence').onclick=e=>{
    const r=$('sequence').getBoundingClientRect(),i=((e.clientX-r.left)/r.width*765-5)/750*(n-1)+1;
    const nearest=[...m.sites.keys()].filter(p=>!cluster||m.sites.get(p).cluster===cluster).sort((a,b)=>Math.abs(i-a)-Math.abs(i-b))[0];if(nearest)selectSite(nearest);
  };
}
function components(){
  $('clusterSummary').textContent='Distinct sites connected within '+params.radius+' Å · Sequence separation >2 residues · Global statistics stay fixed';
  $('showAll').disabled=!cluster;
  $('clusters').innerHTML=m.clusters.length?grid(['Cluster','Sites','Pairs','Residues in RefSeq order','Display'],m.clusters.map((c,j)=>[
    '<b>'+(j+1)+'</b>',c.ids.length,c.pairs,'<span class="muted">'+c.ids.slice(0,12).map(i=>m.g.seq[i-1]+i).join(', ')+(c.ids.length>12?' and '+(c.ids.length-12)+' more':'')+'</span>',
    `<button class="textbtn" data-cluster="${j+1}">${cluster===j+1?'Selected':'Isolate'} ${ic('arrow')}</button>`])):'<div class="empty">No connected components for this selection.</div>';
}


function mappingStatus(r){return !m.pts.has(r.pos)?'Unresolved':!m.eligible.has(r.pos)?'Low confidence':'Mapped'}
function renderTable(){
  const q=$('query').value.trim().toLowerCase(),state=$('status').value;
  const rows=m.chosen.filter(r=>(state==='all'||state===mappingStatus(r))&&(!q||(/^\d+$/.test(q)?String(r.pos)===q||String(r.id)===q:[r.label,r.genomic,r.group,r.sig].join(' ').toLowerCase().includes(q)))).sort((a,b)=>a.pos-b.pos);
  const limit=35;page=clamp(page,0,Math.max(0,Math.ceil(rows.length/limit)-1));const start=page*limit;
  $('rowCount').textContent=`${fmt(rows.length)} of ${fmt(m.chosen.length)} selected observations · ${params.gene} · ${m.g.np}`;
  $('grid').innerHTML=rows.length?grid(['Variant','GRCh38','Group','Mapping','Chain / residue','pLDDT','Cluster',data.example?'ClinVar':'Sample index'],rows.slice(start,start+limit).map(r=>{
    const p=m.pts.get(r.pos),s=m.sites.get(r.pos);
    return [s?`<button data-site="${r.pos}" class="textbtn">${r.label}</button>`:r.label,esc(r.genomic||'—'),esc(r.sig?.replaceAll('_',' ')||r.group),mappingStatus(r),p?p[5]+' / '+p[6]:'—',p?.[4]?.toFixed(1)??'—',s?.cluster||'—',r.id?link('https://www.ncbi.nlm.nih.gov/clinvar/variation/'+r.id+'/',r.id):r.sample??'—'];
  })):'<div class="empty">No records match these filters.</div>';
  $('pageInfo').textContent=(rows.length?start+1:0)+'–'+Math.min(start+limit,rows.length)+' of '+fmt(rows.length);
  $('prev').disabled=!page;$('next').disabled=start+limit>=rows.length;
  $('audit').innerHTML=`<h3>Input checks</h3><p class="small">${fmt(data.n)} input records · ${fmt(data.rows.length)} accepted observations across all genes. One VCF record can yield multiple observations. ${data.example?'The public example counts ClinVar records. Multiple records may affect the same residue.':'The JSON export includes up to 500 exclusion references.'}</p>`+(Object.keys(data.skips).length?grid(['Exclusion reason','Count'],Object.entries(data.skips)):'');
}
function dataRows(){
  const rows=[['gene','protein','variant','position','genomic','group','sample_index','ClinVar_ID','ClinVar_class','structure','status','chain','structure_residue','pLDDT','x','y','z','cluster','degree']];
  for(const r of m.chosen){
    const s=m.sites.get(r.pos),p=m.pts.get(r.pos);
    rows.push([r.gene,m.g.np,r.label,r.pos,r.genomic,r.group,r.sample,r.id,r.sig,m.m.id,mappingStatus(r),p?.[5],p?.[6],p?.[4],p?.[1],p?.[2],p?.[3],s?.cluster||'',s?.neighbors.length]);
  }
  return rows;
}
function pairRows(){
  return [['gene','protein','structure','site_A','site_B','distance_angstrom','cluster','cutoff_angstrom'],...m.links.map(([a,b,d])=>[params.gene,m.g.np,m.m.id,a,b,+d.toFixed(5),m.sites.get(a).cluster,params.radius])];
}
function tsv(rows){
  const cell=x=>typeof x==='number'?String(x):String(x??'').replace(/[\t\r\n]+/g,' ').replace(/^\s*[=+\-@]/,s=>"'"+s);
  return rows.map(r=>r.map(cell).join('\t')).join('\n')+'\n';
}
function save(name,content,kind='text/tab-separated-values'){
  const a=document.createElement('a');a.download=name;
  a.href=URL.createObjectURL(content instanceof Blob?content:new Blob([content],{type:kind}));
  document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(a.href),30000);
}
const filename=suffix=>'Variant3D_'+params.gene+'_'+params.model+suffix;
function exampleInput(){
  if(mode==='fasta'){
    save('RefSeq_proteins.fa',Object.values(D.genes).map(g=>'>'+g.np+' '+g.gene+'\n'+g.seq.match(/.{1,70}/g).join('\n')).join('\n')+'\n','text/plain');return;
  }
  if(mode==='vcf'){
    const records=Object.values(D.genes).flatMap(g=>g.variants.map(([p,r,a,id])=>[g.ch,p,id,r,a,'.','.','.'])).sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
    save('ClinVar.vcf','##fileformat=VCFv4.2\n##reference=GRCh38\n##source=ClinVar\n##fileDate='+D.date+'\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'+tsv(records),'text/plain');return;
  }
  save('ClinVar_variants.tsv',tsv([['gene','variant','group','ClinVar_ID'],...publicData.rows.map(r=>[r.gene,'p.'+r.label,r.group,r.id])]));
}
async function batch(){
  const base={...params},input=data;
  const rows=[];
  $('batch').disabled=true;
  try{
    for(const g of Object.keys(D.genes)){
      if(!input.rows.some(r=>r.gene===g))continue;
      msg('Analyzing '+g+'…');
      const state=engine.spatial(input,{...base,gene:g}),r=await permutation(state.task);
      if(!input.example&&input!==userData){msg('Local cohort changed. Batch export canceled.');return}
      rows.push({g,state,r});
    }
    const good=rows.filter(x=>x.r.p!=null).sort((a,b)=>a.r.p-b.r.p);
    let floor=0;
    good.forEach((x,j)=>{x.adjusted=floor=Math.max(floor,Math.min(1,Number((x.r.p*(good.length-j)).toFixed(8))))});
    const head=['gene','structure','selection','pLDDT_min','radius_A','mapped_records','distinct_positions','close_pairs','components','null','N','k','statistic','observed','null_mean','null_p025','null_p975','iterations','seed','P_one_sided','P_Holm_testable_genes','note'];
    save('Variant3D_panel.tsv',tsv([head,...rows.map(({g,state:v,r,adjusted})=>[g,v.m.id,base.group||'All',v.m.exp?'':base.cutoff,base.radius,v.mapped.length,v.sites.size,v.links.length,v.clusters.length,r.nullType,r.N,r.k,r.statistic,r.observed,r.avg,r.low,r.high,r.iterations,r.seed,r.p,adjusted,r.reason])]));
    msg('Exported '+rows.length+' proteins. '+good.length+' tests were estimable.');
  }catch(e){msg(e.message)}finally{$('batch').disabled=false}
}
function configure(which){
  mode=which;qa('[data-mode]').forEach(b=>b.classList.toggle('active',b.dataset.mode===which));
  $('extra').hidden=which!=='vcf';$('paste').value='';$('file').value='';$('phenos').value='';$('pick').textContent='Choose a file or drop it here';$('inputError').hidden=true;
  const demo=publicData.rows.find(r=>r.gene===params.gene);
  $('guide').innerHTML={
    table:`Use CSV or TSV with <b>gene, variant, sample, group</b>. Only variant is required. A list of substitutions such as <b>p.${demo.label}</b>, one per line, uses ${params.gene}. Use the RefSeq protein numbering in Methods.`,
    vcf:'Provide GRCh38, PASS or unfiltered coding SNVs. The app translates each ALT against MANE Select. With sample columns, only GT carriers are included. The optional two-column table matches exact sample IDs.',
    fasta:'Provide full-length, ungapped human protein sequences, one per FASTA record. Use a gene symbol, exact RefSeq protein or UniProt accession as the first token. Only same-length substitutions are compared. Downloaded RefSeq examples are reference controls with no variants.'
  }[which];
}
function openImport(){configure('table');$('dialog').showModal()}
async function analyze(){
  const file=$('file').files[0]||$('paste').value;
  $('run').disabled=true;
  try{
    if(!file)throw Error('Choose a file or paste your records.');
    const r=await engine.load(file,mode,$('phenos').files[0],params.gene,n=>$('pick').textContent=fmt(n)+' lines processed');
    if(!r.rows.length)throw Error('No supported missense variants. '+Object.entries(r.skips).map(([k,n])=>k+' ('+n+')').join(' · '));
    userData=r;$('dialog').close();setData(r);configure('table');
  }catch(e){$('inputError').textContent=e.message;$('inputError').hidden=false}
  finally{$('run').disabled=false}
}
$('coverage').innerHTML=grid(['Gene','RefSeq transcript','Protein','PDB chain','Verified PDB sites','AlphaFold DB','pLDDT ≥70'],Object.values(D.genes).map(g=>[g.gene,g.nm,link('https://www.ncbi.nlm.nih.gov/protein/'+g.np,g.np),link(pdbUrl(g),g.models.pdb.id+' '+[...new Set(g.models.pdb.points.map(p=>p[5]))].join('/')),g.models.pdb.points.length+'/'+g.seq.length,link(afUrl(g),g.un),g.models.af.points.filter(p=>p[4]>=70).length]));
qa('.docs a').forEach(a=>{a.target='_blank';a.rel='noopener noreferrer'});
$('gene').onchange=()=>{groups();change()};
for(const id of ['structure','group','radius','quality'])$(id).onchange=change;
$('settings').onclick=()=>{$('seed').value=seed;$('perms').value=B;$('prefs').showModal()};
$('defaults').onclick=()=>{$('seed').value=2026;$('perms').value=4999};
$('apply').onclick=()=>{if(!$('seed').value||!$('seed').reportValidity())return;seed=+$('seed').value;B=+$('perms').value;$('prefs').close();change()};
$('restore').onclick=()=>setData(publicData);
$('clear').onclick=()=>{userData=null;configure('table');setData(publicData);renderTable();msg('Local cohort cleared.')};
$('own').onclick=()=>userData?setData(userData):openImport();
$('import').onclick=openImport;
$('run').onclick=analyze;
$('exampleFile').onclick=exampleInput;
$('file').onchange=()=>{if($('file').files.length){$('paste').value='';$('pick').textContent='File selected · '+fmt($('file').files[0].size)+' bytes'}};
$('paste').oninput=()=>{$('file').value='';$('pick').textContent=$('paste').value?'Pasted data selected':'Choose a file or drop it here'};
$('showAll').onclick=()=>selectCluster(0);
$('zoomIn').onclick=()=>modelView.magnify(1.22);$('zoomOut').onclick=()=>modelView.magnify(1/1.22);$('home').onclick=modelView.reset;
$('spin').onclick=()=>{const on=modelView.rotate();$('spin').innerHTML=ic(on?'pause':'play');$('spin').classList.toggle('on',on)};
$('full').onclick=()=>document.querySelector('.stage').classList.toggle('expanded');
for(const [id,key] of [['dots','markers'],['edges','contacts']])$(id).onclick=()=>{
  const on=$(id).classList.toggle('on');$(id).setAttribute('aria-pressed',String(on));modelView.style({[key]:on});
};
$('style').onclick=()=>{const tube=modelView.options().style==='ribbon';modelView.style({style:tube?'trace':'ribbon'});$('style').textContent=tube?'Ribbon':'Trace'};
$('query').oninput=$('status').onchange=()=>{page=0;renderTable()};
$('prev').onclick=()=>{page--;renderTable()};$('next').onclick=()=>{page++;renderTable()};
$('seeTable').onclick=()=>{$('query').value='';$('status').value='all';show('variants')};
$('export').onclick=()=>$('menu').hidden=!$('menu').hidden;
$('ppt').onclick=()=>save(filename('.pptx'),projectionSlide({m,stats,params,angle:modelView.rotation(),small:modelView.options(),source:data.example?'ClinVar '+D.date:data.source},blank));
$('csv').onclick=()=>save(filename('_variants.tsv'),tsv(dataRows()));
$('pairs').onclick=()=>save(filename('_pairs.tsv'),tsv(pairRows()));
$('batch').onclick=batch;
$('report').onclick=()=>{
  if(!stats){msg('The permutation test is still running.');return}
  save(filename('.json'),JSON.stringify({app:'Variant3D 1.0.0',data:data.source,clinvarRelease:data.example?D.date:null,settings:params,protein:m.g.np,structure:m.m.id,statistics:stats,variants:dataRows(),pairs:pairRows(),components:m.clusters,inputRecords:data.n,exclusions:data.skips,firstExcludedLines:data.audit,warnings:data.warnings},null,2),'application/json');
};
document.onclick=e=>{
  if(!e.target.closest('#export'))$('menu').hidden=true;
  const button=e.target.closest('button');if(!button)return;
  const a=button.dataset;
  if(a.page)show(a.page);
  if(a.close)$(a.close).close();
  if(a.mode)configure(a.mode);
  if(a.methods!==undefined)show('methods');
  if(a.cluster)selectCluster(+a.cluster);
  if(a.site){selectSite(+a.site);if(view!=='explore')show('explore')}
};
document.onkeydown=e=>{if(e.key==='Escape'){$('menu').hidden=true;document.querySelector('.stage').classList.remove('expanded')}};
setData(publicData);

