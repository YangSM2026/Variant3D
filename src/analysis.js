// Variant3D. All sites are indexed in the specified human MANE protein, starting at 1.
function variantEngine(db) {
  'use strict';
  function demand(ok,msg){if(!ok)throw Error(msg)}
  const genes=db?.genes||{};
  const one='ARNDCQEGHILKMFPSTWYV';
  const aa='ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(' ');
  const letter=s=>s.length===1?(one.includes(s)?s:null):one[aa.indexOf(s)];
  const table='FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG';
  const tl=s=>table[[...s].reduce((n,c)=>n*4+'TCAG'.indexOf(c),0)];
  const comp={A:'T',T:'A',C:'G',G:'C'};
  // Stream both ordinary gzip and concatenated BGZF members without loading an entire VCF.
  async function* bytes(file) {
    const head=new Uint8Array(await file.slice(0,18).arrayBuffer());
    if(head[0]!==31||head[1]!==139){yield* file.stream();return}
    demand(typeof DecompressionStream!=='undefined','This browser needs uncompressed files. Unzip the input first.');
    if(head[12]===66&&head[13]===67&&(head[3]&4)){
      let offset=0;
      while(offset<file.size){
        const part=new Uint8Array(await file.slice(offset,offset+4*1024*1024).arrayBuffer());
        let j=0;
        while(j+18<=part.length){
          demand(part[j+12]===66&&part[j+13]===67,'Invalid BGZF block. Decompress the file first.');
          const n=1+part[j+16]+256*part[j+17];
          demand(n>=26 && offset+j+n<=file.size,'Truncated BGZF data.');
          if(j+n>part.length)break;
          const chunk=new Blob([part.subarray(j,j+n)]);
          yield* chunk.stream().pipeThrough(new DecompressionStream('gzip'));
          j+=n;
        }
        demand(j>0,'Unreadable BGZF block.');
        offset+=j;
      }
    }else yield* file.stream().pipeThrough(new DecompressionStream('gzip'));
  }
  async function* lines(file) {
    if(typeof file==='string'){
      for(const s of file.split(/\r?\n/))yield s;
      return;
    }
    const decoder=new TextDecoder('utf-8',{fatal:true});let tail='';
    for await(const chunk of bytes(file)){
      const a=(tail+decoder.decode(chunk,{stream:true})).split('\n');
      tail=a.pop();
      for(const s of a)yield s.endsWith('\r')?s.slice(0,-1):s;
      demand(tail.length<64000000,'A single line exceeds 64 MB. Use wrapped FASTA or a smaller VCF.');
    }
    tail+=decoder.decode();if(tail)yield tail;
  }

  function classify(sig){
    if(['Pathogenic','Likely_pathogenic','Pathogenic/Likely_pathogenic'].includes(sig))return 'P / LP';
    if(['Benign','Likely_benign','Benign/Likely_benign'].includes(sig))return 'B / LB';
    if(sig==='Uncertain_significance')return 'VUS';
    if(sig.startsWith('Conflicting'))return 'Conflicting';
    return 'Other';
  }
  const variant=(g,pos,alt)=>g.seq[pos-1]+pos+alt;
  function example(){
    const rows=[];
    for(const g of Object.values(genes))for(const [p,r,a,id,pos,alt,sig] of g.variants){
      rows.push({gene:g.gene,pos,alt,label:variant(g,pos,alt),group:classify(sig),id,sig,genomic:g.ch+':'+p+' '+r+'>'+a});
    }
    return {rows,n:rows.length,skips:{},audit:[],example:true,source:'ClinVar',hasSubjects:false};
  }
  function fields(line,sep){
    const a=[];let value='',quote=false;
    for(let j=0;j<line.length;j++){
      if(line[j]==='"'){if(quote&&line[j+1]==='"'){value+='"';j++}else quote=!quote}
      else if(line[j]===sep&&!quote){a.push(value.trim());value=''}
      else value+=line[j];
    }
    demand(!quote,'Unclosed quote. Supply one record per line.');return a.concat(value.trim());
  }
  function heading(l){
    const sep=l.includes('\t')?'\t':',',names=fields(l,sep).map(s=>s.replace(/^\uFEFF/,'').trim().toLowerCase());
    demand(names.every((k,i)=>names.indexOf(k)===i),'Duplicate column heading.');
    return {sep,names};
  }
  function codingMap(){
    const map=new Map();
    for(const g of Object.values(genes)){
      let k=0;
      for(const [lo,hi] of g.cds){
        for(let j=0;j<=hi-lo;j++)map.set(g.ch+':'+(g.strand==='+'?lo+j:hi-j),[g,k++]);
      }
    }
    return map;
  }
  function annotate(g,k,ref,alt){
    const i=Math.floor(k/3),s=g.dna.slice(i*3,i*3+3);
    if(g.dna[k]!== (g.strand==='+'?ref:comp[ref]))return 'GRCh38 REF mismatch';
    if(!i||i>=g.seq.length)return 'Start or stop codon';
    const a=tl(s.slice(0,k%3)+(g.strand==='+'?alt:comp[alt])+s.slice(k%3+1));
    if(a==='*')return 'Stop gained';
    if(a===g.seq[i])return 'Synonymous';
    return {pos:i+1,alt:a};
  }
  async function load(file,mode,metadata,defaultGene='MEN1',progress=()=>{}){
    const rows=[],skips={},audit=[],names=new Map(),groups=new Map();let n=0,lineno=0;
    function skip(reason){skips[reason]=(skips[reason]||0)+1;if(audit.length<500)audit.push([lineno,reason])}
    function emit(g,pos,alt,sample='',group='',extra={}){
      if(!pos||pos>g.seq.length||!Number.isInteger(pos))return skip('Position outside protein');
      if(g.seq[pos-1]===alt)return skip('Synonymous');
      const tag=group||'Unlabeled';
      demand(tag.length<=75,'Keep group labels under 76 characters.');
      if(sample){
        if(!names.has(sample))names.set(sample,names.size+1);
        if(groups.has(sample))demand(groups.get(sample)===tag,'One sample has multiple phenotype labels. Assign one group per sample.');
        groups.set(sample,tag);
      }
      demand(rows.length<100000,'Over 100,000 mapped observations. Split the cohort by gene.');
      rows.push({gene:g.gene,pos,alt,label:variant(g,pos,alt),sample:sample?names.get(sample):null,group:tag,line:lineno,...extra});
    }
    const meta=new Map();
    if(metadata&&mode==='vcf'){
      let head;
      for await(const l of lines(metadata)){
        if(!l.trim())continue;
        if(!head){head=heading(l);demand(head.names.includes('sample')&&head.names.includes('group'),'Phenotype file needs sample and group columns.');continue}
        const a=fields(l,head.sep),s=a[head.names.indexOf('sample')],grp=a[head.names.indexOf('group')];
        demand(s&&grp&&!meta.has(s),'Missing or duplicate sample in phenotype file.');
        meta.set(s,grp);
      }
      demand(meta.size,'No phenotype labels supplied.');
    }
    const map=mode==='vcf'?codingMap():null;
    let header,hasSubjects=false,samples=[],fasta,seq='',declared=false,withoutGT=0;
    function submitSequence(){
      if(!fasta)return;
      n++;const g=genes[fasta];
      if(!Object.hasOwn(genes,fasta))return skip('Unknown protein accession');
      if(seq.length!==g.seq.length||!/^[ARNDCQEGHILKMFPSTWYV]+$/.test(seq))return skip('Protein length or alphabet mismatch');
      const change=[...seq].map((b,i)=>b!==g.seq[i]?i:-1).filter(j=>j>=0);
      if(!change.length)return skip('Exact reference sequence');
      if(change.length>Math.max(3,g.seq.length*.05))return skip('Divergent protein sequence');
      for(const i of change)emit(g,i+1,seq[i],'seq'+n);
    }
    for await(let l of lines(file)){
      lineno++;if(lineno===1)l=l.replace(/^\uFEFF/,'');
      if(!l.trim())continue;
      if(lineno%20000===0)progress(lineno);
      if(mode==='fasta'){
        if(l.startsWith('>')){
          submitSequence();seq='';const token=l.slice(1).trim().split(/\s/)[0].toUpperCase();
          fasta=Object.values(genes).find(g=>[g.gene,g.np,g.un].includes(token))?.gene||'?';
        }else{
          demand(fasta,'Protein FASTA must start with >GENE or a supported protein accession.');
          seq+=l.replace(/\s/g,'').toUpperCase();demand(seq.length<=10000,'Provide a full protein sequence from the human panel.');
        }
        continue;
      }
      if(mode==='vcf'){
        if(l.startsWith('##')){
          if(/^##(reference|assembly|contig)=/i.test(l)){
            demand(!/GRCh37|hg19|hg18|b37\b|CHM13|hs1\b/i.test(l),'Only GRCh38 coordinates are supported.');
            if(/GRCh38|hg38/i.test(l))declared=true;
          }
          continue;
        }
        if(l.startsWith('#CHROM')){
          const columns=l.split('\t');demand(columns.slice(0,8).join(' ')==='#CHROM POS ID REF ALT QUAL FILTER INFO','Use a tab-delimited VCF.');
          header=true;samples=columns.slice(9);hasSubjects=samples.length>0;
          demand(new Set(samples).size===samples.length&&samples.every(Boolean),'Missing or duplicate VCF sample identifier.');
          if(meta.size)demand(samples.some(s=>meta.has(s)),'No sample names match between the VCF and phenotype table.');
          continue;
        }
        if(l.startsWith('#'))continue;
        demand(header,'Missing VCF #CHROM header.');n++;
        const a=l.split('\t');demand(a.length>=8&&/^[1-9]\d*$/.test(a[1]),'Invalid VCF row at line '+lineno);
        if(!['PASS','.'].includes(a[6])){skip('Excluded by FILTER');continue}
        const key=a[0].toUpperCase().replace(/^CHR/,'');
        const chr=key.startsWith('NC_')?Object.values(genes).find(g=>g.acc===key)?.ch:key;
        const hit=map.get(chr+':'+a[1]);
        if(!hit){skip('Outside panel coding sequence');continue}
        const [g,k]=hit,ref=a[3].toUpperCase(),alts=a[4].toUpperCase().split(','),gt=a[8]?.split(':').indexOf('GT');
        if(hasSubjects&&(!(gt>=0)||a.length!==samples.length+9)){skip('Missing GT or sample column');withoutGT++;continue}
        for(const [index,alt] of alts.entries()){
          if(!/^[ACGT]$/.test(ref)||!/^[ACGT]$/.test(alt)){skip('Non-SNV or ambiguous');continue}
          const h=annotate(g,k,ref,alt);
          if(typeof h==='string'){skip(h);continue}
          const info={genomic:chr+':'+a[1]+' '+ref+'>'+alt};
          if(!hasSubjects)emit(g,h.pos,h.alt,'','',info);
          else{
            let found=false;
            for(let j=0;j<samples.length;j++){
              const call=a[j+9].split(':')[gt];
              if(!call||call==='.')continue;
              demand(/^(?:\.|\d+)(?:[|/](?:\.|\d+))*$/.test(call)&&call.split(/[|/]/).every(x=>x==='.'||Number(x)<=alts.length),'Invalid genotype at line '+lineno);
              if(!call.split(/[|/]/).includes(String(index+1)))continue;
              found=true;emit(g,h.pos,h.alt,samples[j],meta.get(samples[j])||'',info);
            }
            if(!found)skip('No carrier in GT');
          }
        }
        continue;
      }
      if(l.startsWith('#'))continue;
      if(!header){
        const h=heading(l);
        if(h.names.includes('variant')||h.names.includes('hgvsp')){
          header=h;hasSubjects=h.names.includes('sample');continue;
        }
        demand(!l.includes(',')&&!l.includes('\t'),'Include column names gene, variant, sample and group. Only variant is required.');
        header={sep:'\t',names:['variant']};
      }
      n++;
      const a=fields(l,header.sep),col=k=>a[header.names.indexOf(k)]||'';
      if(a.length!==header.names.length){skip('Wrong field count');continue}
      const token=(col('variant')||col('hgvsp')).toUpperCase().replace(/\s/g,'');
      const pair=token.split(':'),fromTx=pair.length===2?Object.values(genes).find(g=>[g.np,g.nm,g.un,g.gene].includes(pair[0])):null;
      const gene=col('gene').toUpperCase()||fromTx?.gene||defaultGene;
      if(!Object.hasOwn(genes,gene)){skip('Gene outside panel');continue}
      if(pair.length>2||(pair.length>1&&fromTx?.gene!==gene)){skip('Transcript or gene mismatch');continue}
      const g=genes[gene],m=pair.at(-1).match(/^(?:P\.)?\(?([A-Z]{1,3})(\d+)([A-Z]{1,3})\)?$/);
      if(!m||!letter(m[1])||!letter(m[3])||pair.at(-1).includes('(')!==pair.at(-1).includes(')')){skip('Unsupported protein substitution');continue}
      if(g.seq[+m[2]-1]!==letter(m[1])){skip('Reference residue mismatch');continue}
      if(hasSubjects&&!col('sample')){skip('Missing sample identifier');continue}
      emit(g,+m[2],letter(m[3]),col('sample'),col('group'));
    }
    if(mode==='fasta'){submitSequence();hasSubjects=true}
    demand(n>0,'No input records found.');
    return {rows,skips,audit,n,hasSubjects,subjects:names.size,source:{table:'Variant list',vcf:'GRCh38 VCF',fasta:'Protein FASTA'}[mode],
      warnings:[...(mode==='vcf'&&!declared?['GRCh38 assumed. No build declaration found.']:[]),...(meta.size?[samples.filter(s=>!meta.has(s)).length+' VCF samples without group labels.']:[]),...(withoutGT?[withoutGT+' records lacked GT or sample columns.']:[])]};
  }
  const distance=(a,b)=>Math.hypot(a[1]-b[1],a[2]-b[2],a[3]-b[3]);
  function spatial(data,params){
    const {gene,model,group,radius,cutoff}=params,g=genes[gene],m=g.models[model];
    const pts=new Map(m.points.map(p=>[p[0],p]));
    const eligible=new Map([...pts].filter(([i,p])=>m.exp||p[4]>=cutoff));
    const input=data.rows.filter(r=>r.gene===gene),chosen=input.filter(r=>!group||r.group===group);
    const mapped=chosen.filter(r=>eligible.has(r.pos));
    const sites=new Map();
    for(const r of mapped){
      if(!sites.has(r.pos))sites.set(r.pos,{i:r.pos,rows:[],neighbors:[],cluster:0});
      sites.get(r.pos).rows.push(r);
    }
    const all=[...sites.values()].sort((a,b)=>a.i-b.i);
    const links=[];
    for(let i=0;i<all.length;i++)for(let j=i+1;j<all.length;j++){
      const a=all[i],b=all[j];
      if(b.i-a.i<=2)continue;
      const d=distance(pts.get(a.i),pts.get(b.i));
      if(d<=radius){a.neighbors.push([b.i,d]);b.neighbors.push([a.i,d]);links.push([a.i,b.i,d])}
    }
    const clusters=[],seen=new Set();
    for(const site of all){
      site.neighbors.sort((a,b)=>a[1]-b[1]);
      if(seen.has(site.i)||!site.neighbors.length)continue;
      const stack=[site.i],ids=[];
      while(stack.length){
        const i=stack.pop();if(seen.has(i))continue;
        seen.add(i);ids.push(i);
        for(const [k] of sites.get(i).neighbors)if(!seen.has(k))stack.push(k);
      }
      clusters.push({ids:ids.sort((a,b)=>a-b),pairs:ids.reduce((n,i)=>n+sites.get(i).neighbors.length,0)/2});
    }
    clusters.sort((a,b)=>b.ids.length-a.ids.length||b.pairs-a.pairs);
    clusters.forEach((c,k)=>c.ids.forEach(i=>sites.get(i).cluster=k+1));
    const subject=!!group&&data.hasSubjects&&group!=='Unlabeled';
    const pool=group?Array.from(new Set(input.filter(r=>!subject||r.group!=='Unlabeled').map(r=>r.pos).filter(i=>eligible.has(i)))):[...eligible.keys()];
    pool.sort((a,b)=>a-b);
    const carriers=new Map();
    if(subject)for(const r of input){
      if(!eligible.has(r.pos)||r.group==='Unlabeled')continue;
      if(!carriers.has(r.sample))carriers.set(r.sample,{selected:r.group===group,indices:new Set()});
      carriers.get(r.sample).indices.add(r.pos);
    }
    const task={points:pool.map(i=>pts.get(i)),selected:[...sites.keys()],radius,iterations:params.iterations,seed:params.seed,
      subjects:subject?[...carriers.values()].map(v=>({indices:[...v.indices].sort((a,b)=>a-b),selected:v.selected})).sort((a,b)=>a.indices.join(',').localeCompare(b.indices.join(','),'en')):null,
      nullType:subject?'Carrier labels':group?'Observed positions':'Covered residues'};
    return {g,m,pts,eligible,input,chosen,mapped,sites,links,clusters,task,missing:chosen.filter(r=>!pts.has(r.pos)).length,
      low:chosen.filter(r=>pts.has(r.pos)&&!eligible.has(r.pos)).length};
  }


  // A global randomization test. Connected components remain descriptive.
  function test(task){
    const {points,subjects,selected,iterations:B,seed,radius}=task;
    const n=points.length,ids=new Map(points.map((p,i)=>[p[0],i]));
    const k=subjects?subjects.filter(x=>x.selected).length:selected.length,N=subjects?subjects.length:n;
    const out={N,k,seed,iterations:B,nullType:task.nullType};
    if(selected.length<2)return {...out,reason:'At least two distinct mapped positions are needed.'};
    if(subjects&&(k<2||N-k<2))return {...out,reason:'Need at least two labeled carriers in each arm.'};
    if(k>=N)return {...out,reason:'No comparison positions remain in the background.'};
    if(subjects&&N*B>80000000)return {...out,reason:'Reduce the permutation count for this many carriers.'};
    const u=[],v=[];
    for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
      const a=points[i],b=points[j];
      if(Math.abs(a[0]-b[0])>2&&distance(a,b)<=radius){u.push(i);v.push(j)}
    }
    if(!u.length)return {...out,reason:'The background contains no qualifying close pairs.'};
    const membership=new Uint32Array(n);
    function statistic(turn,size){
      if(size<2)return 0;
      let count=0;
      for(let l=0;l<u.length;l++)if(membership[u[l]]===turn&&membership[v[l]]===turn)count++;
      return subjects?2*count/(size*(size-1)):count;
    }
    for(const p of selected)membership[ids.get(p)]=1;
    const observed=statistic(1,selected.length),draw=new Float64Array(B);
    let a=seed>>>0;
    function random(){
      a=(a+0x6d2b79f5)>>>0;let t=a;
      t=Math.imul(t^(t>>>15),t|1);t^=t+Math.imul(t^(t>>>7),t|61);
      return ((t^(t>>>14))>>>0)/4294967296;
    }
    const order=Uint32Array.from({length:N},(_,j)=>j);
    const buckets=subjects?.map(s=>s.indices.map(pos=>ids.get(pos)));
    let exceed=0,sum=0;
    for(let b=0;b<B;b++){
      const turn=b+2;let size=0;
      for(let i=0;i<k;i++){
        const j=i+Math.floor(random()*(N-i)),q=order[j];order[j]=order[i];order[i]=q;
        if(buckets){
          for(const target of buckets[q])if(membership[target]!==turn){membership[target]=turn;size++}
        }else{membership[q]=turn;size++}
      }
      const stat=statistic(turn,size);draw[b]=stat;sum+=stat;if(stat>=observed)exceed++;
    }
    draw.sort();
    const avg=sum/B,get=p=>draw[Math.floor((B-1)*p)];
    const hist=Array(24).fill(0),limit=Math.max(observed,draw[B-1])||1;
    for(const t of draw)hist[Math.min(23,Math.floor(24*t/limit))]++;
    return {...out,observed,avg,exceed,p:(exceed+1)/(B+1),ratio:avg?observed/avg:null,
      low:get(.025),high:get(.975),limit,hist,constant:draw[0]===draw[B-1],statistic:subjects?'Close-pair fraction':'Close pairs'};
  }
  return {example,load,spatial,test,distance,annotate,codingMap,variant,classify};

}
if(typeof module!=="undefined")module.exports=variantEngine;
