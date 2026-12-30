
// Store-only ZIP with UTF-8 names, used for editable OOXML.
function packZip(files){
  const enc=new TextEncoder(),table=new Uint32Array(256);
  for(let i=0;i<256;i++){let c=i;for(let j=0;j<8;j++)c=c&1?0xedb88320^(c>>>1):c>>>1;table[i]=c}
  const chunks=[],central=[];let offset=0,dirSize=0;
  const u16=n=>[n&255,(n>>>8)&255],u32=n=>[...u16(n),...u16(n>>>16)];
  for(const [name,body] of Object.entries(files)){
    const key=enc.encode(name),bytes=typeof body==='string'?enc.encode(body):body;
    let crc=0xffffffff;
    for(const x of bytes)crc=table[(crc^x)&255]^(crc>>>8);
    crc=(crc^0xffffffff)>>>0;
    const common=[...u16(20),...u16(2048),...u16(0),...u16(0),...u16(33),...u32(crc),...u32(bytes.length),...u32(bytes.length),...u16(key.length),...u16(0)];
    const local=Uint8Array.from([80,75,3,4,...common,...key]);
    const record=Uint8Array.from([80,75,1,2,...u16(20),...common,...Array(10).fill(0),...u32(offset),...key]);
    chunks.push(local,bytes);central.push(record);dirSize+=record.length;offset+=local.length+bytes.length;
  }
  const tail=Uint8Array.from([80,75,5,6,0,0,0,0,...u16(central.length),...u16(central.length),...u32(dirSize),...u32(offset),0,0]);
  return new Blob([...chunks,...central,tail],{type:'application/zip'});
}
// Each residue and label is an independent, editable PowerPoint object.
function projectionSlide(view,pptBlank){
  const parts={...pptBlank},xml=[];
  const clean=v=>String(v??'').replace(/[\u0000-\u0008\u000B\u000C\u000E-\u001F]/g,'').replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;').replace(/"/g,'&quot;');
  const emu=v=>Math.round(v*914400),ink='192841',muted='536A80',rule='DBE4EB';
  function add(name,pr,text=''){
    const id=xml.length+2;
    xml.push(`<p:sp><p:nvSpPr><p:cNvPr id="${id}" name="${clean(name)} ${id}"/><p:cNvSpPr${text?' txBox="1"':''}/><p:nvPr/></p:nvSpPr><p:spPr>${pr}</p:spPr>${text}</p:sp>`);
  }
  const transform=(x,y,w,h)=>`<a:xfrm><a:off x="${emu(x)}" y="${emu(y)}"/><a:ext cx="${emu(w)}" cy="${emu(h)}"/></a:xfrm>`;
  const shape=k=>`<a:prstGeom prst="${k}"><a:avLst/></a:prstGeom>`;
  const fill=k=>`<a:solidFill><a:srgbClr val="${k.replace('#','')}"/></a:solidFill>`;
  function rect(x,y,w,h,col,label,oval=false){add(label,transform(x,y,w,h)+shape(oval?'ellipse':'rect')+fill(col)+'<a:ln><a:noFill/></a:ln>')}
  function label(t,x,y,w,height=0.36,pt=14,col=ink,bold=false,align='l',font='Arial'){
    add(String(t).slice(0,30),transform(x,y,w,height)+shape('rect')+'<a:noFill/><a:ln><a:noFill/></a:ln>',
      `<p:txBody><a:bodyPr wrap="none" anchor="ctr" lIns="0" rIns="0" tIns="0" bIns="0"><a:normAutofit/></a:bodyPr><a:lstStyle/><a:p><a:pPr algn="${align}"/><a:r><a:rPr lang="en-US" sz="${Math.round(pt*100)}" b="${bold?1:0}">${fill(col)}<a:latin typeface="${font}"/></a:rPr><a:t>${clean(t)}</a:t></a:r></a:p></p:txBody>`);
  }



  const {m,stats,params,angle,small,source}=view;
  const show=i=>!small.cluster||m.sites.get(i)?.cluster===small.cluster;
  const data=m.m.points.map(p=>({i:p[0],ch:p[5],xyz:rotate(p.slice(1,4),...angle)}));
  const x=data.map(a=>a.xyz[0]),y=data.map(a=>a.xyz[1]);
  const mid=a=>(Math.min(...a)+Math.max(...a))/2;
  const scale=Math.min(6.95/(Math.max(...x)-Math.min(...x)||1),4.66/(Math.max(...y)-Math.min(...y)||1));
  const cx=mid(x),cy=mid(y);
  const coords=new Map(data.map(a=>[a.i,[4.35+(a.xyz[0]-cx)*scale,4.09-(a.xyz[1]-cy)*scale]]));
  function segment(a,b,color,width,name){
    const [x,y]=a,[xx,yy]=b;
    const t=transform(Math.min(x,xx),Math.min(y,yy),Math.max(.0001,Math.abs(x-xx)),Math.max(.0001,Math.abs(y-yy))).replace('<a:xfrm>',`<a:xfrm${x>xx?' flipH="1"':''}${y>yy?' flipV="1"':''}>`);
    add(name,t+shape('line')+`<a:ln w="${Math.round(width*12700)}" cap="rnd">${fill(color)}</a:ln>`);
  }
  const clipped=(s,n)=>String(s).length<=n?s:s.slice(0,n-1)+'…';
  const title=m.g.gene+'   |   Spatial distribution of missense variants';
  label(title,.56,.22,12.2,.58,24,ink,true);
  label(`${m.g.np}    ·    ${m.m.id}    ·    ${source}    ·    ${clipped(params.group||'All groups',29)}    ·    Cα distance ≤ ${params.radius} Å`,.58,.88,12.2,.34,14,muted);
  rect(.55,1.38,12.22,.014,rule,'Rule');
  for(let j=1;j<data.length;j++){
    const a=data[j-1],b=data[j];
    if(b.i!==a.i+1||a.ch!==b.ch||Math.hypot(...vec(a.xyz,b.xyz))>4.6)continue;
    segment(coords.get(a.i),coords.get(b.i),m.eligible.has(b.i)?'85A9BF':'D7DFE6',1.6,`Backbone ${a.i}–${b.i}`);
  }
  if(small.contacts)for(const [i,j] of m.links)if(show(i))segment(coords.get(i),coords.get(j),'DB8E67',.72,`Contact ${i}–${j}`);
  const selected=[...m.sites.keys()].filter(show).sort((i,j)=>Number(i===small.focus)-Number(j===small.focus));
  for(const i of selected){
    const [x,y]=coords.get(i),r=i===small.focus?.089:selected.length>250?.034:.055;
    const site=m.sites.get(i),color=i===small.focus?'006B5C':site.neighbors.length?'D95E31':'C79548';
    rect(x-r,y-r,2*r,2*r,color,m.g.seq[i-1]+i,true);
  }
  const focus=m.sites.get(small.focus);
  if(focus&&show(focus.i)){
    const [x,y]=coords.get(focus.i),tx=clamp(x+.26,.72,7.1),ty=clamp(y-.45,1.46,6.22);
    segment([x,y],[tx,ty+.14],'006B5C',1.15,'Selected site');
    rect(tx,ty,1.11,.32,'FFFFFF','Label background');
    label(focus.rows[0].label,tx,ty,1.11,.32,12,'006B5C',true,'ctr');
  }
  const measure=x=>stats?.nullType==='Carrier labels'?(100*x).toFixed(2)+'%':Number(x.toFixed(2)).toString();
  label('Global clustering test',8.52,1.7,4.02,.41,17,ink,true);
  const values=[['Mapped positions',m.sites.size],['Close pairs',m.links.length],['Components (≥2 sites)',m.clusters.length],
    ['Observed statistic',stats&&!stats.reason?measure(stats.observed):'—'],['Null mean',stats&&!stats.reason?measure(stats.avg):'—'],
    ['Permutation P',stats&&!stats.reason?stats.p.toFixed(stats.iterations>9999?5:4):'—']];
  values.forEach(([k,v],i)=>{
    label(k,8.52,2.35+i*.42,2.8,.35,12.8,muted);
    label(v,11.23,2.35+i*.42,1.23,.35,13.5,ink,true,'r');
  });
  label('Background',8.52,5.12,3.7,.33,13,muted);
  label(m.task.nullType,8.52,5.48,4,.33,15,ink,true);
  label(stats&&!stats.reason?`${params.iterations} permutations   ·   Seed ${params.seed}`:'Test unavailable for this selection',8.52,5.95,4.25,.33,12.5,muted);
  const keys=[['Backbone','85A9BF'],['Linked site','D95E31'],['Isolated site','C79548'],['Selection','006B5C']];
  keys.forEach(([s,c],i)=>{rect(.64+1.87*i,6.59,.108,.108,c,'Key',true);label(s,.82+1.87*i,6.50,1.61,.3,11.3,muted)});
  label(`Variant3D 1.0.0    ·    ${m.m.exp?'Experimental coordinates':'AlphaFold DB, pLDDT ≥ '+params.cutoff}    ·    |Δ sequence position| > 2    ·    ${small.cluster?'Component '+small.cluster+' shown, global statistics':'Exploratory, unadjusted P values'}`,.62,6.98,12.11,.27,10.9,muted);
  parts['ppt/slides/slide1.xml']=parts['ppt/slides/slide1.xml'].replace('</p:spTree>',xml.join('')+'</p:spTree>');
  return packZip(parts);

}
