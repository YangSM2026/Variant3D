
/* Orthographic projection of real C-alpha coordinates. All mesh directions derive from the trace. */
const vec=(a,b)=>a.map((v,j)=>v-b[j]),sum3=(a,b)=>a.map((v,j)=>v+b[j]),mult=(v,f)=>v.map(x=>x*f);
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2],cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const norm=v=>mult(v,1/(Math.hypot(...v)||1)),mix=(a,b,t)=>a.map((x,i)=>x+(b[i]-x)*t);
const clamp=(x,a,b)=>Math.min(b,Math.max(a,x));
const xyz=p=>p.slice(1,4);
function rotate(v,yaw,pitch,roll=0){
  const c=Math.cos(yaw),s=Math.sin(yaw),x=c*v[0]+s*v[2],z=c*v[2]-s*v[0],h=Math.cos(pitch),j=Math.sin(pitch);
  const y=h*v[1]-j*z,cr=Math.cos(roll),sr=Math.sin(roll);
  return [cr*x-sr*y,sr*x+cr*y,j*v[1]+h*z];
}
function ribbonMesh(model){
  const paths=[];
  let run=[],last;
  for(const p of model.points){
    if(!last||p[0]!==last[0]+1||p[5]!==last[5]||Math.hypot(...vec(xyz(p),xyz(last)))>4.6){run=[];paths.push(run)}
    run.push(p);last=p;
  }
  const bands=[];
  for(const chain of paths){
    const pt=i=>xyz(chain[clamp(i,0,chain.length-1)]);
    const type=chain.map((p,i)=>{
      if(model.exp)return p[7];
      // Virtual geometry is used for illustration only on predicted traces.
      const d=Math.hypot(...vec(pt(i-1),pt(i+2))),d2=Math.hypot(...vec(pt(i-1),pt(i+1)));
      return d>=4.5&&d<=6.5&&d2<6?'H':d>9.2?'S':'L';
    });
    const axes=[];
    for(let i=0;i<chain.length;i++){
      const tangent=norm(vec(pt(i+1),pt(i-1)));
      let axis=norm(cross(vec(pt(i),pt(i-1)),vec(pt(i+1),pt(i))));
      if(Math.hypot(...axis)<.3)axis=axes.at(-1)||[0,0,1];
      if(type[i]==='S')axis=norm(cross(axis,tangent));
      if(i&&dot(axis,axes[i-1])<0)axis=mult(axis,-1);
      axes.push(axis);
    }
    let prev=null;
    const span=i=>type[i]==='H'?1.32:type[i]==='S'?(type[i+1]==='S'?1.27:1.68):.42;
    for(let i=0;i<chain.length-1;i++){
      const a=pt(i-1),b=pt(i),c=pt(i+1),d=pt(i+2);
      const steps=5;
      for(let k=i?1:0;k<=steps;k++){
        const t=k/steps,t2=t*t,t3=t2*t;
        const q=b.map((v,j)=>.5*(2*v+(-a[j]+c[j])*t+(2*a[j]-5*v+4*c[j]-d[j])*t2+(-a[j]+3*v-3*c[j]+d[j])*t3));
        const w=span(i)*(1-t)+span(i+1)*t;
        const u=norm(mix(axes[i],axes[i+1],t));
        const half=mult(u,w);
        const v={q,l:vec(q,half),r:sum3(q,half),w};
        if(prev){
          const perp=norm(cross(vec(q,prev.q),u));
          const idx=i+(k>steps/2?1:0);
          bands.push({a:prev,b:v,normal:perp,site:chain[idx][0],conf:chain[idx][4],type:type[idx]});
        }
        prev=v;
      }
    }
  }
  return bands;
}
function viewer(canvas,tip,select){
  const ctx=canvas.getContext('2d',{alpha:false});
  let m,mesh,hit=[],frame=0,drag,center=[0,0,0],unit=1,spin=false,zoom=1,pan=[0,0],yaw=.52,pitch=-.24,roll=0,centered=false,w=0,h=0;
  let opts={style:'ribbon',contacts:true,markers:true,focus:null,cluster:0,labels:true};
  const col=(c,b)=>'rgb('+c.map(x=>Math.min(255,Math.round(x*b))).join(',')+')';
  function init(state,keep=false){
    if(!m||m.m!==state.m){mesh=ribbonMesh(state.m);keep=false}
    m=state;
    if(!keep)reset();else request();
  }
  function reset(){
    if(!m)return;
    const coords=m.m.points.map(xyz);
    center=[0,1,2].map(j=>(Math.min(...coords.map(v=>v[j]))+Math.max(...coords.map(v=>v[j])))/2);
    yaw=m.g.gene==='MEN1'?.56:.18;pitch=-.26;
    roll=m.g.gene==='MEN1'&&m.m.exp?.85:0;
    centered=false;zoom=1;pan=[0,0];request();
  }
  function focus(pos){
    if(!m?.pts.has(pos))return;
    center=xyz(m.pts.get(pos));centered=true;pan=[0,0];zoom=2.2;request();
  }
  function request(){if(!frame)frame=requestAnimationFrame(draw)}
  let offset=[0,0];
  const project=(q)=>{const r=rotate(vec(q,center),yaw,pitch,roll);return [w/2+pan[0]+unit*(r[0]-offset[0]),h/2+pan[1]+5-unit*(r[1]-offset[1]),r[2]]};
  const on=i=>opts.cluster===0||m.sites.get(i)?.cluster===opts.cluster;
  function size(){
    w=canvas.clientWidth;h=canvas.clientHeight;
    const scale=Math.min(2,window.devicePixelRatio||1);
    if(canvas.width!==Math.round(w*scale)||canvas.height!==Math.round(h*scale)){
      canvas.width=Math.round(w*scale);canvas.height=Math.round(h*scale);ctx.setTransform(scale,0,0,scale,0,0);
    }
  }
  function stroke(a,b,width,color){
    ctx.strokeStyle=color;ctx.lineWidth=width;ctx.beginPath();ctx.moveTo(a[0],a[1]);ctx.lineTo(b[0],b[1]);ctx.stroke();
  }
  function circle(x,y,r,fill){
    ctx.beginPath();ctx.arc(x,y,r,0,Math.PI*2);ctx.fillStyle=fill;ctx.fill();
  }
  function background(){
    const gradient=ctx.createRadialGradient(w*.5,h*.48,12,w*.5,h*.48,Math.max(w,h)*.75);
    gradient.addColorStop(0,'#182f49');gradient.addColorStop(.6,'#0f223b');gradient.addColorStop(1,'#0b192d');
    ctx.fillStyle=gradient;ctx.fillRect(0,0,w,h);
    ctx.fillStyle='#9ab7de15';
    for(let x=14;x<w;x+=26)for(let y=14;y<h;y+=26)ctx.fillRect(x,y,1,1);
  }
  function draw(){
    frame=0;if(!m||!canvas.clientWidth)return;
    size();background();
    const coords=m.m.points.map(p=>rotate(vec(xyz(p),center),yaw,pitch,roll));
    const limits=[0,1].map(j=>{const a=coords.map(v=>v[j]);return [Math.min(...a),Math.max(...a)]});
    const dims=limits.map(([low,high])=>Math.max(10,high-low));
    offset=centered?[0,0]:limits.map(([low,high])=>(low+high)/2);
    unit=zoom*Math.min((w-100)/(dims[0]+3),(h-88)/(dims[1]+3));
    unit=Math.max(.25,unit);
    const pos=new Map(m.m.points.map(p=>[p[0],project(xyz(p))]));
    ctx.lineCap='round';ctx.lineJoin='round';
    const points=[...pos].sort((a,b)=>a[1][2]-b[1][2]);
    const back=points[0][1][2],zspan=points.at(-1)[1][2]-back||1;
    const depth=z=>clamp((z-back)/zspan,0,1);
    const traces=mesh.map(s=>[s,project(s.a.q),project(s.b.q)]).sort((a,b)=>a[2][2]-b[2][2]);
    for(const [s,a,b] of traces){
      if(Math.min(a[0],b[0])>w+40||Math.max(a[0],b[0])< -40||Math.min(a[1],b[1])>h+40||Math.max(a[1],b[1])< -40)continue;
      const level=depth(b[2]);
      const c=s.conf==null?(s.type==='H'?[103,179,211]:s.type==='S'?[105,153,225]:[161,195,213]):
        s.conf>=90?[65,146,232]:s.conf>=70?[103,204,226]:s.conf>=50?[239,195,85]:[220,124,67];
      ctx.globalAlpha=m.eligible.has(s.site)?1:.28;
      const light=.48+.50*level;
      if(opts.style==='ribbon'&&s.type!=='L'){
        const normal=rotate(s.normal,yaw,pitch,roll);
        const bright=.57+.55*Math.abs(dot(normal,[-.33,.52,.79]));
        const shape=[project(s.a.l),project(s.a.r),project(s.b.r),project(s.b.l)];
        ctx.beginPath();ctx.moveTo(shape[0][0],shape[0][1]);for(const p of shape.slice(1))ctx.lineTo(p[0],p[1]);
        ctx.closePath();ctx.fillStyle=col(c,light*bright);ctx.fill();
        ctx.strokeStyle=ctx.fillStyle;ctx.lineWidth=.75;ctx.stroke();
        stroke(shape[0],shape[3],.95,col(c,light*1.19));stroke(shape[1],shape[2],1,col(c,light*.57));
      }else{
        const radius=clamp(unit*(opts.style==='ribbon'?.37:.22),.62,7);
        stroke(a,b,radius*2.38,col(c,light*.52));stroke(a,b,radius*1.62,col(c,light));
        if(radius>=2)stroke([a[0]-.4,a[1]-.4],[b[0]-.4,b[1]-.4],.76,col(c,light*1.2));
      }
    }
    ctx.globalAlpha=1;
    if(opts.contacts)for(const [i,j] of m.links)if(on(i)){
      const active=i===opts.focus||j===opts.focus;
      stroke(pos.get(i),pos.get(j),active?2.2:1.05,active?'#fff4ba':'#ffb78a8a');
    }
    hit=[];
    const marked=points.filter(([i])=>m.sites.has(i)&&on(i));
    if(opts.markers)for(const [i,[x,y,z]] of marked){
      const r=clamp(unit*.85,3.5,10)*(marked.length>230?.7:1);
      const active=i===opts.focus,touch=m.sites.get(i).neighbors.length>0;
      const fill=touch?'#ff8762':'#f1d29b';
      if(active)continue;
      circle(x,y,r+1.1,'#39252488');
      const gradient=ctx.createRadialGradient(x-.33*r,y-.42*r,.05*r,x,y,r*1.08);
      gradient.addColorStop(0,'#ffedd5');gradient.addColorStop(.44,fill);gradient.addColorStop(1,touch?'#ac422b':'#b1774c');
      circle(x,y,r,gradient);hit.push([x,y,i,r]);
    }
    if(opts.markers&&opts.focus&&pos.has(opts.focus)&&m.sites.has(opts.focus)){
      const [x,y]=pos.get(opts.focus),r=clamp(unit*1.02,5,12);
      circle(x,y,r+7,'#66ffdf32');circle(x,y,r+3,'#f1fff9');circle(x,y,r+1,'#102b40');circle(x,y,r,'#46e9c1');
      circle(x-r*.25,y-r*.3,r*.32,'#bff9e7');hit.push([x,y,opts.focus,r+5]);
      if(opts.labels&&x>0&&x<w&&y>0&&y<h){
        const label=m.sites.get(opts.focus).rows[0].label;
        ctx.font='bold 12px ui-monospace, monospace';
        const tw=ctx.measureText(label).width+18,tx=clamp(x+28,8,w-tw-8),ty=clamp(y-43,20,h-45);
        stroke([x+5,y-5],[tx+3,ty+14],1.4,'#97f6dd');
        ctx.fillStyle='#d7fff3';ctx.beginPath();ctx.roundRect(tx,ty,tw,24,6);ctx.fill();
        ctx.fillStyle='#09493d';ctx.fillText(label,tx+9,ty+16);
      }
    }
    if(unit*10<w*.36){
      ctx.lineWidth=1;ctx.strokeStyle='#b2c6d7';ctx.stroke(new Path2D('M22 '+(h-24)+'v4h'+(unit*10)+'v-4'));
      ctx.fillStyle='#c2d5e5';ctx.font='11px Arial';ctx.fillText('10 Å',22,h-30);
    }
    ctx.fillStyle='#acbfd1';ctx.font='11px Arial';ctx.textAlign='right';
    ctx.fillText('Drag to rotate   ·   Scroll to zoom',w-18,h-19);ctx.textAlign='left';
    if(spin){yaw+=.008;request()}
  }
  function mouse(e){
    const r=canvas.getBoundingClientRect(),x=e.clientX-r.left,y=e.clientY-r.top;
    let nearest=Infinity,found;
    for(const [u,v,i,r] of hit){const d=Math.hypot(x-u,y-v);if(d<Math.max(r+4,9)&&d<nearest){found=i;nearest=d}}
    return {x,y,found};
  }
  canvas.addEventListener('pointerdown',e=>{
    canvas.setPointerCapture(e.pointerId);drag={x:e.clientX,y:e.clientY,dist:0,pan:e.shiftKey||e.button===2};tip.hidden=true;
  });
  canvas.addEventListener('pointermove',e=>{
    if(drag){
      const dx=e.clientX-drag.x,dy=e.clientY-drag.y;
      drag.dist+=Math.hypot(dx,dy);drag.x=e.clientX;drag.y=e.clientY;
      if(drag.pan){pan[0]+=dx;pan[1]+=dy}else{yaw+=(dx*Math.cos(roll)-dy*Math.sin(roll))*.011;pitch+=(dy*Math.cos(roll)+dx*Math.sin(roll))*.011}
      request();return;
    }
    const {x,y,found}=mouse(e);tip.hidden=!found;canvas.style.cursor=found?'pointer':'grab';
    if(found){
      const s=m.sites.get(found);
      tip.textContent=s.rows[0].label+(s.rows.length>1?' + '+(s.rows.length-1)+' more':'')+'  ·  '+s.neighbors.length+' contacts';
      tip.style.left=clamp(x+12,8,w-205)+'px';tip.style.top=clamp(y+16,6,h-46)+'px';
    }
  });
  canvas.onpointerleave=()=>tip.hidden=true;
  canvas.onpointercancel=()=>{drag=null};
  canvas.onpointerup=e=>{if(drag&&drag.dist<5){const p=mouse(e).found;if(p)select(p)}drag=null};
  canvas.oncontextmenu=e=>e.preventDefault();
  canvas.onwheel=e=>{e.preventDefault();zoom=clamp(zoom*Math.exp(-.0012*e.deltaY),.4,6);request()};
  canvas.onkeydown=e=>{if(e.key.startsWith('Arrow')){e.preventDefault();yaw+=e.key==='ArrowLeft'?-.1:e.key==='ArrowRight'?.1:0;pitch+=e.key==='ArrowUp'?-.1:e.key==='ArrowDown'?.1:0;request()}};
  new ResizeObserver(request).observe(canvas);
  return {init,reset,focus,refresh:request,style:a=>{Object.assign(opts,a);request()},magnify:k=>{zoom=clamp(zoom*k,.4,6);request()},
    rotate:()=>{spin=!spin;request();return spin},rotation:()=>[yaw,pitch,roll],options:()=>({...opts})};
}

