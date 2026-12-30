
/* Use the same editable shape generator as the offline application. */
'use strict';
const fs=require('node:fs'),vm=require('node:vm');
const db=require('../data/atlas.json'),app=require('../src/analysis')(db);
const data=app.example(),blank=require('../src/blank.json');
const ctx={Blob,TextEncoder};
vm.createContext(ctx);
vm.runInContext(fs.readFileSync('src/viewer.js','utf8')+'\n'+fs.readFileSync('src/export.js','utf8'),ctx);
async function main(){
  fs.mkdirSync('examples/exports',{recursive:true});
  const rows=[];
  for(const gene of Object.keys(db.genes)){
    const params={gene,model:'pdb',group:'P / LP',radius:8,cutoff:70,seed:2026,iterations:4999};
    const m=app.spatial(data,params),stats=app.test(m.task);
    const focus=[...m.sites.values()].sort((a,b)=>b.neighbors.length-a.neighbors.length||a.i-b.i)[0]?.i;
    if(['MEN1','AIP','GH1'].includes(gene)){
      const slide=ctx.projectionSlide({m,stats,params,source:'ClinVar '+db.date,
        angle:gene==='MEN1'?[.56,-.26,.85]:[.18,-.26,0],small:{focus,cluster:0,contacts:true}},blank);
      fs.writeFileSync('examples/exports/'+gene+'_structure.pptx',Buffer.from(await slide.arrayBuffer()));
    }
    if(gene==='MEN1'){
      const pairs=['site_A\tsite_B\tdistance_A\tcluster',...m.links.map(([i,j,d])=>[i,j,d.toFixed(5),m.sites.get(i).cluster].join('\t'))];
      fs.writeFileSync('examples/exports/MEN1_pairs.tsv',pairs.join('\n')+'\n');
      fs.writeFileSync('examples/exports/MEN1_test.json',JSON.stringify({params,stats},null,2)+'\n');
    }
    rows.push({gene,params,stats,m});
  }
  const tests=rows.filter(x=>x.stats.p!=null).sort((a,b)=>a.stats.p-b.stats.p);
  let prev=0;
  for(const [i,x] of tests.entries())x.adj=prev=Math.max(prev,Math.min(1,(tests.length-i)*x.stats.p));
  const out=['gene\tPDB\tP_LP_records\tmapped_records\tpositions\tbackground\tpairs\tcomponents\tnull_mean\tP\tP_Holm\tnote'];
  for(const {gene,m,stats,adj} of rows)out.push([gene,m.m.id,m.chosen.length,m.mapped.length,m.sites.size,stats.N,m.links.length,m.clusters.length,stats.avg==null?null:+stats.avg.toFixed(6),stats.p,adj==null?null:+adj.toFixed(8),stats.reason].join('\t'));
  fs.writeFileSync('examples/exports/ClinVar_P_LP.tsv',out.join('\n')+'\n');
}
main();

