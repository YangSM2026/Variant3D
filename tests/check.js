
'use strict';
const fs=require('node:fs'), assert=require('node:assert/strict');
const zlib=require('node:zlib'), crypto=require('node:crypto');
const db=require('../data/atlas.json'), eng=require('../src/analysis.js')(db), ref=require('./independent.json');
const contents=path=>fs.readFileSync(path,'utf8');
const params={gene:'MEN1',model:'pdb',group:'P / LP',radius:8,cutoff:70,seed:2026,iterations:4999};
function checkGeometry(d){
  assert.equal(Object.keys(db.genes).length,10);
  assert.equal(Object.keys(ref).length,20);
  for(const gene of Object.keys(db.genes))for(const model of ['pdb','af']){
    const v=eng.spatial(d,{...params,gene,model}),a=ref[gene+'_'+model];
    assert.equal(v.sites.size,a.mapped_distinct);
    assert.equal(v.links.length,a.close_pairs);
    assert.deepEqual(v.clusters.map(c=>c.ids.length),a.sizes);
    assert.equal(v.task.points.length,a.observed_distinct);
    assert(v.links.every(([i,j,r])=>Math.abs(i-j)>2&&r<=8));
    assert.equal(v.clusters.reduce((z,c)=>z+c.pairs,0),v.links.length);
    assert.equal(v.chosen.length,v.mapped.length+v.missing+v.low);
    if(model==='af'){
      assert.equal(v.pts.size,v.g.seq.length);
      assert(v.mapped.every(x=>v.pts.get(x.pos)[4]>=70));
      assert(eng.spatial(d,{...params,gene,model,cutoff:90}).eligible.size<=v.eligible.size);
    }
  }
  const m=eng.spatial(d,params),t=eng.test(m.task);
  assert.equal(m.mapped.length,145);
  assert.equal(t.observed,113);
  assert.equal(t.exceed,0);
  assert.equal(t.p,1/5000);
  assert(Math.abs(t.avg-ref.MEN1_pdb.analytic_mean)<.4);
  assert(Math.abs(t.avg-ref.MEN1_pdb.simulated_mean)<.4);
  assert.equal(t.hist.reduce((n,x)=>n+x,0),4999);
  assert.deepEqual(t,eng.test(eng.spatial({...d,rows:[...d.rows].reverse()},params).task));
  assert.equal(eng.spatial(d,{...params,group:''}).task.nullType,'Covered residues');
  assert.equal(eng.spatial(d,{...params,group:''}).task.points.length,505);
  assert(eng.test({...m.task,selected:[42]}).reason);
  assert(eng.test({...m.task,selected:m.task.points.map(p=>p[0])}).reason);
  console.log('PASS 20 independent geometries, MEN1 statistics, repeatability, low information handling');
  return m;
}
function bgzf(s){
  const gzip=zlib.gzipSync(s),header=Buffer.from(gzip.subarray(0,10));
  header[3]=4;
  const extra=Buffer.from([6,0,66,67,2,0,0,0]);
  extra.writeUInt16LE(gzip.length+extra.length-1,6);
  return Buffer.concat([header,extra,gzip.subarray(10)]);
}
async function checkInputs(d){
  const vcf=contents('examples/ClinVar.vcf'),tsv=contents('examples/ClinVar.tsv');
  const rows=(d,field='label')=>d.rows.map(r=>[r.gene,r.label,r[field]].join('|')).sort();
  const table=await eng.load(tsv,'table'),snv=await eng.load(vcf,'vcf');
  assert.equal(d.n,9961);assert.deepEqual(table.skips,{});assert.deepEqual(snv.skips,{});
  assert.deepEqual(rows(table,'group'),rows(d,'group'));
  assert.deepEqual(rows(snv,'genomic'),rows(d,'genomic'));
  assert.deepEqual(rows(await eng.load(new Blob([zlib.gzipSync(tsv)]),'table')),rows(d));
  const blocks=vcf.match(/[\s\S]{1,12000}/g).map(bgzf);
  assert.deepEqual(rows(await eng.load(new Blob([...blocks,bgzf('')]),'vcf')),rows(d));
  const head=vcf.slice(0,vcf.indexOf('#CHROM')),cols='#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO';
  const records=vcf.trim().split('\n').filter(r=>r.startsWith('11\t')&&r.includes('\t618210\t'));
  assert.equal(records.length,1);
  const r=records[0].split('\t'),other=vcf.split('\n').map(x=>x.split('\t')).find(x=>x[0]===r[0]&&x[1]===r[1]&&x[4]!==r[4]);
  assert(other);assert.equal(db.genes.MEN1.strand,'-');
  const site=r.slice();site[4]+=','+other[4];site[2]='.';
  const body=site.join('\t'),names='sample\tgroup\nsid_398\tX\nsid_497\tY';
  const fmt=gt=>head+cols+'\tFORMAT\tsid_398\tsid_497\n'+body+'\tGT:DP\t'+gt+'\t0/0';
  const one=await eng.load(fmt('0|1'),'vcf',names);
  assert.equal(one.rows.length,1);assert.equal(one.rows[0].label,'G42V');
  assert.equal(one.rows[0].group,'X');assert.equal(one.rows[0].sample,1);
  assert(!JSON.stringify(one).includes('sid_'));
  assert.equal((await eng.load(fmt('1/2'),'vcf',names)).rows.length,2);
  assert.equal((await eng.load(fmt('./.'),'vcf',names)).rows.length,0);
  await assert.rejects(eng.load(fmt('0/3'),'vcf',names),/Invalid genotype/);
  await assert.rejects(eng.load(fmt('0/1').replace('GRCh38','GRCh37'),'vcf'),/Only GRCh38/);
  await assert.rejects(eng.load(fmt('0/1'),'vcf',names+'\nsid_497\tZ'),/duplicate/);
  assert.equal((await eng.load(cols+'\n'+records[0],'vcf')).warnings.length,1);
  const badref=r.slice();badref[3]=r[4];
  assert.equal((await eng.load(head+cols+'\n'+badref.join('\t'),'vcf')).skips['GRCh38 REF mismatch'],1);
  const fa=await eng.load(contents('examples/RefSeq_proteins.fa'),'fasta');
  assert.equal(fa.skips['Exact reference sequence'],10);assert.equal(fa.rows.length,0);
  // Re-express ClinVar Variation 618210 in protein notation, FASTA and VCF.
  const g=db.genes.MEN1;
  const protein='>'+g.np+'\n'+g.seq.slice(0,41)+'V'+g.seq.slice(42);
  assert.deepEqual(rows(await eng.load(protein,'fasta')),rows(one));
  assert.equal((await eng.load(protein.slice(0,-1),'fasta')).rows.length,0);
  const txt='gene,hgvsp\nMEN1,p.(Gly42Val)\nMEN1,p.Phe144Cys\nMEN1,'+g.np+':p.Gly42Arg';
  assert.deepEqual((await eng.load(txt,'table')).rows.map(x=>x.label),['G42V','F144C','G42R']);
  assert.equal((await eng.load('M42V\nR42*\nG42G\nAIP:G42V','table')).rows.length,0);
  await assert.rejects(eng.load('gene,variant,sample,group\nMEN1,G42V,S,P\nMEN1,F144C,S,Q','table'),/multiple phenotype/);
  console.log('PASS 9,961 TSV and VCF translations, BGZF/gzip, 10 RefSeq controls, real missense FASTA, genotype and error handling');
}
async function checkLabels(m){
  // Group four public sites for a finite combinatorial unit test only.
  const [a,b]=m.links[0],p=[...m.sites.keys()].filter(i=>i!==a&&i!==b);
  const ids=[a,b,p[0],p[1]],labels=ids.map((i,j)=>[m.sites.get(i).rows[0].label,j+1,j<2?'X':'Y'].join(','));
  const input=await eng.load('variant,sample,group\n'+[...labels,labels[0]].join('\n'),'table');
  const task=eng.spatial(input,{...params,group:'X',iterations:19999}).task;
  assert.equal(task.subjects.length,4);assert(task.subjects.every(x=>x.indices.length===1));
  assert.equal(task.selected.length,2);
  const exact=m.links.filter(([i,j])=>ids.includes(i)&&ids.includes(j)).length/6;
  const t=eng.test(task);
  assert.equal(t.statistic,'Close-pair fraction');assert.equal(t.observed,1);
  assert(Math.abs(t.p-exact)<.02);assert.equal(t.N,4);
  assert(eng.test({...task,subjects:task.subjects.slice(0,3)}).reason);
  console.log('PASS carrier deduplication and randomization against exact enumeration of six assignments');
}
async function main(){
  assert.equal(crypto.createHash('sha256').update(contents('data/atlas.json')).digest('hex'),require('../data/sources.json').atlas_sha256);
  const d=eng.example(),m=checkGeometry(d);
  await checkInputs(d);await checkLabels(m);
}
main().catch(e=>{console.error(e);process.exitCode=1});

