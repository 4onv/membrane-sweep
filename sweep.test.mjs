import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {spawnSync} from 'node:child_process';
import app from './sweep.js';
const read=name=>readFileSync(new URL(name,import.meta.url),'utf8').replaceAll('\r','').trim();
const ref=app.parse(read('reference.json')),binary=app.parse(read('synthetic.json'));
const r=app.sweep(ref),b=app.sweep(binary);
const close=(a,x,tol=1e-8)=>assert.ok(Number.isFinite(a)&&Math.abs(a-x)<tol,a+' vs '+x);

test('three pressure cases reproduce the rounded #770 reference at 1000 m²',()=>{
  for(const [i,[total,perm,ret]] of [[84.6,62.8,5.12],[76.5,59.6,5.89],[60.8,51.4,7.32]].entries()){
    const row=r.cases[i].rows[20];
    assert.equal(row.areaM2,1000);
    close(row.permeateKmolH,total,.05);
    close(row.components[0].permeateMolPct,perm,.05);
    close(row.limitMolPct,ret,.005);
  }
});
test('equal permeance reproduces analytical constant flux without enrichment',()=>{
  for(const s of b.cases)for(const row of s.rows){
    const amount=1e-8*(10-s.permeateBarA)*1e5*row.areaM2*3.6;
    close(row.permeateKmolH,amount);
    close(row.limitMolPct,30);close(row.recoveryPct,100-amount);
    if(amount)close(row.components[0].permeateMolPct,30);
    assert.equal(row.meets,false);
  }
});
test('vacuum limit follows exact Rayleigh ratio for the two component flows',()=>{
  for(const row of r.cases[0].rows){
    const [a,m]=row.components;
    close(Math.log(a.retentateKmolH/100),3.35e-8/1.67e-9*Math.log(m.retentateKmolH/800),1e-7);
  }
});
test('conservation and composition closure at every sample',()=>{
  for(const s of r.cases){
    assert.ok(s.maxDeltaPP<1e-6);
    for(const row of s.rows){
      close(row.permeateKmolH+row.retentateKmolH,ref.feedKmolH);
      close(row.components.reduce((n,x)=>n+x.retentateMolPct,0),100);
      if(row.areaM2)close(row.components.reduce((n,x)=>n+x.permeateMolPct,0),100);
      for(const [i,x] of row.components.entries()){
        close(x.retentateKmolH+x.permeateKmolH,ref.feedKmolH*ref.components[i].molPct/100);
        assert.ok(x.recoveryPct>=0&&x.recoveryPct<=100+1e-9);
      }
    }
  }
});
test('zero area has no permeate composition',()=>{
  for(const s of r.cases){
    const first=s.rows[0];close(first.stageCutPct,0);
    assert.equal(first.components[0].permeateMolPct,null);
  }
});
test('joint limits preserve single points and empty sets on the sampled grid',()=>{
  assert.deepEqual(r.cases.map(x=>x.windows),[[{fromM2:1050,toM2:1300}],[{fromM2:1350,toM2:1350}],[]]);
  const all=app.sweep({...binary,maxMolPct:30,minRecoveryPct:0});
  assert.deepEqual(all.cases[0].windows,[{fromM2:0,toM2:1000}]);
});
test('permuting components does not change tracked species',()=>{
  const reversed=app.sweep({...ref,components:ref.components.slice().reverse()});
  for(const [i,s] of reversed.cases.entries()){
    close(s.rows[20].limitMolPct,r.cases[i].rows[20].limitMolPct);
    close(s.rows[20].recoveryPct,r.cases[i].rows[20].recoveryPct);
  }
});
test('bar scaling is linear for equal permeance at fixed pressure ratio',()=>{
  const doubled=app.sweep({...binary,feedBarA:20,permeateBarA:[2,6]});
  for(const [i,s] of doubled.cases.entries())close(s.rows[100].permeateKmolH,b.cases[i].rows[100].permeateKmolH*2);
});
test('invalid pressures, unknown keys, missing targets and percentages fail closed',()=>{
  for(const change of [{permeateBarA:[60]},{permeateBarA:[1,1]},{permeateBarA:[-1]},
    {feedKmolH:'1'},{areaM2:0},{limitComponent:'C02'},{retainComponent:'CO2'},{maxMolPct:101},
    {minRecoveryPct:-1},{pressureBara:8},{components:ref.components.slice(0,2)}])
    assert.throws(()=>app.sweep({...ref,...change}));
  for(const change of [{permeanceSI:0},{permeanceSI:-1},{permeanceSI:100},{molPct:0},{name:'Methane'},{name:'=A1'}])
    assert.throws(()=>app.sweep({...ref,components:[{...ref.components[0],...change},...ref.components.slice(1)]}));
});
test('malformed or duplicate JSON and oversized cases are rejected',()=>{
  const raw=read('reference.json');
  assert.deepEqual(app.parse('\uFEFF'+raw),ref);
  for(const text of ['{',' '.repeat(64001),raw.replace('{','{"feedKmol\\u0048":1,')])assert.throws(()=>app.parse(text));
});
test('overdrawn area fails rather than returning clipped flows',()=>{
  assert.throws(()=>app.sweep({...binary,areaM2:100000}),/depleted/);
});
test('CSV covers all pressures and leaves initial permeate composition empty',()=>{
  const lines=app.csv(r).trim().split('\r\n');
  assert.equal(lines.length,1+3*101*4);
  assert.ok(lines.every(x=>x.split(',').length===10));
  assert.equal(lines[1].split(',')[8],'');
});
test('CLI supports both formats and has distinct input errors',()=>{
  const run=(...args)=>spawnSync(process.execPath,['sweep.js',...args],{encoding:'utf8',maxBuffer:4e6});
  assert.deepEqual(JSON.parse(run('synthetic.json').stdout),b);
  assert.equal(run('reference.json','--csv').stdout,app.csv(r));
  for(const args of [[],['.'],['sweep.js'],['synthetic.json','--x']]){
    const result=run(...args);assert.equal(result.status,2);assert.equal(result.stdout,'');
  }
});
test('built-in cases are identical to the downloadable inputs',()=>{
  for(const f of ['reference.json','synthetic.json'])assert.ok(read('index.html').includes(read(f)));
});

test('higher resolution finds qualifying points hidden between standard samples',()=>{
  const input={...ref,minRecoveryPct:95.1,permeateBarA:[1.5]};
  assert.deepEqual(app.sweep(input).cases[0].windows,[]);
  const fine=app.sweep({...input,intervals:1000});
  assert.equal(fine.areaStepM2,5);
  assert.deepEqual(fine.cases[0].windows,[{fromM2:1305,toM2:1335}]);
  assert.equal(fine.cases[0].rows.length,1001);
  assert.equal(app.csv(fine).trim().split('\n').length,4005);
});
test('common grid points agree under refinement and the default stays unchanged',()=>{
  const fine=app.sweep({...ref,intervals:500});
  for(const [i,s] of fine.cases.entries()){
    assert.equal(s.rows.length,501);
    for(const [j,row] of r.cases[i].rows.entries()){
      close(s.rows[5*j].areaM2,row.areaM2);
      close(s.rows[5*j].limitMolPct,row.limitMolPct,1e-6);
    }
  }
  assert.equal(app.sweep(ref).cases[0].rows.length,101);
});
test('reject unsupported resolutions including string and null',()=>{
  for(const intervals of [0,1,10,500.5,10000,null,'1000'])
    assert.throws(()=>app.sweep({...ref,intervals}),/intervals/);
});
