'use strict';

const MembraneSweep=(()=>{
  const sum=v=>v.reduce((a,b)=>a+b,0);
  const valid=(x,min,max)=>Number.isFinite(x)&&x>=min&&x<=max;
  function fields(o,keys,label){
    if(!o||typeof o!=='object'||Array.isArray(o)||Object.keys(o).length!==keys.length||
       !keys.every(key=>Object.hasOwn(o,key)))throw Error(label+' needs exactly '+keys.join(', ')+'.');
  }
  function validate(c){
    const custom=c!=null && Object.hasOwn(c,'intervals');
    if(custom && ![100,500,1000].includes(c.intervals))throw Error('Area intervals must be 100, 500 or 1000.');
    fields(c,[...(custom?['intervals']:[]),'feedKmolH','feedBarA','permeateBarA','areaM2','components','limitComponent','maxMolPct','retainComponent','minRecoveryPct'],'Case');
    if(!valid(c.feedKmolH,0.001,1e7))throw Error('Feed must be 0.001 to 10,000,000 kmol/h.');
    if(!valid(c.feedBarA,0.001,1000))throw Error('Feed pressure must be 0.001 to 1,000 bar absolute.');
    if(!valid(c.areaM2,0.001,1e7))throw Error('Maximum area must be 0.001 to 10,000,000 m².');
    const p=c.permeateBarA;
    if(!Array.isArray(p)||!p.length||p.length>5||new Set(p).size!==p.length||
       p.some(x=>!valid(x,0,c.feedBarA*(1-1e-6))))
      throw Error('Use 1–5 distinct nonnegative absolute pressures below the feed by at least one part per million.');
    if(!Array.isArray(c.components)||c.components.length<2||c.components.length>12)
      throw Error('Use 2–12 components.');
    const names=new Set();
    for(const item of c.components){
      fields(item,['name','molPct','permeanceSI'],'Component');
      const {name,molPct,permeanceSI}=item;
      if(typeof name!=='string'||!/^[a-z0-9][a-z0-9_. ()-]{0,29}$/i.test(name)||name.trim()!==name||names.has(name))
        throw Error('Use distinct plain component names of up to 30 characters.');
      names.add(name);
      if(!valid(molPct,1e-6,100))throw Error(name+' needs positive mol% of at least 0.000001.');
      if(!valid(permeanceSI,1e-15,1e-4))throw Error(name+' needs permeance from 1e-15 to 1e-4 mol/(m² s Pa).');
    }
    if(Math.abs(sum(c.components.map(x=>x.molPct))-100)>1e-8)throw Error('Feed mol% must sum to 100.');
    if(!names.has(c.limitComponent)||!names.has(c.retainComponent)||c.limitComponent===c.retainComponent)
      throw Error('Choose two different components from the feed for the limits.');
    if(!valid(c.maxMolPct,0,100)||!valid(c.minRecoveryPct,0,100))throw Error('Both limits must be 0 to 100%.');
    return c;
  }
  function parse(text){
    if(typeof text!=='string'||new TextEncoder().encode(text).length>64000)throw Error('Use a case up to 64 kB.');
    const raw=text.replace(/^\uFEFF/,'');
    let data;
    try{data=JSON.parse(raw)}catch{throw Error('Invalid JSON. Check quotes, commas and brackets.')}
    const levels=[];
    for(const m of raw.matchAll(/"(?:[^"\\]|\\.)*"\s*:?|[{}]/g)){
      if(m[0]==='{')levels.push(new Set());
      else if(m[0]==='}')levels.pop();
      else if(m[0].endsWith(':')){
        const key=JSON.parse(m[0].slice(0,-1));
        if(levels.at(-1).has(key))throw Error('Duplicate JSON field '+key+'.');
        levels.at(-1).add(key);
      }
    }
    return validate(data);
  }

  // Solve for local total flux in mol/(m² s). Local permeate leaves immediately.
  function flux(n,q,high,low){
    const total=sum(n);
    if(n.some(x=>x<=0||!Number.isFinite(x)))throw Error('Flow depleted. Reduce the maximum area.');
    const a=n.map((v,i)=>v/total*high*q[i]);
    if(low===0)return a;
    let lo=0,hi=sum(a);
    for(let k=0;k<65;k++){
      const j=(lo+hi)*0.5;
      let y=0;
      for(let i=0;i<n.length;i++)y+=a[i]/(j+q[i]*low);
      if(y>1)lo=j;else hi=j;
    }
    const j=(lo+hi)*0.5;
    const result=a.map((v,i)=>v*j/(j+q[i]*low));
    if(!(j>0)||Math.abs(sum(result)/j-1)>1e-9)throw Error('Local flux unresolved. Check pressures and permeances.');
    return result;
  }
  function profile(c,pressure,substeps){
    const feed=c.components.map(x=>x.molPct/100*c.feedKmolH/3.6);
    const q=c.components.map(x=>x.permeanceSI);
    const local=n=>flux(n,q,c.feedBarA*1e5,pressure*1e5);
    const samples=c.intervals??100;
    const h=c.areaM2/samples/substeps;
    const minus=(v,k,f)=>v.map((x,i)=>x-h*f*k[i]);
    let n=feed.slice();
    const collected=feed.map(()=>0),rows=[];
    for(let tick=0;tick<=samples;tick++){
      if(tick)for(let s=0;s<substeps;s++){
        const a=local(n),b=local(minus(n,a,.5)),d=local(minus(n,b,.5)),e=local(minus(n,d,1));
        n=n.map((x,i)=>{
          const passed=h*(a[i]+2*b[i]+2*d[i]+e[i])/6;
          if(passed>=x||!Number.isFinite(passed))throw Error('Flow depleted. Reduce the maximum area.');
          collected[i]+=passed;
          return x-passed;
        });
      }
      const ret=sum(n),perm=sum(collected);
      const components=c.components.map(({name},i)=>({
        name,retentateKmolH:n[i]*3.6,permeateKmolH:collected[i]*3.6,
        retentateMolPct:100*n[i]/ret,permeateMolPct:perm?100*collected[i]/perm:null,
        recoveryPct:100*n[i]/feed[i]
      }));
      const purity=components.find(x=>x.name===c.limitComponent).retentateMolPct;
      const recovery=components.find(x=>x.name===c.retainComponent).recoveryPct;
      rows.push({areaM2:tick*c.areaM2/samples,retentateKmolH:ret*3.6,permeateKmolH:perm*3.6,
        stageCutPct:100*perm/sum(feed),limitMolPct:purity,recoveryPct:recovery,
        meets:purity<=c.maxMolPct+1e-10&&recovery>=c.minRecoveryPct-1e-10,components});
    }
    return rows;
  }
  function intervals(rows){
    const windows=[];
    for(const [i,r] of rows.entries())if(r.meets){
      if(!rows[i-1]?.meets)windows.push({fromM2:r.areaM2,toM2:r.areaM2});
      else windows.at(-1).toM2=r.areaM2;
    }
    return windows;
  }
  function sweep(input){
    const c=validate(input);
    const cases=c.permeateBarA.map(pressure=>{
      const coarse=profile(c,pressure,2),rows=profile(c,pressure,4);
      let maxDeltaPP=0;
      for(const [i,r] of rows.entries()){
        const a=coarse[i];
        maxDeltaPP=Math.max(maxDeltaPP,Math.abs(r.stageCutPct-a.stageCutPct));
        for(const [j,comp] of r.components.entries())for(const field of ['recoveryPct','retentateMolPct','permeateMolPct']){
          if(comp[field]!==null)maxDeltaPP=Math.max(maxDeltaPP,Math.abs(comp[field]-a.components[j][field]));
        }
      }
      if(!Number.isFinite(maxDeltaPP)||maxDeltaPP>0.001)throw Error('Step refinement disagrees at '+pressure+' bar. Reduce the maximum area.');
      return {permeateBarA:pressure,maxDeltaPP,windows:intervals(rows),rows};
    });
    return {schemaVersion:1,input:c,areaStepM2:c.areaM2/(c.intervals??100),cases};
  }
  function csv(report){
    const out=['permeate_bara,area_m2,stage_cut_pct,meets_both,component,retentate_kmol_h,permeate_kmol_h,retentate_mol_pct,permeate_mol_pct,retentate_recovery_pct'];
    for(const scenario of report.cases)for(const r of scenario.rows)for(const x of r.components)
      out.push([scenario.permeateBarA,r.areaM2,r.stageCutPct,r.meets,x.name,x.retentateKmolH,x.permeateKmolH,
        x.retentateMolPct,x.permeateMolPct,x.recoveryPct].join(','));
    return out.join('\r\n')+'\r\n';
  }
  return {parse,sweep,csv};
})();
if(typeof module!=='undefined'&&module.exports){
  module.exports=MembraneSweep;
  if(require.main===module){
    try{
      const fs=require('node:fs'),[file,option,...extra]=process.argv.slice(2);
      if(!file||extra.length||option!==undefined&&option!=='--csv')throw Error('Usage: node sweep.js CASE.json [--csv]');
      const info=fs.statSync(file);
      if(!info.isFile()||info.size>64000)throw Error('Use a regular JSON file up to 64 kB.');
      const input=MembraneSweep.parse(new TextDecoder('utf8',{fatal:true}).decode(fs.readFileSync(file)));
      const report=MembraneSweep.sweep(input);
      process.stdout.write(option?MembraneSweep.csv(report):JSON.stringify(report,null,2)+'\n');
    }catch(e){console.error(e.message);process.exitCode=2}
  }
}
