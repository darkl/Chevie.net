// Exact fixed-multiplier GO catalogs from TsChevie (MIT, PROVENANCE.md).
// node eng/oracles/go-classes.mjs /path/to/pinned/TsChevie [optional-api-bundle]
import assert from 'node:assert/strict';
import {execFileSync} from 'node:child_process';
import {writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';
import {polynomial,marked} from './pgsp-data.mjs';
const root=resolve(process.argv[2]),revision='8848596b37af839c6717847dd3969cdbbea87f59';
assert.equal(execFileSync('git',['rev-parse','HEAD'],{cwd:root,encoding:'utf8'}).trim(),revision);
const moduleAt=name=>import(pathToFileURL(resolve(root,'dist/'+name+'.js')));
const a=process.argv[3]?await import(pathToFileURL(resolve(process.argv[3]))):{
  ...await moduleAt('index'),
  similitudes:(await moduleAt('unipotent/class-functions/selection/orthogonal/Similitudes')).similitudes,
  frame:(await moduleAt('unipotent/class-functions/selection/orthogonal/Frame')).frame,
  groupKey:(await moduleAt('unipotent/class-functions/selection/Field')).groupKey
};
const R=x=>new a.Rational(...String(x).split('/').map(BigInt));
const coefficients=(p,d=1n)=>Array.from({length:p.degree+1},(_,i)=>String(R(p.coefficient(i)).div(d)));
const catalogs=[];
for(const rank of [1,2,3,4,5])for(const witt of [1,-1])for(const residue of [1,3]) {
  const group={kind:'orthogonal',group:'GO',dimension:2*rank,form:witt===1?'split':'nonsplit',characteristic:0,qMod4:residue};
  const datum=rank===1?a.rootdatum(witt===1?'gl':'u',1):a.rootdatum(witt===1?'so':'so-',2*rank);
  // The plane catalog is valid, while the common orthogonal selector starts in dimension three.
  const frame=rank===1?{group,vector:datum,rank,witt,full:true,scalar:true,image:false}:a.frame(group);
  const raw=[...a.similitudes(frame)];
  const columns=rank===1?undefined:a.ordinaryCharacterSelector(group).classes({limit:100000});
  if(columns){assert.equal(columns.nextOffset,null);assert.equal(columns.items.length,raw.length);}
  const source=new a.GOClassCatalog(datum,'GO');
  const infos=[...source.classTypes],byName=new Map(infos.map(c=>[c.name,c]));
  const fields=(residue===1?[5n,9n,25n,3n**100n]:[3n,7n,27n,3n**101n]).map(String);
  const entries=raw.map((native,index)=>{
    const d=native.domain,p=native.native.parameter;
    const chart=p.kind==='connected'?p.class:p;
    const profile={kind:chart.kind,primary:d.slots,scalarOrder:d.fullScalarOrder};
    if(chart.kind==='square') {
      for(const key of ['plusOne','minusOne','orientation'])if(chart.orthogonal[key]!==undefined)profile[key]=chart.orthogonal[key];
    } else if(chart.kind==='square-outer') {
      for(const key of ['plusOne','minusOne','minusDiscriminant'])profile[key]=chart.orthogonal[key];
    } else if(chart.exchanged)profile.returnLabel=chart.exchanged.unipotentLabel;
    const info=source.classInfo(profile);
    assert.ok(byName.has(info.name));
    const count=info.classMultiplicity.branches.find(b=>b.residue===residue).polynomial;
    const fixed=count.numerator.divExact(a.q.sub(1)).mul(2);
    const fixedCount=q=>String(count.evaluate(BigInt(q)).mul(2).div(BigInt(q)-1n).toBigInt());
    const points=[];
    if(rank<=4&&d.slots.every(s=>s.degree<=2))for(const q of residue===1?[5,9]:[3,7,27]) {
      if(count.evaluate(q).toBigInt()===0n)continue;
      const point=marked(a,{domain:{...d,selfDual:[],selfDualFixed:info.selfDualFixed,scalarOrder:d.fullScalarOrder}},{domain:{slots:[]}},q);
      if(!point)continue;
      point.eigenvalues.c=String(R(point.eigenvalues.mu).div(2));
      native.native.validate({fieldSize:BigInt(q),eigenvalues:Object.fromEntries(Object.entries(point.eigenvalues).map(([k,v])=>[k,R(v)]))});
      points.push({fieldSize:String(q),eigenvalues:point.eigenvalues});
    }
    const id=columns?.items[index].id??a.groupKey(group)+'/class/'+index+'/'+encodeURIComponent(JSON.stringify([native.series,native.label]));
    if(columns)assert.equal(native.label,columns.items[index].label);
    return {id,label:native.label,name:info.name,profile:info.profile,
      component:info.determinantSign,branch:info.multiplierSquareClass,semisimple:info.isSemisimple,
      selfDualFixed:info.selfDualFixed,marks:info.rationalMarks.map(m=>m.kind==='square-outer'?
        {...m,positiveDiscriminant:d.plusOne.discriminantSign*m.minusDiscriminant}:m),representatives:d.representatives,
      orientation:d.orientation,fused:d.fused??false,
      input:native.inputs.map(i=>({name:i.name,degree:i.element.field.degree})),
      multiplicity:polynomial(native.multiplicity),fixedMultiplicity:coefficients(fixed,count.denominator),
      scalarFiber:coefficients(info.scalarFiber),centralizer:coefficients(info.centralizerOrderPolynomial),
      classSize:coefficients(info.classSize),capacities:native.capacities.map(p=>({...p,available:polynomial(p.available)})),
      counts:fields.map(fixedCount),points};
  });
  const totals=[];
  for(const branch of ['square','nonsquare'])for(const component of [1,-1]) {
    const selected=entries.filter(c=>c.branch===branch&&c.component===component);
    totals.push({branch,component,counts:fields.map((q,i)=>String(selected.reduce((n,c)=>n+BigInt(c.counts[i]),0n)))});
  }
  console.log(rank,witt,residue,entries.length,entries.reduce((n,c)=>n+c.points.length,0));
  catalogs.push({rank,witt,residue,fields,order:coefficients(source.groupOrder),entries,totals});
}
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/go-classes.json',import.meta.url),
 JSON.stringify([{revision,catalogs}]).replaceAll('{"id":','\n{"id":')+'\n');
