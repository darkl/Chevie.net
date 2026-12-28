// Exact native proper-similitude catalogs from TsChevie (MIT, PROVENANCE.md).
// node eng/oracles/gso-classes.mjs /path/to/pinned/TsChevie /path/to/oracle-api.mjs
import assert from 'node:assert/strict';
import {execFileSync} from 'node:child_process';
import {writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';
import {polynomial, marked} from './pgsp-data.mjs';
const root=resolve(process.argv[2]), revision='ff1fd7664ddee8f224063f5743d8d02581f2f124';
assert.equal(execFileSync('git',['rev-parse','HEAD'],{cwd:root,encoding:'utf8'}).trim(),revision);
const a=await import(pathToFileURL(resolve(process.argv[3])));
const coefficients=(p,d=1n)=>Array.from({length:p.degree+1},(_,i)=>String(R(p.coefficient(i)).div(d)));
const R=x=>new a.Rational(...String(x).split('/').map(BigInt));
const fixedCount=(n,q)=>{
  n=BigInt(n)*2n; const denominator=BigInt(q)-1n;
  assert.equal(n%denominator,0n);
  return String(n/denominator);
};
const catalogs=[];
for(const rank of [2,3,4,5])for(const witt of [1,-1])for(const residue of [1,3]) {
  const group={kind:'orthogonal',group:'GSO',dimension:2*rank,
    form:witt===1?'split':'nonsplit',characteristic:0,qMod4:residue};
  const selector=a.ordinaryCharacterSelector(group), columns=selector.classes({limit:100000});
  assert.equal(columns.nextOffset,null);
  const source=new a.GOClassCatalog(a.rootdatum(witt===1?'so':'so-',2*rank),'GO',{determinantSign:1});
  const raw=[...a.similitudes(a.frame(group))];
  assert.equal(raw.length,columns.items.length);
  const fields=(residue===1?[5n,9n,25n,3n**100n]:[3n,7n,27n,3n**101n]).map(String);
  const entries=columns.items.map((c,index)=>{
    const native=raw[index], parameter=native.native.parameter.class, d=c.domain;
    assert.equal(native.label,c.label);
    const profile={kind:parameter.kind,primary:d.slots,scalarOrder:d.fullScalarOrder};
    if(parameter.kind==='square') {
      if(parameter.orthogonal.plusOne)profile.plusOne=parameter.orthogonal.plusOne;
      if(parameter.orthogonal.minusOne)profile.minusOne=parameter.orthogonal.minusOne;
      profile.orientation=parameter.orthogonal.orientation;
    } else if(parameter.exchanged)profile.returnLabel=parameter.exchanged.unipotentLabel;
    const info=source.classInfo(profile);
    const count=info.classMultiplicity.branches.find(b=>b.residue===residue).polynomial;
    const fixed=count.numerator.divExact(a.q.sub(1)).mul(2);
    const input=c.inputs.map(i=>({name:i.name,degree:i.element.field.degree}));
    const points=[];
    if(rank<=4&&d.slots.every(s=>s.degree<=2))for(const q of residue===1?[5,9]:[3,7,27]) {
      if(selector.multiplicity(c.id,String(q))==='0')continue;
      const forSearch={domain:{...d,scalarOrder:d.fullScalarOrder,selfDualFixed:info.selfDualFixed,selfDual:[]}};
      const point=marked(a,forSearch,{domain:{slots:[]}},q);
      if(!point)continue;
      point.eigenvalues.c=String(R(point.eigenvalues.mu).div(2));
      const eigenvalues=Object.fromEntries(Object.entries(point.eigenvalues).map(([k,v])=>[k,R(v)]));
      native.native.validate({fieldSize:BigInt(q),eigenvalues});
      points.push({fieldSize:String(q),eigenvalues:point.eigenvalues});
    }
    const size=coefficients(info.classSize,d.orientation==='unique'?1n:2n);
    return {id:c.id,label:c.label,name:info.name,profile:info.profile,orientation:d.orientation,
      scalarOrder:d.scalarOrder,fullScalarOrder:d.fullScalarOrder,selfDualFixed:info.selfDualFixed,
      semisimple:info.isSemisimple,marks:info.rationalMarks,representatives:d.representatives,
      input,multiplicity:polynomial(c.multiplicity),fixedMultiplicity:coefficients(fixed,count.denominator),
      capacities:c.capacities.map(p=>({...p,available:polynomial(p.available)})),
      centralizer:polynomial(c.centralizerOrder),classSize:size,
      counts:fields.map(q=>fixedCount(selector.multiplicity(c.id,q),q)),points};
  });
  console.log(rank,witt,residue,entries.length,entries.reduce((n,c)=>n+c.points.length,0));
  catalogs.push({rank,witt,residue,fields,order:coefficients(source.groupOrder.divExact(2)),
    entries,totals:fields.map((q,i)=>[q,...['square','nonsquare'].map(b=>String(entries.filter(e=>e.profile.kind===b).reduce((n,e)=>n+BigInt(e.counts[i]),0n)))])});
}
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/gso-classes.json',import.meta.url),
 JSON.stringify([{revision,catalogs}]).replaceAll('{"id":','\n{"id":')+'\n');
