// Characteristic-two GSp catalogs and values from TsChevie (MIT, PROVENANCE.md).
// node eng/oracles/gsp-characteristic-two.mjs /path/to/pinned/TsChevie [optional-api-bundle]
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { polynomial } from './pgsp-data.mjs';
import { coefficients } from './gl-character-data.mjs';
const root = resolve(process.argv[2]);
const revision = '6d3df4df1cd40eef374df9e6bed78001a53e66ed';
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd: root, encoding: 'utf8' }).trim(), revision);
const a = await import(pathToFileURL(resolve(process.argv[3] ?? resolve(root, 'dist/index.js'))));
const R=(n,d=1)=>new a.Rational(BigInt(n),BigInt(d));
const mod=x=>R((x.numerator%x.denominator+x.denominator)%x.denominator,x.denominator);
const fields=['2','4','8','16',String(2n**100n)];
function decode(value) {
  assert.equal(value.kind,'generic');
  return { nextOffset:value.terms.nextOffset, items:value.terms.items.map(t=>{
    assert.deepEqual(t.phase.powers,[]);
    assert.equal(t.phase.multiplier,undefined);
    return { coefficient:polynomial(t.coefficient), arguments:t.phase.arguments };
  })};
}
function point(row,column,q) {
  const choose=slots=>{
    const used=new Set(), result=[];
    for(const s of slots) {
      const m=BigInt(q)**BigInt(s.degree)-BigInt(s.sign);
      let found;
      for(let k=1n;k<m;k++) {
        const orbit=[];
        for(let j=0;j<s.degree;j++) {
          const x=mod(R(k*BigInt(q)**BigInt(j),m));
          orbit.push(String(x),String(mod(x.neg())));
        }
        if(new Set(orbit).size!==2*s.degree||orbit.some(x=>used.has(x))) continue;
        for(const x of orbit) used.add(x);
        found=k;break;
      }
      if(found===undefined)return;
      result.push(found);
    }
    return result;
  };
  const digits=choose(row.domain.slots), marks=choose(column.domain.slots);
  if(!digits||!marks)return;
  const mu=R(q===2?0:1,q-1), root=mod(mu.mul(q/2));
  const values={mu:String(mu)};
  for(const [i,s] of column.domain.slots.entries())
    values['x'+(i+1)]=String(mod(R(marks[i],BigInt(q)**BigInt(s.degree)-BigInt(s.sign)).add(root)));
  let conductor=1n;
  const gcd=(x,y)=>y===0n?x:gcd(y,x%y);
  for(const x of Object.values(values)) {
    const d=new a.Rational(...x.split('/').map(BigInt)).denominator;
    conductor=conductor/gcd(conductor,d)*d;
  }
  if(conductor>128n)return;
  return {fieldSize:String(q),eigenvalues:values,character:digits.map(String)};
}
const catalogs=[];
for(const rank of [1,2,3,4]) {
  const picker=a.ordinaryCharacterSelector({kind:'gsp',rank,characteristic:2});
  const rows=picker.characters({limit:10000}), columns=picker.classes({limit:10000});
  assert.equal(rows.nextOffset,null);assert.equal(columns.nextOffset,null);
  const catalog=a.symplecticClassTypes(a.rootdatum('csp',2*rank),{characteristic:2});
  const native=[...catalog.classTypes];
  const identity=columns.items.find(c=>!c.domain.slots.length&&c.domain.selfDual[0].unipotentLabel==='1'.repeat(2*rank));
  const entry=f=>({id:f.id,label:f.label,domain:f.domain,marks:f.marks,
    inputs:f.inputs.map(i=>({name:i.name,...(i.kind==='residue'?{modulus:polynomial(i.modulus)}:{fieldDegree:i.element.field.degree})})),
    multiplicity:polynomial(f.multiplicity),
    capacities:f.capacities.map(c=>({...c,available:polynomial(c.available)})),
    counts:fields.map(q=>picker.multiplicity(f.id,q))});
  const r=rows.items.map(f=>({...entry(f),degree:polynomial(picker.expression({characterId:f.id,classId:identity.id},{limit:1}).degree)}));
  const c=columns.items.map((f,i)=>({...entry(f),centralizer:polynomial(f.centralizerOrder),
    fixedMultiplicity:coefficients(native[i].classMultiplicity),name:native[i].name}));
  const indices=new Map(),add=(r,c)=>{assert.ok(r>=0&&c>=0);indices.set(r+'/'+c,[r,c]);};
  if(rank<=2) for(let r=0;r<rows.items.length;r++)for(let c=0;c<columns.items.length;c++)add(r,c);
  else {
    for(let j=0;j<18;j++) add(Math.floor(j*(r.length-1)/17),Math.floor(j*(c.length-1)/17));
    const nonuniform=rows.items.findIndex(r=>r.marks[0].positive[0].join()==='0,1,2'&&
      !r.marks[0].positive[1].length&&r.domain.slots.length===1&&r.domain.slots[0].degree===1&&
      r.domain.slots[0].sign===(rank===3?-1:1)&&r.domain.slots[0].partition.join()===(rank===3?'1':'2'));
    for(const [j,col]of columns.items.entries())if(col.domain.selfDual[0]?.rank===2&&col.domain.slots.length)
      add(nonuniform,j);
  }
  const pairs=[];
  for(const [ri,ci]of indices.values()) {
    const row=rows.items[ri],column=columns.items[ci],selection={characterId:row.id,classId:column.id};
    const full=picker.expression(selection,{limit:100000}),decoded=decode(full.value);
    assert.equal(decoded.nextOffset,null);
    const pages=[...new Set([0,1,decoded.items.length,decoded.items.length+2])].map(offset=>({
      offset,limit:1,...decode(picker.expression(selection,{offset,limit:1}).value)}));
    const points=[];
    for(const q of [2,4,8]) {
      if(q>4&&[...row.domain.slots,...column.domain.slots].some(s=>s.degree>2))continue;
      if([row,column].some(f=>picker.multiplicity(f.id,String(q))==='0'))continue;
      const marked=point(row,column,q);if(!marked)continue;
      for(const omega of q===2?[0]:[0,1]) {
        const p={...marked,character:[...marked.character,String(omega)]};
        const value=picker.specialize(selection,p);
        assert.equal(value.radicand,'1');assert.deepEqual(value.b.coefficients,['0']);
        points.push({...p,value:value.a});
      }
    }
    pairs.push({...selection,degree:polynomial(full.degree),terms:decoded.items,pages,points});
  }
  catalogs.push({rank,fields,rows:r,columns:c,pairs,
    totals:fields.map((q,i)=>[q,String(r.reduce((s,f)=>s+BigInt(f.counts[i]),0n)),String(c.reduce((s,f)=>s+BigInt(f.counts[i]),0n))])});
  console.log('GSp characteristic two',rank,r.length,c.length,pairs.length);
}
const custom=[];
for(const name of ['mu','x1','rho',null]) {
  const multiplier=name===null?a.symbolicConstant(1):a.symbolicElement(name,{fieldDegree:1});
  const catalog=a.symplecticClassTypes(a.rootdatum('csp',8),{characteristic:2,multiplier});
  const info=catalog.classInfo({primary:[{degree:2,sign:-1,partition:[1]}],
    selfDual:[{root:'unique',rank:2,unipotentLabel:'4(2)'}]});
  custom.push({multiplier:name,name:info.name,multiplicity:coefficients(info.classMultiplicity),
    eigenvalues:info.parameter.cycles.map(c=>c.element.expression.name),
    tracePairs:info.traceOrbits.map(t=>t.terms)});
}
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/gsp-characteristic-two.json',import.meta.url),
  JSON.stringify([{revision,catalogs,custom}]).replaceAll('{"id":','\n{"id":').replaceAll('{"characterId":','\n{"characterId":')+'\n');
