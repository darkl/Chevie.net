// Odd-dimensional GO/GSO catalogs and values from TsChevie (MIT, PROVENANCE.md).
// node eng/oracles/go-odd.mjs /path/to/pinned/TsChevie [optional-api-bundle]
import assert from 'node:assert/strict';
import {execFileSync} from 'node:child_process';
import {writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';
import {polynomial} from './pgsp-data.mjs';
import {power} from './sp-character-data.mjs';
const root=resolve(process.argv[2]),revision='7664409cfb17da9f66d215f86ddab6884a4c3a76';
assert.equal(execFileSync('git',['rev-parse','HEAD'],{cwd:root,encoding:'utf8'}).trim(),revision);
const a=await import(pathToFileURL(resolve(process.argv[3]??resolve(root,'dist/index.js'))));
const R=(n,d=1)=>new a.Rational(BigInt(n),BigInt(d));
const mod=x=>R((x.numerator%x.denominator+x.denominator)%x.denominator,x.denominator);
function marks(slots,q) {
  const used=new Set(),result=[];
  for(const s of slots) {
    const m=BigInt(q)**BigInt(s.degree)-BigInt(s.sign);let found;
    for(let k=1n;k<m;k++) {
      const orbit=[];
      for(let j=0;j<s.degree;j++){
        const x=mod(R(k*BigInt(q)**BigInt(j),m));orbit.push(String(x),String(mod(x.neg())));
      }
      if(new Set(orbit).size!==2*s.degree||orbit.some(x=>used.has(x)))continue;
      for(const x of orbit)used.add(x);
      found=k;break;
    }
    if(found===undefined)return;
    result.push(found);
  }
  return result;
}
function formalPower(node) {
  if(node.kind==='frobenius'&&node.value.kind==='norm')return {...power(node.value),frobenius:node.power};
  if(node.kind==='power'&&node.value.kind==='frobenius'&&node.value.value.kind==='norm')
    return {...formalPower(node.value),exponent:node.exponent};
  return power(node);
}
function terms(value) {
  assert.equal(value.kind,'generic');
  return {nextOffset:value.terms.nextOffset,items:value.terms.items.map(t=>({
    coefficient:polynomial(t.coefficient),
    arguments:t.phase.arguments.map(x=>(x.kind==='product'?x.factors:[x]).map(formalPower)),
    powers:t.phase.powers.map(p=>{
      assert.equal(p.argument.kind,'eigenvalue');
      return {orbit:p.argument.name,exponent:polynomial(p.exponent)};
    })
  }))};
}
const catalogs=[],expressions=[],expressionIndex=new Map();
function intern(expression) {
  const key=JSON.stringify(expression);
  if(!expressionIndex.has(key)){expressionIndex.set(key,expressions.length);expressions.push(expression);}
  return expressionIndex.get(key);
}
for(const group of ['GO','GSO'])for(const residue of [1,3])for(const rank of [1,2,3,4]) {
  const picker=a.ordinaryCharacterSelector({kind:'orthogonal',group,dimension:2*rank+1,form:'split',characteristic:0,qMod4:residue});
  const rows=picker.characters({limit:10000}),columns=picker.classes({limit:10000});
  assert.equal(rows.nextOffset,null);assert.equal(columns.nextOffset,null);
  const fields=(residue===1?[5n,9n,25n,3n**100n]:[3n,7n,27n,3n**101n]).map(String);
  const encode=f=>({id:f.id,label:f.label,marks:f.marks,
    inputs:f.inputs.map(i=>({name:i.name,...(i.kind==='residue'?{modulus:polynomial(i.modulus)}:{fieldDegree:i.element.field.degree})})),
    multiplicity:polynomial(f.multiplicity),capacities:f.capacities.map(c=>({...c,available:polynomial(c.available)})),
    counts:fields.map(q=>picker.multiplicity(f.id,q))});
  const identity=columns.items.find(c=>!c.domain.slots.length&&c.marks[0].rank===rank&&
    c.marks[0].label===(rank===1?'11':'1'.repeat(2*rank+1)));
  assert.ok(identity);
  const r=rows.items.map(f=>({...encode(f),degree:polynomial(picker.expression({characterId:f.id,classId:identity.id},{limit:1}).degree)}));
  const c=columns.items.map(f=>({...encode(f),centralizer:polynomial(f.centralizerOrder)}));
  const pairs=new Map(),add=(r,c)=>{assert.ok(r>=0&&c>=0);pairs.set(r+'/'+c,[r,c]);};
  if(rank<=2)for(let i=0;i<r.length;i++)for(let j=0;j<c.length;j++)add(i,j);
  else {
    for(let i=0;i<16;i++)add(Math.floor(i*(r.length-1)/15),Math.floor(i*(c.length-1)/15));
    const mixed=rows.items.findIndex(f=>f.marks[0].positive[0].join()==='0,1,2'&&
      f.marks[0].positive[1].length===0&&f.domain.slots.length===1&&f.domain.slots[0].degree===1);
    for(const [j,col]of columns.items.entries())
      if((col.marks[0].rank===2||col.marks[1]?.rank===2)&&col.domain.slots.length)add(mixed,j);
  }
  const output=[];
  for(const [ri,ci]of pairs.values()) {
    const selection={characterId:rows.items[ri].id,classId:columns.items[ci].id};
    const full=picker.expression(selection,{limit:100000}),decoded=terms(full.value);
    assert.equal(decoded.nextOffset,null);
    const pages=[...new Set([0,1,decoded.items.length,decoded.items.length+2])].map(offset=>({
      offset,limit:1,...terms(picker.expression(selection,{offset,limit:1}).value)}));
    const points=[];
    for(const q of residue===1?[5,9]:[3,7]) {
      if([...rows.items[ri].domain.slots,...columns.items[ci].domain.slots].some(s=>s.degree>2))continue;
      if([rows.items[ri],columns.items[ci]].some(f=>picker.multiplicity(f.id,String(q))==='0'))continue;
      const ks=marks(rows.items[ri].domain.slots,q),xs=marks(columns.items[ci].domain.slots,q);
      if(!ks||!xs)continue;
      const eigenvalues=Object.fromEntries(xs.map((k,i)=>['x'+(i+1),
        String(R(k,BigInt(q)**BigInt(columns.items[ci].domain.slots[i].degree)-BigInt(columns.items[ci].domain.slots[i].sign)))]));
      const gcd=(x,y)=>y===0n?x:gcd(y,x%y);
      let conductor=BigInt(q-1);
      for(const x of Object.values(eigenvalues)){const d=new a.Rational(...x.split('/').map(BigInt)).denominator;conductor=conductor/gcd(conductor,d)*d;}
      if(conductor>128n)continue;
      for(const scalar of [0,1]) {
        const point={fieldSize:String(q),character:[...ks.map(String),'1'],
          eigenvalues:{...eigenvalues,c:scalar===0?'0':String(R(1,q-1))}};
        const value=picker.specialize(selection,point);
        assert.equal(value.radicand,'1');assert.deepEqual(value.b.coefficients,['0']);
        points.push({...point,value:value.a});
      }
    }
    output.push({...selection,expression:intern({degree:polynomial(full.degree),terms:decoded.items,pages,points})});
  }
  catalogs.push({group,residue,rank,fields,rows:r,columns:c,pairs:output,
    totals:fields.map((q,i)=>[q,String(r.reduce((n,x)=>n+BigInt(x.counts[i]),0n)),String(c.reduce((n,x)=>n+BigInt(x.counts[i]),0n))])});
  console.log(group,residue,rank,r.length,c.length,output.length);
}
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/go-odd.json',import.meta.url),
  JSON.stringify([{revision,catalogs,expressions}]).replaceAll('{"id":','\n{"id":').replaceAll('{"characterId":','\n{"characterId":')+'\n');
