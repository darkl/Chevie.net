// Exact PSp/PGSp characteristic-two catalogs and values (TsChevie MIT, PROVENANCE.md).
// node eng/oracles/symplectic-characteristic-two-quotients.mjs /path/to/pinned/TsChevie [optional-api-bundle]
import assert from 'node:assert/strict';
import {execFileSync} from 'node:child_process';
import {readFileSync,writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';
import {polynomial} from './pgsp-data.mjs';
const revision='6d3df4df1cd40eef374df9e6bed78001a53e66ed';
const root=resolve(process.argv[2]);
assert.equal(execFileSync('git',['rev-parse','HEAD'],{cwd:root,encoding:'utf8'}).trim(),revision);
const a=await import(pathToFileURL(resolve(process.argv[3]??resolve(root,'dist/index.js'))));
const seed=JSON.parse(readFileSync(new URL('../../tests/Chevie.Tests/Fixtures/gsp-characteristic-two.json',import.meta.url)))[0];
assert.equal(seed.revision,revision);
const R=x=>new a.Rational(...x.split('/').map(BigInt));
const mod=x=>new a.Rational((x.numerator%x.denominator+x.denominator)%x.denominator,x.denominator);
function terms(value) {
  assert.equal(value.kind,'generic');
  return {nextOffset:value.terms.nextOffset,items:value.terms.items.map(t=>{
    assert.deepEqual(t.phase.powers,[]);assert.equal(t.phase.multiplier,undefined);
    return {coefficient:polynomial(t.coefficient),arguments:t.phase.arguments};
  })};
}
const catalogs=[];
for(const kind of ['psp','pgsp'])for(const base of seed.catalogs) {
  const {rank,fields}=base;
  const s=a.ordinaryCharacterSelector({kind,rank,characteristic:2});
  const rows=s.characters({limit:10000}),cols=s.classes({limit:10000});
  assert.equal(rows.nextOffset,null);assert.equal(cols.nextOffset,null);
  assert.equal(rows.items.length,base.rows.length);assert.equal(cols.items.length,base.columns.length);
  const native=kind==='pgsp'?[...a.projectiveSymplecticClassTypes(a.rootdatum('psp',2*rank),{characteristic:2,scope:'all'}).classTypes]:[];
  const entry=f=>({id:f.id,label:f.label,marks:f.marks,domain:f.domain,
    inputs:f.inputs.map(i=>({name:i.name,...(i.kind==='residue'?{modulus:polynomial(i.modulus)}:{fieldDegree:i.element.field.degree})})),
    capacities:f.capacities.map(c=>({...c,available:polynomial(c.available)})),
    multiplicity:polynomial(f.multiplicity),counts:fields.map(q=>s.multiplicity(f.id,q))});
  const r=rows.items.map((f,i)=>({...entry(f),degree:base.rows[i].degree}));
  const c=cols.items.map((f,i)=>({...entry(f),centralizer:polynomial(f.centralizerOrder),
    name:kind==='pgsp'?native[i].name:base.columns[i].name}));
  const pairs=[];
  for(const sample of base.pairs) {
    const ri=base.rows.findIndex(r=>r.id===sample.characterId),ci=base.columns.findIndex(c=>c.id===sample.classId);
    const selection={characterId:rows.items[ri].id,classId:cols.items[ci].id};
    const full=s.expression(selection,{limit:100000}),decoded=terms(full.value);
    assert.equal(decoded.nextOffset,null);
    const pages=[...new Set([0,1,decoded.items.length,decoded.items.length+2])].map(offset=>({
      offset,limit:1,...terms(s.expression(selection,{offset,limit:1}).value)}));
    const points=[],seen=new Set();
    for(const p of sample.points) {
      const q=BigInt(p.fieldSize),root=mod(R(p.eigenvalues.mu).mul(q/2n));
      const normalized=Object.fromEntries(Object.entries(p.eigenvalues).filter(([k])=>k!=='mu')
        .map(([k,v])=>[k,String(mod(R(v).sub(root)))]));
      const character=p.character.slice(0,-1);
      const lifts=kind==='psp'?[normalized]:[p.eigenvalues,{mu:'0',...normalized}];
      for(const eigenvalues of lifts) {
        const point={fieldSize:p.fieldSize,character,eigenvalues};
        const key=JSON.stringify(point);if(seen.has(key))continue;seen.add(key);
        const value=s.specialize(selection,point);
        assert.equal(value.radicand,'1');assert.deepEqual(value.b.coefficients,['0']);
        points.push({...point,value:value.a});
      }
    }
    pairs.push({...selection,degree:polynomial(full.degree),terms:decoded.items,pages,points});
  }
  catalogs.push({kind,rank,fields,rows:r,columns:c,pairs,totals:fields.map((q,i)=>[
    q,String(r.reduce((n,x)=>n+BigInt(x.counts[i]),0n)),String(c.reduce((n,x)=>n+BigInt(x.counts[i]),0n))])});
  console.log(kind,rank,r.length,c.length,pairs.length);
}
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/symplectic-characteristic-two-quotients.json',import.meta.url),
  JSON.stringify([{revision,catalogs}]).replaceAll('{"id":','\n{"id":').replaceAll('{"characterId":','\n{"characterId":')+'\n');
