// Native odd-field GSO character metadata from TsChevie (MIT, PROVENANCE.md).
// node eng/oracles/gso-characters.mjs /path/to/pinned/TsChevie [optional-api-bundle]
import assert from 'node:assert/strict';
import {execFileSync} from 'node:child_process';
import {writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';
import {polynomial} from './pgsp-data.mjs';
const root=resolve(process.argv[2]),revision='481a276ce56b57e3a4de186a38fd93a02d811649';
assert.equal(execFileSync('git',['rev-parse','HEAD'],{cwd:root,encoding:'utf8'}).trim(),revision);
const moduleAt=name=>import(pathToFileURL(resolve(root,'dist/'+name+'.js')));
const a=process.argv[3]?await import(pathToFileURL(resolve(process.argv[3]))):{
  ...await moduleAt('index'),
  orthogonalRows:(await moduleAt('unipotent/class-functions/selection/orthogonal/Characters')).rows,
  frame:(await moduleAt('unipotent/class-functions/selection/orthogonal/Frame')).frame,
  gsoCharacterData:(await moduleAt('unipotent/class-functions/irreducible/gso/GSOCharacterData')).gsoCharacterData,
  orthogonalCharacterDegree:(await moduleAt('unipotent/class-functions/irreducible/orthogonal/OrthogonalCharacterDomain')).orthogonalCharacterDegree,
  characterExponents:(await moduleAt('unipotent/class-functions/irreducible/even-symplectic/EvenCharacterSpecialization')).characterExponents,
  orthogonalFieldSize:(await moduleAt('unipotent/class-functions/catalogs/orthogonal/RegularOrthogonalClasses')).orthogonalFieldSize
};
const coefficients=p=>Array.from({length:Math.max(1,p.degree+1)},(_,i)=>String(p.coefficient(i)));
const R=(n,d=1n)=>new a.Rational(BigInt(n),BigInt(d));
const mod=x=>R((x.numerator%x.denominator+x.denominator)%x.denominator,x.denominator);
function starts(slots,q) {
  const used=new Set(),digits=[];
  for(const s of slots) {
    const m=q**BigInt(s.degree)-BigInt(s.sign);let found;
    for(let k=1n;k<m&&k<128n;k++) {
      const orbit=[];
      for(let j=0;j<s.degree;j++) {
        const x=mod(R(k*q**BigInt(j),m));orbit.push(String(x),String(mod(x.neg())));
      }
      if(new Set(orbit).size!==2*s.degree||orbit.some(x=>used.has(x)))continue;
      found=k;for(const x of orbit)used.add(x);break;
    }
    if(found===undefined)return;
    digits.push(found);
  }
  return digits;
}
const catalogs=[];
for(const rank of [2,3,4,5])for(const witt of [1,-1])for(const residue of [1,3]) {
  const group={kind:'orthogonal',group:'GSO',dimension:2*rank,form:witt===1?'split':'nonsplit',
    characteristic:0,qMod4:residue};
  const selector=a.ordinaryCharacterSelector(group),rows=selector.characters({limit:100000}),
    columns=selector.classes({limit:100000});
  assert.equal(rows.nextOffset,null);assert.equal(columns.nextOffset,null);
  const raw=[...a.orthogonalRows(a.frame(group))];assert.equal(raw.length,rows.items.length);
  const fields=(residue===1?[5n,9n,25n,3n**100n]:[3n,7n,27n,3n**101n,2n**61n-1n]).map(String);
  const entries=rows.items.map((r,index)=>{
    const native=raw[index];assert.equal(native.label,r.label);
    const connected=native.native.connected;assert.ok(connected);
    const datum=a.rootdatum(witt===1?'so':'so-',2*rank),data=a.gsoCharacterData(datum,connected);
    assert.equal(data.graphAction,r.domain.graphAction);
    const points=[];
    const sizes=residue===1?[5n,9n]:[3n,7n,27n];
    if(index<16)sizes.push(residue===1?3n**100n:3n**101n);
    for(const q of sizes) {
      if(selector.multiplicity(r.id,String(q))==='0')continue;
      const free=starts(r.domain.slots,q);if(free===undefined)continue;
      const marked=[...free,0n],shifted=marked.slice();
      const unitary=r.domain.slots.findIndex(s=>s.sign===-1);
      if(unitary>=0)shifted[unitary]+=q**BigInt(r.domain.slots[unitary].degree)+1n;
      else if(shifted.length>1)shifted[0]-=q**BigInt(r.domain.slots[0].degree)-1n;
      shifted[shifted.length-1]=-1n;
      a.orthogonalFieldSize(q);
      for(const digits of [marked,shifted]) {
        const accepted=a.characterExponents({
          character:data.character.orthogonal,characterConditions:data.conditions,characterCoordinates:data.coordinates
        },q,{character:digits});
        assert.deepEqual(accepted,digits);
        points.push({fieldSize:String(q),exponents:accepted.map(String),degree:String(data.degree.evaluate(q))});
      }
    }
    const d=r.domain;
    return {id:r.id,label:r.label,slots:d.slots,positive:d.positive,negative:d.negative,
      positiveSymbol:r.marks[0].positive,negativeSymbol:r.marks[0].negative,
      spinor:d.spinorTwist,orientation:d.orientation,constituent:d.constituent,
      extension:String(d.connectedExtension),graphAction:d.graphAction,
      degree:polynomial(r.degree),orthogonalDegree:coefficients(a.orthogonalCharacterDegree(
        connected.orthogonal,{rank,form:group.form,even:true})),
      multiplicity:polynomial(r.multiplicity),inputs:r.inputs.map(i=>({name:i.name,modulus:polynomial(i.modulus)})),
      coordinates:data.coordinates.map(c=>({...c,modulus:coefficients(c.modulus)})),conditions:data.conditions,
      capacities:r.capacities.map(c=>({...c,available:polynomial(c.available)})),
      counts:fields.map(q=>selector.multiplicity(r.id,q)),points};
  });
  const chosen=[...new Set([0,1,2,Math.floor(columns.items.length/2),columns.items.length-2,columns.items.length-1])];
  console.log(rank,witt,residue,entries.length,entries.reduce((n,r)=>n+r.points.length,0));
  catalogs.push({rank,witt,residue,fields,entries,classCount:columns.items.length,
    columns:chosen.map(i=>({index:i,id:columns.items[i].id,label:columns.items[i].label,
      multiplicity:polynomial(columns.items[i].multiplicity),counts:fields.map(q=>selector.multiplicity(columns.items[i].id,q))})),
    totals:fields.map((q,i)=>[q,String(entries.reduce((n,r)=>n+BigInt(r.counts[i]),0n)),
      String(columns.items.reduce((n,c)=>n+BigInt(selector.multiplicity(c.id,q)),0n))])});
}
// Share identical source payloads across quadratic lifts; every query above is retained.
const rows=[],payloads=new Map();
for(const c of catalogs)c.entries=c.entries.map(({id,label,extension,...payload})=>{
  const key=JSON.stringify(payload);
  if(!payloads.has(key)){payloads.set(key,rows.length);rows.push(payload);}
  return {id,label,extension,data:payloads.get(key)};
});
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/gso-characters.json',import.meta.url),
 JSON.stringify([{revision,catalogs,rows}]).replaceAll('{"id":','\n{"id":').replaceAll('{"slots":','\n{"slots":')+'\n');
