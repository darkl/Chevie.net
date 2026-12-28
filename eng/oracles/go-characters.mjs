// Exact GO ordinary Clifford catalogs from TsChevie (MIT, PROVENANCE.md).
// node eng/oracles/go-characters.mjs /path/to/pinned/TsChevie [optional-api-bundle]
import assert from 'node:assert/strict';
import {execFileSync} from 'node:child_process';
import {writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';
import {polynomial} from './pgsp-data.mjs';
import {reciprocalStarts} from './similitude-character-data.mjs';
const root=resolve(process.argv[2]),revision='63ea83a9ef4ee32df34d10d5e8aa252e7d74962f';
assert.equal(execFileSync('git',['rev-parse','HEAD'],{cwd:root,encoding:'utf8'}).trim(),revision);
const moduleAt=name=>import(pathToFileURL(resolve(root,'dist/'+name+'.js')));
const a=process.argv[3]?await import(pathToFileURL(resolve(process.argv[3]))):{
  ...await moduleAt('index'),
  orthogonalRows:(await moduleAt('unipotent/class-functions/selection/orthogonal/Characters')).rows,
  frame:(await moduleAt('unipotent/class-functions/selection/orthogonal/Frame')).frame,
  gsoCharacterData:(await moduleAt('unipotent/class-functions/irreducible/gso/GSOCharacterData')).gsoCharacterData,
  characterExponents:(await moduleAt('unipotent/class-functions/irreducible/even-symplectic/EvenCharacterSpecialization')).characterExponents,
  orthogonalFieldSize:(await moduleAt('unipotent/class-functions/catalogs/orthogonal/RegularOrthogonalClasses')).orthogonalFieldSize
};
const coefficients=p=>Array.from({length:Math.max(1,p.degree+1)},(_,i)=>String(p.coefficient(i)));
const signature=d=>JSON.stringify([d.slots,d.positive??null,d.negative??null,d.spinorTwist,d.orientation??null,d.constituent??null,d.connectedExtension]);
const catalogs=[],rows=[],pool=new Map();
function intern(payload){const key=JSON.stringify(payload);if(!pool.has(key)){pool.set(key,rows.length);rows.push(payload);}return pool.get(key);}
for(const rank of [2,3,4,5])for(const witt of [1,-1])for(const residue of [1,3]) {
  const group={kind:'orthogonal',group:'GO',dimension:2*rank,form:witt===1?'split':'nonsplit',characteristic:0,qMod4:residue};
  const picker=a.ordinaryCharacterSelector(group),selected=picker.characters({limit:100000}),columns=picker.classes({limit:100000});
  const gso=a.ordinaryCharacterSelector({...group,group:'GSO'}).characters({limit:100000});
  assert.equal(selected.nextOffset,null);assert.equal(columns.nextOffset,null);assert.equal(gso.nextOffset,null);
  const connected=new Map(gso.items.map(r=>[signature(r.domain),r]));
  assert.equal(connected.size,gso.items.length);
  const raw=[...a.orthogonalRows(a.frame(group))];assert.equal(raw.length,selected.items.length);
  const datum=a.rootdatum(witt===1?'so':'so-',2*rank);
  const fields=(residue===1?[5n,9n,25n,3n**100n]:[3n,7n,27n,3n**101n,2n**61n-1n]).map(String);
  const entries=selected.items.map((r,index)=>{
    const native=raw[index];assert.equal(r.label,native.label);
    const d=r.domain,data=a.gsoCharacterData(datum,native.native.connected);
    const restriction=[connected.get(signature(d))];assert.ok(restriction[0]);
    if(d.graphAction==='orientation')restriction.push(connected.get(signature({...d,orientation:'odd'})));
    else if(d.graphAction==='multiplier')restriction.push(connected.get(signature({...d,connectedExtension:-1})));
    assert.ok(restriction.every(Boolean));
    const points=[];
    const sizes=residue===1?[5n,9n]:[3n,7n,27n];
    if(index<16)sizes.push(residue===1?3n**100n:3n**101n);
    for(const q of sizes) {
      if(picker.multiplicity(r.id,String(q))==='0')continue;
      const free=reciprocalStarts(a,d.slots,q);if(free===undefined)continue;
      const original=[...free,0n],shifted=original.slice();
      const unitary=d.slots.findIndex(s=>s.sign===-1);
      if(unitary>=0)shifted[unitary]+=q**BigInt(d.slots[unitary].degree)+1n;
      else if(shifted.length>1)shifted[0]-=q**BigInt(d.slots[0].degree)-1n;
      shifted[shifted.length-1]=-1n;
      a.orthogonalFieldSize(q);
      for(const digits of [original,shifted]) {
        const accepted=a.characterExponents({character:data.character.orthogonal,
          characterConditions:data.conditions,characterCoordinates:data.coordinates},q,{character:digits});
        assert.deepEqual(accepted,digits);
        points.push({fieldSize:String(q),exponents:accepted.map(String)});
      }
    }
    const payload={restriction:restriction.map(r=>r.id),slots:d.slots,positive:d.positive,negative:d.negative,
      positiveSymbol:r.marks[0].positive,negativeSymbol:r.marks[0].negative,
      spinor:d.spinorTwist,orientation:d.orientation,constituent:d.constituent,
      connectedExtension:String(d.connectedExtension),graphAction:d.graphAction,
      degree:polynomial(r.degree),multiplicity:polynomial(r.multiplicity),
      inputs:r.inputs.map(i=>({name:i.name,modulus:polynomial(i.modulus)})),
      coordinates:data.coordinates.map(c=>({...c,modulus:coefficients(c.modulus)})),conditions:data.conditions,
      capacities:r.capacities.map(c=>({...c,available:polynomial(c.available)})),
      counts:fields.map(q=>picker.multiplicity(r.id,q)),points};
    return {id:r.id,label:r.label,extension:String(d.extension),data:intern(payload)};
  });
  const chosen=[...new Set([0,1,2,Math.floor(columns.items.length/2),columns.items.length-2,columns.items.length-1])];
  console.log(rank,witt,residue,entries.length,entries.reduce((sum,r)=>sum+rows[r.data].points.length,0));
  catalogs.push({rank,witt,residue,fields,entries,classCount:columns.items.length,
    columns:chosen.map(i=>({index:i,id:columns.items[i].id,label:columns.items[i].label,
      multiplicity:polynomial(columns.items[i].multiplicity),counts:fields.map(q=>picker.multiplicity(columns.items[i].id,q))})),
    totals:fields.map((q,i)=>[q,String(entries.reduce((sum,r)=>sum+BigInt(rows[r.data].counts[i]),0n)),
      String(columns.items.reduce((sum,c)=>sum+BigInt(picker.multiplicity(c.id,q)),0n))])});
}
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/go-characters.json',import.meta.url),
 JSON.stringify([{revision,catalogs,rows}]).replaceAll('{"id":','\n{"id":').replaceAll('{"restriction":','\n{"restriction":')+'\n');
