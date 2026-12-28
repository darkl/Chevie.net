// Exact GO ordinary values from TsChevie (MIT, PROVENANCE.md).
// node eng/oracles/go-values.mjs /path/to/pinned/TsChevie [optional-api-bundle]
import assert from 'node:assert/strict';
import {execFileSync} from 'node:child_process';
import {writeFileSync} from 'node:fs';
import {resolve} from 'node:path';
import {pathToFileURL} from 'node:url';
import {polynomial,marked} from './pgsp-data.mjs';
const root=resolve(process.argv[2]),revision='63ea83a9ef4ee32df34d10d5e8aa252e7d74962f';
assert.equal(execFileSync('git',['rev-parse','HEAD'],{cwd:root,encoding:'utf8'}).trim(),revision);
const moduleAt=name=>import(pathToFileURL(resolve(root,'dist/'+name+'.js')));
const a=process.argv[3]?await import(pathToFileURL(resolve(process.argv[3]))):{
  ...await moduleAt('index'),
  similitudes:(await moduleAt('unipotent/class-functions/selection/orthogonal/Similitudes')).similitudes,
  frame:(await moduleAt('unipotent/class-functions/selection/orthogonal/Frame')).frame
};
const R=x=>new a.Rational(...String(x).split('/').map(BigInt));
const payloads=[],pool=new Map(),catalogs=[];
function intern(data){const key=JSON.stringify(data);if(!pool.has(key)){pool.set(key,payloads.length);payloads.push(data);}return pool.get(key);}
function terms(v){
  assert.equal(v.kind,'generic');
  return {nextOffset:v.terms.nextOffset,items:v.terms.items.map(t=>({
    coefficient:polynomial(t.coefficient),arguments:t.phase.arguments,
    powers:t.phase.powers.map(p=>({argument:p.argument,exponent:polynomial(p.exponent)}))
  }))};
}
for(const rank of [2,3,4,5,6])for(const witt of [1,-1])for(const residue of [1,3]) {
  const group={kind:'orthogonal',group:'GO',dimension:2*rank,form:witt===1?'split':'nonsplit',characteristic:0,qMod4:residue};
  const selector=a.ordinaryCharacterSelector(group),rows=selector.characters({limit:100000}),columns=selector.classes({limit:100000});
  assert.equal(rows.nextOffset,null);assert.equal(columns.nextOffset,null);
  const raw=[...a.similitudes(a.frame(group))];assert.equal(raw.length,columns.items.length);
  const datum=a.rootdatum(witt===1?'so':'so-',2*rank),source=new a.GOClassCatalog(datum,'GO');
  const fixed=columns.items.map((c,i)=>{
    const p=raw[i].native.parameter,chart=p.kind==='connected'?p.class:p,d=c.domain;
    const profile={kind:chart.kind,primary:d.slots,scalarOrder:d.fullScalarOrder};
    if(chart.kind==='square'||chart.kind==='square-outer')
      Object.assign(profile,...['plusOne','minusOne','orientation','minusDiscriminant'].filter(k=>chart.orthogonal[k]!==undefined).map(k=>({[k]:chart.orthogonal[k]})));
    else if(chart.exchanged)profile.returnLabel=chart.exchanged.unipotentLabel;
    return source.classInfo(profile).selfDualFixed;
  });
  const cusps=Object.fromEntries(['split','nonsplit'].map(form=>[form,a.unipotentCharacters(a.rootdatum(form==='split'?'so':'so-',8)).characters.findIndex(r=>r.name===(form==='split'?'D4':'.3'))]));
  const pairs=[];
  for(const [ri,r]of rows.items.entries())for(const [ci,c]of columns.items.entries()) {
    const d=r.domain,v=c.domain,outer=v.component===-1;
    if(rank===2&&!(outer||ci%3===0))continue;
    if(rank===3&&!(ri%13===0&&ci%11===0)&&!((ri*17+ci*29)%997===0))continue;
    if(rank>=4) {
      const core=d.positive??d.negative;
      const forkCase=rank===5&&d.positive?.rank===1&&d.negative?.rank===4&&d.negative.degenerate;
      if(d.slots.length||(!forkCase&&(core?.rank!==4||core.characterIndex!==cusps[core.form])))continue;
      if(rank===4&&d.positive&&d.negative)continue;
      if(rank===5&&!forkCase&&d.negative?.rank!==1)continue;
      if(rank===6&&!(d.negative?.rank===2&&d.negative.degenerate))continue;
      if(rank===4&&!(outer&&v.multiplierSquareClass==='nonsquare')&&ci%53!==0)continue;
      if(rank===5&&(forkCase?!(outer&&v.multiplierSquareClass==='nonsquare'&&v.exchanged?.rank===2&&v.slots.length===0):!(outer&&v.multiplierSquareClass==='square'&&[v.plusOne,v.minusOne].some(b=>b?.rank===4&&b.partition[0]>1))))continue;
      if(rank===6&&!(outer&&v.multiplierSquareClass==='nonsquare'&&v.exchanged?.rank===1&&v.slots.length===1&&v.slots[0].partition.join()==='1'))continue;
    }
    const selection={characterId:r.id,classId:c.id},message=selector.expression(selection,{limit:100000});
    const full=terms(message.value);assert.equal(full.nextOffset,null);
    const pages=[...new Set([0,1,full.items.length,full.items.length+2])].map(offset=>({
      offset,limit:1,...terms(selector.expression(selection,{offset,limit:1}).value)}));
    const points=[];
    if(d.slots.every(s=>s.degree<=2)&&v.slots.every(s=>s.degree<=(rank===6?3:2)))
    for(const q of residue===1?[5,9]:[3,7,27]) {
      if(selector.multiplicity(r.id,String(q))==='0'||selector.multiplicity(c.id,String(q))==='0')continue;
      const point=marked(a,{domain:{...v,selfDual:[],selfDualFixed:fixed[ci],scalarOrder:v.fullScalarOrder}},r,q);
      if(!point)continue;
      point.eigenvalues.c=String(R(point.eigenvalues.mu).div(2));
      const gcd=(x,y)=>y===0n?x:gcd(y,x%y);let conductor=1n;
      for(const x of Object.values(point.eigenvalues)){const den=R(x).denominator;conductor=conductor/gcd(conductor,den)*den;}
      if(conductor>128n&&!(rank===6&&d.slots.length===0))continue;
      for(const twist of [0,1]) {
        const eigenvalues={...point.eigenvalues},character=[...point.character,String(twist)];
        if(v.multiplierSquareClass==='square'&&twist===1){eigenvalues.c=String(new a.Rational(1,q-1));eigenvalues.mu=String(new a.Rational(2,q-1));}
        const input={fieldSize:String(q),eigenvalues,character};
        const value=selector.specialize(selection,input);
        assert.equal(value.radicand,'1');assert.deepEqual(value.b.coefficients,['0']);
        points.push({...input,value:value.a});
      }
    }
    pairs.push({...selection,data:intern({degree:polynomial(message.degree),terms:full.items,pages,points})});
  }
  console.log(rank,witt,residue,pairs.length);
  catalogs.push({rank,witt,residue,pairs});
}
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/go-values.json',import.meta.url),
 JSON.stringify([{revision,catalogs,payloads}]).replaceAll('{"characterId":','\n{"characterId":').replaceAll('{"degree":','\n{"degree":')+'\n');
