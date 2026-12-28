// Characteristic-two Sp Jordan and selector metadata (TsChevie MIT, PROVENANCE.md).
// node eng/oracles/sp-characteristic-two-catalog.mjs /path/to/pinned/TsChevie [optional-api-bundle]
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { coefficients } from './gl-character-data.mjs';
import { polynomial } from './pgsp-data.mjs';
const root = resolve(process.argv[2]);
const revision = '3cf1acbf5edd7231241c4f4b31bf71f9d9eaf7a6';
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd: root, encoding: 'utf8' }).trim(), revision);
const a = await import(pathToFileURL(resolve(process.argv[3] ?? resolve(root, 'dist/index.js'))));
const fields = ['2', '4', '8', '16', String(2n ** 100n)];
const catalogs = [];
function native(info) {
  const centralizer = a.projectiveSymplecticJordanCentralizer(info, 2, 1, 1);
  return { name: info.name, profile: info.profile, selfDual: info.selfDualClasses.map(b => {
      assert.equal(b.root, 'unique');
      const choice = a.symplecticBlockClass(b.rank, 1, 2, { label: b.unipotentLabel, characteristic: 2 });
      const epsilonZeroParts = choice.provider.geometricClasses[b.geometricClassIndex].epsilonZeroParts ?? [];
      return { ...b, epsilonZeroParts };
    }),
    multiplicity: coefficients(info.classMultiplicity), centralizer: coefficients(centralizer),
    primary: info.parameter.cycles.map(c => {
      const norm = c.element.constraints.find(t => t.kind === 'norm');
      if (norm) assert.deepEqual(norm.equals, { kind: 'constant', value: 1 });
      return { name: c.element.expression.name, fieldDegree: c.element.field.degree,
        normToDegree: norm?.toDegree ?? null };
    })
  };
}
for (const rank of [1, 2, 3, 4]) {
  const datum = a.rootdatum('sp', 2 * rank);
  const catalog = a.symplecticClassTypes(datum, { characteristic: 2 });
  const picker = a.ordinaryCharacterSelector({ kind: 'sp', rank, characteristic: 2 });
  const rows = picker.characters({ limit: 10000 }), columns = picker.classes({ limit: 10000 });
  assert.equal(rows.nextOffset, null); assert.equal(columns.nextOffset, null);
  const types = [...catalog.classTypes];
  assert.equal(types.length, columns.items.length);
  const identity = columns.items.find(c => !c.domain.slots.length &&
    c.label === 'unique ' + '1'.repeat(2 * rank));
  assert.ok(identity);
  function entry(f) {
    return { id: f.id, label: f.label, marks: f.marks, domain: f.domain,
      inputs: f.inputs.map(i => ({ name: i.name, ...(i.kind === 'residue' ?
        { modulus: polynomial(i.modulus) } : { fieldDegree: i.element.expression.degree }) })),
      capacities: f.capacities.map(c => ({ ...c, available: polynomial(c.available) })),
      multiplicity: polynomial(f.multiplicity),
      counts: fields.map(q => picker.multiplicity(f.id, q)) };
  }
  const r = rows.items.map(f => ({ ...entry(f), degree: polynomial(
    picker.expression({ characterId: f.id, classId: identity.id }, { limit: 1 }).degree) }));
  const c = columns.items.map((f, i) => ({ ...entry(f), native: native(types[i]) }));
  assert.throws(() => picker.multiplicity(rows.items[0].id, 3));
  const pools = [];
  for (let degree = 1; degree <= 8; degree++) for (const sign of [1, -1])
    pools.push({ degree, sign, available: coefficients(catalog.orbitCount(degree, sign)) });
  catalogs.push({ rank, fields, pools, rows: r, columns: c,
    classCounts: fields.map(q => String(catalog.classCount(BigInt(q)))),
    rowCounts: fields.map(q => String(r.reduce((n, f) => n + BigInt(f.counts[fields.indexOf(q)]), 0n))) });
  console.log('Sp characteristic two', rank, r.length, c.length);
}
const mixed = [];
function sample(rank, primary, selfDual = []) {
  const catalog = a.symplecticClassTypes(a.rootdatum('sp', 2 * rank), { characteristic: 2 });
  const info = catalog.classInfo({ primary, selfDual });
  const item = native(info);
  mixed.push({ rank, ...item, counts: fields.map(q => {
    const capacities = info.conditions.filter(c => c.kind === 'orbit-capacity');
    return capacities.every(c => c.available.evaluate(BigInt(q)).toBigInt() >= BigInt(c.required)) ?
      String(info.classMultiplicity.evaluate(BigInt(q)).toBigInt()) : '0';
  }) });
}
sample(4, [{ degree: 2, sign: -1, partition: [2] }]);
sample(6, [{ degree: 2, sign: -1, partition: [2] }],
  [{ root: 'unique', rank: 2, unipotentLabel: '(22)' }]);
sample(6, [{ degree: 1, sign: -1, partition: [2] }, { degree: 1, sign: -1, partition: [1, 1] },
  { degree: 1, sign: -1, partition: [2] }]);
for (const label of ['4(11)', '4(2)'])
  sample(5, [{ degree: 3, sign: 1, partition: [1] }],
    [{ root: 'unique', rank: 2, unipotentLabel: label }]);
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/sp-characteristic-two-catalog.json', import.meta.url),
  JSON.stringify([{ revision, fields, catalogs, mixed }]).replaceAll('{"id":', '\n{"id":') + '\n');
