// Ordered odd-characteristic Sp and SO(odd) families and marked Sp values.
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { power } from './sp-character-data.mjs';

const cwd = resolve(process.argv[2]);
const revision = '1782610c2ca606db3adbe961dbdbd76a5e7d2315';
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd, encoding: 'utf8' }).trim(), revision);
const { ordinaryCharacterSelector } = await import(pathToFileURL(resolve(cwd, 'dist/index.js')));
const file = name => new URL('../../tests/Chevie.Tests/Fixtures/' + name + '.json', import.meta.url);
function polynomial({ terms }) {
  const result = [];
  for (const { twicePower, coefficient } of terms) {
    assert.equal(coefficient.order, 1);
    assert.equal(twicePower % 2, 0);
    while (result.length < twicePower / 2) result.push('0');
    result.push(coefficient.coefficients[0]);
  }
  return result;
}

const catalogs = [];
for (const kind of ['sp', 'so-odd']) for (const rank of [1, 2, 3, 4]) {
  const group = kind === 'sp' ? { kind, rank, characteristic: 0 } : { kind, rank };
  const picker = ordinaryCharacterSelector(group);
  const profiles = new Map();
  function families(side) {
    const page = picker[side]({ limit: 2000 });
    assert.equal(page.nextOffset, null);
    const entries = [];
    for (const [index, f] of page.items.entries()) {
      // At rank four sample the free profiles and retain every pure −1 block.
      if (rank === 4 && index % 41 && !f.marks.some(m => m.negative?.length && !f.domain.slots.length ||
        m.sign === -1 && m.rank === rank)) continue;
      const { slots } = f.domain;
      const capacities = f.capacities.map(c => [c.degree, c.sign, c.required, polynomial(c.available)]);
      const data = { slots, capacities, multiplicity: polynomial(f.multiplicity),
        counts: [3, 5, 7, 9].map(q => String(picker.multiplicity(f.id, q))) };
      const key = JSON.stringify(slots);
      if (!profiles.has(key)) profiles.set(key, data);
      else assert.deepEqual(profiles.get(key), data);
      for (const [i, x] of f.inputs.entries()) {
        const { degree, sign } = slots[i];
        if (side === 'characters') {
          assert.equal(x.name, 'k' + (i + 1));
          assert.deepEqual(polynomial(x.modulus), [String(-sign), ...Array(degree - 1).fill('0'), '1']);
        } else {
          assert.equal(x.name, 'x' + (i + 1));
          const atom = { kind: 'eigenvalue', name: x.name, degree: sign === 1 ? degree : 2 * degree };
          assert.deepEqual(f.domain.tracePairs[i], [atom, { kind: 'power', value: atom, exponent: -1 }]);
        }
      }
      entries.push({ index, id: f.id, label: f.label, profile: [...profiles.keys()].indexOf(key),
        marks: f.marks, centralizer: f.centralizerOrder && polynomial(f.centralizerOrder) });
    }
    return { count: page.items.length, entries };
  }
  const rows = families('characters'), columns = families('classes');
  catalogs.push({ kind, rank, profiles: [...profiles.values()], rows, columns });
  console.log(kind, rank, rows.count, columns.count, rows.entries.length + columns.entries.length, 'checked');
}
writeFileSync(file('reciprocal-selection'), '[\n' + catalogs.map(c =>
  JSON.stringify(c).replaceAll('{"index":', '\n{"index":')).join(',\n') + '\n]\n');

const picker = ordinaryCharacterSelector({ kind: 'sp', rank: 2, characteristic: 0 });
function sample(row, column, q, character, turns) {
  const pair = { characterId: picker.characters({ offset: row, limit: 1 }).items[0].id,
    classId: picker.classes({ offset: column, limit: 1 }).items[0].id };
  const eigenvalues = Object.fromEntries(turns.map((x, i) => ['x' + (i + 1), x]));
  const point = { fieldSize: q, character, eigenvalues };
  const { degree, value } = picker.expression(pair);
  const branches = (value.kind === 'generic' ? [value] : value.branches).map(b => {
    assert.equal(b.terms.nextOffset, null);
    return { residue: b.condition?.residue, coreSign: b.coreCentralSign,
      terms: b.terms.items.map(({ coefficient, phase }) => ({
        coefficient: coefficient.terms,
        arguments: phase.arguments.map(a => (a.kind === 'product' ? a.factors : [a]).map(power)),
        quadratic: phase.powers.map(p => ({ orbit: p.argument.name, exponent: polynomial(p.exponent) })),
      })) };
  });
  return { ...pair, ...point, degree: polynomial(degree), branches, result: picker.specialize(pair, point) };
}
const samples = [
  sample(0, 0, 7, [1, 2], ['1/6', '1/3']),
  sample(8, 8, 3, [1], ['1/10']),
  sample(3, 3, 5, [1], ['1/4']),
  sample(26, 19, 3, [], []),
  sample(11, 11, 5, [1], ['1/4']),
  sample(12, 11, 7, [1], ['1/6']),
  sample(37, 19, 3, [], []),
  sample(38, 19, 9, [], []),
];
writeFileSync(file('reciprocal-sp-values'), JSON.stringify(samples, null, 2) + '\n');
