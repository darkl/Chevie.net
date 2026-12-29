// Odd-field O±(2n,q) character catalogs from TsChevie (MIT, PROVENANCE.md).
// node eng/oracles/o-even-characters.mjs /path/to/pinned/TsChevie [optional-api-bundle]
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { polynomial } from './pgsp-data.mjs';
import { reciprocalStarts } from './similitude-character-data.mjs';

const revision = '892791ded7757462ca32fa365c5282be3c69c1a5';
const cwd = resolve(process.argv[2]);
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd, encoding: 'utf8' }).trim(), revision);
const dist = name => import(pathToFileURL(resolve(cwd, 'dist', name + '.js')));
const local = name => dist('unipotent/class-functions/' + name);
const api = process.argv[3] ? await import(pathToFileURL(resolve(process.argv[3]))) : {
  ...await dist('index'),
  orthogonalRows: (await local('selection/orthogonal/Characters')).rows,
  frame: (await local('selection/orthogonal/Frame')).frame,
  ...await local('irreducible/full-orthogonal/OuterExpression'),
  ...await local('irreducible/orthogonal/OrthogonalCharacterDomain'),
  ...await local('irreducible/even-symplectic/EvenCharacterSpecialization')
};
const catalogs = [], data = [], pools = [];
function intern(table) {
  const keys = new Map();
  return payload => {
    const key = JSON.stringify(payload);
    if (!keys.has(key)) keys.set(key, table.push(payload) - 1);
    return keys.get(key);
  };
}
const metadata = intern(data), pool = intern(pools);
const key = d => JSON.stringify([d.slots, d.positive, d.negative, d.spinorTwist, d.orientation, d.constituent]);
function all(page) {
  assert.equal(page.nextOffset, null);
  return page.items;
}

function parameters(row, character, fields, counts) {
  const { coordinates, conditions } = api.orthogonalCharacterCoordinates(character);
  const inputs = row.inputs.map(i => ({ name: i.name, modulus: polynomial(i.modulus) }));
  assert.deepEqual(inputs, coordinates.map(c => ({ name: c.name,
    modulus: Array.from({ length: c.degree + 1 }, (_, i) => String(c.modulus.coefficient(i))) })));
  const points = [];
  const source = { character, characterCoordinates: coordinates, characterConditions: conditions };
  for (const size of fields.slice(0, 3)) {
    if (counts[fields.indexOf(size)] === '0' || !coordinates.length) continue;
    const q = BigInt(size);
    const starts = reciprocalStarts(api, row.domain.slots, q);
    if (!starts) continue;
    function check(digits, valid) {
      const run = () => api.characterExponents(source, q, { character: digits });
      if (valid) assert.deepEqual(run(), digits);
      else assert.throws(run, RangeError);
      points.push({ size, digits: digits.map(String), valid });
    }
    check(starts, true);
    check(starts.map((v, i) => v - coordinates[i].modulus.evaluate(q).toBigInt()), true);
    check(starts.with(0, 0n), false);
    const pair = conditions.find(c => c.kind === 'distinct-dual-orbits');
    if (pair) check(starts.with(pair.right, -starts[pair.left]), false);
  }
  return { slots: row.domain.slots, inputs, counts, points, conditions,
    multiplicity: polynomial(row.multiplicity),
    capacities: row.capacities.map(c => ({ ...c, available: polynomial(c.available) })) };
}

for (const rank of [2, 3, 4]) for (const witt of [1, -1]) for (const residue of [1, 3]) {
  const group = { kind: 'orthogonal', group: 'O', dimension: 2 * rank,
    form: witt === 1 ? 'split' : 'nonsplit', characteristic: 0, qMod4: residue };
  const selector = api.ordinaryCharacterSelector(group);
  const window = { limit: 10000 };
  const selected = all(selector.characters(window)), columns = all(selector.classes(window));
  const so = all(api.ordinaryCharacterSelector({ ...group, group: 'SO' }).characters(window));
  const byLabel = new Map(so.map(r => [key(r.domain), r]));
  assert.equal(byLabel.size, so.length);
  const raw = [...api.orthogonalRows(api.frame(group))];
  assert.equal(raw.length, selected.length);
  const prefix = selected[0].id.split('/character/')[0], soPrefix = so[0].id.split('/character/')[0];
  const fields = (residue === 1 ? [5n, 9n, 3n ** 100n] : [3n, 7n, 3n ** 101n, 2n ** 61n - 1n]).map(String);
  const entries = selected.map((r, i) => {
    assert.equal(raw[i].label, r.label);
    const d = r.domain, character = raw[i].native.orthogonal;
    const symbols = api.outerSymbols(character);
    assert.equal(api.checkedOrthogonalExtension(symbols, d.extension), d.extension);
    // FullOrthogonalExpression uses one SO row for an extension and the
    // two graph-related orientations, in order, for an induced row.
    const sources = [byLabel.get(key(d))];
    if (symbols.induced) {
      assert.equal(d.orientation, 'even');
      sources.push(byLabel.get(key({ ...d, orientation: 'odd' })));
    }
    const restriction = sources.map(s => {
      assert.ok(s.id.startsWith(soPrefix + '/character/'));
      assert.deepEqual(s.multiplicity, r.multiplicity);
      return s.id.slice(soPrefix.length);
    });
    const counts = fields.map(q => selector.multiplicity(r.id, q));
    assert.ok(r.id.startsWith(prefix + '/character/'));
    return { suffix: r.id.slice(prefix.length), label: r.label, extension: String(d.extension),
      restriction, pool: pool(parameters(r, character, fields, counts)), data: metadata({
        positive: d.positive, negative: d.negative, spinor: d.spinorTwist,
        positiveSymbol: r.marks[0].positive, negativeSymbol: r.marks[0].negative,
        orientation: d.orientation, constituent: d.constituent, degree: polynomial(r.degree) }) };
  });
  const outer = columns.findIndex(c => c.domain.component === -1);
  const sample = [0, outer - 1, outer, outer + 1, columns.length - 1].map(index => {
    const c = columns[index];
    return { index, id: c.id, label: c.label, counts: fields.map(q => selector.multiplicity(c.id, q)) };
  });
  const totals = fields.map((q, i) => {
    const count = entries.reduce((sum, e) => sum + BigInt(pools[e.pool].counts[i]), 0n);
    assert.equal(count, columns.reduce((sum, c) => sum + BigInt(selector.multiplicity(c.id, q)), 0n));
    return String(count);
  });
  console.log(rank, witt, residue, entries.length, entries.filter(r => r.extension === 'induced').length);
  catalogs.push({ rank, witt, residue, prefix, soPrefix, fields, entries, columns: sample, totals });
}

writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/o-even-characters.json', import.meta.url),
  JSON.stringify([{ revision, catalogs, data, pools }]).replaceAll('{"suffix":', '\n{"suffix":')
    .replaceAll('{"slots":', '\n{"slots":').replaceAll('{"positive":', '\n{"positive":') + '\n');
