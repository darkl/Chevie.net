// Odd-field O±(2n,q) ordinary expressions from TsChevie (MIT, PROVENANCE.md).
// node eng/oracles/o-even-values.mjs /path/to/pinned/TsChevie [optional-api-bundle]
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { polynomial, terms } from './so-even-data.mjs';
import { reciprocalStarts } from './similitude-character-data.mjs';

const revision = '892791ded7757462ca32fa365c5282be3c69c1a5';
const cwd = resolve(process.argv[2]);
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd, encoding: 'utf8' }).trim(), revision);
const dist = name => import(pathToFileURL(resolve(cwd, 'dist', name + '.js')));
const local = name => dist('unipotent/class-functions/' + name);
const api = process.argv[3] ? await import(pathToFileURL(resolve(process.argv[3]))) : {
  ...await dist('index'),
  orthogonalRows: (await local('selection/orthogonal/Characters')).rows,
  isometries: (await local('selection/orthogonal/Isometries')).isometries,
  frame: (await local('selection/orthogonal/Frame')).frame,
  fullIsometrySum: (await local('irreducible/orthogonal-variants/FullOrthogonalExpression')).fullIsometrySum
};
const catalogs = [], payloads = [], pool = new Map();
function intern(data) {
  const key = JSON.stringify(data);
  if (!pool.has(key)) pool.set(key, payloads.push(data) - 1);
  return pool.get(key);
}
const number = x => ({ order: x.order, coefficients: x.coefficients.map(String) });
const gcd = (x, y) => y === 0n ? x : gcd(y, x % y);

function* marks(r, c, residue) {
  for (const q of residue === 1 ? [9n, 5n] : [3n, 7n]) {
    const starts = reciprocalStarts(api, r.slots, q), roots = reciprocalStarts(api, c.slots, q);
    if (!starts || !roots) continue;
    const values = c.slots.map((s, i) => new api.Rational(roots[i], q ** BigInt(s.degree) - BigInt(s.sign)));
    // Keep only small cyclotomic fields in the finite fixtures. The symbolic
    // comparison is independent of this choice and includes empty families.
    const order = values.reduce((m, x) => m / gcd(m, x.denominator) * x.denominator, 1n);
    if (order > 96n) continue;
    const eigenvalues = Object.fromEntries(values.map((x, i) => ['x' + (i + 1), x]));
    yield { fieldSize: q, eigenvalues, character: starts };
    if (!r.slots.length && !c.slots.length) break;
  }
}

function* choices(rank, rows, columns) {
  for (const [i, row] of rows.entries()) {
    const d = row.domain;
    // At rank five pair D4 with a plane on the reversing component.
    // The mixed proper samples retain a free split factor instead.
    const four = d.positive?.rank === 4 && new Set(row.marks[0].positive.flat()).size === 4 &&
      row.marks[0].positive.flat().length === 4;
    const outer = four && d.positive.form === 'split' && row.marks[0].positive[1].length === 0 && d.negative?.rank === 1;
    const mixed = four && d.slots.length === 1 && d.slots[0].sign === 1;
    if (rank === 5 && !outer && !mixed) continue;
    for (const [j, column] of columns.entries()) {
      const v = column.domain;
      if (rank === 2) yield [i, j];
      if (rank === 3) {
        // Both signs of a mixed fixed-plane row on matched reciprocal profiles,
        // together with free graph pairs and a spread of mixed class types.
        const line = d.positive?.rank === 1 && d.negative?.rank === 1;
        const mixedLine = line && v.slots.length === 1 && v.slots[0].partition.join() === '1';
        if (mixedLine || (i < 12 && j < 12) || (i * 37 + j * 11) % 223 === 0) yield [i, j];
      }
      if (rank !== 5) continue;
      if (outer && v.component === -1 && [v.plusOne, v.minusOne].some(b => b.partition.join() === '5,3,1'))
        yield [i, j];
      if (mixed && v.component === 1 && v.slots.length === 1 && v.slots[0].sign === 1 &&
          v.plusOne?.form === 'split' && [v.plusOne, v.minusOne].every(b =>
            b?.rank === 2 && ['2,2(11)', '2,2(2)'].includes(b.label))) yield [i, j];
    }
  }
}

for (const rank of [2, 3, 5]) for (const witt of [1, -1]) for (const residue of [1, 3]) {
  const group = { kind: 'orthogonal', group: 'O', dimension: 2 * rank,
    form: witt === 1 ? 'split' : 'nonsplit', characteristic: 0, qMod4: residue };
  const selector = api.ordinaryCharacterSelector(group), frame = api.frame(group);
  const rows = selector.characters({ limit: 10000 }), columns = selector.classes({ limit: 10000 });
  assert.equal(rows.nextOffset, null);
  assert.equal(columns.nextOffset, null);
  const nativeRows = [...api.orthogonalRows(frame)], nativeColumns = [...api.isometries(frame)];
  const rowIds = new Map(), classIds = new Map(), pairs = [];
  let evaluations = 0;
  for (const [i, j] of choices(rank, rows.items, columns.items)) {
    const r = rows.items[i], c = columns.items[j];
    assert.equal(nativeRows[i].label, r.label);
    assert.equal(nativeColumns[j].label, c.label);
    if (!rowIds.has(r.id)) rowIds.set(r.id, rowIds.size);
    if (!classIds.has(c.id)) classIds.set(c.id, classIds.size);
    const selection = { characterId: r.id, classId: c.id };
    const full = selector.expression(selection, { limit: 100000 });
    const all = terms(full.value);
    assert.equal(all.nextOffset, null);
    const pages = [...new Set([0, 1, all.items.length, all.items.length + 1])].map(offset =>
      ({ offset, ...terms(selector.expression(selection, { offset, limit: 1 }).value) }));
    const points = [];
    let sum;
    for (const mark of marks(r.domain, c.domain, residue)) {
      const input = { fieldSize: String(mark.fieldSize), character: mark.character.map(String),
        eigenvalues: Object.fromEntries(Object.entries(mark.eigenvalues).map(([k, x]) => [k, String(x)])) };
      const value = selector.specialize(selection, input);
      const source = nativeRows[i].native;
      sum ??= api.fullIsometrySum(frame.vector, source.orthogonal, nativeColumns[j].native.parameter, source.extension);
      const exact = sum.specialize(mark);
      assert.deepEqual(value.a, number(exact.value));
      assert.deepEqual(value.b.coefficients, ['0']);
      assert.equal(value.radicand, '1');
      assert.equal(exact.terms.length, all.items.length);
      points.push({ ...input, value: value.a, terms: exact.terms.map(t =>
        ({ coefficient: String(t.coefficient), theta: number(t.theta) })) });
      evaluations++;
    }
    const data = intern({ degree: polynomial(full.degree), terms: all.items, pages, points });
    pairs.push({ row: rowIds.get(r.id), column: classIds.get(c.id), data });
  }
  assert.ok(evaluations > 0);
  console.log(rank, witt, residue, pairs.length, evaluations);
  catalogs.push({ rank, witt, residue, rows: [...rowIds.keys()], columns: [...classIds.keys()], pairs });
}

writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/o-even-values.json', import.meta.url),
  JSON.stringify([{ revision, catalogs, payloads }]).replaceAll('{"rank":', '\n{"rank":')
    .replaceAll('{"degree":', '\n{"degree":').replaceAll('{"row":', '\n{"row":') + '\n');
