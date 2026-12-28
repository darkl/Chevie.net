// Exact ordinary values through the odd SO public selector (MIT, see PROVENANCE.md).
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { power } from './sp-character-data.mjs';

const cwd = resolve(process.argv[2]);
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd, encoding: 'utf8' }).trim(),
  '1782610c2ca606db3adbe961dbdbd76a5e7d2315');
const a = await import(pathToFileURL(resolve(cwd, 'dist/index.js')));
if (process.argv.includes('--large-only')) { largeFields(); process.exit(0); }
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
function marks(family, q) {
  const chosen = [], seen = new Set();
  for (const s of family.domain.slots) {
    const m = BigInt(q) ** BigInt(s.degree) - BigInt(s.sign);
    let found = false;
    for (let k = 1n; k < m; k++) {
      const phases = new Set();
      let x = k;
      for (let j = 0; j < s.degree; j++) {
        for (const y of [x, (m - x) % m]) phases.add(String(new a.Rational(y, m)));
        x = x * BigInt(q) % m;
      }
      if (phases.size !== 2 * s.degree || [...phases].some(x => seen.has(x))) continue;
      chosen.push(k);
      for (const x of phases) seen.add(x);
      found = true;
      break;
    }
    if (!found) return;
  }
  return chosen;
}
function formalPower(node) {
  if (node.kind === 'frobenius' && node.value.kind === 'norm')
    return { ...power(node.value), frobenius: node.power };
  if (node.kind === 'power' && node.value.kind === 'frobenius' && node.value.value.kind === 'norm')
    return { ...formalPower(node.value), exponent: node.exponent };
  return power(node);
}
function terms(b) {
  assert.equal(b.terms.nextOffset, null);
  return b.terms.items.map(t => ({ coefficient: polynomial(t.coefficient),
    arguments: t.phase.arguments.map(x => (x.kind === 'product' ? x.factors : [x]).map(formalPower)),
    powers: t.phase.powers.map(x => {
      assert.equal(x.argument.kind, 'eigenvalue');
      return { orbit: x.argument.name, exponent: polynomial(x.exponent) };
    }),
  }));
}
const catalogs = [];
function catalog(rank, pairs) {
  const p = a.ordinaryCharacterSelector({ kind: 'so-odd', rank });
  const rows = p.characters({ limit: 20000 }).items;
  const columns = p.classes({ limit: 20000 }).items;
  const data = [];
  for (const [r, c] of pairs(rows, columns)) {
    const row = typeof r === 'number' ? rows[r] : rows.find(x => x.label === r);
    const column = typeof c === 'number' ? columns[c] : columns.find(x => x.label === c);
    assert.ok(row, String(r)); assert.ok(column, String(c));
    const pair = { characterId: row.id, classId: column.id };
    const f = p.expression(pair);
    const branches = (f.value.kind === 'generic' ? [f.value] : f.value.branches).map(b => ({
      residue: b.condition?.residue, terms: terms(b),
    }));
    const points = [];
    for (const q of [3, 5, 9]) {
      const character = marks(row, q), classMarks = marks(column, q);
      if (!character || !classMarks) continue;
      const eigenvalues = Object.fromEntries(column.domain.slots.map((s, i) =>
        ['x' + (i + 1), String(new a.Rational(classMarks[i], BigInt(q) ** BigInt(s.degree) - BigInt(s.sign)))]));
      const point = { fieldSize: q, character: character.map(String), eigenvalues };
      const value = p.specialize(pair, point);
      assert.deepEqual(value.b, { order: 1, coefficients: ['0'] });
      assert.equal(value.radicand, '1');
      points.push({ ...point, degree: String(f.degree.terms.reduce((v, t) =>
        v.add(new a.Rational(...t.coefficient.coefficients[0].split("/").map(BigInt)).mul(BigInt(q) ** BigInt(t.twicePower / 2))),
        new a.Rational(0)).toBigInt()), value: value.a });
    }
    data.push({ ...pair, row: row.label, column: column.label, degree: polynomial(f.degree), branches, points });
  }
  catalogs.push({ rank, pairs: data });
  console.log('SO(' + (2 * rank + 1) + ')', data.length, 'ordered pairs');
}
for (const rank of [1, 2]) catalog(rank, (rows, columns) =>
  rows.flatMap((_, r) => columns.map((_, c) => [r, c])));
catalog(3, () => [
  [65, 114], [65, 119], [65, 45], [65, 46], [65, 53], [65, 54],
  [75, 45], [109, 45], [115, 46], [126, 119],
  [2, 2], [3, 3], [4, 5], [7, 6], [15, 8], [22, 22], [0, 130], [20, 20], ...Array.from({ length: 14 }, (_, i) => [65, 56 + i]),
]);
catalog(4, (rows) => [...rows.filter(r => !r.domain.slots.length &&
  r.marks[0].positive.flat().reduce((v, x) => v + x, 0) === 3 &&
  r.marks[0].negative.flat().reduce((v, x) => v + x, 0) === 3).flatMap(r =>
  ['+ 531(11,11)', '+ 531(11,2)', '+ 531(2,11)', '+ 531(2,2)'].map(c => [r.label, c])), ['(0 | ) +2[1,1]', '+ 1 +4[1]'],
  ['(0 | ) −2[1,1]', '+ 1 +4[1]']]);
catalog(6, (rows) => ['+ 531(11,11) − split 2,2(11)', '+ 531(11,2) − split 2,2(11)',
  '+ 531(2,11) − split 2,2(11)', '+ 531(2,2) − split 2,2(11)'].map(c =>
  [rows.find(r => r.label === '(0,1,2,3,4 | )').label, c]));
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/so-odd-values.json', import.meta.url),
  '[\n' + catalogs.map(c => JSON.stringify(c).replaceAll('{"characterId":', '\n{"characterId":')).join(',\n') + '\n]\n');


// GL(4, q²) inside SO(17) with two repeated degree-four class blocks.
// Genuine norms coexist with Frobenius powers and products in this example.
const x = a.symbolicElement('x1', { fieldDegree: 4 });
const native = a.orthogonalCharacterExpression(a.rootdatum('so', 17),
  { factors: [{ degree: 2, sign: 1, partition: [2, 2], character: 'eta' }] },
  { kind: 'odd-orthogonal', stratum: 'semisimple-cycles',
    cycles: [{ length: 4, sign: 1, multiplicity: 2, unipotentPartition: [1, 1], element: x }],
    plusOne: { rank: 0 } });
const coefficients = p => Array.from({ length: p.degree + 1 }, (_, i) => String(p.coefficient(i)));
const nativeTerms = native.terms.map(t => ({
  coefficient: coefficients(t.coefficient),
  arguments: t.theta.argument.map(v => (v.kind === 'product' ? v.factors : [v]).map(formalPower)),
  powers: [],
}));
const normValue = native.specialize({ fieldSize: 3, eigenvalues: { x1: new a.Rational(1, 80) }, character: [1] });
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/so-odd-norms.json', import.meta.url),
  JSON.stringify([{ degree: coefficients(native.degree), terms: nativeTerms, value: normValue.value.toJSON() }], null, 2) + '\n');
console.log('SO(17)', nativeTerms.length, 'direct norm terms');

function largeFields() {
  const selector = a.ordinaryCharacterSelector({ kind: 'so-odd', rank: 1 });
  const rows = selector.characters().items, columns = selector.classes().items;
  const result = [];
  for (const [fieldSize, row, column, eigenvalues, character] of [
    [3n ** 101n, 5, 2, {}, []],
    [3n ** 100n, 5, 2, {}, []],
    [3n ** 100n, 0, 0, { x1: '1/5' }, ['1']],
    [(2n ** 31n - 1n) ** 4n, 0, 0, { x1: '1/5' }, ['1']],
  ]) {
    const pair = { characterId: rows[row].id, classId: columns[column].id };
    const point = { fieldSize: String(fieldSize), eigenvalues, character };
    const value = selector.specialize(pair, point);
    assert.deepEqual(value.b, { order: 1, coefficients: ['0'] });
    assert.equal(value.radicand, '1');
    result.push({ ...pair, ...point, degree: String(row === 5 ? 1 : fieldSize + 1n), value: value.a });
  }
  writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/so-odd-large.json', import.meta.url),
    JSON.stringify(result, null, 2) + '\n');
  console.log('SO(3)', result.length, 'arbitrary-precision marked values');
}
largeFields();
