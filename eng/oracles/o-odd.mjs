// Odd O and its finite isometry images (TsChevie, MIT, PROVENANCE.md).
// node eng/oracles/o-odd.mjs /path/to/pinned/TsChevie [optional-api-bundle]
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { polynomial } from './pgsp-data.mjs';
import { terms as vectorTerms } from './so-even-data.mjs';
import { reciprocalStarts } from './similitude-character-data.mjs';

const revision = '952529d6ad27e3e27cf618d2855dde93cb8e0867';
const cwd = resolve(process.argv[2]);
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd, encoding: 'utf8' }).trim(), revision);
const dist = name => import(pathToFileURL(resolve(cwd, 'dist', name + '.js')));
const api = process.argv[3] ? await import(pathToFileURL(resolve(process.argv[3]))) : {
  ...await dist('index'), ...await dist('unipotent/class-functions/selection/Reciprocal')
};

const catalogs = [], metadata = [], expressions = [], atoms = [];
function intern(table) {
  const keys = new Map();
  return value => {
    const key = JSON.stringify(value);
    if (!keys.has(key)) keys.set(key, table.push(value) - 1);
    return keys.get(key);
  };
}
const entry = intern(metadata), expression = intern(expressions), atom = intern(atoms);
const number = x => ({ order: x.order, coefficients: x.coefficients.map(String) });
const gcd = (a, b) => b === 0n ? a : gcd(b, a % b);

function terms(value) {
  const vector = vectorTerms(value);
  // Keep the scalar ±1 even when its contribution evaluates to one.
  const items = vector.items.map(({coefficient, arguments: args}, i) => atom({
    coefficient, arguments: args, powers: value.terms.items[i].phase.powers.map(p =>
      ({argument: p.argument, exponent: polynomial(p.exponent)}))
  }));
  return {items, nextOffset: vector.nextOffset};
}

function* marks(row, column, fields) {
  for (const q of fields) {
    const k = reciprocalStarts(api, row.domain.slots, q);
    const x = reciprocalStarts(api, column.domain.slots, q);
    if (!k || !x) continue;
    const phases = x.map((n, i) => {
      const s = column.domain.slots[i];
      return new api.Rational(n, q ** BigInt(s.degree) - BigInt(s.sign));
    });
    const conductor = phases.reduce((m, v) => m / gcd(m, v.denominator) * v.denominator, 1n);
    if (conductor > 96n) continue;
    if (q >= 7n && k.length) {
      const s = row.domain.slots[0];
      k[0] -= q ** BigInt(s.degree) - BigInt(s.sign);
    }
    yield {fieldSize: q, character: k, eigenvalues: Object.fromEntries(phases.map((v, i) => ['x' + (i + 1), v]))};
  }
}

// Indices here refer to the normalized SO labels. Expand every selected
// pair over all four sign combinations in O and over each finite image.
function* samples(rank, rows, columns) {
  for (const [i, r] of rows.entries()) for (const [j, c] of columns.entries()) {
    const s = r.marks[0];
    const mixed = s.positive[0].join() === '0,1,2' || s.negative[0]?.join() === '0,1,2';
    if (rank === 1 || (rank === 2 && (i === j || (13 * i + j) % 11 === 0)) ||
        (rank === 3 && (17 * i + j) % 233 === 0) ||
        (mixed && c.marks.some(b => b.rank === 2) && c.domain.slots.length === rank - 2))
      yield [i, j];
  }
}

for (const rank of [1, 2, 3]) for (const residue of [1, 3]) {
  const model = {kind: 'so-odd', rank};
  const sourceRows = [...api.reciprocalRows(model)], sourceColumns = [...api.oddColumns(model)];
  const vector = api.rootdatum('so', 2 * rank + 1);
  const fields = residue === 1 ? [5n, 9n] : [3n, 7n];
  const sizes = [...fields, 3n ** (residue === 1 ? 100n : 101n)].map(String);
  for (const group of ['O', 'PO-image', 'PSO-image']) {
    const selector = api.ordinaryCharacterSelector({kind: 'orthogonal', group,
      dimension: 2 * rank + 1, form: 'split', characteristic: 0, qMod4: residue});
    const signed = group === 'O', factor = signed ? 2 : 1;
    const window = {limit: 5000};
    const rows = selector.characters(window), columns = selector.classes(window);
    const prefix = rows.items[0].id.split('/character/')[0];
    function entries(page, source) {
      assert.equal(page.nextOffset, null);
      assert.equal(page.items.length, factor * source.length);
      return page.items.map((f, i) => {
        const base = source[Math.floor(i / factor)];
        const sign = signed ? f.marks.at(-1).sign : null;
        assert.equal(sign, signed ? (i % 2 ? -1 : 1) : null);
        assert.deepEqual(f.marks, signed ? [...base.marks, {kind: 'central-scalar', sign}] : base.marks);
        assert.equal(f.label, base.label + (signed ? ' scalar ' + sign : ''));
        assert.ok(f.id.startsWith(prefix + '/'));
        return {suffix: f.id.slice(prefix.length), sign, data: entry({
          label: base.label, inputs: f.inputs.map(t => ({name: t.name, ...(t.kind === 'residue'
            ? {modulus: polynomial(t.modulus)} : {degree: t.element.field.degree})})),
          multiplicity: polynomial(f.multiplicity), counts: sizes.map(q => selector.multiplicity(f.id, q)),
          capacities: f.capacities.map(c => ({...c, available: polynomial(c.available)})),
          ...(f.degree ? {degree: polynomial(f.degree)} : {centralizer: polynomial(f.centralizerOrder)})
        })};
      });
    }
    const characters = entries(rows, sourceRows), classes = entries(columns, sourceColumns), pairs = [];
    for (const [i, j] of samples(rank, sourceRows, sourceColumns)) {
      const row = api.orthogonalRow(sourceRows[i].native), column = sourceColumns[j].native;
      const points = [...marks(sourceRows[i], sourceColumns[j], fields)];
      for (let r = i * factor; r < (i + 1) * factor; r++)
      for (let c = j * factor; c < (j + 1) * factor; c++) {
        const ids = {characterId: rows.items[r].id, classId: columns.items[c].id};
        const full = selector.expression(ids, {limit: 100000});
        const all = terms(full.value);
        assert.equal(all.nextOffset, null);
        const pages = [0, 1, all.items.length + 1].map(offset =>
          ({offset, ...terms(selector.expression(ids, {offset, limit: 1}).value)}));
        const native = signed ? api.orthogonalVariantCharacterExpression(
          {kind: 'o', specialOrthogonal: vector}, {orthogonal: row, centralSign: characters[r].sign},
          {orthogonal: column, scalars: [api.symbolicConstant(classes[c].sign)]})
          : api.orthogonalCharacterExpression(vector, row, column);
        const evaluations = points.map(point => {
          const input = {fieldSize: String(point.fieldSize), character: point.character.map(String),
            eigenvalues: Object.fromEntries(Object.entries(point.eigenvalues).map(([k, x]) => [k, String(x)]))};
          const result = selector.specialize(ids, input), exact = native.specialize(point);
          assert.deepEqual(result.a, number(exact.value));
          assert.deepEqual(result.b.coefficients, ['0']);
          assert.equal(result.radicand, '1');
          assert.equal(exact.terms.length, all.items.length);
          return {...input, value: result.a, terms: exact.terms.map(t =>
            ({coefficient: String(t.coefficient), theta: number(t.theta)}))};
        });
        pairs.push({row: r, column: c, data: expression({terms: all.items, pages, evaluations})});
      }
    }
    catalogs.push({rank, residue, group, sizes, prefix, characters, classes, pairs});
    console.log(group, rank, residue, characters.length, classes.length, pairs.length);
  }
}
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/o-odd.json', import.meta.url),
  JSON.stringify([{revision, catalogs, metadata, expressions, atoms}])
    .replaceAll('{"suffix":', '\n{"suffix":').replaceAll('{"row":', '\n{"row":')
    .replaceAll('{"label":', '\n{"label":').replaceAll('{"terms":', '\n{"terms":') + '\n');
