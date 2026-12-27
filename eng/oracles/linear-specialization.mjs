// Exact public TsChevie selector and native expression values (MIT, see PROVENANCE.md).
import assert from 'node:assert/strict';
import { execFileSync } from 'node:child_process';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';

const cwd = resolve(process.argv[2]);
const revision = 'b4758da8c762c2bf8af754dcc20051fb264cf060';
assert.equal(execFileSync('git', ['rev-parse', 'HEAD'], { cwd, encoding: 'utf8' }).trim(), revision);
const { ordinaryCharacterSelector, rootdatum, Rational, unitaryCharacterExpression,
  generalLinearCharacterExpression } = await import(pathToFileURL(resolve(cwd, 'dist/index.js')));
const cases = [];

function sample(kind, dimension, row, column, q, phases, exponents, valid = true) {
  const picker = ordinaryCharacterSelector({ kind, dimension });
  const r = picker.characters({ offset: row, limit: 1 }).items[0];
  const c = picker.classes({ offset: column, limit: 1 }).items[0];
  const pair = { characterId: r.id, classId: c.id };
  const point = { fieldSize: String(q), character: exponents.map(String),
    eigenvalues: Object.fromEntries(phases.map((x, i) => ['x' + (i + 1), x])) };
  const data = { kind, dimension, row: r.label, column: c.label, q: point.fieldSize,
    phases, exponents: point.character, valid };
  const evaluate = kind === 'gl' ? generalLinearCharacterExpression : unitaryCharacterExpression;
  const factors = r.domain.slots.map((s, i) => ({ ...s, character: r.inputs[i].name }));
  const primary = c.domain.slots.map((s, i) => ({ ...s, element: c.inputs[i].element }));
  const expr = evaluate(rootdatum(kind === 'gl' ? 'gl' : 'u', dimension), { factors }, primary);
  const native = () => expr.specialize({
    fieldSize: BigInt(q), character: exponents.map(BigInt),
    eigenvalues: Object.fromEntries(Object.entries(point.eigenvalues).map(([name, x]) =>
      [name, new Rational(...x.split('/').map(BigInt))])),
  });
  if (!valid) {
    assert.throws(() => picker.specialize(pair, point), RangeError);
    assert.throws(native, RangeError);
    cases.push(data);
    return;
  }
  const selected = picker.specialize(pair, point);
  const { value, terms } = native();
  assert.deepEqual(selected.a, value.toJSON());
  assert.deepEqual(selected.b.coefficients, ['0']);
  cases.push({ ...data, degree: String(expr.degree.evaluate(BigInt(q))), value, terms });
}

// The first principal pair, large exponents and extension fields from
// ordinary-selection.test.ts and ordinary-field-counts.test.ts.
sample('gl', 2, 0, 0, 5, ['0', '1/2'], [0, 1]);
sample('gl', 2, 0, 1, 2n ** 64n, ['0'], [0, 1]);
sample('gu', 1, 0, 0, 3, ['1/4'], [9007199254740993n]);
sample('gu', 2, 3, 3, 3, ['1/8'], [1]);
sample('gu', 2, 2, 3, 3, ['1/8'], [1]);
sample('gu', 3, 7, 7, 2, ['1/9'], [1]);
for (const j of [1, 2, 3, 8, 7]) {
  for (const k of [1, 8]) sample('gu', 3, 7, j === 7 ? 4 : 7, 3, [j + '/28'], [k]);
}
sample('gu', 3, 7, 7, 3, ['7/28'], [1], false);
sample('gu', 3, 7, 7, 3, ['1/28'], [7], false);
sample('gu', 3, 7, 7, 3, ['1/728'], [1], false);
for (const j of [1, 3]) sample('gl', 3, 7, 7, 2, [j + '/7'], [1]);

for (const kind of ['gl', 'gu']) {
  const gl = kind === 'gl';
  const period = gl ? 2 : 4;
  const conjugate = gl ? 3 : 5;
  sample(kind, 3, 1, 1, 3, ['0', '1/' + period], [-1, 0]);
  sample(kind, 4, 10, 3, 3, ['0', '1/' + period, '-1/8'], [-1, 1]);
  sample(kind, 4, 19, 21, 3, ['1/16'], [-1]);
  sample(kind, 6, 97, 101, 3, [gl ? '1/26' : '1/28'], [1]);
  sample(kind, 4, 18, 18, 3, ['1/8', conjugate + '/8'], [1, -1], false);
  sample(kind, 4, 18, 18, 3, ['1/8', '-1/8'], [1, conjugate], false);
  // A torus miss must still check both spectra.
  sample(kind, 2, 0, 3, 3, ['1/8'], [0, 1]);
  sample(kind, 2, 0, 3, 3, ['1/2'], [0, 1], false);
  sample(kind, 2, 0, 3, 3, ['1/8'], [0, period], false);
  sample(kind, 1, 0, 0, 6, ['0'], [0], false);
}
const file = new URL('../../tests/Chevie.Tests/Fixtures/linear-specialization.json', import.meta.url);
writeFileSync(file, '[\n' + cases.map(s => JSON.stringify(s)).join(',\n') + '\n]\n');
console.log(cases.length, 'points,', cases.filter(c => c.valid).length, 'valid,',
  cases.flatMap(c => c.terms ?? []).length, 'ordered contributions');
