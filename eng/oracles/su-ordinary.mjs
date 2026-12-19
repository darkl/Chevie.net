// Exact SU restrictions from TsChevie (MIT, see PROVENANCE.md).
import assert from 'node:assert/strict';
import { coefficients } from './gl-character-data.mjs';
import { unitaryTerms } from './gu-character-data.mjs';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { rootdatum } from './ts-reference.mjs';

const dist = pathToFileURL(resolve(process.argv[2], 'dist') + '/');
const classes = new URL('unipotent/class-functions/', dist);
const { specialUnitaryCharacterExpression, determinantOneJordanClass, symbolicConstant, Rational } = await import(new URL('index.js', dist));
const { unitaryReturnSign } = await import(new URL('GeneralLinearClasses.js', classes));
const { symbolicCycleElement } = await import(new URL('symbolic/signed-cycles/SignedCycleData.js', classes));

function sample(row, column, power, q, phases, rejectedPhases, rows, invalid = []) {
  const factors = row.map(([character, degree, partition]) => ({ character, degree, partition }));
  const primary = column.map(([orbit, degree, partition]) => ({ orbit, degree, partition }));
  const n = primary.reduce((n, p) => n + p.degree * p.partition.reduce((a, b) => a + b), 0);
  const group = rootdatum('su', n);
  const parameter = { kind: 'special-unitary', primary: primary.map(({ orbit, degree, partition }) =>
    ({ degree, partition, element: symbolicCycleElement(orbit, degree, unitaryReturnSign(degree), symbolicConstant(1)) })) };
  const marked = determinantOneJordanClass(group, parameter, power);
  const e = specialUnitaryCharacterExpression(group, { factors }, marked);
  assert.equal(e.characterConditions.at(-1).kind, 'determinant-stabilizer-trivial');
  assert.equal(e.terms, e.lift.terms);
  assert.equal(e.degree, e.lift.degree);
  const options = inputs => ({ fieldSize: q, eigenvalues: Object.fromEntries(inputs.map((s, i) =>
    [primary[i].orbit, new Rational(...s.split('/').map(Number))])) });
  const label = e.parameter.specialize(options(phases)).label;
  assert.equal(label.power, power);
  for (const input of rejectedPhases) {
    assert.throws(() => marked.specialize(options(input)), /regularity|equality|declared field|norm condition|Missing eigenvalue/);
  }
  const outside = determinantOneJordanClass(group, parameter, label.order);
  assert.throws(() => outside.specialize(options(phases)), /outside/);

  const restrictions = rows.map(exponents => {
    const index = e.restrictionIndex(q, exponents);
    const check = () => e.specialize({ ...options(phases), character: exponents });
    if (index === 1) {
      const value = check();
      assert.equal(value.label.power, power);
      const twist = e.determinantTwist.map((p, i) => p.evaluate(q).toBigInt() + BigInt(exponents[i]));
      const twisted = e.specialize({ ...options(phases), character: twist });
      assert(value.value.equals(twisted.value));
    } else assert.throws(check, /individual SU constituent/);
    return { exponents, index };
  });
  assert(restrictions.some(r => r.index === 1));
  for (const input of invalid) assert.throws(() => e.restrictionIndex(q, input), /disjoint|full Frobenius|exponent/);
  return { factors: e.character.factors, primary, power, order: label.order, q, phases, rejectedPhases,
    restrictions, invalid, twist: e.determinantTwist.map(coefficients), degree: coefficients(e.degree),
    terms: unitaryTerms(e) };
}

const even = [['eta', 2, [1]]];
const pair = [['eta', 1, [1]], ['xi', 1, [1]]];
const regular = [['x', 1, [2]]];
const mixed = [['b', 2, [2]]];
const samples = [
  sample([['eta', 1, [1]]], [['x', 1, [1]]], 0, 3, ['0'], [['1/4']], [[0], [3]]),
  ...[0, 1].map(i => sample(even, regular, i, 5, ['0'], [['1/6'], ['1/8']],
    [[1], [2], [-3], [25]], [[0], [4], []])),
  sample(pair, [['x', 1, [1]], ['y', 1, [1]]], 0, 3, ['1/4', '-1/4'],
    [['0', '1/4'], ['1/2', '1/2'], ['0']], [[1, 0], [1, 3], [0, 2]], [[0, 4]]),
  sample(even, [['b', 2, [1]]], 0, 5, ['1/4'], [['1/8'], ['1/2']], [[1], [2], [7]], [[4]]),
  sample(pair, [['b', 2, [1]]], 0, 5, ['1/4'], [], [[1, 0], [1, 4]]),
  sample([...pair, ['u', 1, [1]]], [['x', 1, [1]], ['y', 1, [1]], ['z', 1, [1]]],
    0, 5, ['0', '1/6', '5/6'], [], [[0, 1, 2], [0, 2, 4]]),
  sample([['psi', 1, [1, 1]], ['eta', 1, [1]]], [['x', 1, [2]], ['y', 1, [1]]],
    0, 5, ['1/6', '2/3'], [['1/6', '5/6']], [[1, 4]]),
  sample([['a', 1, [1]], ['b', 2, [1]]], [['x', 1, [1]], ['y', 2, [1]]],
    0, 5, ['1/6', '1/24'], [['1/6', '1/8']], [[0, 1], [2, 2]]),
  sample([['eta', 3, [1]]], [['b', 3, [1]]], 0, 5, ['1/21'], [['1/126'], ['1/6']], [[1], [7]], [[21]]),
  ...[0, 1].map(i => sample([['eta', 1, [3, 1]]], mixed, i, 5, ['1/8'], [['0'], ['1/24']], [[0], [1]])),
  sample([['eta', 2, [2]]], mixed, 1, 5, ['1/8'], [], [[1], [2]]),
  sample([['psi', 2, [1]], ['eta', 1, [2]]], [['x', 1, [2]], ['b', 2, [1]]],
    0, 5, ['1/6', '1/12'], [['1/6', '1/24']], [[2, 1], [3, 0]]),
  sample([['v', 2, [1]], ['u', 2, [1]]], [['z', 2, [1]], ['a', 2, [1]]],
    0, 5, ['1/24', '-1/24'], [['1/6', '5/6']], [[1, 5], [1, 13]], [[1, 19]]),
  sample([['v', 1, [2]], ['u', 1, [1, 1]]], [['x', 1, [1, 1, 1, 1]]],
    0, 5, ['0'], [], [[0, 3]]),
  sample([['u', 2, [2, 1]]], [['x', 3, [2]]], 1, 5, ['1/21'], [], [[1], [2]]),
  sample([['a', 1, [1]], ['b', 1, [1]], ['c', 1, [1]], ['d', 1, [1]]],
    [['x', 1, [4]]], 3, 7, ['1/4'], [['1/8']], [[0, 1, 2, 3], [0, 2, 4, 6]]),
  sample([['t', 1, [3]]], [['x', 1, [3]]], 2, 2, ['1/3'], [], [[0], [1]]),
  sample([['t', 1, [4]]], [['x', 4, [1]]], 0, 3, ['1/20'], [['1/80']], [[1]]),
];

writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/su-ordinary.json', import.meta.url),
  '[\n' + samples.map(s => JSON.stringify(s)).join(',\n') + '\n]\n');
console.log('SU expressions:', samples.length, 'terms:', samples.flatMap(s => s.terms).length,
  'indices:', samples.flatMap(s => s.restrictions.map(r => r.index)),
  'invalid rows:', samples.flatMap(s => s.invalid).length,
  'invalid classes:', samples.flatMap(s => s.rejectedPhases).length);
