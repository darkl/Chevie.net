// Exact SL restrictions from the pinned TsChevie API (MIT, see PROVENANCE.md).
import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { rootdatum } from './ts-reference.mjs';
import { characterTerms, coefficients } from './gl-character-data.mjs';

const dist = pathToFileURL(resolve(process.argv[2], 'dist') + '/');
const { specialLinearCharacterExpression, determinantOneJordanClass, symbolicElement, Rational } =
  await import(new URL('index.js', dist));
const { linearCharacterResidues } = await import(new URL(
  'unipotent/class-functions/irreducible/type-a/LinearCharacterDomain.js', dist));

function sample(row, column, power, q, phases, rejectedPhases, rows, invalid = []) {
  const factors = row.map(([character, degree, partition]) => ({ character, degree, partition }));
  const primary = column.map(([orbit, degree, partition]) => ({ orbit, degree, partition }));
  const n = primary.reduce((n, p) => n + p.degree * p.partition.reduce((a, b) => a + b), 0);
  const group = rootdatum('sl', n);
  const parameter = { kind: 'special-linear', primary: primary.map(({ orbit, degree, partition }) =>
    ({ degree, partition, element: symbolicElement(orbit, { fieldDegree: degree }) })) };
  const marked = determinantOneJordanClass(group, parameter, power);
  const e = specialLinearCharacterExpression(group, { factors }, marked);
  assert.equal(e.characterConditions.at(-1).kind, 'determinant-stabilizer-trivial');
  assert.equal(e.terms, e.lift.terms);
  assert.equal(e.degree, e.lift.degree);
  const options = inputs => ({ fieldSize: q, eigenvalues: Object.fromEntries(inputs.map((s, i) =>
    [primary[i].orbit, new Rational(...s.split('/').map(Number))])) });
  const label = e.parameter.specialize(options(phases)).label;
  assert.equal(label.power, power);
  for (const input of rejectedPhases) {
    assert.throws(() => marked.specialize(options(input)), /regularity|equality|declared field|Missing eigenvalue/);
  }
  const outside = determinantOneJordanClass(group, parameter, label.order);
  assert.throws(() => outside.specialize(options(phases)), /outside/);

  const restrictions = rows.map(exponents => {
    const index = e.restrictionIndex(q, exponents);
    const check = () => linearCharacterResidues(e.character, e.characterCoordinates,
      e.characterConditions, BigInt(q), exponents);
    if (index === 1) check();
    else assert.throws(check, /individual SL constituent/);
    return { exponents, index };
  });
  assert(restrictions.some(r => r.index === 1));
  for (const input of invalid) assert.throws(() => e.restrictionIndex(q, input), /disjoint|full Frobenius|exponent/);
  return { factors: e.character.factors, primary, power, order: label.order, q, phases, rejectedPhases,
    restrictions, invalid, twist: e.determinantTwist.map(coefficients), degree: coefficients(e.degree),
    terms: characterTerms(e) };
}

const cusp = [['eta', 2, [1]]];
const principal = [['eta', 1, [1]], ['xi', 1, [1]]];
const elliptic = [['b', 2, [1]]];
const mixed = [['b', 2, [2]]];
const samples = [
  sample([['eta', 1, [1]]], [['x', 1, [1]]], 0, 5, ['0'], [['1/4']], [[0], [3]]),
  ...[0, 1].map(i => sample(cusp, [['x', 1, [2]]], i, 3, ['0'], [['1/4']],
    [[1], [2], [-3]], [[0], [4], []])),
  sample(principal, [['x', 1, [1]], ['y', 1, [1]]], 0, 5, ['1/4', '-1/4'],
    [['0', '1/4'], ['1/2', '1/2'], ['0']], [[1, 0], [1, 3], [0, 2]], [[0, 4]]),
  sample(cusp, elliptic, 0, 5, ['1/6'], [['1/8'], ['1/2']], [[1], [3], [7]], [[6]]),
  sample(principal, elliptic, 0, 5, ['1/6'], [], [[1, 0], [1, 3]]),
  sample([...principal, ['u', 1, [1]]], [['x', 1, [1]], ['y', 1, [1]], ['z', 1, [1]]],
    0, 7, ['0', '1/6', '5/6'], [], [[0, 1, 2], [0, 2, 4]]),
  sample([['psi', 1, [1, 1]], ['eta', 1, [1]]], [['x', 1, [2]], ['y', 1, [1]]],
    0, 7, ['1/6', '2/3'], [['1/6', '5/6']], [[1, 4]]),
  sample([['a', 1, [1]], ['b', 2, [1]]], [['x', 1, [1]], ['y', 2, [1]]],
    0, 2, ['0', '1/3'], [], [[0, 1]]),
  sample([['eta', 3, [1]]], [['b', 3, [1]]], 0, 4, ['1/21'], [], [[1], [7]]),
  ...[0, 1].map(i => sample([['eta', 1, [3, 1]]], mixed, i, 3, ['1/4'], [['0']], [[0], [1]])),
  sample([['eta', 2, [2]]], mixed, 1, 3, ['1/8'], [], [[1], [2]]),
  sample([['psi', 2, [1]], ['eta', 1, [2]]], [['x', 1, [2]], ['b', 2, [1]]],
    0, 5, ['1/4', '1/12'], [['1/4', '1/6']], [[2, 1], [3, 0]]),
  sample([['v', 2, [1]], ['u', 2, [1]]], [['z', 2, [1]], ['a', 2, [1]]],
    0, 5, ['1/24', '-1/24'], [['1/6', '5/6']], [[1, 3], [1, 13]], [[1, 5]]),
  sample([['v', 1, [2]], ['u', 1, [1, 1]]], [['x', 1, [1, 1, 1, 1]]],
    0, 5, ['0'], [], [[0, 2]]),
  sample([['u', 2, [2, 1]]], [['x', 3, [2]]], 1, 3, ['1/13'], [], [[1], [2]]),
];

writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/sl-ordinary.json', import.meta.url),
  '[\n' + samples.map(s => JSON.stringify(s)).join(',\n') + '\n]\n');
console.log('SL expressions:', samples.length, 'terms:', samples.flatMap(s => s.terms).length,
  'indices:', samples.flatMap(s => s.restrictions.map(r => r.index)),
  'invalid rows:', samples.flatMap(s => s.invalid).length,
  'invalid classes:', samples.flatMap(s => s.rejectedPhases).length);
