// Exact PGL descent from the pinned TsChevie character API (MIT, see PROVENANCE.md).
import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { rootdatum } from './ts-reference.mjs';
import { characterTerms, coefficients } from './gl-character-data.mjs';

const dist = pathToFileURL(resolve(process.argv[2], 'dist') + '/');
const { projectiveLinearCharacterExpression, symbolicElement, Rational } =
  await import(new URL('index.js', dist));
const { linearCharacterResidues } = await import(new URL(
  'unipotent/class-functions/irreducible/type-a/LinearCharacterDomain.js', dist));

function expression(row, column, scalarOrder) {
  const factors = row.map(([character, degree, partition]) => ({ character, degree, partition }));
  const primary = column.map(([orbit, degree, partition]) => ({
    degree, partition, element: symbolicElement(orbit, { fieldDegree: degree }),
  }));
  const n = primary.reduce((n, p) => n + p.degree * p.partition.reduce((a, b) => a + b), 0);
  return projectiveLinearCharacterExpression(rootdatum('pgl', n), { factors },
    { kind: 'projective-linear', primary, scalarOrder, conditions: [] });
}

function sample(row, column, order, q, accepted, rejected) {
  const e = expression(row, column, order);
  assert.equal(e.terms, e.lift.terms);
  assert.equal(e.degree, e.lift.degree);
  const central = e.characterConditions.at(-1);
  assert.equal(central.kind, 'scalar-trivial');
  const check = exponents => linearCharacterResidues(e.character, e.characterCoordinates,
    e.characterConditions, BigInt(q), exponents);
  for (const input of accepted) check(input);
  for (const input of rejected) assert.throws(() => check(input), /scalar-trivial|disjoint|full Frobenius|exponent/);
  const primary = column.map(([orbit, degree, partition]) => ({ orbit, degree, partition }));
  return { factors: e.character.factors, primary, scalarOrder: e.scalarCondition.order,
    weights: central.weights, modulus: coefficients(central.modulus), degree: coefficients(e.degree),
    terms: characterTerms(e), q, accepted, rejected };
}

const cuspidal = [['eta', 2, [1]]];
const elliptic = [['b', 2, [1]]];
const principal = [['eta', 1, [1]], ['xi', 1, [1]]];
const split = [['x', 1, [1]], ['y', 1, [1]]];
const samples = [
  sample([['eta', 1, [1]]], [['x', 1, [1]]], 1, 5, [[0], [4]], [[1]]),
  sample(cuspidal, elliptic, 2, 3, [[2], [-2], [10]], [[1], [0], [4]]),
  sample(cuspidal, elliptic, 1, 5, [[4], [8]], [[1], [6]]),
  sample(cuspidal, split, 1, 5, [[4]], [[1]]),
  sample(principal, split, 1, 5, [[1, 3], [-1, 1]], [[1, 0], [2, 2], [1]]),
  sample(principal, split, 2, 5, [[1, 3]], [[2, 0]]),
  sample([['psi', 1, [1, 1]], ['eta', 1, [1]]], [['x', 1, [2]], ['y', 1, [1]]],
    1, 7, [[1, 4], [3, 0]], [[1, 5], [2, 2]]),
  sample([['psi', 2, [1]], ['eta', 1, [2]]], [['x', 1, [2]], ['b', 2, [1]]],
    1, 5, [[2, 1], [4, 0]], [[1, 1], [6, 1]]),
  sample([['u', 2, [2]]], [['b', 4, [1]]], 1, 5, [[2], [4]], [[1], [6]]),
  sample([['v', 2, [1]], ['u', 2, [1]]], [['z', 2, [1]], ['a', 2, [1]]],
    1, 5, [[1, 3]], [[2, 10], [1, 2]]),
  sample([['u', 2, [2, 1]]], [['x', 3, [2]]], 1, 7, [[2]], [[1], [8]]),
];

// The PGL(2,3) example in type-a-ordinary-descent.test.ts uses two scalar-related lifts.
const f = expression(cuspidal, elliptic, 2);
const lifts = [1, 3].map(k => f.specialize({
  fieldSize: 3, character: [2], eigenvalues: { b: new Rational(k, 4) },
}));
assert.equal(lifts[0].rationalKey, lifts[1].rationalKey);
assert(lifts.every(v => v.value.equals(2)));
assert.throws(() => expression(cuspidal, elliptic, 3), /positive divisor/);
assert.throws(() => expression(cuspidal, elliptic, 0), /positive divisor/);

writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/pgl-ordinary.json', import.meta.url),
  '[\n' + samples.map(s => JSON.stringify(s)).join(',\n') + '\n]\n');
console.log('PGL expressions:', samples.length, 'terms:', samples.flatMap(s => s.terms).length,
  'accepted:', samples.flatMap(s => s.accepted).length, 'rejected:', samples.flatMap(s => s.rejected).length);
