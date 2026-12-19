// Exact PGU descent from TsChevie (MIT, see PROVENANCE.md).
import assert from 'node:assert/strict';
import { coefficients } from './gl-character-data.mjs';
import { unitaryTerms } from './gu-character-data.mjs';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { rootdatum } from './ts-reference.mjs';

const dist = pathToFileURL(resolve(process.argv[2], 'dist') + '/');
const classes = new URL('unipotent/class-functions/', dist);
const { projectiveUnitaryCharacterExpression, symbolicConstant, Rational } = await import(new URL('index.js', dist));
const { unitaryReturnSign } = await import(new URL('GeneralLinearClasses.js', classes));
const { symbolicCycleElement } = await import(new URL('symbolic/signed-cycles/SignedCycleData.js', classes));

const { linearCharacterResidues } = await import(new URL('irreducible/type-a/LinearCharacterDomain.js', classes));
const { projectiveSpectrum } = await import(new URL('catalogs/projective/ScalarStabilizer.js', classes));

function expression(row, column, scalarOrder) {
  const factors = row.map(([character, degree, partition]) => ({ character, degree, partition }));
  const primary = column.map(([orbit, degree, partition]) => ({
    degree, partition, element: symbolicCycleElement(orbit, degree, unitaryReturnSign(degree), symbolicConstant(1)),
  }));
  const n = primary.reduce((n, p) => n + p.degree * p.partition.reduce((a, b) => a + b), 0);
  // TsChevie calls the adjoint root datum 'psu'. Its full fixed-point group is PGU.
  return projectiveUnitaryCharacterExpression(rootdatum('psu', n), { factors },
    { kind: 'projective-unitary', primary, scalarOrder, conditions: [] });
}

function sample(row, column, order, q, accepted, rejected, lifts = [], invalid = []) {
  const e = expression(row, column, order);
  assert.equal(e.terms, e.lift.terms);
  assert.equal(e.degree, e.lift.degree);
  const central = e.characterConditions.at(-1);
  assert.equal(central.kind, 'scalar-trivial');
  const check = exponents => linearCharacterResidues(e.character, e.characterCoordinates,
    e.characterConditions, BigInt(q), exponents, -1);
  for (const input of accepted) check(input);
  for (const input of rejected) assert.throws(() => check(input), /scalar-trivial|disjoint|full Frobenius|exponent/);
  const checkLift = phases => projectiveSpectrum(e.parameter, {
    fieldSize: q, eigenvalues: Object.fromEntries(column.map(([name], i) => [name, new Rational(...phases[i])])),
  }, -1);
  for (const phases of lifts) checkLift(phases);
  for (const phases of invalid) assert.throws(() => checkLift(phases), RangeError);
  const primary = column.map(([orbit, degree, partition]) => ({ orbit, degree, partition }));
  const terms = unitaryTerms(e);
  return { factors: e.character.factors, primary, scalarOrder: e.scalarCondition.order,
    weights: central.weights, modulus: coefficients(central.modulus), degree: coefficients(e.degree),
    terms, q, accepted, rejected, lifts, invalid };
}

const determinant = [['eta', 1, [2]]];
const principal = [['eta', 2, [1]]];
const even = [['b', 2, [1]]];
const cuspidal = [['eta', 1, [1]], ['xi', 1, [1]]];
const pair = [['x', 1, [1]], ['y', 1, [1]]];
const decorated = [['x', 1, [2]], ['y', 1, [2]]];
const row4 = [['eta', 1, [3, 1]]];
const samples = [
  sample([['t', 1, [1]]], [['x', 1, [1]]], 1, 3, [[0], [-4]], [[2]], [[[1, 4]]], [[[1, 8]]]),
  sample(determinant, even, 2, 3, [[2], [-2], [6]], [[1], [3], []],
    [[[1, 8]], [[3, 8]], [[-1, 8]]], [[[1, 4]], [[1, 3]]]),
  sample(determinant, even, 1, 3, [[2]], [[1]], [], [[[1, 8]]]),
  sample(principal, even, 1, 5, [[6], [-6], [30]], [[2], [4], [12], [0]], [[[1, 24]], [[5, 24]]]),
  sample(principal, pair, 1, 5, [[6]], [[4], [12]], [[[0], [1, 6]]], [[[0], [1, 2]]]),
  sample(cuspidal, pair, 2, 3, [[1, 3], [-1, 1]], [[1, 1], [0, 2], [1]],
    [[[0], [1, 2]], [[1, 4], [3, 4]]], [[[0], [0]], [[0], [1, 4]]]),
  sample(cuspidal, even, 2, 3, [[1, 3]], [[0, 2]]),
  sample(row4, decorated, 2, 3, [[1], [2]], [[1, 2]], [[[0], [1, 2]], [[1, 4], [3, 4]]],
    [[[0], [1, 4]]]),
  sample(row4, [['x', 1, [2]], ['y', 1, [1, 1]]], 1, 3, [[1]], [[]], [[[0], [1, 2]]]),
  sample(row4, [['x', 1, [2]], ['y', 1, [1, 1]]], 2, 3, [[1]], [[]], [], [[[0], [1, 2]]]),
  sample([['psi', 1, [1, 1]], ['eta', 1, [1]]], [['x', 1, [2]], ['y', 1, [1]]],
    1, 5, [[1, 4], [3, 0]], [[1, 2], [2, 2]], [[[0], [1, 6]]]),
  sample([['psi', 2, [1]], ['eta', 1, [2]]], [['x', 1, [2]], ['b', 2, [1]]],
    1, 5, [[2, 2], [6, 0]], [[2, 1], [4, 1]], [[[0], [1, 24]]]),
  sample([['u', 2, [2]]], [['b', 4, [1]]], 1, 5, [[3], [6]], [[2], [12]], [[[1, 624]]]),
  sample([['v', 2, [1]], ['u', 2, [1]]], [['z', 2, [1]], ['a', 2, [1]]],
    1, 5, [[1, 5], [1, -1]], [[3, 9], [1, 2]], [[[1, 24], [2, 24]]], [[[1, 24], [19, 24]]]),
  sample([['v', 3, [1]]], [['x', 3, [1]]], 1, 3, [[4], [8]], [[2], [0]], [[[1, 28]]], [[[1, 4]], [[1, 728]]]),
  sample([['u', 2, [2, 1]]], [['x', 3, [2]]], 1, 5, [[2]], [[1], [4]], [[[1, 126]]]),
];

// Independent checks on scalar-related representatives from unitary-ordinary.test.ts.
for (const [row, column, exponent, phases, expected] of [
  [determinant, even, 2, [[1], [3]], -1],
  [row4, decorated, 1, [[0, 4], [2, 6]], -1],
]) {
  const e = expression(row, column, 2);
  const lifts = phases.map(values => e.specialize({
    fieldSize: 3, character: [exponent],
    eigenvalues: Object.fromEntries(column.map(([name], i) => [name, new Rational(values[i], 8)])),
  }));
  assert.equal(lifts[0].rationalKey, lifts[1].rationalKey);
  assert(lifts.every(v => v.value.equals(expected)));
}
assert.throws(() => expression(determinant, even, 3), /positive divisor/);
assert.throws(() => expression(determinant, even, 0), /positive divisor/);

writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/pgu-ordinary.json', import.meta.url),
  '[\n' + samples.map(s => JSON.stringify(s)).join(',\n') + '\n]\n');
console.log('PGU expressions:', samples.length, 'terms:', samples.flatMap(s => s.terms).length,
  'accepted:', samples.flatMap(s => s.accepted).length, 'rejected:', samples.flatMap(s => s.rejected).length);
