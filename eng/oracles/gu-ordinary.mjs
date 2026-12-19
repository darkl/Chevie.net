// Exact GU determinant arguments from TsChevie (MIT, see PROVENANCE.md).
import assert from 'node:assert/strict';
import { coefficients } from './gl-character-data.mjs';
import { unitaryTerms } from './gu-character-data.mjs';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { rootdatum } from './ts-reference.mjs';

const dist = pathToFileURL(resolve(process.argv[2], 'dist') + '/');
const classes = new URL('unipotent/class-functions/', dist);
const { unitaryCharacterExpression, symbolicConstant } = await import(new URL('index.js', dist));
const { unitaryReturnSign } = await import(new URL('GeneralLinearClasses.js', classes));
const { symbolicCycleElement } = await import(new URL('symbolic/signed-cycles/SignedCycleData.js', classes));

function sample(row, column) {
  const factors = row.map(([character, degree, partition]) => ({ character, degree, partition }));
  const primary = column.map(([orbit, degree, partition]) => ({ orbit, degree, partition }));
  const n = primary.reduce((n, p) => n + p.degree * p.partition.reduce((a, b) => a + b), 0);
  const marks = primary.map(({ orbit, degree, partition }) => ({
    degree, partition, element: symbolicCycleElement(orbit, degree, unitaryReturnSign(degree), symbolicConstant(1)),
  }));
  const e = unitaryCharacterExpression(rootdatum('u', n), { factors }, marks);
  const coordinates = e.characterCoordinates.map(({ name, degree, modulus }) =>
    ({ name, degree, modulus: coefficients(modulus) }));
  const distinct = e.characterConditions.filter(c => c.kind === 'distinct-dual-orbits')
    .map(c => [c.left, c.right]);
  assert.deepEqual(e.characterConditions.slice(0, factors.length), factors.map((f, coordinate) =>
    ({ kind: 'full-unitary-orbit', coordinate, degree: f.degree })));
  const terms = unitaryTerms(e);
  return { n, factors, primary, coordinates, distinct, degree: coefficients(e.degree), terms };
}

const cuspidalPair = [['eta', 1, [1]], ['xi', 1, [1]]];
const principal = [['eta', 2, [1]]];
const mixed = [['eta', 1, [1, 1]], ['xi', 1, [1]]];
const samples = [
  sample([['t', 1, [1]]], [['x', 1, [1]]]),
  ...[principal, cuspidalPair, [['eta', 1, [1, 1]]]].flatMap(row => [
    sample(row, [['x', 1, [1, 1]]]),
    sample(row, [['x', 1, [2]]]),
    sample(row, [['y', 1, [1]], ['x', 1, [1]]]),
    sample(row, [['b', 2, [1]]]),
  ]),
  sample(mixed, [['x', 1, [1, 1]], ['y', 1, [1]]]),
  sample(mixed, [['x', 1, [2]], ['y', 1, [1]]]),
  sample([['z', 3, [1]]], [['a', 3, [1]]]),
  sample([['t', 1, [2, 1]]], [['a', 1, [3]]]),
  sample([['psi', 2, [1]], ['eta', 1, [2]]], [['x', 1, [2]], ['b', 2, [1]]]),
  sample([['t', 2, [1, 1]]], [['x', 2, [2]]]),
  sample([['t', 2, [2]]], [['x', 2, [1, 1]]]),
  sample([['t', 2, [2]]], [['b', 4, [1]]]),
  sample([['t', 1, [3, 1]]], [['x', 1, [1, 2]], ['a', 1, [1]]]),
  sample([['u', 1, [2, 1]], ['v', 1, [2]]], [['z', 1, [1, 2]], ['a', 1, [1, 1]]]),
  sample([['u', 2, [1]], ['v', 2, [1]], ['w', 2, [1]]],
    [['z', 2, [1]], ['b', 2, [1]], ['c', 2, [1]]]),
  sample([['u', 2, [2, 1]]], [['x', 3, [2]]]),
  sample([['u', 2, [2]], ['v', 1, [1, 1]]], [['z', 2, [1, 1]], ['x', 1, [2]]]),
  sample([['u', 1, [4, 2]]], [['x', 2, [1]], ['z', 1, [1]], ['a', 1, [3]]]),
  sample([['eta', 1, [2]], ['xi', 1, [1]]], [['x', 1, [2]], ['y', 1, [1]]]),
  sample([['t', 1, [2, 1]]], [['x', 1, [1, 1, 1]]]),
  sample([['t', 1, [2, 1]]], [['x', 3, [1]]]),
  sample([['t', 1, [4]]], [['b', 4, [1]]]),
  sample([['a', 2, [1]], ['b', 3, [1]]], [['z', 3, [1]], ['y', 2, [1]]]),
  sample([['u', 3, [2]]], [['x', 2, [3]]]),
  sample([['u', 3, [1, 1]]], [['x', 3, [1, 1]]]),
  sample([['u', 3, [2]]], [['x', 6, [1]]]),
  sample([['u', 1, [6]]], [['x', 3, [2]]]),
  sample([['u', 2, [3]]], [['x', 3, [2]]]),
  sample([['u', 1, [3, 1]], ['v', 2, [1]]], [['x', 2, [1]], ['y', 1, [2]], ['z', 2, [1]]]),
  sample([['u', 1, [8]]], [['b', 4, [1]], ['a', 4, [1]]]),
  sample([['u', 2, [4]]], [['x', 4, [1, 1]]]),
  sample([['u', 3, [3]]], [['z', 9, [1]]]),
  sample([['η', 1, [2, 1]], ['ξ', 3, [2]]], [['a', 3, [2]], ['b', 2, [1]], ['c', 1, [1]]]),
];
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/gu-ordinary.json', import.meta.url),
  '[\n' + samples.map(s => JSON.stringify(s)).join(',\n') + '\n]\n');
console.log('GU ordinary expressions:', samples.length, 'terms:', samples.flatMap(s => s.terms).length);
