// Exact ordinary GL expressions from the pinned TsChevie API (MIT, see PROVENANCE.md).
import { characterTerms, coefficients } from './gl-character-data.mjs';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { rootdatum } from './ts-reference.mjs';

const { generalLinearCharacterExpression, symbolicElement } =
  await import(pathToFileURL(resolve(process.argv[2], 'dist/index.js')));

function sample(row, column) {
  const factors = row.map(([character, degree, partition]) => ({ character, degree, partition }));
  const primary = column.map(([orbit, degree, partition]) => ({ orbit, degree, partition }));
  const n = primary.reduce((n, p) => n + p.degree * p.partition.reduce((a, b) => a + b), 0);
  const marks = primary.map(({ orbit, degree, partition }) => ({
    degree, partition, element: symbolicElement(orbit, { fieldDegree: degree }),
  }));
  const e = generalLinearCharacterExpression(rootdatum('gl', n), { factors }, marks);
  const coordinates = e.characterCoordinates.map(({ name, degree, modulus }) =>
    ({ name, degree, modulus: coefficients(modulus) }));
  const distinct = e.characterConditions.filter(c => c.kind === 'distinct-dual-orbits')
    .map(c => [c.left, c.right]);
  const terms = characterTerms(e);
  return { n, factors, primary, coordinates, distinct, degree: coefficients(e.degree), terms };
}

const principal = [['eta', 1, [1]], ['xi', 1, [1]]];
const cuspidal = [['eta', 2, [1]]];
const mixed = [['eta', 1, [1, 1]], ['xi', 1, [1]]];
const samples = [
  sample([['t', 1, [1]]], [['x', 1, [1]]]),
  ...[principal, cuspidal, [['eta', 1, [1, 1]]]].flatMap(row => [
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
];
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/gl-ordinary.json', import.meta.url),
  '[\n' + samples.map(s => JSON.stringify(s)).join(',\n') + '\n]\n');
console.log('GL ordinary expressions:', samples.length, 'terms:', samples.flatMap(s => s.terms).length);
