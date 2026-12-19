// Exact GL unipotent columns from the TsChevie ordinary character API (see PROVENANCE.md).
import assert from 'node:assert/strict';
import { writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { pathToFileURL } from 'node:url';
import { rootdatum, unipotentValues } from './ts-reference.mjs';

const { Rational, generalLinearCharacterExpression, symbolicElement } =
  await import(pathToFileURL(resolve(process.argv[2], 'dist/index.js')));

// A single degree-one dual factor with trivial determinant character has theta = 1
// on every argument. Add exact coefficients without specializing q or the marks.
function coefficients(group, partition, marks) {
  const row = { factors: [{ degree: 1, partition, character: 'theta' }] };
  const { terms } = generalLinearCharacterExpression(group, row, marks);
  const result = [];
  for (const { coefficient, theta } of terms) {
    assert.equal(theta.argument.length, 1);
    assert(coefficient.valuation >= 0);
    for (let i = 0; i <= coefficient.degree; i++)
      result[i] = (result[i] ?? Rational.of(0)).add(coefficient.coefficient(i));
  }
  while (result.length && result.at(-1).numerator === 0n) result.pop();
  return result.map(String);
}

function sample(...input) {
  const primary = input.map(([orbit, degree, partition]) => ({ orbit, degree, partition }));
  const dimension = primary.reduce((n, p) => n + p.degree * p.partition.reduce((a, b) => a + b), 0);
  const marks = primary.map(({ orbit, degree, partition }) => ({
    degree, partition, element: symbolicElement(orbit, { fieldDegree: degree }),
  }));
  const group = rootdatum('gl', dimension);
  const { rowNames, rowPartitions } = unipotentValues(group);
  // The rank-zero Weyl table uses [] for the GL(1) row. Its dual partition is [1].
  const values = rowPartitions.map(p => coefficients(group, dimension === 1 ? [1] : p, marks));
  return { dimension, primary, rowNames, rowPartitions, values };
}

const samples = [
  sample(['a', 1, [1]]),
  sample(['a', 1, [1]], ['b', 1, [1]]),
  sample(['b', 2, [1]]),
  sample(['c', 3, [1]]),
  sample(['a', 1, [1, 1]], ['b', 1, [1]]),
  sample(['a', 1, [2]], ['b', 1, [1]]),
  sample(['b', 2, [1]], ['a', 1, [2]]),
  sample(['b', 2, [1, 1]]),
  sample(['b', 2, [2]]),
  sample(['b', 2, [1]], ['c', 2, [1]]),
  sample(['x', 1, [1, 1]], ['y', 1, [1, 1]]),
  sample(['b', 2, [1]], ['a', 1, [1, 2]]),
  sample(['b', 2, [1, 1]], ['a', 1, [2]]),
  sample(['z', 3, [1, 1]]),
  sample(['a', 1, [2]], ['b', 1, [2]], ['c', 1, [1, 1]]),
  sample(['b', 2, [2, 1]], ['x', 1, [1]]),
  sample(['c', 3, [1]], ['b', 2, [1, 1]], ['a', 1, [1]]),
];
writeFileSync(new URL('../../tests/Chevie.Tests/Fixtures/gl-unipotent-columns.json', import.meta.url),
  '[\n' + samples.map(s => JSON.stringify(s)).join(',\n') + '\n]\n');
console.log('GL unipotent columns:', samples.length, 'values:', samples.flatMap(s => s.values).length);
